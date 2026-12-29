"""Headless discovery and deterministic review operations shared by Streamlit and CLI."""

from collections import Counter
from concurrent.futures import FIRST_COMPLETED, CancelledError, ThreadPoolExecutor, wait
from contextvars import copy_context
from itertools import islice
from threading import Event
import json
import re
from http.client import HTTPException
from datetime import datetime, timezone
from urllib.parse import parse_qs, urlsplit
from .execution import STUDY_WORKERS, process_study
from . import conditions, interventions, specimens
from .policy import library_match, library_value


def read_geo_records(geo, gse, pace):
    """Retain only the agreed Series and Sample fields for both clients."""
    series, records = geo.fetch_series_and_samples(gse, pace)
    return geo.retain_series_metadata(series), records


def study_accession(value):
    """Accept a single accession or extract it from an NCBI Series link. Never fetch user URLs."""
    value = value.strip()
    if value.lower().startswith(("https://", "http://")):
        link = urlsplit(value)
        if (
            link.netloc.lower() in ("www.ncbi.nlm.nih.gov", "ncbi.nlm.nih.gov")
            and link.path == "/geo/query/acc.cgi"
        ):
            ids = parse_qs(link.query, keep_blank_values=True).get("acc", [])
            if len(ids) == 1:
                value = ids[0]
    if not re.fullmatch(r"GSE[1-9][0-9]{0,11}", value, re.ASCII | re.I):
        raise ValueError("Enter one GEO Series ID such as GSE138202 or its NCBI GEO link.")
    return value.upper()


def study_accessions(text):
    """Validate the whole input before replacing a run or attempting any retrieval."""
    ids = {}
    for position, value in enumerate(re.split(r"[\s,;]+", text.strip(" \t\r\n,;")), 1):
        if not value:
            continue
        try:
            ids[study_accession(value)] = None
        except ValueError as exc:
            raise ValueError(f"Item {position} must be a GSE ID or an NCBI GEO Series link.") from exc
    if not ids:
        raise ValueError("Enter at least one GSE ID.")
    return list(ids)


def audit_selection(accessions, source, *, parent=None):
    """Freeze an explicit roster. GEO metadata is retrieved only for the requested screening batch."""
    from . import runs

    ids = list(dict.fromkeys(study_accession(gse) for gse in accessions))
    if not ids or source not in ("atlas", "list"):
        raise ValueError("Select a nonempty CRC Atlas cohort or GSE list.")
    if source == "atlas":
        ids.sort(key=lambda gse: int(gse[3:]))
    result = {
        "audit_source": source,
        "retrieved_at": runs.utc(),
        "candidates": ids,
        "limit": len(ids),
        "visited": [(gse, "candidate") for gse in ids],
        "saved": [],
        "excluded": [],
        "exclusion_source": "none",
        "library_sources": (),
        "library_strategies": (),
        "metadata": {},
        "sra_lookup": {},
        "overlap_status": "not_required",
        "check_raw_counts": False,
    }
    runs.begin(result, original={"source": source, "accessions": ids}, parent=parent)
    return result


def discover(
    query,
    *,
    geo,
    atlas,
    read_records,
    populate,
    complete,
    limit,
    library_sources=(),
    library_strategies=(),
    workers=6,
    on_progress=None,
    excluded_ids=None,
    defer_overlap=False,
    cancel=None,
    on_candidates=None,
    run_options=None,
    reuse=None,
    manual_accessions=(),
    manual_only=False,
):
    """Collect unique, unsaved GEO studies that satisfy the active sample filters."""
    started = datetime.now(timezone.utc).isoformat()
    geo.SEARCH_TOTAL.set(None)
    seen = set()
    visited = {}
    rejected = {}
    excluded = []
    candidates = []
    metadata = {}
    checked = 0

    def report(stage):
        if on_progress is not None:
            on_progress(stage, seen=len(seen), saved=len(excluded), checked=checked, matched=len(candidates))

    report("catalog")
    saved = atlas.saved() if excluded_ids is None else set(excluded_ids)
    if any(not geo.GSE.fullmatch(value) for value in saved):
        raise ValueError("The existing catalog contains an invalid GSE accession.")

    from . import runs
    from .progress import Journal

    cancel = cancel or Event()
    skipped = Counter()
    result = {
        "retrieved_at": started,
        "visited": [],
        "rejected_metadata": rejected,
        "saved": sorted(saved),
        "exclusion_source": "atlas" if excluded_ids is None else "provided",
        "query": query,
        "limit": limit,
        "excluded": excluded,
        "candidates": candidates,
        "library_sources": library_sources,
        "library_strategies": library_strategies,
        "library_skipped": skipped,
        "metadata": metadata,
        "sra_lookup": {},
        "pending_stage": "selection",
        "defer_overlap": defer_overlap,
    }
    if manual_accessions:
        result["manual_accessions"] = list(dict.fromkeys(study_accession(g) for g in manual_accessions))
        result["manual_only"] = manual_only
    if run_options is not None:
        runs.begin(result, **run_options)
    journal = Journal(result, {})
    previous = {}
    if reuse:
        result["exclusion_source"] = reuse.get("exclusion_source", "atlas")
        result["continued_from"] = reuse["run"]["run_id"]
        if any(
            reuse.get(key) != result[key]
            for key in ("query", "library_sources", "library_strategies", "limit")
        ):
            raise ValueError("Cannot continue a different search")
        previous = {**reuse.get("rejected_metadata", {}), **reuse.get("metadata", {})}

    def unsaved_accessions():
        if manual_only:
            return
        for accession in geo.search_accessions(query):
            if cancel.is_set():
                break
            if accession in seen:
                continue
            seen.add(accession)
            rank = len(seen)
            visited[accession] = "saved" if accession in saved else "pending"
            if accession in saved:
                excluded.append(accession)
                journal.append("visit", rank, accession, "saved", None)
                report("geo")
            else:
                yield rank, accession

    pending = unsaved_accessions()
    filters = {
        field: {library_value(value) for value in values}
        for field, values in (("library_source", library_sources), ("library_strategy", library_strategies))
        if values
    }
    report("geo")
    pace = geo.sample_request_pacer()

    def check(gse):
        if previous.get(gse, {}).get("records"):
            retained = previous[gse]
        else:
            try:
                series, records = read_records(gse, pace)
            except (OSError, HTTPException, ValueError, KeyError) as error:
                return "unverified", {"error": str(error), "records": {}}
            retained = {"series": series, "records": records}
        return library_match(
            retained["records"], filters, geo.field_values, geo.EXPORT_FIELDS, geo.MISSING_MATERIAL
        ), retained

    if workers < 1:
        raise ValueError("At least one retrieval worker is required")
    if filters:
        # Reserve one possible match for each active task. A rejected study releases
        # its slot immediately, even when an earlier-ranked study is still running.
        active = {}
        exhausted = False
        with ThreadPoolExecutor(max_workers=workers) as pool:
            while active or (not exhausted and not cancel.is_set() and len(candidates) < limit):
                capacity = min(workers, limit - len(candidates)) - len(active)
                if capacity and not exhausted and not cancel.is_set():
                    report("geo")
                    batch = list(islice(pending, capacity))
                    exhausted = len(batch) < capacity
                    if batch:
                        report("libraries")
                        for rank, gse in batch:
                            active[pool.submit(copy_context().run, check, gse)] = (rank, gse)
                if not active:
                    break
                finished, _ = wait(active, return_when=FIRST_COMPLETED)
                for future in finished:
                    rank, gse = active.pop(future)
                    status, retained = future.result()
                    checked += 1
                    if status == "matched":
                        status = "candidate"
                        candidates.append(gse)
                        metadata[gse] = retained
                    else:
                        skipped[status] += 1
                        rejected[gse] = retained
                    visited[gse] = status
                    journal.append("visit", rank, gse, status, retained)
                    report("libraries")
        candidates[:] = [g for g in visited if visited[g] == "candidate"]
    else:
        if not cancel.is_set():
            for rank, accession in islice(pending, limit):
                candidates.append(accession)
                visited[accession] = "candidate"
                record = previous.get(accession)
                if record and record.get("records"):
                    metadata[accession] = record
                else:
                    record = None
                journal.append("visit", rank, accession, "candidate", record)
                report("geo")
                if cancel.is_set():
                    break

    keyword_total = geo.SEARCH_TOTAL.get()
    for gse in result.get("manual_accessions", ()):
        if cancel.is_set():
            break
        if gse in seen:
            continue
        seen.add(gse)
        retained = None
        if gse in saved:
            excluded.append(gse)
            status = "saved"
        else:
            # Match the exact Series under the selected organism and assay, independent of keywords.
            config = result["run"]["config"]
            exact = geo.build_search_query({**config, "search_terms": [gse]})
            if gse not in geo.search_accessions(exact):
                status = "not_found"
            else:
                status, retained = check(gse)
                checked += 1
                if status == "matched":
                    status = "candidate"
                    candidates.append(gse)
                    metadata[gse] = retained
                else:
                    skipped[status] += 1
                    rejected[gse] = retained
        visited[gse] = status
        journal.append("visit", len(seen), gse, status, retained)

    selection = dict(
        total=keyword_total,
        visited=list(visited.items()),
        stop_reason="cancelled" if cancel.is_set() else "limit" if len(candidates) == limit else "exhausted",
        pending_stage="selection" if cancel.is_set() else "metadata",
        candidates=candidates,
        excluded=excluded,
        library_skipped=skipped,
    )
    journal.append("selection", selection)
    result.update(selection)
    result["metadata"] = {g: metadata[g] for g in candidates if g in metadata}
    if candidates and on_candidates:
        on_candidates(tuple(candidates))
    if not cancel.is_set():
        if candidates:
            populate(result, pace, report, read_records, complete, cancel=cancel, journal=journal)
        if not cancel.is_set():
            result.pop("pending_stage", None)
            report("results")
    return result


def append_study(current, addition, geo):
    """Extend discovery without mutating the original run or any screening decisions."""
    (gse,) = addition["candidates"]
    if gse in current["candidates"]:
        raise ValueError(f"{gse} is already in this run.")
    if current.get("pending_stage") or current.get("frozen"):
        raise ValueError("Add studies to a completed, live discovery run.")
    manual = [*current.get("manual_accessions", []), gse]
    visited = [(g, status) for g, status in current["visited"] if g != gse]
    updated = {
        **current,
        "manual_accessions": manual,
        "candidates": [*current["candidates"], gse],
        "visited": [*visited, (gse, "candidate")],
        "metadata": {**current["metadata"], gse: addition["metadata"][gse]},
        "rejected_metadata": {k: v for k, v in current.get("rejected_metadata", {}).items() if k != gse},
        "library_skipped": Counter(status for _, status in visited if status in ("mismatch", "unverified")),
    }
    if current.get("manual_only"):
        run = dict(current["run"])
        for key in ("original", "config"):
            run[key] = {**run[key], "search_terms": manual, "limit": len(manual)}
        updated.update(run=run, limit=len(manual), query=geo.build_search_query(run["config"]))
    if not current["candidates"]:
        # An empty keyword search never initialized overlap tracking.
        for key in ("overlap_status", "overlap_scope", "sra_lookup", "read_overlap", "atlas_index_sha256"):
            if key in addition:
                updated[key] = addition[key]
    elif current.get("overlap_scope") != "eligible" and "read_overlap" in current:
        # An existing all-candidate comparison no longer covers the entire list.
        updated.pop("read_overlap", None)
        updated.pop("atlas_index_sha256", None)
        updated["overlap_status"] = "pending"
    elif current.get("overlap_status") == "not_required":
        updated["overlap_status"] = "awaiting_screening"
    return updated


def plan_overlap(search, state):
    """Keep the comparison roster current and return whether to start the lookup now."""
    if not search:
        return False
    rows = state.get("rows", {})
    if (
        rows
        and search.get("defer_overlap")
        and "overlap_scope" not in search
        and search.get("overlap_status") == "pending"
        and "read_overlap" not in search
    ):
        search["overlap_scope"] = "eligible"
    if search.get("overlap_scope") != "eligible":
        return False
    included = [
        g
        for g in search["candidates"]
        if g in rows and effective_screening_row(state, g)["decision"] == "include"
    ]
    if search.get("overlap_candidates") != included:
        search["overlap_candidates"] = included
        search.pop("read_overlap", None)
        search.pop("atlas_index_sha256", None)
        search["overlap_status"] = "pending"
    if not included:
        search["overlap_status"] = (
            "awaiting_screening" if len(rows) < len(search["candidates"]) else "not_required"
        )
    return search["overlap_status"] == "pending" and not search.get("defer_overlap")


def finish_retrieval(search, state, *, geo, atlas, read_records, cache, cancel=None, on_progress=None):
    """Continue interrupted retrieval or explicitly request a pending overlap comparison."""
    from .progress import Journal

    if search.get("audit_source"):
        raise ValueError("Use screening to retrieve studies for this read-only audit.")
    cancel = cancel or Event()
    if search.get("pending_stage") == "selection":
        old = search["run"]
        return discover(
            search["query"],
            geo=geo,
            atlas=atlas,
            read_records=read_records,
            populate=cache.populate,
            complete=completed_studies,
            limit=search["limit"],
            library_sources=search["library_sources"],
            library_strategies=search["library_strategies"],
            cancel=cancel,
            on_progress=on_progress,
            excluded_ids=search["saved"],
            reuse=search,
            manual_accessions=search.get("manual_accessions", ()),
            manual_only=search.get("manual_only", False),
            defer_overlap=search.get("defer_overlap", False),
            run_options=dict(
                config=old["config"], original=old["original"], widgets=old["widgets"], parent=old["run_id"]
            ),
        )
    if search.get("pending_stage") == "metadata":
        cache.populate(
            search,
            geo.sample_request_pacer(),
            lambda stage: None,
            read_records,
            completed_studies,
            cancel=cancel,
            journal=Journal(search, state),
        )
    else:
        if search.get("overlap_status") == "awaiting_screening" or (
            search.get("defer_overlap") and "overlap_scope" not in search
        ):
            # Explicit discovery-time comparison retains the original all-candidate workflow.
            search["overlap_scope"] = "all"
            search.pop("overlap_candidates", None)
        elif search.get("overlap_status") == "not_required":
            return search
        search["overlap_status"] = "pending"
        search.pop("read_overlap", None)
        search.pop("atlas_index_sha256", None)
        search.setdefault("sra_lookup", {})
        cache.refresh_overlap(
            search, geo.sample_request_pacer(), retry=True, cancel=cancel, journal=Journal(search, state)
        )
    return search


def completed_studies(items, process, stop, workers=STUDY_WORKERS):
    """Refill available worker slots without queuing the whole run."""
    pending = iter(items)
    active = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        try:
            while True:
                if not stop.is_set():
                    for item in islice(pending, workers - len(active)):
                        active[pool.submit(copy_context().run, process_study, stop, process, item)] = item
                if not active:
                    break
                finished, _ = wait(active, return_when=FIRST_COMPLETED)
                for future in finished:
                    item = active.pop(future)
                    try:
                        result = future.result()
                    except CancelledError:
                        if not stop.is_set():
                            raise
                        continue
                    yield item, result
        finally:
            if active:
                stop.set()
                for future in active:
                    future.cancel()


def can_manually_include(state, gse):
    row = state["rows"][gse]
    skipped = state.get("check_raw_counts") is False and row.get("count_status") == "not_checked"
    return gse in state["metadata"] and (row.get("raw_counts") == "Available" or skipped)


def effective_screening_row(state, gse):
    """Apply manual review without replacing the original screening evidence."""
    row = state["rows"][gse]
    manual = state.get("manual_decisions", {}).get(gse)
    if row["decision"] != "uncertain" or manual not in ("include", "exclude"):
        return row
    if manual == "include" and not can_manually_include(state, gse):
        return row
    reason = "Manually included after review." if manual == "include" else "Manually excluded after review."
    return {**row, "decision": manual, "reason": reason}


def review_tables(preview, retained, decisions, geo, sample_fields):
    """Rebuild the draft from the original annotation and catalog snapshot after each review."""
    accepted, reviews = [], []
    for gse in preview["accessions"]:
        if gse in preview.get("annotation_errors", {}):
            # No validated annotation exists for a curator to clarify.
            continue
        study = preview["annotations"][gse]
        if study.get("condition_status") == "review" or not study["conditions"]:
            decision = decisions.get(gse, {})
            status = decision.get("status", "review")
            review = {
                "GEO accession": gse,
                "Status": status,
                "Reason": study.get("condition_review_reason")
                or "Experimental conditions could not be established for all samples.",
            }
            reviews.append(review)
            if status != "clarified":
                continue
            if study.get("claim_review_required"):
                raise ValueError(f"{gse} requires review of the disputed annotation before use.")
            mapping = decision["conditions_by_gsm"]
            if (
                set(mapping) != set(retained[gse]["records"])
                or not mapping
                or len(mapping) != int(study["sample_count"])
            ):
                raise ValueError(f"{gse} needs a condition for every expected GSM.")
            if not decision["source"].strip():
                raise ValueError("Cite the source that defines these conditions.")
            review["Curator evidence"] = decision["source"]
            if any(not isinstance(label, str) or not label.strip() for label in mapping.values()):
                raise ValueError("Enter a condition for every sample.")
            labels = list(dict.fromkeys(label.strip() for label in mapping.values()))
            study = {
                **study,
                "conditions_by_gsm": {gsm: value.strip() for gsm, value in mapping.items()},
                "condition_status": "resolved",
                "condition_review_reason": "",
                "same_condition": len(labels) == 1,
                "conditions": json.dumps(labels, ensure_ascii=False),
                "n_of_conditions": len(labels),
            }
            if "n_of_factors" in study:
                study["n_of_factors"] = conditions.label_factor_count(labels)
        if preview.get("catalog_version", 0) >= 7:
            # Rebuild after manual clarification, without changing the model annotation.
            study = dict(
                study,
                samples_per_group=conditions.samples_per_group(
                    json.loads(study["conditions"]), study["conditions_by_gsm"]
                ),
            )
        accepted.append(study)
    accepted_records = {study["gse"]: retained[study["gse"]]["records"] for study in accepted}
    accepted_samples = {gsm for records in accepted_records.values() for gsm in records}
    # The catalog merger enriches rows in place. Start from the snapshot so an undo also removes GSM memberships.
    existing_samples = {gsm: dict(row) for gsm, row in preview["existing_samples"].items()}
    sample_fields, merged_samples = geo.merge_accepted_sample_rows(
        sample_fields,
        existing_samples,
        accepted,
        accepted_records,
        source="Supabase catalog",
    )
    samples = [
        {field: row.get(field, "") for field in sample_fields}
        for row in merged_samples
        if row["gsm"] in accepted_samples
    ]
    internal = {
        "conditions_by_gsm",
        "interventions_by_gsm",
        "specimens_by_gsm",
        "replicate_details",
        "annotation_evidence",
        "pooling_details",
        "factor_plan",
        "condition_limitation",
    }
    study_rows = [{k: v for k, v in row.items() if k not in internal} for row in accepted]
    # Keep old checkpoints byte-for-byte reproducible until the user prepares a new draft.
    if "intervention_version" in preview:
        if preview["intervention_version"] not in (
            *interventions.PREVIOUS_VERSIONS,
            interventions.VERSION,
            *interventions.MODEL_VERSIONS,
        ):
            raise ValueError("This draft uses an unsupported intervention policy.")
        interventions.enrich(
            study_rows,
            samples,
            accepted,
            accepted_records,
            preview["existing_samples"],
            geo,
            version=preview["intervention_version"],
        )
    if "specimen_version" in preview:
        if preview["specimen_version"] not in (1, specimens.VERSION):
            raise ValueError("This draft uses an unsupported specimen policy.")
        specimens.enrich(
            study_rows,
            samples,
            accepted,
            accepted_records,
            preview["existing_samples"],
            version=preview["specimen_version"],
        )
    return {
        "studies": study_rows,
        "samples": samples,
        "condition_reviews": reviews,
        "condition_decisions": decisions,
        "unresolved": [row["GEO accession"] for row in reviews if row["Status"] == "review"],
    }
