"""Headless discovery and deterministic review operations shared by Streamlit and CLI."""

from collections import Counter
from concurrent.futures import FIRST_COMPLETED, CancelledError, ThreadPoolExecutor, wait
from contextvars import copy_context
from itertools import islice
from threading import Event
import json
from http.client import HTTPException
from datetime import datetime, timezone
from .execution import process_study
from .policy import library_match, library_value


def read_geo_records(geo, gse, pace):
    """Retain only the agreed Series and Sample fields for both clients."""
    series, records = geo.fetch_series_and_samples(gse, pace)
    return geo.retain_series_metadata(series), records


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

    selection = dict(
        total=geo.SEARCH_TOTAL.get(),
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


def plan_overlap(search, state):
    """Invalidate an old comparison whenever the effective inclusion set changes."""
    if not search or search.get("overlap_scope") != "eligible":
        return False
    rows = state.get("rows", {})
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
    return search["overlap_status"] == "pending"


def finish_retrieval(search, state, *, geo, atlas, read_records, cache, cancel=None, on_progress=None):
    """Continue interrupted retrieval or explicitly request a pending overlap comparison."""
    from .progress import Journal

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
        if search.get("overlap_status") == "awaiting_screening":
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


def completed_studies(items, process, stop, workers=6):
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
    study_rows = [{k: v for k, v in row.items() if k != "conditions_by_gsm"} for row in accepted]
    return {
        "studies": study_rows,
        "samples": samples,
        "condition_reviews": reviews,
        "condition_decisions": decisions,
        "unresolved": [row["GEO accession"] for row in reviews if row["Status"] == "review"],
    }
