"""Headless discovery and deterministic review operations shared by Streamlit and CLI."""

from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from itertools import islice
import json
from http.client import HTTPException
from datetime import datetime, timezone
from .policy import library_match, library_value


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

    def unsaved_accessions():
        for accession in geo.search_accessions(query):
            if accession in seen:
                continue
            seen.add(accession)
            visited[accession] = "saved" if accession in saved else "candidate"
            if accession in saved:
                excluded.append(accession)
                report("geo")
            else:
                yield accession

    pending = unsaved_accessions()
    filters = {
        field: {library_value(value) for value in values}
        for field, values in (("library_source", library_sources), ("library_strategy", library_strategies))
        if values
    }
    skipped = Counter()
    report("geo")
    pace = geo.sample_request_pacer()
    if filters:

        def check(gse):
            try:
                series, records = read_records(gse, pace)
            except (OSError, HTTPException, ValueError, KeyError) as error:
                return "unverified", {"error": str(error), "records": {}}
            return library_match(
                records, filters, geo.field_values, geo.EXPORT_FIELDS, geo.MISSING_MATERIAL
            ), {"series": series, "records": records}

        with ThreadPoolExecutor(max_workers=workers) as pool:
            while len(candidates) < limit:
                report("geo")
                batch = list(islice(pending, min(workers, limit - len(candidates))))
                if not batch:
                    break
                report("libraries")
                for gse, (status, retained) in zip(batch, pool.map(check, batch)):
                    checked += 1
                    if status == "matched":
                        candidates.append(gse)
                        metadata[gse] = retained
                    else:
                        skipped[status] += 1
                        visited[gse] = status
                        rejected[gse] = retained
                    report("libraries")
    else:
        for accession in islice(pending, limit):
            candidates.append(accession)
            report("geo")
    result = {
        "retrieved_at": started,
        "total": geo.SEARCH_TOTAL.get(),
        "visited": list(visited.items()),
        "rejected_metadata": rejected,
        "saved": sorted(saved),
        "stop_reason": "limit" if len(candidates) == limit else "exhausted",
        "query": query,
        "limit": limit,
        "excluded": excluded,
        "candidates": candidates,
        "library_sources": library_sources,
        "library_strategies": library_strategies,
        "library_skipped": skipped,
        "metadata": metadata,
        "sra_lookup": {},
    }
    if candidates:
        populate(result, pace, report, read_records, complete)
    report("results")
    return result


def completed_studies(items, process, stop, workers=6):
    """Refill available worker slots without queuing the whole run."""
    pending = iter(items)
    active = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        try:
            while True:
                if not stop.is_set():
                    for item in islice(pending, workers - len(active)):
                        active[pool.submit(process, item)] = item
                if not active:
                    break
                finished, _ = wait(active, return_when=FIRST_COMPLETED)
                for future in finished:
                    yield active.pop(future), future.result()
        finally:
            stop.set()


def effective_screening_row(state, gse):
    """Apply manual review without replacing the original screening evidence."""
    row = state["rows"][gse]
    manual = state.get("manual_decisions", {}).get(gse)
    if row["decision"] != "uncertain" or manual not in ("include", "exclude"):
        return row
    if manual == "include" and (row.get("raw_counts") != "Available" or gse not in state["metadata"]):
        return row
    reason = "Manually included after review." if manual == "include" else "Manually excluded after review."
    return {**row, "decision": manual, "reason": reason}


def review_tables(preview, retained, decisions, geo, sample_fields):
    """Rebuild the draft from the original annotation and catalog snapshot after each review."""
    accepted, reviews = [], []
    for gse in preview["accessions"]:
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
