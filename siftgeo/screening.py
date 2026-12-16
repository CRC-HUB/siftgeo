"""Screening orchestration with injectable I/O, callbacks and worker limits."""

from collections import Counter
from contextlib import contextmanager
from http.client import HTTPException
from threading import Event
from time import perf_counter

from . import runs
from .policy import CountEvidence, classify_candidate


SCREENING_RESULT_VERSION = 4
RAW_COUNT_RESULT_VERSION = 7


def supports_screening(discovery):
    config = ((discovery or {}).get("run") or {}).get("config") or {}
    assay = config.get("assay", "").strip().casefold()
    return not assay or assay == "expression profiling by high throughput sequencing"


def verify_counts(supp_file_checker, gse, pace, *, series, records, review_preview):
    try:
        result = supp_file_checker.check_rna_seq(
            gse,
            pace,
            verify_rsem=True,
            review_preview=review_preview,
            series_metadata=series,
            sample_records=records,
            infer_sample_counts=True,
        )
    except supp_file_checker.LOOKUP_ERRORS as exc:
        return CountEvidence(gse=gse, unit="unknown", status="lookup_failed", detail=str(exc)).as_row()
    counts = CountEvidence.from_checks(gse, result).as_row()
    return counts


@contextmanager
def measure_stage(timings, stage):
    started = perf_counter()
    try:
        yield
    finally:
        timings[stage] = perf_counter() - started


def collect_provenance(state, classifier):
    calls = getattr(classifier, "provenance", None)
    if isinstance(calls, list):
        state.setdefault("models", []).extend(calls)
        calls.clear()


def screen(
    selected,
    classifier,
    state,
    *,
    geo,
    relevance,
    discovery_geo_records,
    screen_raw_counts,
    completed_studies,
    report,
    refresh,
    library_strategies=(),
    library_sources=(),
    discovery=None,
):
    if not supports_screening(discovery):
        raise ValueError(
            "The current count verifier supports expression profiling by high throughput sequencing only."
        )
    state.setdefault("batches", []).append(
        {
            "started": runs.utc(),
            "classifier": "llm",
            "selected": list(selected),
            "limit": len(selected),
            "prompt_version": state.get("prompt_version"),
            "retry": [g for g in selected if g in state["rows"]],
        }
    )
    pace = geo.sample_request_pacer()
    stop = Event()
    started = perf_counter()
    study_timings = {gse: {} for gse in selected}
    if isinstance(getattr(classifier, "model", None), str):
        state["model"] = classifier.model
    # A running Streamlit session can retain the previous module during deployment.
    prepare_cached = getattr(relevance, "candidate_study_and_samples", None)
    cached = discovery.setdefault("metadata", {}) if discovery is not None else {}

    verified = {}
    for attempt in state.get("history", []):
        if attempt["stage"] != "screening":
            continue
        evidence = attempt["after"].get("count_verification", {})
        if evidence.get("status") == "present":
            verified[attempt["gse"]] = (attempt["source_sha256"], evidence)

    def screen_candidate(gse):
        if stop.is_set():
            return None
        try:
            with measure_stage(study_timings[gse], "metadata"):
                retained = cached.get(gse, {})
                if retained.get("records") and prepare_cached is not None:
                    series, records = retained["series"], retained["records"]
                    study, samples = prepare_cached(gse, series, records)
                elif discovery and discovery.get("frozen"):
                    raise ValueError("Missing frozen GEO metadata. Refresh discovery to fetch the record.")
                elif (library_sources or library_strategies) and prepare_cached is not None:
                    series, records = discovery_geo_records(gse, pace)
                    cached[gse] = {"series": series, "records": records}
                    study, samples = prepare_cached(gse, series, records)
                else:
                    study, samples, series, records = relevance.fetch_candidate_metadata(gse, pace)
                    series = geo.retain_series_metadata(series)
                    cached[gse] = {"series": series, "records": records}
        except (OSError, HTTPException, ValueError, KeyError) as error:
            warning = None
            if isinstance(error, (OSError, HTTPException)):
                stop.set()
                warning = "GEO retrieval failed. Run GEO search again once connectivity is restored."
            return {"decision": "unverified", "reason": f"Metadata retrieval: {error}"}, None, warning

        if stop.is_set():
            return None
        with measure_stage(study_timings[gse], "counts"):
            previous = verified.get(gse)
            if previous and previous[0] == runs.source_id(cached[gse]):
                counts = CountEvidence.model_validate(previous[1]).as_row()
            else:
                counts = screen_raw_counts(
                    gse, pace, series=series, records=records, review_preview=classifier.review_count_preview
                )
        if counts["raw_counts"] != "Available":
            reason = (
                "Count verification failed."
                if counts["count_status"] == "lookup_failed"
                else "No raw integer counts or RSEM expected counts were verified."
            )
            decision = (
                "unverified" if counts["count_status"] in ("lookup_failed", "unverified") else "exclude"
            )
            return {"decision": decision, "reason": reason, **counts}, None, None
        if stop.is_set():
            return None
        try:
            with measure_stage(study_timings[gse], "relevance"):
                decision = classify_candidate(classifier, study, samples, library_strategies)
        except relevance.CRCRelevanceValidationError as error:
            return (
                {"decision": "unverified", "reason": str(error), **counts},
                None,
                "Invalid study response. Marked unverified.",
            )
        except (OSError, ValueError) as error:
            stop.set()
            return (
                {"decision": "unverified", "reason": str(error), **counts},
                None,
                "CRC classification failed. Stopped starting new studies.",
            )

        metadata = None
        if decision["decision"] in ("include", "uncertain"):
            study = {**study, **{field: counts[field] for field in geo.COUNT_FIELDS}}
            metadata = {"study": study, "samples": samples, "series": series, "records": records}
        return {**decision, **counts}, metadata, None

    completed = 0
    try:
        for gse, result in completed_studies(selected, screen_candidate, stop):
            if result is None:
                continue
            decision, metadata, warning = result
            prior = state["rows"].get(gse)
            state["rows"][gse] = {"gse": gse, **decision}
            state.setdefault("manual_decisions", {}).pop(gse, None)
            previous = state["metadata"].pop(gse, None)
            if metadata is not None:
                state["metadata"][gse] = metadata
            runs.record(
                state,
                "screening",
                gse,
                prior,
                state["rows"][gse],
                reason=decision.get("reason", ""),
                reviewer="automated",
            )
            event = state["history"][-1]
            event["source_sha256"] = runs.source_id(cached.get(gse, {}))
            attempts = state.setdefault("attempts", {})
            attempts[gse] = attempts.get(gse, 0) + 1
            event["attempt"] = attempts[gse]
            event["reason_code"] = (
                "metadata_unverified"
                if "count_status" not in decision
                else decision["count_status"]
                if decision.get("raw_counts") != "Available"
                else "classification_" + decision["decision"]
            )
            if metadata != previous and previous is not None:
                state.setdefault("changed_studies", set()).add(gse)
            completed += 1
            report(completed, f"{gse} - {warning}" if warning else None)
    finally:
        collect_provenance(state, classifier)
    totals = Counter()
    for timings in study_timings.values():
        totals.update(timings)
    state["screen_timing"] = {"elapsed": perf_counter() - started, "stages": totals, "completed": completed}
    if discovery is not None and "read_overlap" in discovery and not discovery.get("frozen"):
        refresh(discovery, pace)
