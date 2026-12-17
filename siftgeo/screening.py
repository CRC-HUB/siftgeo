"""Screening orchestration with injectable I/O, callbacks and worker limits."""

from collections import Counter
from contextlib import contextmanager
from http.client import HTTPException
from threading import Event
from time import perf_counter

from . import conditions, runs, workflow
from .progress import Journal
from .policy import CountEvidence, classify_candidate


SCREENING_RESULT_VERSION = 4
RAW_COUNT_RESULT_VERSION = 10


def policy_versions(relevance, strategies):
    prompt = relevance.STRATEGY_PROMPT_VERSION if strategies else relevance.PROMPT_VERSION
    return {
        "screening_result_version": SCREENING_RESULT_VERSION,
        "raw_count_result_version": RAW_COUNT_RESULT_VERSION,
        "library_strategies": strategies,
        "prompt_version": prompt + relevance.RAW_COUNT_PROMPT_SUFFIX,
    }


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
    return CountEvidence.from_checks(gse, result).as_row()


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
    cancel=None,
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
    stop = cancel or Event()
    started = perf_counter()
    study_timings = {gse: {} for gse in selected}
    if isinstance(getattr(classifier, "model", None), str):
        state["model"] = classifier.model
    # A running Streamlit session can retain the previous module during deployment.
    prepare_cached = getattr(relevance, "candidate_study_and_samples", None)
    cached = discovery.setdefault("metadata", {}) if discovery is not None else {}

    journal = Journal(discovery, state)
    model_cursor = 0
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
            reason = "No raw integer counts or RSEM expected counts were verified."
            if counts["count_status"] == "lookup_failed":
                reason = "Count verification failed."
            elif counts["count_status"] == "unverified":
                reason = "Could not resolve count availability or units. Review the file checks."
            elif counts["count_evidence"]:
                reason = f"{counts['count_evidence']}. {reason}"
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

    def timed_candidate(gse):
        with measure_stage(study_timings[gse], "elapsed"):
            return screen_candidate(gse)

    completed = 0
    try:
        for gse, result in completed_studies(selected, timed_candidate, stop):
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
            event["timing"] = study_timings[gse].copy()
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
            calls = getattr(classifier, "provenance", None)
            recent = calls[model_cursor:] if isinstance(calls, list) else []
            model_cursor += len(recent)
            journal.append(
                "screen",
                gse,
                cached.get(gse),
                state["rows"][gse],
                metadata,
                event,
                recent,
                gse in state.get("changed_studies", ()),
            )
            completed += 1
            report(completed, f"{gse} - {warning}" if warning else None)
    finally:
        collect_provenance(state, classifier)
    totals = Counter()
    for timings in study_timings.values():
        totals.update({k: v for k, v in timings.items() if k != "elapsed"})
    for stage in ("metadata", "counts", "relevance"):
        totals.setdefault(stage, 0.0)
    state["screen_timing"] = {"elapsed": perf_counter() - started, "stages": totals, "completed": completed}
    state["batches"][-1].update(
        completed=completed, interrupted=completed < len(selected), timing=state["screen_timing"]
    )
    if workflow.plan_overlap(discovery, state):
        if not stop.is_set():
            refresh(discovery, pace, cancel=stop, journal=journal)
    elif (
        not stop.is_set()
        and discovery is not None
        and discovery.get("overlap_scope") != "eligible"
        and "read_overlap" in discovery
        and not discovery.get("frozen")
    ):
        refresh(discovery, pace)


def prepare_catalog_preview(
    included, retained, classifier, *, geo, catalog, atlas, report, previous=None, cancel=None, workers=6
):
    """Build the proposed study and sample rows from the retained GEO records."""
    started = perf_counter()
    timings = {}
    records_by_study = {gse: retained[gse]["records"] for gse in included}
    included_samples = {gsm for records in records_by_study.values() for gsm in records}
    with measure_stage(timings, "catalog"):
        saved, existing_samples = atlas.preview(included, included_samples)
    already_saved = saved.intersection(included)
    if already_saved:
        raise ValueError(
            f"These studies are already in the catalog ({', '.join(sorted(already_saved))}). Run discovery again."
        )

    catalog_fields = [
        field
        for field in catalog.STUDY_FIELDS
        if field != "comparisons" and field not in geo.RETIRED_STUDY_FIELDS
    ]
    study_fields = list(dict.fromkeys([*catalog_fields, *geo.FIELDS[:7], *geo.COUNT_FIELDS, *geo.FIELDS[7:]]))

    def annotate(gse):
        start = perf_counter()
        study = dict(retained[gse]["study"])
        sample_metadata = [
            {
                "gsm": gsm,
                **{field: geo.field_values(record, keys) for field, keys in geo.EXPORT_FIELDS.items()},
            }
            for gsm, record in records_by_study[gse].items()
        ]
        study["contain_cell_lines"] = study["contain_cell_lines"] or any(
            map(geo.sample_has_cell_line, sample_metadata)
        )
        # A failed annotation must never produce an empty or guessed sample assignment.
        # Keep catalog, merge and cancellation errors outside this per-study boundary.
        try:
            annotation, by_gsm = classifier.classify_with_samples(study, sample_metadata)
        except (ValueError, OSError) as exc:
            error = str(exc).removeprefix(f"{gse}: ") or type(exc).__name__
            return None, error, perf_counter() - start
        study.update(annotation)
        row = {field: study.get(field, "") for field in study_fields}
        return {**row, "conditions_by_gsm": by_gsm}, None, perf_counter() - start

    by_gse = {}
    errors = {}
    elapsed = {}
    calls = getattr(classifier, "provenance", None)
    offset = len(calls) if isinstance(calls, list) else 0
    cancel = cancel or Event()
    with measure_stage(timings, "annotation"):
        for gse, (study, error, duration) in workflow.completed_studies(included, annotate, cancel, workers):
            elapsed[gse] = duration
            if error is not None:
                errors[gse] = error
            else:
                by_gse[gse] = study
            report(len(by_gse) + len(errors))
    if len(by_gse) + len(errors) != len(included):
        return None

    merge_started = perf_counter()
    if isinstance(calls, list):
        # A classifier may have handled earlier runs. Only count this batch, after workers finish.
        cached = set()
        requests = Counter()
        for call in calls[offset:]:
            if call.get("cache"):
                cached.add(call.get("input", {}).get("gse"))
            elif call.get("gse"):
                requests[call["gse"]] += 1
        timings["studies"] = [
            {
                "gse": gse,
                "elapsed": elapsed[gse],
                "cached": gse in cached,
                "requests": requests[gse],
                "failed": gse in errors,
            }
            for gse in included
        ]
    fingerprints = {gse: runs.source_id(retained[gse]) for gse in included}
    archive = dict((previous or {}).get("archived_reviews", {}))
    if previous:
        for gse, decision in previous.get("condition_decisions", {}).items():
            archive[gse] = {
                "decision": decision,
                "annotation": previous["annotations"][gse],
                "source": previous.get("fingerprints", {}).get(gse),
            }
    preview = {
        "fingerprints": fingerprints,
        "archived_reviews": archive,
        "accessions": included,
        "annotations": by_gse,
        "condition_policy": conditions.POLICY["version"],
        "vocabulary_sha256": runs.fingerprint(conditions.POLICY),
        "annotation_errors": {gse: errors[gse] for gse in included if gse in errors},
        "existing_samples": existing_samples,
        "timings": timings,
    }
    decisions = {}
    for gse, saved_review in archive.items():
        if (
            gse in by_gse
            and saved_review["annotation"] == by_gse[gse]
            and saved_review["source"] == fingerprints[gse]
        ):
            decisions[gse] = saved_review["decision"]
    preview.update(workflow.review_tables(preview, retained, decisions, geo, catalog.SAMPLE_FIELDS))
    preview["interpretation_notes"] = conditions.interpretation_notes(by_gse, preview["samples"])
    timings["tables"] = perf_counter() - merge_started
    timings["elapsed"] = perf_counter() - started
    return preview
