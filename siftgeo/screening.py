"""Screening orchestration with injectable I/O, callbacks and worker limits."""

from collections import Counter
from contextlib import contextmanager
from http.client import HTTPException
from threading import Event
from time import perf_counter

from . import conditions, interventions, replicates, review_timing, runs, workflow
from .progress import Journal
from .execution import MODEL_LIMIT, track_model_calls
from .policy import CountEvidence, classify_candidate


SCREENING_RESULT_VERSION = 4
RAW_COUNT_RESULT_VERSION = 10


def policy_versions(relevance, strategies, *, check_raw_counts=True):
    prompt = relevance.STRATEGY_PROMPT_VERSION if strategies else relevance.PROMPT_VERSION
    return {
        "screening_result_version": SCREENING_RESULT_VERSION,
        "raw_count_result_version": RAW_COUNT_RESULT_VERSION,
        "check_raw_counts": check_raw_counts,
        "library_strategies": strategies,
        "prompt_version": prompt + relevance.RAW_COUNT_PROMPT_SUFFIX if check_raw_counts else prompt,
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


def unchecked_counts():
    return {
        "raw_counts": "Not checked",
        "count_status": "not_checked",
        "count_terms": "",
        "count_evidence": "",
    }


def sample_exclusion(geo, records):
    """Stop on the first decisive GSM. Absence of a match never establishes eligibility."""
    for checked, (gsm, record) in enumerate(records.items(), start=1):
        if evidence := geo.disqualifying_specimen(record):
            role = evidence["role"]
            return {
                "decision": "exclude",
                "screening_method": "sample_exclusion_v1",
                "samples_checked": checked,
                "reason": f"{gsm} identifies an ineligible cohort ({evidence['quote']}).",
                "evidence": [{"gsm": gsm, **evidence}],
                f"{role}_cohorts_present": "present",
                **unchecked_counts(),
            }
    return None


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
    on_overlap=None,
):
    started = perf_counter()
    if not supports_screening(discovery):
        raise ValueError(
            "The current count verifier supports expression profiling by high throughput sequencing only."
        )
    check_counts = state.setdefault("check_raw_counts", True)
    if discovery is not None:
        discovery["check_raw_counts"] = check_counts
    state.setdefault("batches", []).append(
        {
            "started": runs.utc(),
            "classifier": "llm",
            "check_raw_counts": check_counts,
            "selected": list(selected),
            "limit": len(selected),
            "prompt_version": state.get("prompt_version"),
            "retry": [g for g in selected if g in state["rows"]],
        }
    )
    pace = geo.sample_request_pacer()
    stop = cancel or Event()
    study_timings = {gse: {} for gse in selected}
    if isinstance(getattr(classifier, "model", None), str):
        state["model"] = classifier.model
    # A running Streamlit session can retain the previous module during deployment.
    prepare_cached = getattr(relevance, "candidate_study_and_samples", None)
    metadata_options = {} if check_counts else {"check_raw_counts": False}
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
                study = None
                if retained.get("records") and prepare_cached is not None:
                    series, records = retained["series"], retained["records"]
                elif discovery and discovery.get("audit_source"):
                    # An audit freezes the list up front, then retains full GEO records per batch.
                    series, records = workflow.read_geo_records(geo, gse, pace)
                    if not records:
                        raise ValueError("No GEO sample records were available.")
                    cached[gse] = {"series": series, "records": records}
                elif discovery and discovery.get("frozen"):
                    raise ValueError("Missing frozen GEO metadata. Refresh discovery to fetch the record.")
                elif (library_sources or library_strategies) and prepare_cached is not None:
                    series, records = discovery_geo_records(gse, pace)
                    cached[gse] = {"series": series, "records": records}
                else:
                    study, samples, series, records = relevance.fetch_candidate_metadata(
                        gse, pace, **metadata_options
                    )
                    series = geo.retain_series_metadata(series)
                    cached[gse] = {"series": series, "records": records}
                if exclusion := sample_exclusion(geo, records):
                    return exclusion, None, None
                if study is None:
                    study, samples = prepare_cached(gse, series, records, **metadata_options)
                if check_counts and discovery and discovery.get("audit_source"):
                    assays = {v.strip().casefold() for v in study.get("geo_experiment_type", "").split(";")}
                    if "expression profiling by high throughput sequencing" not in assays:
                        raise ValueError(
                            "GEO does not confirm the expression assay required for count checks."
                        )
        except (OSError, HTTPException, ValueError, KeyError) as error:
            warning = None
            if isinstance(error, (OSError, HTTPException)):
                stop.set()
                warning = (
                    "GEO retrieval failed. Retry unverified studies once connectivity is restored."
                    if discovery and discovery.get("audit_source")
                    else "GEO retrieval failed. Run GEO search again once connectivity is restored."
                )
            return {"decision": "unverified", "reason": f"Metadata retrieval: {error}"}, None, warning

        if stop.is_set():
            return None
        counts = unchecked_counts()
        if check_counts:
            with measure_stage(study_timings[gse], "counts"):
                previous = verified.get(gse)
                if previous and previous[0] == runs.source_id(cached[gse]):
                    counts = CountEvidence.model_validate(previous[1]).as_row()
                else:
                    counts = screen_raw_counts(
                        gse,
                        pace,
                        series=series,
                        records=records,
                        review_preview=classifier.review_count_preview,
                    )
        if check_counts and counts["raw_counts"] != "Available":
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
                decision = classify_candidate(
                    classifier, study, samples, library_strategies, check_raw_counts=check_counts
                )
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
        with track_model_calls(study_timings[gse]), measure_stage(study_timings[gse], "elapsed"):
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
                "sample_exclusion"
                if decision.get("screening_method") == "sample_exclusion_v1"
                else "metadata_unverified"
                if "count_status" not in decision
                else decision["count_status"]
                if check_counts and decision.get("raw_counts") != "Available"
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
    timing = {
        "eligibility_elapsed": perf_counter() - started,
        "stages": totals,
        "completed": completed,
        "model_limit": MODEL_LIMIT,
    }
    try:
        eligible = workflow.plan_overlap(discovery, state)
        repeat_all = (
            discovery is not None
            and discovery.get("overlap_scope") != "eligible"
            and "read_overlap" in discovery
            and not discovery.get("frozen")
        )
        if not stop.is_set() and (eligible or repeat_all):
            with measure_stage(timing, "overlap_elapsed"):
                if on_overlap:
                    on_overlap()
                if eligible:
                    refresh(discovery, pace, cancel=stop, journal=journal)
                else:
                    refresh(discovery, pace)
    finally:
        # The stage totals above sum concurrent workers. Measure the batch independently.
        timing["elapsed"] = perf_counter() - started
        state["screen_timing"] = timing
        state["batches"][-1].update(completed=completed, interrupted=completed < len(selected), timing=timing)


def prepare_catalog_preview(
    included,
    retained,
    classifier,
    *,
    geo,
    catalog,
    atlas,
    report,
    previous=None,
    cancel=None,
    workers=6,
    history=None,
):
    """Time one real preparation, including failed and cancelled attempts."""
    started = perf_counter()
    timings = {"started": runs.utc()}
    calls = getattr(classifier, "provenance", None)
    offset = len(calls) if isinstance(calls, list) else 0
    if classifier is None:
        classifier = geo.make_condition_classifier("review")
    status = "Failed"
    elapsed, errors = {}, {}
    try:
        preview = _build_catalog_preview(
            included,
            retained,
            classifier,
            timings,
            elapsed,
            errors,
            geo=geo,
            catalog=catalog,
            atlas=atlas,
            report=report,
            previous=previous,
            cancel=cancel,
            workers=workers,
        )
        status = "Cancelled" if preview is None else "Partial" if errors else "Complete"
        return preview
    finally:
        timings["elapsed"] = perf_counter() - started
        calls = getattr(classifier, "provenance", None)
        timings["studies"] = review_timing.study_times(
            included, calls[offset:] if isinstance(calls, list) else [], elapsed, errors
        )
        if history is not None:
            item = review_timing.summary(
                timings, included, retained, getattr(classifier, "model", None), status
            )
            history.append(item)
            review_timing.append_local(item)


def _build_catalog_preview(
    included,
    retained,
    classifier,
    timings,
    elapsed,
    errors,
    *,
    geo,
    catalog,
    atlas,
    report,
    previous,
    cancel,
    workers,
):
    """Build the proposed study and sample rows from the retained GEO records."""
    records_by_study = {gse: retained[gse]["records"] for gse in included}
    included_samples = {gsm for records in records_by_study.values() for gsm in records}
    with measure_stage(timings, "catalog"):
        # A rescreen is an isolated draft, never a catalog addition or a merge with saved labels.
        saved, existing_samples = (
            atlas.preview(included, included_samples) if atlas is not None else (set(), {})
        )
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
        # A failed annotation must never produce an empty or guessed sample assignment.
        # Keep catalog, merge and cancellation errors outside this per-study boundary.
        try:
            annotation, by_gsm = classifier.classify_with_samples(study, sample_metadata)
            assignments = annotation.get("interventions_by_gsm")
            if not isinstance(assignments, dict) or assignments.keys() != records_by_study[gse].keys():
                raise ValueError("The model did not assign interventions to the complete sample roster.")
        except (ValueError, OSError) as exc:
            error = str(exc).removeprefix(f"{gse}: ") or type(exc).__name__
            return None, error, perf_counter() - start
        study.update(annotation)
        row = {field: study.get(field, "") for field in study_fields}
        # A model uncertainty is encoded as "". A missing assessment has no such evidence.
        row["contain_treatment"] = annotation.get("contain_treatment")
        sample_types = annotation.get("sample_types")
        row["contain_cell_lines"] = "cell_line" in sample_types.split("; ") if sample_types else ""
        row["interventions_by_gsm"] = assignments
        row["possible_pairs"] = replicates.possible_pairs(sample_metadata)
        return {**row, "conditions_by_gsm": by_gsm}, None, perf_counter() - start

    by_gse = {}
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
    fingerprints = {gse: runs.source_id(retained[gse]) for gse in included}
    archive = dict((previous or {}).get("archived_reviews", {}))
    if previous:
        for gse, decision in previous.get("condition_decisions", {}).items():
            archive[gse] = {
                "decision": decision,
                "annotation": previous["annotations"][gse],
                "source": previous.get("fingerprints", {}).get(gse),
            }
    pairs = {g: row.pop("possible_pairs") for g, row in by_gse.items()}
    preview = {
        "replicate_version": replicates.VERSION,
        "possible_pairs": {g: pairs[g] for g in included if pairs.get(g)},
        "replicate_sources": {g: replicates.SOURCES[g] for g in by_gse if g in replicates.SOURCES},
        "fingerprints": fingerprints,
        "archived_reviews": archive,
        "accessions": included,
        "annotations": by_gse,
        "intervention_version": interventions.MODEL_VERSION,
        "grouping_version": "full",
        "grouping": {g: {"source": "full"} for g in by_gse},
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
    return preview
