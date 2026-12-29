"""Review timing is scoped to the current user and distinct from scientific results."""

import csv
import io

from siftgeo import review_timing, runs


def sample_attempt():
    return review_timing.summary(
        {
            "started": "2026-02-17T09:23:04+00:00",
            "elapsed": 16.57,
            "catalog": 0.54,
            "annotation": 16,
            "tables": 0.01,
            "studies": [{"gse": "GSE1", "cached": False, "requests": 2}],
        },
        ["GSE1"],
        {"GSE1": {"records": {"GSM1": {"title": "Private sample"}}}},
        "example",
        "Complete",
    )


def test_medians_separate_cache_and_fresh_exclude_incomplete_or_different_workloads():
    entry = sample_attempt()
    history = [
        entry,
        dict(entry, elapsed=10),
        dict(entry, source="Cached", elapsed=0.2),
        dict(entry, source="Mixed", elapsed=8),
        dict(entry, status="Failed", elapsed=600),
        dict(entry, status="Cancelled", elapsed=500),
        dict(entry, status="Partial", elapsed=900),
        dict(entry, studies=2, elapsed=80),
        dict(entry, samples=300, elapsed=30),
        dict(entry, model="different", elapsed=1),
    ]
    assert list(review_timing.typical_times(history, entry)) == [
        ("Fresh", 2, (16.57 + 10) / 2),
        ("Cached", 1, 0.2),
    ]


def test_timing_download_contains_only_aggregate_measurements():
    text = review_timing.history_csv([sample_attempt()])
    assert "GSE1" not in text and "GSM1" not in text and "Private sample" not in text
    (row,) = list(csv.DictReader(io.StringIO(text)))
    assert row["elapsed_seconds"] == "16.57"
    assert row["annotation_seconds"] == "16"
    assert row["fresh"] == "1" and row["calls"] == "2" and row["repairs"] == "1"
    assert row["started_utc"] == "2026-02-17T09:23:04+00:00"


def test_previous_checkpoint_without_timestamp_migrates_once_and_missing_data_stays_unknown():
    state = {
        "catalog_preview": {"accessions": ["GSE1"], "timings": {"elapsed": 9.5}},
        "metadata": {"GSE1": {"records": {"GSM1": {}}}},
    }
    (attempt,) = review_timing.history_for(state)
    assert attempt["source"] == "Unknown" and attempt["calls"] is None and attempt["started"] is None
    assert review_timing.history_for(state) == [attempt]
    assert review_timing.history_for({}) == []


def test_attempt_source_and_completion_are_distinct_in_private_history():
    fresh = {"requests": 1, "cached": False}
    cached = {"requests": 0, "cached": True}
    studies = ["GSE1", "GSE2"]
    first = review_timing.summary({"studies": [fresh]}, studies, {}, "example", "Failed")
    second = review_timing.summary({"studies": [fresh, cached]}, studies, {}, "example", "Complete")
    assert (first["source"], first["status"]) == ("Partial", "Failed")
    assert (second["source"], second["status"]) == ("Mixed", "Complete")


def test_private_log_keeps_multiple_preparations_and_a_single_header(tmp_path, monkeypatch):
    monkeypatch.setattr(runs, "RUNS", tmp_path / "runs")
    item = sample_attempt()
    review_timing.append_local(item)
    review_timing.append_local(dict(item, started="2026-02-18T09:23:04+00:00"))
    data = (runs.RUNS / "review_timings.csv").read_text()
    assert data.count("started_utc") == 1
    assert len(list(csv.DictReader(io.StringIO(data)))) == 2
    assert "GSE1" not in data and "GSM1" not in data


def test_unavailable_timing_log_does_not_interrupt_review(tmp_path, monkeypatch):
    monkeypatch.setattr(runs, "RUNS", tmp_path)
    (tmp_path / "review_timings.csv").mkdir()
    item = sample_attempt()
    review_timing.append_local(item)
    assert item["log_unavailable"] and item["status"] == "Complete"


def test_factor_assessment_is_billable_but_is_not_a_citation_repair():
    calls = [
        {"gse": "GSE1"},
        {"gse": "GSE1", "factor_review": {"decision": "approve", "seconds": 1, "reason": "Private"}},
    ]
    details = review_timing.study_times(["GSE1"], calls, {}, {})
    attempt = review_timing.summary({"studies": details}, ["GSE1"], {}, "test", "Complete")
    assert (attempt["calls"], attempt["repairs"]) == (2, 0)
    assert attempt["factor_reviews"] == [{"gse": "GSE1", "decision": "approve", "seconds": 1}]


def test_output_limit_retry_is_separate_from_repairs():
    calls = [{"gse": "GSE1"}, {"gse": "GSE1", "output_limit_retry": True}]
    details = review_timing.study_times(["GSE1"], calls, {}, {})
    result = review_timing.summary({"studies": details}, ["GSE1"], {}, "test", "Complete")
    assert (result["calls"], result["output_limit_retries"], result["repairs"]) == (2, 1, 0)


def test_parallel_reader_and_adjudication_are_separate_from_repairs():
    calls = [
        {"gse": "GSE1", "independent_design": True, "seconds": 4},
        {"gse": "GSE1"},
        {"gse": "GSE1", "factor_review": {"decision": "approve", "seconds": 1}},
    ]
    details = review_timing.study_times(["GSE1"], calls, {"GSE1": 6}, {})
    attempt = review_timing.summary({"studies": details}, ["GSE1"], {}, "test", "Complete")
    assert attempt["calls"] == 3 and attempt["repairs"] == 0
    assert attempt["independent_designs"] == 1 and details[0]["independent_design_seconds"] == 4


def test_interleaved_corrections_and_cache_hits_stay_with_their_studies():
    repair = {
        "outcome": "Corrected",
        "seconds": 0.5,
        "issues": [
            {"path": "study_category[0].evidence[0]", "reason": "Missing citation", "source_field": None}
        ],
    }
    calls = [
        {"gse": "GSE2"},
        {"gse": "GSE1"},
        {"cache": True, "input": {"gse": "GSE3"}, "record": {"citation_repair": repair}},
        {"gse": "GSE1", "citation_repair": repair},
        {"gse": "GSE2", "citation_repair": dict(repair, outcome="Validation failed")},
    ]
    ids = ["GSE1", "GSE2", "GSE3"]
    details = review_timing.study_times(ids, calls, {}, {"GSE2": "failed"})
    assert details[2]["cached"] and not details[2].get("citation_repairs")
    attempt = review_timing.summary({"studies": details}, ids, {}, "test", "Partial")
    assert attempt["calls"] == 4 and attempt["repairs"] == 2
    assert [(r["gse"], r["outcome"]) for r in attempt["citation_repairs"]] == [
        ("GSE1", "Corrected"),
        ("GSE2", "Validation failed"),
    ]
    csv_text = review_timing.history_csv([attempt])
    assert "GSE1" not in csv_text and "Missing citation" not in csv_text
