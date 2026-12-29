"""Offline scientific regression, benchmark and independent review contracts."""

import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pytest

from scripts import import_atlas_catalog
from siftgeo import benchmark, catalog, cli, frozen, runs, screening, validation, workflow


@pytest.fixture(autouse=True)
def isolated(tmp_path, monkeypatch):
    monkeypatch.setattr(runs, "RUNS", tmp_path / "runs")
    monkeypatch.delenv("SUPABASE_DATABASE_URL", raising=False)
    monkeypatch.delenv("OPENAI_API_KEY", raising=False)
    with (
        patch("socket.socket.connect", side_effect=AssertionError("Network request during evaluation")),
        patch("siftgeo.clients.OpenAIClient.request", side_effect=AssertionError("Live model request")),
    ):
        yield


def save_cases(outcomes):
    ids = [f"GSE{i}" for i in range(1, len(outcomes) + 1)]
    search = {
        "query": "fixture",
        "candidates": ids,
        "metadata": {g: {"series": g, "records": {}} for g in ids},
    }
    runs.begin(search, config={"assay": "fixture"})
    rows = {
        g: {"gse": g, "decision": decision, "reason": "private prediction"}
        for g, decision in zip(ids, outcomes, strict=True)
        if decision != "unscreened"
    }
    overrides = {g: "exclude" for g, d in zip(ids, outcomes, strict=True) if d == "uncertain"}
    return runs.save(
        search, {"rows": rows, "metadata": {}, "manual_decisions": overrides, "model": "fixture"}
    )


def reviews(tmp_path, archive, labels):
    search, _ = runs.replay(archive)
    rows = [
        dict(
            **validation.identity(search, g),
            reference=label,
            reviewer="fixture",
            reviewed_on="2026-01-02",
            assay="bulk" if i % 2 else "mixed",
            count_source="ncbi_generated" if i % 2 else "unknown",
            evidence="Synthetic review",
        )
        for i, (g, label) in enumerate(zip(search["candidates"], labels, strict=True))
    ]
    path = tmp_path / "labels.csv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=validation.Reference.model_fields)
        writer.writeheader()
        writer.writerows(rows)
    return path


def test_blinded_sheet_and_audit_never_claim_accuracy_without_labels(tmp_path, capsys):
    archive = save_cases(["include", "unverified", "uncertain", "unscreened"])
    before = archive.read_bytes()
    sheet = tmp_path / "review.csv"
    assert cli.main(["review-sheet", str(archive), "--output", str(sheet)]) == 0
    with sheet.open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 4
    assert all(
        set(r) == set(validation.Reference.model_fields)
        and r["source_sha256"]
        and not any(
            r[k] for k in ("reference", "evidence", "assay", "count_source", "reviewer", "reviewed_on")
        )
        for r in rows
    )
    assert "private prediction" not in sheet.read_text()
    assert cli.main(["review-sheet", str(archive), "--output", str(sheet)]) == 2
    assert cli.main(["evaluate", str(archive), "--reference", str(sheet)]) == 2
    assert "Invalid or incomplete" in capsys.readouterr().err
    assert cli.main(["evaluate", str(archive)]) == 0
    report = json.loads(capsys.readouterr().out)
    assert "scores" not in report
    assert report["audit"]["automated"]["uncertain"] == 1
    assert report["audit"]["automated"]["unverified"] == 1
    assert report["audit"]["manual_overrides_ignored"] == 1
    assert archive.read_bytes() == before


def test_review_metrics_preserve_denominators_and_original_decisions(tmp_path):
    archive = save_cases(
        [
            "include",
            "exclude",
            "include",
            "exclude",
            "uncertain",
            "unverified",
            "unscreened",
            "include",
            "uncertain",
        ]
    )
    sheet = reviews(
        tmp_path,
        archive,
        ["include", "include", "exclude", "exclude", "exclude", "include", "include", "review", "review"],
    )
    result = validation.evaluate(archive, sheet)
    scores = result["scores"]
    overall = scores["overall"]
    assert overall["n"] == 9 and overall["screened"] == 8
    assert overall["binary_references"] == 7 and overall["binary_decisions"] == 4
    assert overall["false_inclusions"] == overall["false_exclusions"] == 1
    assert overall["accuracy_decided"] == overall["precision_decided"] == 0.5
    assert overall["sensitivity_decided"] == overall["specificity_decided"] == 0.5
    assert overall["confusion"]["exclude"]["uncertain"] == 1
    assert overall["decision_coverage"] == 4 / 7
    assert overall["review_rate"] == 3 / 8
    assert overall["correct_fraction_all_binary"] == 2 / 7
    assert overall["three_way_agreement"] == 3 / 9
    assert overall["reference_review_auto_decided"] == 1
    assert scores["by_assay"]["mixed"]["n"] == 5
    assert scores["by_count_source"]["ncbi_generated"]["n"] == 4
    assert "Synthetic review" not in json.dumps(result)


def test_all_referred_or_unassessed_cannot_be_perfect():
    report = validation.metrics(
        [("include", "unverified"), ("exclude", "uncertain"), ("exclude", "unscreened")]
    )
    assert report["accuracy_decided"] is None and report["precision_decided"] is None
    assert report["decision_coverage"] == 0 and report["review_rate"] == 1
    assert report["correct_fraction_all_binary"] == 0
    assert validation.metrics([("review", "unscreened")])["review_rate"] is None
    assert validation.metrics([("include", "include")])["specificity_decided"] is None


def test_compare_verified_archives_with_the_same_reference(tmp_path):
    archive = save_cases(["include", "uncertain"])
    prior = save_cases(["exclude", "unverified"])
    sheet = reviews(tmp_path, archive, ["include", "exclude"])
    output = tmp_path / "comparison.json"
    args = [
        "evaluate",
        str(archive),
        "--reference",
        str(sheet),
        "--baseline",
        str(prior),
        "--output",
        str(output),
    ]
    assert cli.main(args) == 0
    report = json.loads(output.read_bytes())
    assert report["scores"]["overall"]["false_exclusions"] == 0
    assert report["baseline"]["scores"]["overall"]["false_exclusions"] == 1
    assert report["changes"] == [
        {"gse": "GSE1", "before": "exclude", "after": "include"},
        {"gse": "GSE2", "before": "unverified", "after": "uncertain"},
    ]
    assert cli.main(args) == 2
    with pytest.raises(ValueError, match="independent"):
        validation.evaluate(archive, baseline=prior)


@pytest.mark.parametrize(
    "error", ["duplicate", "subset", "extra", "metadata", "policy", "label", "incomplete", "bad_header"]
)
def test_reject_bad_references_and_changed_inputs(tmp_path, error):
    archive = save_cases(["include", "exclude"])
    sheet = reviews(tmp_path, archive, ["include", "exclude"])
    lines = sheet.read_text().splitlines()
    if error == "duplicate":
        lines.append(lines[1])
    elif error == "subset":
        lines.pop()
    elif error == "extra":
        lines.append(lines[1].replace("GSE1", "GSE3"))
    elif error in ("metadata", "policy"):
        search, state = runs.replay(archive)
        if error == "metadata":
            search["metadata"]["GSE1"]["series"] = "correction"
        else:
            search["library_strategies"] = ("RNA-Seq",)
        runs.save(search, state)
    elif error == "label":
        lines[1] = lines[1].replace("include", "accepted")
    elif error == "incomplete":
        lines[1] = lines[1].replace("Synthetic review", " ")
    else:
        lines[0] = lines[0].replace("evidence", "reason")
    sheet.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError):
        validation.evaluate(archive, sheet)


def test_offline_benchmark_probes_the_real_validators_and_cache(tmp_path):
    path = tmp_path / "report.json"
    assert cli.main(["benchmark", "--repeats", "1", "--workers", "2", "--output", str(path)]) == 0
    report = json.loads(path.read_bytes())
    assert report["provider"] == "synthetic" and report["screened"] == 15 and report["visits"] == 18
    assert report["expected_decisions_passed"] == {
        "include": 5,
        "exclude": 5,
        "uncertain": 2,
        "unverified": 3,
    }
    cold, warm = [report["stages"][name] for name in ("cold", "warm")]
    assert cold["calls"]["count_retries"] == 1 and warm["calls"]["count_retries"] == 0
    assert warm["calls"]["matrix_bytes"] < cold["calls"]["matrix_bytes"]
    # Three model-based cohort exclusions are checked twice and cached once confirmed.
    assert cold["calls"]["model_requests"] == 16 and warm["calls"]["model_requests"] == 2
    assert cold["calls"]["exclusion_rechecks"] == 3 and warm["calls"]["exclusion_rechecks"] == 0
    assert cold["calls"]["sample_exclusions"] == warm["calls"]["sample_exclusions"] == 0
    assert cold["calls"]["count_cache_hits"] == 0 and warm["calls"]["count_cache_hits"] == 13
    assert warm["calls"]["model_validation_failures"] == 2
    for condition in (cold, warm):
        assert condition["peak_python_bytes"] > 0
        assert 0 < condition["timings"]["candidates_ms"]["median"] <= condition["timings"]["wall_ms"]["p95"]
    assert not runs.RUNS.exists()


def test_nearest_rank_and_even_median():
    assert benchmark.summarize(list(range(1, 21))) == {
        "median": 10.5,
        "p95": 19,
        "samples": list(range(1, 21)),
    }


def test_frozen_workflow_review_replay_and_import(tmp_path):
    observations, expected, overlap, _ = frozen.corpus()
    # Keep fingerprinted filenames below Windows path limits, as the benchmark does.
    with TemporaryDirectory() as directory:
        providers = frozen.Providers(observations, Path(directory))
        search, state, _, _ = benchmark.run_once(providers, Path(directory), 1)
    benchmark.check_results(search, state, expected, overlap, False)
    assert state["attempts"]["GSE900000008"] == 2
    assert all("expected" not in case for case in observations.values())
    assert "missing_citation" not in validation.audit(search, state)["flags"]
    included = tuple(g for g in search["candidates"] if state["rows"][g]["decision"] == "include")
    # Force a manual condition review of the first study. The shared normal
    # sample must retain its memberships in both studies after offline replay.
    annotations = {
        "GSM900000002": "Normal",
        "GSM900000003": "Adenoma",
        "GSM900000010": "FAP",
        "GSM900000018": "Metastasis",
        "GSM900000019": "Tumor",
    }

    from tests import mock_assignments

    def annotate(study, samples):
        assignments = mock_assignments(*(s["gsm"] for s in samples))
        if study["gse"] == included[0]:
            return {**assignments, "condition_status": "review", "conditions": ""}, {}
        mapping = {sample["gsm"]: annotations[sample["gsm"]] for sample in samples}
        return {
            "condition_status": "resolved",
            "conditions": json.dumps(list(mapping.values())),
            **assignments,
            "n_of_conditions": len(mapping),
        }, mapping

    draft = screening.prepare_catalog_preview(
        included,
        state["metadata"],
        SimpleNamespace(classify_with_samples=annotate),
        geo=providers.geo,
        catalog=catalog,
        atlas=Mock(preview=Mock(return_value=(set(), {}))),
        report=lambda n: None,
    )
    assert draft["unresolved"] == [included[0]]
    decision = {
        "status": "clarified",
        "conditions_by_gsm": {"GSM900000001": "Tumor", "GSM900000002": "Normal"},
        "source": "Synthetic figure 1",
    }
    with patch.dict(draft["annotations"][included[0]], claim_review_required=True):
        with pytest.raises(ValueError, match="disputed annotation"):
            workflow.review_tables(
                draft, state["metadata"], {included[0]: decision}, providers.geo, catalog.SAMPLE_FIELDS
            )
    draft.update(
        workflow.review_tables(
            draft, state["metadata"], {included[0]: decision}, providers.geo, catalog.SAMPLE_FIELDS
        )
    )
    runs.record(state, "conditions", included[0], None, decision, reviewer="fixture")
    state["catalog_preview"] = draft
    path = runs.save(search, state)
    _, resumed = runs.replay(path, tmp_path / "tables")
    ref = tmp_path / "references.json"
    ref.write_text(
        json.dumps(
            [
                {
                    "gse": included[0],
                    "source_sha256": runs.source_id(state["metadata"][included[0]]),
                    "reviewer": "frozen case",
                    "reviewed_on": "2026-01-02",
                    "evidence": "Fixture",
                    "conditions_by_gsm": None,
                }
            ]
        ),
        encoding="utf-8",
    )
    assert validation.evaluate_annotations(path, ref)["counts"] == {"agreed_review": 1}
    assert resumed["catalog_preview"]["unresolved"] == []
    studies, samples = import_atlas_catalog.load_catalog(tmp_path / "tables" / "studies.csv")
    assert (len(studies), len(samples)) == (5, 6)
    with (tmp_path / "tables" / "memberships.csv").open(encoding="utf-8") as stream:
        memberships = list(csv.DictReader(stream))
    assert len(memberships) == 7
    for g in included:
        assert [m["condition"] for m in memberships if m["gse"] == g] == expected[g]["conditions"]
    assert len([m for m in memberships if m["gsm"] == "GSM900000002"]) == 2
    expected[included[0]]["decision"] = "exclude"
    with pytest.raises(ValueError, match="attempts"):
        benchmark.check_results(search, state, expected, overlap, False)


def test_audit_reports_untraceable_evidence(tmp_path):
    path = save_cases(["include", "exclude", "include"])
    search, state = runs.replay(path)
    state["rows"]["GSE1"]["reason"] = " "
    state["rows"]["GSE2"]["count_verification"] = {"status": "absent"}
    state["rows"]["GSE3"]["evidence"] = [{"field": "title", "gsm": "GSM1", "quote": "Invented quote"}]
    flags = validation.audit(search, state)["flags"]
    assert flags["missing_count_verification"] == ["GSE1", "GSE3"]
    assert flags["missing_reason"] == flags["missing_citation"] == ["GSE1"]
    assert flags["unmatched_citation"] == ["GSE3"]
