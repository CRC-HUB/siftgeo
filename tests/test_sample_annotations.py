"""Synthetic checks for local annotations and field-only, evidence-checked model fallback."""

import json
from unittest.mock import Mock

import pytest

from siftgeo import annotations, cli, execution, grouping, review_timing, workflow

geo = cli.adapters()[0]
from llm_condition_classifier import LLMClassificationError, OpenAIConditionClassifier  # noqa: E402


def study(n=2, **metadata):
    return {"gse": "GSE90", "sample_count": n, **metadata}


def sample(i, condition, *, title="", **metadata):
    return {"gsm": f"GSM{i}", "characteristics": condition, "title": title, **metadata}


def unexpected():
    raise AssertionError("No model needed")


def screened(**changes):
    return {
        "GSE90": {
            "actual_strategy_check": dict(
                {
                    "status": "matched",
                    "coverage": "complete",
                    "strategies": ["RNA-Seq"],
                    "evidence": [{"field": "overall_design", "quote": "RNA sequencing"}],
                },
                **changes,
            )
        }
    }


def test_all_catalog_fields_are_local_and_grouping_is_unchanged():
    rows = [
        sample(
            i,
            f"cell line: HCT116\ntreatment: {drug}",
            title=f"Biological replicate {rep}",
            library_strategy="RNA-Seq",
            library_source="transcriptomic",
        )
        for i, (drug, rep) in enumerate(
            [
                ("vehicle", 1),
                ("vehicle", 2),
                ("small molecule inhibitor", 1),
                ("small molecule inhibitor", 2),
            ],
            1,
        )
    ]
    classifier = grouping.SampleFirst(unexpected, geo=geo, screened=screened())
    original, _ = grouping.group_samples(rows, 4)
    output, groups = classifier.classify_with_samples(study(4, title="Apoptosis in cancer cells"), rows[::-1])
    assert groups == original
    assert {k: output[k] for k in annotations.FIELDS} == {
        "seq_type": "RNA-Seq",
        "sample_types": "cell_line",
        "contain_treatment": True,
        "treatment_type": "drug_treatment",
        "study_category": "Cell Biology; Treatments",
        "biological_replicates": "T",
        "technical_replicates": "",
    }
    evidence = classifier.decisions["GSE90"]["annotations"]
    assert set(evidence) == set(annotations.FIELDS) and "screening" in evidence["seq_type"]


@pytest.mark.parametrize("exposure", ["CRISPR-Cas9 gene editing", "transfected with siGENEX-1", "mock"])
def test_genetic_perturbation_and_mock_do_not_establish_treatment(exposure):
    rows = [sample(1, "treatment: none"), sample(2, "treatment: " + exposure)]
    result, _ = grouping.SampleFirst(unexpected).classify_with_samples(study(title="Gene editing"), rows)
    assert result["contain_treatment"] is False
    assert result["treatment_type"] == "not_reported"


@pytest.mark.parametrize(
    "label,expected",
    [
        ("biol rep", ("T", "")),
        ("technical replicate", ("", "T")),
        ("rep", ("", "")),
        ("batch", ("", "")),
        ("clone", ("", "")),
        ("lane", ("", "")),
        ("patient id:", ("T", "")),
    ],
)
def test_replicate_type_requires_explicit_evidence_in_the_same_group(label, expected):
    rows = [
        sample(
            i,
            f"condition: untreated\n{label} {i}" if label.endswith(":") else "condition: untreated",
            title=f"{label} {i}",
        )
        for i in (1, 2)
    ]
    for mapping, flags in [({"GSM1": "a", "GSM2": "a"}, expected), ({"GSM1": "a", "GSM2": "b"}, ("", ""))]:
        assessed = annotations.assess(study(), rows, mapping)
        assert (assessed.values["biological_replicates"], assessed.values["technical_replicates"]) == flags


def test_possible_pairs_need_consistent_tissues_and_complete_matching_labels():
    from siftgeo import replicates

    rows = [
        sample(i, "tissue: " + ("Normal" if title.endswith("A") else "Tumor"), title=title)
        for i, title in enumerate(("S2A", "S3A", "S2B", "S3B"), 1)
    ]
    pairs = replicates.possible_pairs(rows)
    assert pairs == {"S2": {"normal": "S2A", "tumor": "S2B"}, "S3": {"normal": "S3A", "tumor": "S3B"}}
    assert replicates.possible_pairs(rows[::-1]) == pairs
    labels = {"GSM1": "Normal", "GSM2": "Normal", "GSM3": "Tumor", "GSM4": "Tumor"}
    values = annotations.assess(study(), rows, labels).values
    assert values["biological_replicates"] == values["technical_replicates"] == ""
    assert not replicates.possible_pairs(rows[:-1])
    assert not replicates.possible_pairs([*rows, rows[0]])
    assert not replicates.possible_pairs([*rows[:3], dict(rows[3], characteristics="tissue: Normal")])
    assert not replicates.possible_pairs([dict(r, title="Rep1") for r in rows])
    assert not replicates.possible_pairs(rows[::2])
    assert not replicates.possible_pairs([dict(r, characteristics="cell line: HCT116") for r in rows])
    assert (
        len(replicates.possible_pairs([dict(r, title=t) for r, t in zip(rows, ["N1", "N2", "T1", "T2"])]))
        == 2
    )


def test_legacy_flags_and_silent_metadata_never_imply_absence():
    from siftgeo import replicates

    assert replicates.display("F", None) == "Unknown"
    assert replicates.display("", replicates.VERSION) == "Unknown"
    assert replicates.display("T", None) == "Yes"
    assert replicates.display("F", replicates.VERSION) == "No"
    info = annotations.assess(
        study(geo_overall_design="No technical replicates were reported."),
        [sample(1, "tissue: Tumor")],
        {"GSM1": "Tumor"},
    )
    assert info.values["technical_replicates"] == ""


def test_design_negation_and_conflicting_replication_do_not_create_a_positive_flag():
    rows = [sample(i, "condition: tumor", title=f"biological replicate {i}") for i in (1, 2)]
    info = annotations.assess(
        study(geo_overall_design="No biological replicates and no technical replicates."),
        rows,
        {"GSM1": "a", "GSM2": "a"},
    )
    assert set(info.pending) == {"biological_replicates"}
    assert info.values["technical_replicates"] == "F"
    assert "biological_replicates" not in info.values


def test_ambiguous_assay_and_treatment_request_only_unsettled_fields_once():
    rows = [
        sample(1, "treatment: vehicle", source_name="organoid"),
        sample(2, "treatment: siRNA plus compound", source_name="organoid"),
    ]
    llm = Mock()
    llm.classify_fields.return_value = {
        "seq_type": "scRNA-seq",
        "contain_treatment": True,
        "treatment_type": "drug_treatment",
        "study_category": "Treatments",
    }
    classifier = grouping.SampleFirst(lambda: llm, geo=geo, screened=screened(coverage="partial"))
    result, labels = classifier.classify_with_samples(study(), rows)
    assert labels == {"GSM1": "Vehicle", "GSM2": "siRNA plus compound"}
    assert result["seq_type"] == "scRNA-seq" and result["sample_types"] == "organoid"
    llm.classify_with_samples.assert_not_called()
    llm.classify_fields.assert_called_once()
    assert set(llm.classify_fields.call_args.args[2]) == set(llm.classify_fields.return_value)
    timing = review_timing.study_times(
        ["GSE90"], [{"gse": "GSE90"}], {"GSE90": 0.1}, {}, classifier.decisions
    )
    assert timing[0]["requests"] == 1 and not timing[0]["local"]
    llm.classify_fields.return_value["conditions"] = "[]"
    with pytest.raises(ValueError, match="exactly"):
        classifier.classify_with_samples(study(), rows)


def response(data):
    return {
        "status": "completed",
        "output": [{"type": "message", "content": [{"type": "output_text", "text": json.dumps(data)}]}],
    }


def test_session_annotation_ignores_disk_cache_and_stays_in_its_own_worker_context(tmp_path):
    rows = [sample(1, "condition: tumor"), sample(2, "condition: normal")]
    info = study(title="Clinical profiling of samples")
    citation = {"gsm": "", "field": "title", "quote": info["title"]}
    transport = Mock(
        return_value=response({"study_category": [{"label": "clinical", "evidence": [citation]}]})
    )
    model = OpenAIConditionClassifier(None, cache_dir=tmp_path, transport=transport)

    def annotate(_):
        return model.classify_fields(info, rows, ["study_category"])

    def background(job):
        return dict(workflow.completed_studies(["GSE90"], annotate, job.cancel, 1))["GSE90"]

    reference = annotate(None)  # An identical, valid CLI entry is already on disk.
    files = {p: p.stat().st_mtime_ns for p in tmp_path.iterdir()}
    assert len(files) == 1
    session = {}
    for memory, expected_calls in ((session, 2), (session, 2), ({}, 3)):
        with execution.session_storage(memory):
            task = execution.Job(background)
        assert task.future.result(timeout=5) == reference
        assert transport.call_count == expected_calls and len(memory) == 1
        assert execution.session_cache.get() is None
    assert {p: p.stat().st_mtime_ns for p in tmp_path.iterdir()} == files
    assert annotate(None) == reference and transport.call_count == 3


def test_partial_model_schema_repair_cache_and_limits(tmp_path):
    rows = [
        sample(i, "condition: " + value, data_processing="internal text")
        for i, value in enumerate(("Tumor", "Normal"), 1)
    ]
    info = study(title="Patient specimens in colorectal cancer")
    item = {"gsm": "", "field": "title", "quote": "Patient specimens"}
    invalid = {"study_category": [{"label": "clinical", "evidence": [dict(item, quote="invented")]}]}
    transport = Mock(side_effect=[response(invalid), response({"citation_0": item})])
    model = OpenAIConditionClassifier(None, cache_dir=tmp_path, transport=transport)
    classifier = grouping.SampleFirst(lambda: model, geo=geo)
    first = classifier.classify_with_samples(info, rows)
    assert first[0]["study_category"] == "Clinical Features" and first[0]["n_of_conditions"] == 2
    assert first == classifier.classify_with_samples(info, rows[::-1])
    assert transport.call_count == 2 and model.provenance[-1]["cache"]
    body = transport.call_args_list[0].args[0]
    assert list(body["text"]["format"]["schema"]["properties"]) == ["study_category"]
    assert "internal text" not in body["input"] and not body["store"]
    assert set(transport.call_args_list[1].args[0]["text"]["format"]["schema"]["properties"]) == {
        "citation_0"
    }
    transport.side_effect = [response(invalid)]
    with pytest.raises(LLMClassificationError, match="schema"):
        model.classify_fields(info, rows, ["technical_replicates"])
    assert len(list(tmp_path.glob("*.json"))) == 1
    with pytest.raises(LLMClassificationError, match="selection"):
        model.classify_fields(info, rows, ["contain_treatment"])


def test_partial_treatment_result_cannot_assign_unrelated_category_or_false_negative(tmp_path):
    rows = [sample(1, "condition: Control"), sample(2, "condition: Exposed")]
    data = {
        "contain_treatment": "unclear",
        "treatment_type": [
            {
                "label": "not_reported",
                "evidence": [{"gsm": "GSM2", "field": "characteristics", "quote": "Exposed"}],
            }
        ],
    }
    transport = Mock(return_value=response(data))
    model = OpenAIConditionClassifier(None, cache_dir=tmp_path, transport=transport)
    result = model.classify_fields(study(), rows, annotations.TREATMENT)
    assert result == {"contain_treatment": "", "treatment_type": "not_reported"}
    transport.return_value = response(dict(data, study_category=[]))
    with pytest.raises(LLMClassificationError, match="schema"):
        model.classify_fields(study(title="Changed"), rows, annotations.TREATMENT)
