"""Frozen checks of the model boundary and independent annotation scoring."""

import pytest
from jsonschema import Draft202012Validator

from siftgeo import claim_review, llm_contracts, runs, validation


def test_strict_model_rejects_extra_keys_and_coercion():
    valid = {"header_row": 0, "feature_column": 1, "count_columns": [2]}
    assert llm_contracts.CountPreview.accepts(valid)
    for invalid in (dict(valid, header_row=True), dict(valid, count_columns=["2"]), dict(valid, extra="")):
        assert not llm_contracts.CountPreview.accepts(invalid)
    Draft202012Validator.check_schema(claim_review.checks_schema(2))


def test_structured_gene_control_has_no_target_or_free_text_role():
    group = {"gsms": ["GSM1"], "treatments": "not_reported", "evidence": [1]}
    for item in ({"control": "Control shRNA", "target": "BACH1"}, {"control": "MOCK"}):
        assert not llm_contracts.InterventionGroup.accepts(dict(group, interventions=[item]))


def test_claim_checks_are_complete_and_bound_to_the_correct_group():
    groups = [{"gsms": [g], "evidence": [1]} for g in ("GSM1", "GSM2")]
    claims = list(claim_review.targets({"specimen_groups": groups}, "claim_conflict"))
    assert len(claims) == 2
    passages = {1: {"gsm": "GSM1"}, 2: {"gsm": "GSM2"}, 3: {"gsm": ""}}
    checks = [{"claim_id": n, "support": "supported", "evidence": [n], "reason": "Sample title"}
              for n in (1, 2)]
    assert not claim_review.verify(checks, claims, passages)
    for invalid in (checks[:1], [checks[0]] * 2):
        with pytest.raises(ValueError, match="exactly one"):
            claim_review.verify(invalid, claims, passages)
    for citations in ([1], [1, 2], [3], [999]):
        with pytest.raises(ValueError):
            claim_review.verify([checks[0], dict(checks[1], evidence=citations)], claims, passages)


def test_annotation_benchmark_ignores_wording_but_checks_membership_source_and_method():
    metadata = {"GSE1": {"records": {"GSM1": {}, "GSM2": {}, "GSM3": {}}, "study": {}}}
    ref = validation.AnnotationReference(
        gse="GSE1", source_sha256=runs.source_id(metadata["GSE1"]), reviewer="fixture",
        reviewed_on="2026-01-01", evidence="frozen sample labels",
        conditions_by_gsm={"GSM1": "A", "GSM2": "A", "GSM3": "B"},
        intervention_methods={"GSM3": "Knockdown"},
    )
    row = {"condition_status": "resolved", "conditions_by_gsm": {"GSM1": "x", "GSM2": "x", "GSM3": "y"},
           "interventions_by_gsm": {"GSM3": {"intervention_method": "Knockout"}}}
    preview = {"accessions": ["GSE1"], "annotations": {"GSE1": row}}
    score = validation.score_annotations(metadata, preview, [ref])
    assert score["counts"] == {"same_groups": 1}
    assert score["studies"]["GSE1"]["method_mismatches"] == ["GSM3"]
    assert not score["studies"]["GSE1"]["exact_labels"]
    row["conditions_by_gsm"].update(GSM2="y", GSM3="x")
    assert validation.score_annotations(metadata, preview, [ref])["counts"] == {"different_groups": 1}
    preview["annotations"].clear()
    assert validation.score_annotations(metadata, preview, [ref])["counts"] == {"annotation_error": 1}
    with pytest.raises(ValueError, match="Duplicate"):
        validation.score_annotations(metadata, preview, [ref, ref])
    metadata["GSE1"]["records"]["GSM4"] = {}
    with pytest.raises(ValueError, match="source changed"):
        validation.score_annotations(metadata, preview, [ref])
