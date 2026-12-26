"""Display-only condition summaries should preserve the scientific data."""

from copy import deepcopy
import json

import pytest

from app.review import _with_group_sizes, display_rows, experiment_groups, factor_groups
from siftgeo import catalog
from siftgeo.conditions import label_factor_count


def test_independent_experiments_have_distinct_controls_and_no_product():
    labels = ["Tissue — Control", "Tissue — Tumor", "Cells — Control", "Cells — Knockdown"]
    annotation = {
        "condition_status": "resolved",
        "factor_plan": [
            {"experiment": "Tissue", "name": "State", "role": "primary"},
            {"experiment": "Cells", "name": "Treatment", "role": "primary"},
        ],
    }
    info = experiment_groups(labels, annotation)
    assert info["experiments"] == 2
    assert "×" not in info["summary"]
    assert info["rows"][2] == {"Experiment": "Cells", "Factors": "Treatment", "Condition": "Control"}
    assert len(set(info["labels"].values())) == 4
    assert experiment_groups(labels, {}) is None


def test_factor_counts_use_full_labels_and_ignore_constant_fields():
    assert label_factor_count([]) is None
    assert label_factor_count(["Untreated"]) == 0
    assert label_factor_count(["Control", "KO", "Rescue"]) == 1
    labels = ["Genotype: WT + Dose: Low", "Genotype: WT + Dose: High", "Genotype: KO + Dose: High"]
    assert label_factor_count(labels[:2]) == 1
    assert label_factor_count(labels) == 2
    assert label_factor_count([*labels, "Unknown"]) is None


def test_crossed_conditions_give_short_unambiguous_labels_and_keep_qualifiers():
    labels = [
        f"Treatment: {drug} + Polysome fraction: {part}"
        for part in ("Input (total lysate)", "Heavy polysomes (at least 3)")
        for drug in ("DMSO vehicle, 8 h", "2 uM Drug-A, 8 h (target depletion)")
    ]
    info = factor_groups(labels)
    assert info["summary"] == "(DMSO, Drug-A) × (Input, Heavy polysomes)"
    assert info["rows"][-1] == {"Treatment": "Drug-A", "Polysome fraction": "Heavy polysomes"}
    assert "Drug-A = 2 uM Drug-A, 8 h (target depletion)" in info["notes"]
    assert "Input = Input (total lysate)" in info["notes"]
    assert len(set(info["labels"].values())) == 4
    assert "×" not in factor_groups(labels[:-1])["summary"]


def test_different_doses_and_times_never_merge_and_malformed_groups_stay_verbatim():
    levels = ["1 uM Drug-A, 4 h", "2 uM Drug-A, 4 h", "2 uM Drug-A, 8 h"]
    labels = [f"Treatment: {v} + Polysome fraction: Input (lysate)" for v in levels]
    assert [r["Treatment"] for r in factor_groups(labels)["rows"]] == levels
    for malformed in ["Other", "Treatment: Foo + Treatment: Bar", "Treatment: A + Time: 2 h"]:
        assert factor_groups([*labels, malformed]) is None
    assert factor_groups(["Vehicle", "Treated"]) is None


def test_shared_sample_uses_only_the_matching_study_alias_and_exports_stay_unchanged():
    labels = [
        "Treatment: Vehicle + Time: Early",
        "Treatment: Drug + Time: Late",
    ]
    studies = [{"gse": "GSE1", "conditions": json.dumps(labels)}]
    samples = [
        {"gse_ids": '["GSE1"]', "condition": labels[1]},
        {"gse_ids": '["GSE1", "GSE2"]', "condition": json.dumps({"GSE1": labels[0], "GSE2": labels[1]})},
    ]
    before = deepcopy((studies, samples))
    shown, records = display_rows(studies, samples, {"GSE1": factor_groups(labels)})
    assert "×" not in shown[0]["conditions"]
    assert records[0]["condition"] == "Drug · Late"
    assert json.loads(records[1]["condition"]) == {"GSE1": "Vehicle · Early", "GSE2": labels[1]}
    assert (studies, samples) == before


def test_old_draft_counts_follow_condition_order_even_for_shared_samples():
    studies = [
        dict(gse="GSE1", sample_count=3, conditions='["Drug", "Control"]', n_of_conditions=2),
        dict(gse="GSE2", sample_count=1, conditions='["Tumor"]', n_of_conditions=1),
    ]
    samples = [
        dict(
            gsm="GSM1",
            gse_ids='["GSE1", "GSE2"]',
            queried_gse_ids='["GSE1", "GSE2"]',
            condition='{"GSE1": "Control", "GSE2": "Tumor"}',
        ),
        dict(gsm="GSM2", gse_ids='["GSE1"]', queried_gse_ids='["GSE1"]', condition="Drug"),
        dict(gsm="GSM3", gse_ids='["GSE1"]', queried_gse_ids='["GSE1"]', condition="Control"),
    ]
    rows = _with_group_sizes(studies, samples)
    assert [json.loads(row["samples_per_group"]) for row in rows] == [[1, 2], [1]]
    assert "samples_per_group" not in studies[0]
    assert len(catalog.memberships(rows, samples)) == 4
    for invalid in ("[2, 1]", "[true, 2]", "[1]", "[1, 3]"):
        rows[0]["samples_per_group"] = invalid
        with pytest.raises(ValueError, match="samples_per_group"):
            catalog.memberships(rows, samples)


def test_unequal_crossed_groups_display_each_observed_combination_in_count_order():
    labels = [
        f"Genotype: {genotype} + Treatment: {drug}"
        for drug in ("Vehicle", "Drug")
        for genotype in ("WT", "KO")
    ]
    study = dict(gse="GSE1", conditions=json.dumps(labels), samples_per_group="[3, 1, 2, 3]")
    shown, _ = display_rows([study], [], {"GSE1": factor_groups(labels)})
    assert shown[0]["conditions"].split("  |  ") == ["WT · Vehicle", "KO · Vehicle", "WT · Drug", "KO · Drug"]
    assert shown[0]["samples_per_group"] == study["samples_per_group"]
