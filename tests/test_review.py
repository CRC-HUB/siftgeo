"""Display-only condition summaries should preserve the scientific data."""

from copy import deepcopy
import json

from app.review import display_rows, factor_groups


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
