"""Synthetic review cases. These checks never retrieve GEO records or contact a model."""

import json

import pytest

from app.review import _display_exposure
from siftgeo import interventions as ix


def sample(text="", label="", **kwargs):
    return ix.sample_fields({"characteristics": text, **kwargs}, label)


def test_model_collapses_gene_type_but_preserves_multiple_methods_and_targets():
    assert "Vehicle control" in ix.MODEL_TYPES
    assert len(set(ix.MODEL_TYPES) - {ix.NO_INTERVENTION, "Unknown"}) == 11
    assert not {ix.GENETIC, ix.EXPRESSION}.intersection(ix.MODEL_TYPES)
    groups = [
        {
            "gsms": ["GSM1"],
            "interventions": [
                {"type": "Gene perturbation", "method": "Knockout", "target": "GENE1"},
                {"type": "Gene perturbation", "method": "Overexpression", "target": "GENE2"},
            ],
            "treatment_status": "not_reported",
            "treatment_type": ["not_reported"],
        },
        {
            "gsms": ["GSM2"],
            "interventions": [{"type": "Gene perturbation", "method": "Knockdown", "target": "GENE3"}],
            "treatment_status": "not_reported",
            "treatment_type": ["not_reported"],
        },
    ]
    assignments = ix.model_assignments(groups)
    assert assignments["GSM1"]["intervention_type"] == "Gene perturbation"
    assert assignments["GSM1"]["intervention_method"] == "Knockout; Overexpression"
    summary = ix._model_summary({"contain_treatment": False}, assignments.values())
    assert summary["intervention_type"] == "Gene perturbation"
    assert summary["intervention_method"] == "Knockdown; Knockout; Overexpression"
    assert summary["intervention_target"] == "GENE1; GENE2; GENE3"
    assert summary["treatment_status"] == "not_reported"


@pytest.mark.parametrize(
    "text,method,target",
    [
        ("genotype: GENE1 KO#3\ntreatment: GENE1-genomic editing by CRISPR-CAS9", "Knockout", "GENE1"),
        ("genotype: GENE1-knockout", "Knockout", "GENE1"),
        ("knockout: GENE1", "Knockout", "GENE1"),
        ("treatment: shRNA targeting GENE2", "Knockdown", "GENE2"),
        ("treatment: transfected with siGENE2-1\ngenotype: GENE2 knockdown", "Knockdown", "GENE2"),
        ("treatment: shGENE2", "Knockdown", "GENE2"),
        ("genotype: GENE3 OE", "Overexpression", "GENE3"),
        ("genotype: GENE4 knock-in", "Knock-in", "GENE4"),
        ("genotype: IL-6 KO", "Knockout", "IL-6"),
    ],
)
def test_genetic_changes_are_not_drug_treatments(text, method, target):
    info = sample(text)
    assert info["intervention_method"] == method and info["intervention_target"] == target
    assert info["treatment_status"] == "not_reported"
    assert info["intervention_type"] == (
        ix.EXPRESSION if method in ("Knockdown", "Overexpression") else ix.GENETIC
    )


@pytest.mark.parametrize(
    "text",
    [
        "treatment: MOCK",
        "treatment: siNC",
        "treatment: DMSO vehicle, 4 h",
        "genotype: GENE1 G13D",
        "treatment: non-targeting siRNA",
        "tissue: tumor",
        "",
    ],
)
def test_missing_or_control_labels_do_not_imply_absence(text):
    row = sample(text)
    assert row["treatment_status"] == "not_reported"
    assert row["intervention_type"] == "Unknown" and row["intervention_target"] == ""


def test_no_assumed_target_from_cell_line_or_control():
    row = sample("cell line: HCT116\ngenotype: KO", title="HCT116 KO")
    assert row["intervention_target"] == ""
    assert sample("treatment: shRNA control")["intervention_target"] == ""


def test_combined_interventions_and_controls():
    treated = sample("genotype: GENE1 KO\ntreatment: 5-FU")
    assert set(treated["intervention_type"].split("; ")) == {ix.GENETIC, ix.PHARMA}
    assert set(treated["intervention_target"].split("; ")) == {"GENE1", "5-FU"}
    assert treated["treatment_status"] == "present" and treated["treatment_type"] == "drug_treatment"
    control = sample("genotype: GENE1 KO\ntreatment: none")
    assert control["treatment_status"] == "absent" and control["intervention_method"] == "Knockout"
    summary = ix.study_fields({}, [treated, control])
    assert summary["treatment_status"] == "present"
    assert summary == ix.study_fields({}, [control, treated])
    assert ix.study_fields({}, [control, sample()])["treatment_status"] == "not_reported"
    assert ix.study_fields({}, [control])["treatment_status"] == "absent"


def test_explicit_absence_uncertainty_and_unspecified_therapy():
    untreated = sample("treatment: untreated")
    assert untreated["intervention_type"] == "No intervention"
    assert sample("treatment: none\ndrug: 5-FU")["treatment_status"] == "unclear"
    assert sample("treatment: possibly treated")["treatment_status"] == "unclear"
    assert sample("treatment: drug resistant")["treatment_status"] != "present"
    assert ix.study_fields({"contain_treatment": True}, [untreated])["treatment_status"] == "unclear"
    assert ix.study_fields({"contain_treatment": ""}, [sample()])["treatment_status"] == "unclear"
    assert (
        ix.study_fields({"geo_overall_design": "All samples were untreated."}, [sample()])["treatment_status"]
        == "absent"
    )
    unknown = sample("neoadjuvant therapy: yes")
    assert unknown["treatment_status"] == "present"
    assert _display_exposure(unknown)["treatment_type"] == "Unspecified"
    assert unknown["treatment_type"] == "not_reported"
    only_study = ix.study_fields({"contain_treatment": True, "treatment_type": "chemotherapy"}, [sample()])
    assert only_study["treatment_type"] == "chemotherapy" and only_study["intervention_type"] == ix.PHARMA


@pytest.mark.parametrize(
    "text,kind",
    [
        ("exposure: hypoxia", "Environmental exposure"),
        ("treatment: mechanical stress", "Physical intervention"),
        ("treatment: IL-6", "Biological treatment"),
        ("treatment: infected with bacteria", "Microbial exposure"),
        ("therapy: immunotherapy", "Biological treatment"),
    ],
)
def test_nongenetic_interventions(text, kind):
    assert sample(text)["intervention_type"] == kind


def test_degrader_and_vehicle_keep_separate_assignments():
    treated = sample("treatment: 1 uM dTAGV-1, 4 h (GENE1 depletion)")
    vehicle = sample("treatment: DMSO vehicle, 4 h")
    assert treated["intervention_target"] == "dTAGV-1 / GENE1"
    assert treated["intervention_method"] == "Induced protein degradation"
    assert not vehicle["intervention_target"]
    assert ix.study_fields({}, [vehicle, treated])["intervention_target"] == treated["intervention_target"]


def test_shared_sample_keeps_each_study_and_existing_membership_separate():
    class Geo:
        EXPORT_FIELDS = {k: k for k in ("title", "description", "characteristics")}

        @staticmethod
        def field_values(row, key):
            return row.get(key, "")

    existing = {"GSM1": {"gse_ids": '["GSE3"]', "intervention_target": "GENE3"}}
    studies = [{"gse": "GSE1"}, {"gse": "GSE2"}]
    samples = [{"gsm": "GSM1", "gse_ids": '["GSE1","GSE2","GSE3"]'}]
    accepted = [{"conditions_by_gsm": {"GSM1": label}} for label in ("GENE1 KO", "GENE2 knockdown")]
    ix.enrich(studies, samples, accepted, {g: {"GSM1": {}} for g in ("GSE1", "GSE2")}, existing, Geo)
    assert [r["intervention_target"] for r in studies] == ["GENE1", "GENE2"]
    assert json.loads(samples[0]["intervention_target"]) == {
        "GSE1": "GENE1",
        "GSE2": "GENE2",
        "GSE3": "GENE3",
    }
    assert existing["GSM1"]["intervention_target"] == "GENE3"


@pytest.mark.parametrize(
    "text,kind,method,target",
    [
        ("sorting method: FACS sorted for GFP", ix.SORTING, "FACS", "GFP"),
        ("cell sorting: MACS CD133+", ix.SORTING, "MACS", "CD133"),
        ("condition: sorted for EpCAM", ix.SORTING, ix.SORTING, "EpCAM"),
        ("reporter: eGFP", ix.REPORTER, "Fluorescent reporter", "eGFP"),
        ("assay: dual-luciferase reporter assay", ix.REPORTER, "Luciferase assay", "Luciferase"),
        ("condition: induced differentiation", ix.DIFFERENTIATION, "Induced differentiation", ""),
        ("differentiation: day 5", ix.DIFFERENTIATION, "Induced differentiation", ""),
        ("culture condition: Transwell co-culture", ix.COCULTURE, "Transwell co-culture", ""),
        ("treatment: cocultured with fibroblasts", ix.COCULTURE, ix.COCULTURE, ""),
        ("co-culture: yes", ix.COCULTURE, ix.COCULTURE, ""),
        ("oxygen level: hypoxia", ix.ENVIRONMENT, "Hypoxia", ""),
        ("treatment: oxidative stress", ix.ENVIRONMENT, "Oxidative stress", ""),
        ("medium: serum starvation", ix.ENVIRONMENT, "Nutrient deprivation", ""),
        ("treatment: heat shock", ix.ENVIRONMENT, "Heat shock", ""),
    ],
)
def test_nontherapeutic_procedures(text, kind, method, target):
    info = sample(text)
    assert (info["intervention_type"], info["intervention_method"], info["intervention_target"]) == (
        kind,
        method,
        target,
    )
    assert info["treatment_status"] == "not_reported"
    assert ix.study_fields({}, [sample(), info])["intervention_type"] == kind


@pytest.mark.parametrize(
    "text",
    [
        "sorting: unsorted",
        "condition: unsorted GFP control",
        "condition: FACS analysis",
        "group: GFP+",
        "genotype: WT (eGFP)",
        "reporter: negative",
        "condition: no reporter assay",
        "condition: poorly differentiated tumor",
        "differentiation: well differentiated",
        "group: undifferentiated",
        "co-culture: no",
        "culture: monoculture",
        "culture: without co-culture",
        "environment: normoxia",
        "condition: hypoxia response signature",
        "group: heat shock protein",
        "condition: non-hypoxic",
        "condition: control for hypoxia",
        "treatment: siCTL",
        "treatment: empty knockdown vector",
        "treatment: shCtrl",
    ],
)
def test_procedure_controls_and_background_are_not_experimental_interventions(text):
    assert sample(text)["intervention_type"] == "Unknown"


def test_sorting_requires_sample_support_and_marker_agreement():
    design = "Cells expressing a GFP reporter were either unsorted or FACS sorted for GFP"
    control = ix.sample_fields({"title": "Cells, unsorted control"}, design=design)
    assert control["intervention_type"] == "Unknown" and control["intervention_target"] == ""
    specimen = {"title": "Cells, sorted for GFP-2"}
    sorted_cell = ix.sample_fields(specimen, design=design)
    assert sorted_cell["intervention_method"] == "FACS"
    assert ix.sample_fields(specimen, design="FACS sorted for CD133")["intervention_method"] == ix.SORTING
    assert ix.sample_fields(specimen, design="No FACS sorting for GFP")["intervention_method"] == ix.SORTING
    assert ix.sample_fields(specimen, "FACS-sorted for GFP")["intervention_method"] == "FACS"
    summary = ix.study_fields({"geo_overall_design": design}, [control, sorted_cell])
    assert summary["intervention_type"] == ix.SORTING
    assert summary["intervention_target"] == "GFP"
    assert summary["treatment_status"] == "not_reported"


def test_combinations_preserve_therapy_and_multiple_procedures():
    info = sample(
        "treatment: hypoxia and 5-FU\ngenotype: GENE1 KO", "Co-culture", description="Sorted for CD44 by FACS"
    )
    assert set(info["intervention_type"].split("; ")) == {
        ix.SORTING,
        ix.ENVIRONMENT,
        ix.COCULTURE,
        ix.PHARMA,
        ix.GENETIC,
    }
    assert info["treatment_status"] == "present"
    assert info["treatment_type"] == "drug_treatment"
    assert sample("treatment: none", "Induced differentiation")["treatment_status"] == "absent"


def test_control_codes_and_library_abbreviations_are_not_targets():
    assert sample("genotype: GENE2KO")["intervention_target"] == "GENE2"
    assert sample("genotype: Linc01234 knockdown")["intervention_target"] == "Linc01234"
    assert sample("genotype: GENE1 KO", title="KO-ABC_1")["intervention_target"] == "GENE1"
    assert (
        sample("treatment: siGENE2", title="siGENE2 (GENE2 knockdown) siN2")["intervention_target"] == "GENE2"
    )
    assert sample("treatment: doxycycline")["treatment_type"] == "drug_treatment"


def test_squelching_and_exposure_require_sample_specific_evidence():
    assert (
        ix.sample_fields({}, "squelched", design="Squelched and control cells")["intervention_type"]
        == ix.EXPRESSION
    )
    assert (
        ix.sample_fields({}, "Control", design="Squelched and control cells")["intervention_type"]
        == "Unknown"
    )
    assert sample("treatment: HSV-1 infected")["intervention_method"] == "Infection"
    design = "Control and F. nucleatum treatment"
    assert (
        ix.sample_fields({"title": "Cells, F. nucleatum"}, design=design)["intervention_method"]
        == "Bacterial exposure"
    )
    assert ix.sample_fields({"title": "Control"}, design=design)["intervention_type"] == "Unknown"


def test_no_intervention_is_distinct_from_missing_or_conflicting_reports():
    explicit = sample("intervention: none")
    assert explicit["intervention_type"] == "No intervention"
    assert explicit["treatment_status"] == "not_reported"
    assert ix.study_fields({}, [explicit])["intervention_type"] == "No intervention"
    assert ix.study_fields({}, [explicit, sample()])["intervention_type"] == "Unknown"
    assert ix.study_fields({"contain_treatment": True}, [explicit])["intervention_type"] == "Unknown"
    assert ix.study_fields({}, [explicit, sample("genotype: GENE1 KO")])["intervention_type"] == ix.GENETIC
    assert ix.sample_fields({}, "Untreated", version=2)["intervention_type"] == "None"
    assert (
        ix.study_fields({"geo_overall_design": "No experimental interventions were performed."}, [sample()])[
            "intervention_type"
        ]
        == "No intervention"
    )


def test_construct_aliases_resolve_squelching_without_curated_condition_names():
    design = "Squelched (ABC-X1, TPL B-4) and control (mCherry), squelched (DEF-GFP/lib22) and control (GFP/lib17)."
    for label in ("ABC X1", "TPL B-4", "lib22, replicate 3", "DEF-GFP"):
        row = ix.sample_fields({"title": label}, design=design)
        assert row["intervention_method"] == "Transcriptional squelching"
        assert row["treatment_status"] == "not_reported"
    for label in ("lib17, replicate 2", "mCherry", "ABC", "GFP", "WT (GFP)", "lib222"):
        assert ix.sample_fields({"title": label}, design=design)["intervention_type"] == "Unknown"
    assert ix.sample_fields({"title": "lib17"}, "DEF-GFP", design=design)["intervention_type"] == "Unknown"
    assert ix.sample_fields({"title": "DEF-GFP"}, design=design, version=2)["intervention_type"] == "Unknown"


@pytest.mark.parametrize(
    "design,expected",
    [
        ("Tissue origin compared in tumor versus normal organoids.", "No intervention"),
        ("Comparison of normal and tumor samples.", "No intervention"),
        ("Comparison of normal and tumor samples after exposure to drug.", "Unknown"),
        ("Normal and tumor tissues at different time points.", "Unknown"),
        ("Tumor and normal tissues in hypoxia.", "Unknown"),
        ("Organoids.", "Unknown"),
    ],
)
def test_only_concordant_tissue_comparisons_establish_no_intervention(design, expected):
    class Geo:
        EXPORT_FIELDS = {k: k for k in ("title", "characteristics", "description", "source_name")}

        @staticmethod
        def field_values(row, key):
            return row.get(key, "")

    def run(extra="", version=ix.VERSION):
        records = {
            "GSM1": {"source_name": "tumor tissue", "characteristics": extra},
            "GSM2": {"characteristics": "tissue: tumor-adjacent healthy organoids"},
        }
        studies = [{"gse": "GSE1", "geo_overall_design": design}]
        samples = [{"gsm": gsm, "gse_ids": '["GSE1"]'} for gsm in records]
        accepted = [{"conditions_by_gsm": {"GSM1": "Cancer", "GSM2": "Healthy"}}]
        ix.enrich(studies, samples, accepted, {"GSE1": records}, {}, Geo, version=version)
        return studies[0], samples

    row, samples = run()
    assert row["intervention_type"] == expected
    assert row["treatment_status"] == "not_reported"
    assert all(s["intervention_type"] == expected for s in samples)
    assert run("treatment: 5-FU")[0]["intervention_type"] == ix.PHARMA
    assert run("genotype: GENE1 KO")[0]["intervention_type"] == ix.GENETIC
    assert run("treatment: unknown")[0]["intervention_type"] == "Unknown"
    assert run(version=2)[0]["intervention_type"] == "Unknown"
