"""Synthetic mixed-specimen reviews and compatibility with shared GSM records."""

import json

import pytest

from siftgeo import specimens


def profile(kind, site="Unresolved", model="Unresolved"):
    return dict(specimen_type=kind, anatomical_site=site, experimental_model=model)


def test_primary_culture_and_established_lines_keep_distinct_model_labels():
    primary = profile("Primary cells", "Colon", "Primary culture")
    line = profile("Cultured cells", "Not applicable", "Cell line")
    rows = specimens.assignments([dict(gsms=["GSM1"], **primary), dict(gsms=["GSM2"], **line)])
    assert rows == {"GSM1": primary, "GSM2": line}
    assert specimens.summary(rows)["anatomical_sites"] == "Colon"


def test_shared_growth_protocol_keeps_tissue_and_culture_assignments_separate():
    protocol = "Patient-derived stem cells were maintained in culture."
    samples = [
        dict(source_name=name, growth_protocol=protocol)
        for name in ("tumor tissue", "treated cells", "patient-derived organoid")
    ]
    assert specimens.shared_tissue_protocol(samples)
    samples[-1]["growth_protocol"] = "Distinct."
    assert not specimens.shared_tissue_protocol(samples)
    profiles = [
        profile("Tissue", "Liver", "Direct specimen"),
        profile("Primary cells", "Liver", "Primary culture"),
        profile("3D culture", "Liver", "Organoid"),
    ]
    rows = specimens.assignments([dict(gsms=[f"GSM{i}"], **p) for i, p in enumerate(profiles)])
    assert list(rows.values()) == profiles


@pytest.mark.parametrize("name", ["patient-derived cells", "donor-derived stem cells", "primary fibroblasts"])
def test_primary_material_passages_reach_model_verbatim(name):
    text = f"We isolated {name} from the specimen."
    assert specimens.growth_evidence(text) == text


def test_cell_line_sites_never_inflate_mixed_studies_or_replace_a_tissue_site():
    rows = specimens.assignments(
        [
            dict(gsms=["GSM1", "GSM2"], **profile("Cultured cells", "Colon", "Cell line")),
            dict(gsms=["GSM3"], **profile("Metastatic tissue", "Liver", "Direct specimen")),
        ]
    )
    assert rows["GSM1"]["anatomical_site"] == "Not applicable"
    assert specimens.summary({"GSM2": rows["GSM2"]})["anatomical_sites"] == "Not applicable"
    assert specimens.summary(rows)["anatomical_sites"] == "Liver"
    rows["GSM3"]["anatomical_site"] = "Not applicable"
    with pytest.raises(ValueError, match="Only cell lines"):
        specimens.summary(rows)


@pytest.mark.parametrize(
    "types,count,multiple",
    [
        (["Tissue", "Liquid biopsy", "Tissue"], 2, True),
        (["Tissue", "Unresolved", "Whole blood"], 2, True),
        (["Tissue", "Unresolved"], 1, None),
        (["Unresolved"], 0, None),
        (["Tissue", "Tissue"], 1, False),
    ],
)
def test_count_only_known_specimens(types, count, multiple):
    profiles = {f"GSM{i}": profile(kind) for i, kind in enumerate(types)}
    result = specimens.summary(profiles)
    assert result["n_specimen_types"] == count
    assert result["multiple_specimen_types"] is multiple
    assert result == specimens.summary(dict(reversed(profiles.items())))


def test_model_and_site_do_not_add_specimen_types():
    result = specimens.summary(
        {
            "GSM1": profile("3D culture", "Rectum", "Organoid"),
            "GSM2": profile("3D culture", "Colon", "Spheroid"),
        }
    )
    assert result["anatomical_sites"] == "Colon; Rectum"
    assert result["experimental_models"] == "Organoid; Spheroid"
    assert "cell_compartments" not in result
    assert result["n_specimen_types"] == 1
    assert result["multiple_specimen_types"] is False
    assert result["sample_types"] == "organoid; spheroid"


def test_shared_gsm_round_trip_preserves_prior_study_and_raw_material():
    prior = profile("Tissue", "Colon", "Direct specimen")
    current = profile("Tissue", "Colorectum", "Direct specimen")
    existing = {"GSM1": dict(gsm="GSM1", gse_ids='["GSE1"]', **prior)}
    samples = [dict(gsm="GSM1", gse_ids='["GSE1","GSE2"]', biological_material="Reported biopsy")]
    studies = [dict(gse="GSE2", sample_count=1)]
    specimens.enrich(
        studies, samples, [{"specimens_by_gsm": {"GSM1": current}}], {"GSE2": {"GSM1": {}}}, existing
    )
    assert json.loads(samples[0]["anatomical_site"]) == {"GSE1": "Colon", "GSE2": "Colorectum"}
    assert samples[0]["biological_material"] == "Reported biopsy"
    assert existing["GSM1"]["anatomical_site"] == "Colon"
    studies.append(dict(gse="GSE1", sample_count=1, **specimens.summary({"GSM1": prior})))
    specimens.validate_catalog(studies, samples)
    studies[0]["n_specimen_types"] = "2"
    with pytest.raises(ValueError, match="n_specimen_types"):
        specimens.validate_catalog(studies, samples)
    samples[0]["specimen_type"] = '{"GSE3":"Tissue"}'
    with pytest.raises(ValueError, match="specimen_type"):
        specimens.validate_catalog(studies, samples)
