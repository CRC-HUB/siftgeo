"""Synthetic sample-first cases. No model calls or hosted data are required."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from unittest.mock import Mock

import pytest

from siftgeo import grouping, review_timing


def records(*rows):
    return [{"gsm": f"GSM{i}", "characteristics": text} for i, text in enumerate(rows, 1)]


def test_grouping_is_blind_to_study_prose_and_independent_of_sample_order():
    samples = records("condition: Untreated", "condition: Drug", "condition: Drug")
    for index, sample in enumerate(samples):
        sample.update(
            description=f"Library #{index}",
            data_processing="Unrelated processing",
            condition="Old label",
            study_category="Old annotation",
        )
    fallback = Mock(side_effect=AssertionError("A clear study must not construct any model client"))
    classifier = grouping.SampleFirst(fallback)
    study = {"gse": "GSE1", "sample_count": 3, "geo_overall_design": "All specimens are identical."}
    result = classifier.classify_with_samples(study, samples)
    assert result == classifier.classify_with_samples({**study, "geo_overall_design": ""}, samples[::-1])
    assert json.loads(result[0]["conditions"]) == ["Untreated", "Drug"]
    assert result[0]["n_of_conditions"] == 2 and not result[0]["same_condition"]
    assert result[1] == {"GSM1": "Untreated", "GSM2": "Drug", "GSM3": "Drug"}
    assert "study_category" not in result[0] and "biological_replicates" not in result[0]
    assert json.loads(result[0]["samples_per_group"]) == [1, 2]
    assert not classifier.provenance
    fallback.assert_not_called()


def test_group_numbered_knockouts_only_with_matching_backgrounds_and_retain_originals():
    samples = records(
        "genotype: parental\ntreatment: none",
        "genotype: mock control\ntreatment: MOCK",
        "genotype: GENEA KO#1\ntreatment: GENEA editing",
        "genotype: GENEA KO#2\ntreatment: GENEA editing",
    )
    mapping, fields = grouping.group_samples(samples, 4)
    assert fields == ["Genotype"]
    assert list(mapping.values()) == ["Parental", "MOCK", "GENEA KO", "GENEA KO"]
    assert "KO#2" in samples[-1]["characteristics"]
    with pytest.raises(grouping.Ambiguous, match="Clone-level"):
        grouping.group_samples(samples[2:], 2)
    samples[-1]["characteristics"] = "genotype: GENEA KO#2\ntreatment: drug"
    with pytest.raises(grouping.Ambiguous, match="different sample characteristics"):
        grouping.group_samples(samples, 4)


def test_knockdown_and_transfection_describing_the_same_assignment_are_one_axis():
    samples = records(
        "genotype: non-targeting control\ntreatment: non-targeting siRNA",
        "genotype: ABC knockdown\ntreatment: transfected with siABC-2",
        "genotype: DEF knockdown\ntreatment: transfected with siDEF-3",
    )
    mapping, fields = grouping.group_samples(samples, 3)
    assert fields == ["Genotype"]
    assert list(mapping.values()) == ["Non-targeting control", "ABC knockdown", "DEF knockdown"]
    samples[-1]["characteristics"] = "genotype: DEF knockdown\ntreatment: siDEF plus drug 2 uM"
    assert grouping.group_samples(samples, 3)[1] == ["Genotype", "Treatment"]


def test_crossed_conditions_keep_timing_dose_and_only_observed_combinations():
    rows = [
        f"treatment: {drug}\npolysome fraction: {part}\npatient id: P{i}\nbatch: {i}\nbiological replicate: {i}"
        for drug in ("Vehicle", "Drug")
        for part in ("Input", "Heavy")
        for i in range(3)
    ]
    labels, fields = grouping.group_samples(records(*rows), 12)
    assert fields == ["Treatment", "Polysome fraction"]
    assert list(Counter(labels.values()).values()) == [3, 3, 3, 3]
    assert len(set(grouping.group_samples(records(*rows[:-3]), 9)[0].values())) == 3
    samples = records(
        "treatment: Drug; dose: 5 uM; time point: 2 h",
        "treatment: Drug; dose: 5 uM; time point: 8 h",
        "treatment: Drug; dose: 1 uM; time point: 8 h",
    )
    labels, fields = grouping.group_samples(samples, 3)
    assert fields == ["Treatment", "Dose", "Time"]
    assert labels["GSM1"] == "Treatment: Drug + Dose: 5 uM + Time: 2 h"


def test_explicit_title_terms_work_without_treating_replicate_ids_as_groups():
    samples = [
        {"gsm": f"GSM{i}", "title": title}
        for i, title in enumerate(("Tumor replicate 1", "Tumor replicate 2", "Normal replicate 1"), 1)
    ]
    labels, fields = grouping.group_samples(samples, 3)
    assert fields == ["title"] and list(labels.values()) == ["Tumor", "Tumor", "Normal"]
    samples = records("condition: Vehicle", "condition: vehicle control")
    assert list(grouping.group_samples(samples, 2)[0].values()) == ["Vehicle", "Vehicle"]


@pytest.mark.parametrize(
    "samples",
    [
        records("batch: 1\npatient: P1", "batch: 2\npatient: P2"),
        records("group: A", "group: B"),
        records("group: Patient A", "group: Patient B"),
        records("genotype: WT", "genotype: unknown"),
        records("treatment: vehicle", "batch: 2"),
        records("condition: WT\ncondition: KO", "condition: KO"),
        records("condition: WT\ngroup: KO", "condition: KO\ngroup: WT"),
        records("cell line: Model1", "cell line: Model2"),
        records("genotype: WT\nstatus: donor", "genotype: KO\nstatus: patient"),
        records("condition: =unsafe", "condition: Tumor"),
        [
            {"gsm": "GSM1", "title": "Tumor", "characteristics": "condition: Normal"},
            {"gsm": "GSM2", "title": "Normal", "characteristics": "condition: Tumor"},
        ],
    ],
)
def test_ambiguous_fields_use_the_existing_study_classifier_without_overriding_review(samples):
    study = {"gse": "GSE7", "sample_count": 2, "geo_overall_design": "Use this evidence only after fallback."}
    fallback = Mock()
    expected = ({"condition_status": "review", "conditions": "", "n_of_conditions": None}, {})
    fallback.classify_with_samples.return_value = expected
    classifier = grouping.SampleFirst(lambda: fallback)
    assert classifier.classify_with_samples(study, samples) == expected
    assert classifier.decisions["GSE7"]["source"] == "fallback"
    assert classifier.decisions["GSE7"]["reason"]
    fallback.classify_with_samples.assert_called_once_with(study, samples)


@pytest.mark.parametrize(
    "samples, expected",
    [
        ([], 0),
        (records("condition: Normal"), 2),
        ([{"gsm": "GSM1"}, {"gsm": "GSM1"}], 2),
        ([{"gsm": "invalid"}], 1),
    ],
)
def test_invalid_rosters_do_not_generate_a_billable_attempt(samples, expected):
    factory = Mock()
    with pytest.raises(ValueError):
        grouping.SampleFirst(factory).classify_with_samples(
            {"gse": "GSE1", "sample_count": expected}, samples
        )
    factory.assert_not_called()


def test_concurrent_fallback_constructs_one_client_only_for_ambiguous_studies():
    fallback = Mock()
    fallback.classify_with_samples.return_value = ({"condition_status": "review"}, {})
    factory = Mock(return_value=fallback)
    classifier = grouping.SampleFirst(factory)

    def attempt(index):
        rows = records("condition: Tumor", "condition: Normal") if index % 2 else records("", "")
        return classifier.classify_with_samples({"gse": f"GSE{index}", "sample_count": 2}, rows)

    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(attempt, range(1, 9)))
    factory.assert_called_once()
    assert fallback.classify_with_samples.call_count == 4
    assert [r[0]["condition_status"] for r in results] == ["resolved", "review"] * 4
    details = review_timing.study_times(
        ["GSE1", "GSE2"],
        [{"gse": "GSE2", "cache": False}],
        {"GSE1": 0.001, "GSE2": 20},
        {},
        classifier.decisions,
    )
    summary = review_timing.summary({"studies": details}, ["GSE1", "GSE2"], {}, "model", "Complete")
    assert (summary["source"], summary["local"], summary["calls"]) == ("Mixed", 1, 1)
