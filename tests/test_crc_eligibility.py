"""Synthetic counterparts of 14 manually assessed cohorts. Never use live pilot records in CI.

Scripted observations exercise the schema, policy checks, correction and cache. They do not
measure model accuracy. Live agreement must be checked separately on fresh responses.
"""

import json
from unittest.mock import Mock

import pytest

from app.main import relevance as crc
from siftgeo.execution import session_storage, track_model_calls

STUDY = {"gse": "GSE900009999", "sample_count": 1}
SAMPLES = [{"gsm": "GSM1", "characteristics": "phenotype: FAP\nage: 37\ntissue: Left colon"}]


def citation(quote, role="crc_cohort", gsm="GSM1", field="characteristics"):
    return dict(quote=quote, role=role, gsm=gsm, field=field)


def response(*evidence, decision="include", reason="Synthetic screening reason"):
    roles = {item["role"] for item in evidence}
    result = {"decision": decision, "reason": reason, "evidence": list(evidence)}
    for field, role in (
        ("crc_samples_present", "crc_cohort"),
        ("healthy_colorectal_samples_present", "healthy_colorectal_cohort"),
        ("colorectal_polyp_or_fap_samples_present", "colorectal_polyp_or_fap_cohort"),
        ("lynch_colorectal_samples_present", "lynch_colorectal_cohort"),
        ("other_disease_cohorts_present", "other_disease"),
        ("other_cancer_cohorts_present", "other_cancer"),
    ):
        result[field] = "present" if role in roles else "absent"
    content = [{"type": "output_text", "text": json.dumps(result)}]
    return {"status": "completed", "output": [{"type": "message", "content": content}]}


@pytest.mark.parametrize(
    "design,specimen,role,expected",
    [
        ("CRC patients", "material: blood exosomes", "crc_cohort", "include"),
        ("Lynch syndrome carriers", "tissue: rectosigmoid mucosa", "lynch_colorectal_cohort", "include"),
        ("Colon cancer primary and metastasis", "site: liver metastasis", "crc_cohort", "include"),
        ("CRC patients and healthy donors", "material: PBMCs", "crc_cohort", "include"),
        ("NFYA depletion", "source: HCT116 colon cancer cells", "crc_cohort", "include"),
        ("Targeted colorectal adenocarcinoma assay", "tissue: FFPE colon", "crc_cohort", "include"),
        ("ETV5 study", "source: HT29 human CRC cells", "crc_cohort", "include"),
        ("LAMB3 in colorectal cancer", "source: LoVo cells", "crc_cohort", "include"),
        ("Human colorectal cancer xenografts", "material: engineered tissue", "crc_cohort", "include"),
        ("SETDB1 depletion", "source: HCT116 CRC cell line", "crc_cohort", "include"),
        ("FAP and healthy colon organoids", "phenotype: FAP", "colorectal_polyp_or_fap_cohort", "include"),
        ("Patient-matched CRC biopsies", "tissue: rectal carcinoma", "crc_cohort", "include"),
        (
            "Toxicity in a rat colon cancer model",
            "tissue: skeletal muscle",
            "exclude_no_eligible_specimens",
            "exclude",
        ),
        ("Metastatic CRC patients", "material: plasma vesicle RNA", "crc_cohort", "include"),
    ],
)
def test_reviewed_cohorts(design, specimen, role, expected):
    decision = "exclude" if role == "exclude_no_eligible_specimens" else "include"
    transport = Mock(
        return_value=response(
            citation(specimen, role), citation(design, role, "", "overall_design"), decision=decision
        )
    )
    study = dict(STUDY, overall_design=design)
    samples = [{"gsm": "GSM1", "characteristics": specimen}]
    with session_storage({}):
        classifier = crc.OpenAICRCRelevanceClassifier("", "offline", transport=transport)
        first = classifier.classify_relevance(study, samples)
        assert first["decision"] == expected
        assert classifier.classify_relevance(study, samples) == first
        assert transport.call_count == (2 if expected == "exclude" else 1)
        assert first["evidence"][0]["quote"] == specimen
        if role == "lynch_colorectal_cohort":
            assert first[crc.LYNCH_FIELD] == "present"
            assert first[crc.POLYP_FIELD] == first["healthy_colorectal_samples_present"] == "absent"
        if expected == "exclude":
            a, b = (call.args[0] for call in transport.call_args_list)
            assert a["input"] == b["input"] and a["instructions"] != b["instructions"]
            assert "Synthetic screening reason" not in b["instructions"] + b["input"]


def evidence_patch(reply):
    original = json.loads(reply["output"][0]["content"][0]["text"])
    patch = json.dumps({key: original[key] for key in ("reason", "evidence")})
    return {
        "status": "completed",
        "output": [{"type": "message", "content": [{"type": "output_text", "text": patch}]}],
    }


def test_correction_cannot_rewrite_screening_decision():
    bad = response(citation("invented", crc.POLYP_ROLE))
    replacement = response(citation("tissue: Left colon", "no_crc_cohort"), decision="exclude")
    transport = Mock(side_effect=[bad, replacement])
    with session_storage({}):
        classifier = crc.OpenAICRCRelevanceClassifier("", "offline", transport=transport)
        with pytest.raises(crc.CRCRelevanceValidationError, match="only replace"):
            classifier.classify_relevance(STUDY, SAMPLES)
    assert transport.call_count == 2


def test_nonadjacent_values_split_into_verified_citations_without_repair():
    reply = response(citation("phenotype: FAP\ntissue: Left colon", crc.POLYP_ROLE))
    transport = Mock(return_value=reply)
    with session_storage({}):
        classifier = crc.OpenAICRCRelevanceClassifier("", "offline", transport=transport)
        row = classifier.classify_relevance(STUDY, SAMPLES)
    assert row["evidence"] == [
        citation("phenotype: FAP", crc.POLYP_ROLE),
        citation("tissue: Left colon", crc.POLYP_ROLE),
    ]
    transport.assert_called_once()


@pytest.mark.parametrize(
    "wrong", ["phenotype: FAP\ntissue: Right colon", "phenotype: FAP\ncolon", "invented"]
)
def test_crc_only_repair_retains_original_reason_and_error(wrong):
    bad = response(citation(wrong, crc.POLYP_ROLE), reason="First explanation")
    good = response(citation("phenotype: FAP", crc.POLYP_ROLE), reason="Repaired explanation")
    transport = Mock(side_effect=[bad, evidence_patch(good)])
    metrics = {}
    with session_storage({}), track_model_calls(metrics):
        classifier = crc.OpenAICRCRelevanceClassifier("", "offline", transport=transport)
        row = classifier.classify_relevance(STUDY, SAMPLES)
        assert classifier.classify_relevance(STUDY, SAMPLES) == row
    assert metrics == {"model_corrections": 1, "model_cache_hits": 1}
    first, repair = row["screening_attempts"]
    assert "must quote" in first["validation_error"]
    assert first["reason"] == "First explanation" and repair["reason"] == "Repaired explanation"
    assert transport.call_count == 2


def test_repeated_invalid_gsm_does_not_poison_cache():
    bad = response(citation("phenotype: FAP", crc.POLYP_ROLE, "GSM2"))
    good = response(citation("phenotype: FAP", crc.POLYP_ROLE))
    with session_storage({}):
        transport = Mock(side_effect=[bad, evidence_patch(bad), good])
        classifier = crc.OpenAICRCRelevanceClassifier("", "offline", transport=transport)
        with pytest.raises(crc.CRCRelevanceValidationError) as failure:
            classifier.classify_relevance(STUDY, SAMPLES)
        assert len(failure.value.attempts) == 2
        assert all(a["gse"] == STUDY["gse"] and a["validation_error"] for a in failure.value.attempts)
        assert classifier.classify_relevance(STUDY, SAMPLES)["decision"] == "include"
        assert transport.call_count == 3


def test_conflicting_recheck_goes_to_review_and_is_not_cached():
    negative = response(citation("tissue: Left colon", "no_crc_cohort"), decision="exclude")
    positive = response(citation("phenotype: FAP", crc.POLYP_ROLE))
    with session_storage({}):
        transport = Mock(side_effect=[negative, positive, positive])
        classifier = crc.OpenAICRCRelevanceClassifier("", "offline", transport=transport)
        row = classifier.classify_relevance(STUDY, SAMPLES)
        assert row["decision"] == "uncertain"
        assert [a["decision"] for a in row["screening_attempts"]] == ["exclude", "include"]
        assert classifier.classify_relevance(STUDY, SAMPLES)["decision"] == "include"


def test_one_shared_repair_budget_for_both_passes():
    bad = response(citation("invented", "exclude_no_eligible_specimens"), decision="exclude")
    negative = response(citation("tissue: Left colon", "exclude_no_eligible_specimens"), decision="exclude")
    transport = Mock(side_effect=[bad, evidence_patch(negative), bad])
    with session_storage({}):
        classifier = crc.OpenAICRCRelevanceClassifier("", "offline", transport=transport)
        with pytest.raises(crc.CRCRelevanceValidationError) as failure:
            classifier.classify_relevance(STUDY, SAMPLES)
    assert [item["stage"] for item in failure.value.attempts] == ["screen", "repair", "recheck"]
    assert transport.call_count == 3
