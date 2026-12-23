"""SiftGeo offline regression tests."""

from siftgeo import specimens


def mock_assignments(*gsms):
    return {
        "interventions_by_gsm": mock_interventions(*gsms),
        "specimens_by_gsm": {gsm: dict.fromkeys(specimens.SAMPLE_FIELDS, specimens.UNKNOWN) for gsm in gsms},
    }


def mock_interventions(*gsms):
    """Synthetic model answer for tests unrelated to interventions."""
    return {
        gsm: {
            "intervention_type": "Unknown",
            "intervention_method": "",
            "intervention_target": "",
            "treatment_status": "not_reported",
            "treatment_type": "not_reported",
        }
        for gsm in gsms
    }
