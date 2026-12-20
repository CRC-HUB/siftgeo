"""SiftGeo offline regression tests."""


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
