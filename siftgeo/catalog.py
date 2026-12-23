"""Versioned Atlas interchange schema. The membership key is (gse, gsm)."""

import json
from collections import Counter, defaultdict

from . import interventions, specimens

SCHEMA_VERSION = 8
LEGACY_STUDY_FIELDS = (
    "gse",
    "title",
    "geo_release_status",
    "sample_count",
    "geo_experiment_type",
    "geo_overall_design",
    "geo_species",
    "count_status",
    "count_terms",
    "count_evidence",
    "seq_type",
    "contain_treatment",
    "contain_cell_lines",
    "sample_types",
    "same_condition",
    "comparisons",
    "treatment_type",
)
SAMPLE_FIELDS = (
    "gsm",
    "gse_ids",
    "queried_gse_ids",
    "title",
    "characteristics",
    "organism",
    "source_name",
    "library_strategy",
    "platform_id",
    "instrument_model",
    "description",
    "data_processing",
    "submission_date",
    "library_source",
    "library_selection",
    "molecule",
    "sample_class",
    "cohort_group",
    "biosample",
    "biological_material",
    "condition",
)
MEMBERSHIP_FIELDS = ("gse_ids", "queried_gse_ids")


EXTENDED_FIELDS = (
    "study_category",
    "conditions",
    "n_of_conditions",
    "technical_replicates",
    "biological_replicates",
    "condition_status",
    "condition_review_reason",
)
V2_STUDY_FIELDS = LEGACY_STUDY_FIELDS + EXTENDED_FIELDS
REPLICATE_FIELDS = {"technical_replicates", "biological_replicates"}
STUDY_FIELDS = V2_STUDY_FIELDS + ("samples_per_group",)
V7_STUDY_FIELDS = tuple(k for k in STUDY_FIELDS if k not in REPLICATE_FIELDS)
# Keep v2 field order for replay and for queries against existing Atlas installations.
DESIGN_FIELDS = ("n_of_factors", "samples_per_group")
IMPORT_STUDY_FIELDS = (
    V2_STUDY_FIELDS + interventions.STUDY_FIELDS + specimens.IMPORT_STUDY_FIELDS + DESIGN_FIELDS
)
IMPORT_SAMPLE_FIELDS = SAMPLE_FIELDS + interventions.SAMPLE_FIELDS + specimens.IMPORT_SAMPLE_FIELDS
CLI_FIELDS = set(V2_STUDY_FIELDS) - {"comparisons"}
ATLAS_FIELDS = CLI_FIELDS - {
    "count_status",
    "count_terms",
    "count_evidence",
    "contain_cell_lines",
    "condition_status",
    "condition_review_reason",
}


def validate_frames(studies, samples):
    import pandas as pd
    import pandera.pandas as pa

    for records, field, pattern in ((studies, "gse", r"^GSE[0-9]+$"), (samples, "gsm", r"^GSM[0-9]+$")):
        schema = pa.DataFrameSchema({field: pa.Column(str, pa.Check.str_matches(pattern), unique=True)})
        try:
            schema.validate(pd.DataFrame(records))
        except pa.errors.SchemaError as error:
            raise ValueError(f"Invalid or duplicate {field} accession.") from error
    links = memberships(studies, samples)
    specimens.validate_catalog(studies, samples)
    for study in studies:
        factors = study.get("n_of_factors")
        if factors not in (None, ""):
            if not str(factors).isdecimal() or not str(study.get("n_of_conditions")).isdecimal():
                raise ValueError(f"{study['gse']} has an invalid factor or group count.")
            groups = int(study["n_of_conditions"])
            if groups < 1 or (int(factors) == 0) != (groups == 1):
                raise ValueError(f"{study['gse']} factor count disagrees with its groups.")
        status = study.get("treatment_status")
        if status and status not in interventions.STATUSES:
            raise ValueError(f"{study['gse']} has an invalid treatment status.")
    for sample in samples:
        ids = json.loads(sample["gse_ids"])
        for field in interventions.SAMPLE_FIELDS:
            value = sample.get(field)
            if not value:
                continue
            values = {ids[0]: value} if len(ids) == 1 else json.loads(value)
            if (
                not isinstance(values, dict)
                or not values.keys() <= set(ids)
                or any(
                    not isinstance(v, str)
                    or (field == "treatment_status" and v not in interventions.STATUSES)
                    for v in values.values()
                )
            ):
                raise ValueError(f"{sample['gsm']} has invalid study-specific {field}.")
    return links


def memberships(studies, samples, *, subset=False):
    """Validate identifiers, roster counts and condition vocabularies before import."""
    by_id = {s["gse"]: s for s in studies}
    totals = defaultdict(int)
    observed = defaultdict(Counter)
    rows = []
    for sample in samples:
        gsm = sample["gsm"]
        ids, queried = [json.loads(sample[k]) for k in MEMBERSHIP_FIELDS]
        for group in (ids, queried):
            if (
                not isinstance(group, list)
                or any(not isinstance(g, str) for g in group)
                or len(group) != len(set(group))
            ):
                raise ValueError(f"{gsm} has invalid study memberships.")
        if not ids or not set(queried) <= set(ids) or (not subset and not set(ids) <= by_id.keys()):
            raise ValueError(f"{gsm} has inconsistent study memberships.")
        value = sample.get("condition", "")
        labels = {ids[0]: value} if len(ids) == 1 else json.loads(value or "{}")
        if not isinstance(labels, dict) or not labels.keys() <= set(ids):
            raise ValueError(f"{gsm} has invalid study-specific conditions.")
        for gse in sorted(ids):
            if gse not in by_id:
                continue
            condition = labels.get(gse, "")
            if not isinstance(condition, str):
                raise ValueError(f"{gse} has a non-text condition.")
            totals[gse] += 1
            if condition.strip():
                observed[gse][condition] += 1
            elif by_id[gse].get("conditions") and by_id[gse].get("conditions") != "[]":
                raise ValueError(f"{gse} has no condition for {gsm}.")
            rows.append(dict(gse=gse, gsm=gsm, queried=gse in queried, condition=condition))
    for gse, study in by_id.items():
        if str(totals[gse]) != str(study["sample_count"]) or not totals[gse]:
            raise ValueError(f"{gse} sample_count does not match its GSM membership.")
        if study.get("conditions") or str(study.get("n_of_conditions", "")) or study.get("samples_per_group"):
            labels = json.loads(study.get("conditions") or "[]")
            if (
                not isinstance(labels, list)
                or any(not isinstance(x, str) or not x.strip() for x in labels)
                or len(set(labels)) != len(labels)
                or str(len(labels)) != str(study["n_of_conditions"])
                or set(labels) != observed[gse].keys()
            ):
                raise ValueError(f"{gse} condition vocabulary disagrees with its GSM assignments.")
            if raw := study.get("samples_per_group"):
                sizes = json.loads(raw)
                if (
                    not isinstance(sizes, list)
                    or any(type(n) is not int for n in sizes)
                    or sizes != [observed[gse][label] for label in labels]
                ):
                    raise ValueError(f"{gse} samples_per_group disagrees with its GSM assignments.")
    return sorted(rows, key=lambda row: (row["gse"], row["gsm"]))
