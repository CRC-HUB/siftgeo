"""Sample-level specimen annotations and deterministic Atlas summaries."""

from collections import defaultdict
import json
import re

VERSION = 2
UNKNOWN = "Unresolved"
NOT_APPLICABLE = "Not applicable"

# One observation per GSM. Site and model never inflate the specimen count.
VOCABULARY = {
    "specimen_type": (
        "Tissue",
        "Metastatic tissue",
        "Liquid biopsy",
        "Peripheral blood cells",
        "Whole blood",
        "Primary cells",
        "Cultured cells",
        "3D culture",
        "Stool",
        "Other",
        UNKNOWN,
    ),
    "anatomical_site": (
        "Colon",
        "Rectum",
        "Rectosigmoid",
        "Colorectum",
        "Small intestine",
        "Liver",
        "Lung",
        "Peritoneum",
        "Lymph node",
        "Blood",
        "Bone marrow",
        "Skeletal muscle",
        "Brain",
        "Ovary",
        "Skin",
        "Other",
        NOT_APPLICABLE,
        UNKNOWN,
    ),
    "experimental_model": (
        "Direct specimen",
        "Cell line",
        "Organoid",
        "Xenograft",
        "Spheroid",
        "Primary culture",
        "Engineered tissue",
        "Animal model",
        "Other",
        UNKNOWN,
    ),
}
# Only used when importing or replaying an earlier four-field review.
V1_VOCABULARY = {
    **VOCABULARY,
    "cell_compartment": (
        "Bulk",
        "Epithelial",
        "Stromal",
        "Immune",
        "Endothelial",
        "Other",
        UNKNOWN,
    ),
}
PLURALS = {
    "specimen_type": "specimen_types",
    "anatomical_site": "anatomical_sites",
    "experimental_model": "experimental_models",
    "cell_compartment": "cell_compartments",
}
SAMPLE_FIELDS = tuple(VOCABULARY)
STUDY_FIELDS = (*(PLURALS[k] for k in SAMPLE_FIELDS), "n_specimen_types", "multiple_specimen_types")
IMPORT_SAMPLE_FIELDS = tuple(V1_VOCABULARY)
IMPORT_STUDY_FIELDS = (*PLURALS.values(), "n_specimen_types", "multiple_specimen_types")
LEGACY_LABELS = (
    "biospecimen",
    "stromal",
    "epithelial",
    "cell_line",
    "organoid",
    "xenograft",
    "spheroid",
    "immune_cells",
    "endothelial_cells",
    "intestinal_tissue",
    "skeletal_muscle",
)


_ORIGIN = re.compile(
    r"\b(?:(?:patient|donor|biopsy|tissue|tumou?r)[\s-]+derived|primary (?:\w+ ){0,3}"
    r"(?:cultures?|cells?|fibroblasts?|isolates?)|isolated from (?:\w+ ){0,3}(?:patients?|donors?))\b",
    re.I,
)
_LINE = re.compile(r"\b(?:cell[ -]?lines?|immortali[sz]ed|established lines?)\b", re.I)
_MODEL = re.compile(
    r"\b(?:organoids?|spheroids?|(?:colono|tumou?r|neuro|mammo)spheres?|xenografts?|pdx)\b", re.I
)
_INCUBATION = re.compile(r"\batmosphere\b", re.I)
_TISSUE = re.compile(r"\b(?:tissue|biopsy|biopsies|resection)\b", re.I)


def growth_evidence(value):
    """Keep origin, model and incubation passages scoped to the GSM."""
    sentences = re.split(r"(?<=[.!?])\s+|\n+", value or "")
    return "\n".join(
        s.strip() for s in sentences if any(p.search(s) for p in (_ORIGIN, _LINE, _MODEL, _INCUBATION))
    )


def shared_tissue_protocol(samples):
    """Detect a repeated culture description that can be mistaken for tissue-specific evidence."""
    protocols = {s.get("growth_protocol", "") for s in samples}
    return (
        len(protocols) == 1
        and bool(next(iter(protocols)))
        and any(
            _TISSUE.search(s["source_name"])
            and not _MODEL.search(s["source_name"])
            and "engineered" not in s["source_name"].casefold()
            for s in samples
        )
    )


def assignments(groups):
    """Expand validated, disjoint model groups into independent sample records."""
    profiles = {}
    for group in groups:
        profile = {key: group[key] for key in SAMPLE_FIELDS}
        if profile["experimental_model"] == "Cell line":
            profile["anatomical_site"] = NOT_APPLICABLE
        for gsm in group["gsms"]:
            profiles[gsm] = profile.copy()
    return profiles


def _legacy_types(row):
    model = row["experimental_model"]
    compartment = row.get("cell_compartment", UNKNOWN)
    if model in ("Cell line", "Organoid", "Xenograft", "Spheroid"):
        yield model.lower().replace(" ", "_")
    elif row["specimen_type"] in ("Tissue", "Metastatic tissue"):
        site = row["anatomical_site"]
        if site == "Skeletal muscle":
            yield "skeletal_muscle"
        elif site in ("Colon", "Rectum", "Rectosigmoid", "Colorectum", "Small intestine"):
            yield "intestinal_tissue"
        elif compartment in ("Bulk", "Other", UNKNOWN):
            yield "biospecimen"
    elif model == "Direct specimen" and compartment in ("Bulk", "Other", UNKNOWN):
        yield "biospecimen"
    if compartment in ("Epithelial", "Stromal", "Immune", "Endothelial"):
        yield {"Immune": "immune_cells", "Endothelial": "endothelial_cells"}.get(
            compartment, compartment.lower()
        )


def summary(by_gsm, *, version=VERSION):
    """Count distinct documented types, treating partial coverage as inconclusive for a negative flag."""
    if not by_gsm:
        raise ValueError("Specimen classification requires at least one sample.")
    vocabulary = V1_VOCABULARY if version == 1 else VOCABULARY
    if any(
        not isinstance(profile, dict) or profile.keys() != vocabulary.keys() for profile in by_gsm.values()
    ):
        raise ValueError("Incomplete specimen assignment.")
    result = {}
    for field, choices in vocabulary.items():
        if any(sample[field] not in choices for sample in by_gsm.values()):
            raise ValueError(f"Unsupported {field} label.")
        labels = {sample[field] for sample in by_gsm.values()}
        if field == "anatomical_site":
            if any(
                sample[field] == NOT_APPLICABLE and sample["experimental_model"] != "Cell line"
                for sample in by_gsm.values()
            ):
                raise ValueError("Only cell lines can omit the collection site as not applicable.")
            if len(labels) > 1:
                labels.discard(NOT_APPLICABLE)
        result[PLURALS[field]] = "; ".join(label for label in choices if label in labels)
    types = {sample["specimen_type"] for sample in by_gsm.values()}
    n = len(types - {UNKNOWN})
    result["n_specimen_types"] = n
    result["multiple_specimen_types"] = True if n > 1 else None if UNKNOWN in types else False
    legacy = {label for sample in by_gsm.values() for label in _legacy_types(sample)}
    result["sample_types"] = "; ".join(label for label in LEGACY_LABELS if label in legacy)
    return result


def _values(row, ids, field):
    value = row.get(field)
    if not value or not ids:
        return {}
    values = {ids[0]: value} if len(ids) == 1 else json.loads(value)
    if (
        not isinstance(values, dict)
        or not values.keys() <= set(ids)
        or any(label not in V1_VOCABULARY[field] for label in values.values())
    ):
        raise ValueError(f"{row['gsm']} has invalid study-specific {field}.")
    return values


def validate_catalog(studies, samples):
    """Check both sides of the export, allowing pre-specimen studies with no assignments."""
    profiles = defaultdict(dict)
    for row in samples:
        ids = json.loads(row["gse_ids"])
        for field in IMPORT_SAMPLE_FIELDS:
            for gse, label in _values(row, ids, field).items():
                profiles[gse].setdefault(row["gsm"], {})[field] = label
    for row in studies:
        gse = row["gse"]
        if not profiles[gse] and all(row.get(k) in (None, "") for k in IMPORT_STUDY_FIELDS):
            continue
        if len(profiles[gse]) != int(row["sample_count"]):
            raise ValueError(f"{gse} requires a specimen assignment for every GSM.")
        version = 1 if row.get("cell_compartments") else VERSION
        expected = summary(profiles[gse], version=version)
        for key in IMPORT_STUDY_FIELDS if version == 1 else STUDY_FIELDS:
            actual = row.get(key)
            if ("" if actual is None else str(actual)) != (
                "" if expected[key] is None else str(expected[key])
            ):
                raise ValueError(f"{gse} {key} disagrees with its GSM assignments.")


def enrich(studies, samples, accepted, records, existing, *, version=VERSION):
    """Keep shared GSM annotations scoped to their GSE, including existing catalog memberships."""
    grouped = defaultdict(dict)
    for study, annotation in zip(studies, accepted, strict=True):
        gse = study["gse"]
        by_gsm = annotation["specimens_by_gsm"]
        if by_gsm.keys() != records[gse].keys():
            raise ValueError(f"{gse} requires a specimen assignment for every GSM.")
        study.update(summary(by_gsm, version=version))
        for gsm, info in by_gsm.items():
            grouped[gsm][gse] = info
    for row in samples:
        gsm = row["gsm"]
        saved = existing.get(gsm, {})
        prior = json.loads(saved.get("gse_ids") or "[]")
        ids = json.loads(row["gse_ids"])
        for key in IMPORT_SAMPLE_FIELDS if version == 1 else SAMPLE_FIELDS:
            values = _values(saved, prior, key)
            values.update({g: info[key] for g, info in grouped[gsm].items()})
            row[key] = values[ids[0]] if len(ids) == 1 else json.dumps(values, sort_keys=True)
