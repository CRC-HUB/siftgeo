"""Strict model responses. Keep study-specific rosters and citation checks at the call site."""

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field, ValidationError

from . import factors, interventions, replicates, specimens


class Response(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)

    @classmethod
    def accepts(cls, data):
        try:
            cls.model_validate(data)
        except ValidationError:
            return False
        return True

    @classmethod
    def schema_for_request(cls):
        """Inline references so each occurrence can receive its own passage and GSM constraints."""
        raw = cls.model_json_schema()
        definitions = raw.pop("$defs", {})

        def expand(node):
            if isinstance(node, list):
                return [expand(value) for value in node]
            if not isinstance(node, dict):
                return node
            if "$ref" in node:
                return expand(definitions[node["$ref"].split("/")[-1]])
            out = {}
            for key, value in node.items():
                if key == "properties":
                    out[key] = {k: expand(v) for k, v in value.items()}
                elif key == "const":
                    out["enum"] = [value]
                elif key != "title":
                    out[key] = expand(value)
            return out

        return expand(raw)


class CountPreview(Response):
    header_row: int
    feature_column: int
    count_columns: list[int]


STUDY_FIELDS = ("title", "summary", "overall_design")
SAMPLE_FIELDS = ("title", "characteristics", "source_name")
METHOD_SAMPLE_FIELDS = (
    *SAMPLE_FIELDS,
    "description",
    "data_processing",
    "library_source",
    "library_selection",
    "molecule",
    "extract_protocol",
)
EVIDENCE_ROLES = (
    "crc_cohort",
    "other_cancer",
    "other_disease",
    "no_crc_cohort",
    "uncertainty",
    "healthy_colorectal_cohort",
    "colorectal_polyp_or_fap_cohort",
    "lynch_colorectal_cohort",
)
Presence = Literal["present", "absent", "unclear"]


class Quote(Response):
    gsm: str
    field: Literal[*sorted(set(STUDY_FIELDS + SAMPLE_FIELDS))]
    quote: str
    role: Literal[*EVIDENCE_ROLES]


class Screening(Response):
    decision: Literal["include", "exclude", "uncertain"]
    crc_samples_present: Presence
    other_disease_cohorts_present: Presence
    other_cancer_cohorts_present: Presence
    reason: str
    evidence: list[Quote]
    healthy_colorectal_samples_present: Presence
    colorectal_polyp_or_fap_samples_present: Presence
    lynch_colorectal_samples_present: Presence


class MethodEvidence[T](Response):
    strategy: T
    gsm: str
    field: Literal[*sorted(set(STUDY_FIELDS + METHOD_SAMPLE_FIELDS))]
    quote: str


class Strategy(Response):
    status: Literal["matched", "mismatch", "uncertain"]
    gsm: str


class ActualStrategy[T](Response):
    status: Literal["matched", "mismatch", "uncertain"]
    coverage: Literal["complete", "uncertain"]
    strategies: list[T]
    reason: str
    evidence: list[MethodEvidence[T]]


class ScreeningWithStrategy[T](Screening):
    strategy_check: Strategy
    actual_strategy_check: ActualStrategy[T]


class Factor(Response):
    name: str
    experiment: str
    kind: Literal[*factors.KINDS]
    role: Literal[*factors.ROLES]
    reason: str
    evidence: list[int]
    assessment: Literal[*factors.ASSESSMENTS]


class Replication(Response):
    present: Literal[*replicates.FLAGS]
    evidence: list[int]


class Label[T](Response):
    label: T
    evidence: list[int]


class Unclear(Response):
    unclear_reason: str


class Provisional(Response):
    basis: Literal["replicate_suffix_increment", "linked_file_code"]
    provisional_reason: str
    affected_gsms: list[str] = Field(min_length=1)


class Limited(Response):
    limited_reason: str


class Conflict(Response):
    conflict_reason: str


class Missing(Response):
    missing_reason: str


class Group(Response):
    label: str
    interpretation: Literal["clear"] | Unclear
    gsms: list[str]
    evidence: list[int]


class Contrast(Response):
    groups: list[str]
    basis: Literal["explicit", "inferred"]
    evidence: list[int]


class Axis(Response):
    axis: str
    basis: Literal["observed", "inferred", "design_only"]
    groups: list[Group]
    contrasts: list[Contrast]


class Pooling(Response):
    libraries_per_condition: Annotated[int, Field(ge=1)] | None
    evidence: list[int]


Site = Literal[*[s for s in specimens.VOCABULARY["anatomical_site"] if s != specimens.NOT_APPLICABLE]]


class CellLine(Response):
    gsms: list[str]
    specimen_type: Literal["Cultured cells"]
    experimental_model: Literal["Cell line"]
    evidence: list[int]


class PrimaryCulture(Response):
    gsms: list[str]
    specimen_type: Literal["Primary cells"]
    anatomical_site: Site
    experimental_model: Literal["Primary culture"]
    evidence: list[int]


class OtherSpecimen(Response):
    gsms: list[str]
    specimen_type: Literal[*specimens.VOCABULARY["specimen_type"]]
    anatomical_site: Site
    experimental_model: Literal[
        *[m for m in specimens.VOCABULARY["experimental_model"] if m not in ("Cell line", "Primary culture")]
    ]
    evidence: list[int]


MODALITIES = ("drug_treatment", "chemotherapy", "immunotherapy", "molecular_treatment")


class Cohort(Response):
    treatments: list[Literal[*MODALITIES, "present_unspecified", "unclear"]] = Field(min_length=1)
    evidence: list[int]


class Intervention(Response):
    type: Literal[*[t for t in interventions.MODEL_TYPES if t not in ("Unknown", "No intervention")]]
    method: str
    target: str


class GeneControl(Response):
    control: Literal[*interventions.GENE_CONTROLS]


class InterventionGroup(Response):
    gsms: list[str]
    interventions: (
        Literal["Unknown", "No intervention"]
        | Annotated[list[Intervention | GeneControl], Field(min_length=1)]
    )
    treatments: (
        Literal["absent", "not_reported", "unclear", "present_unspecified"]
        | Annotated[list[Literal[*MODALITIES]], Field(min_length=1)]
    )
    evidence: list[int]


class Annotation[Category, Method](Response):
    factor_plan: list[Factor]
    technical_replicates: Replication | None
    biological_replicates: Replication | None
    study_category: list[Label[Category]]
    same_condition: Literal["same", "mixed"] | Unclear | Provisional | Limited | Conflict | Missing
    condition_evidence: list[int]
    uniform_condition: str
    uniform_interpretation: Literal["clear"] | Unclear | None
    axes: list[Axis]
    seq_type: list[Label[Method]]
    biological_pooling: Pooling | None
    specimen_groups: list[CellLine | PrimaryCulture | OtherSpecimen]
    cohort_only: Cohort | None
    intervention_groups: list[InterventionGroup]
    factor_dispute: Literal[*factors.DISPUTES]


class ClaimCheck(Response):
    claim_id: int
    support: Literal["supported", "contradicted", "insufficient"]
    evidence: list[int] = Field(min_length=1, max_length=4)
    reason: str = Field(min_length=1)
