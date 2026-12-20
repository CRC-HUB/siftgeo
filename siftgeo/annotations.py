"""Evidence for catalog annotations, independent of assigning GSMs to conditions."""

from collections import defaultdict
from dataclasses import dataclass, field
import json
from pathlib import Path
import re

CATEGORIES = {
    item["id"]: item["name"]
    for item in json.loads(
        (Path(__file__).resolve().parents[1] / "knowledge_base" / "study_categories.json").read_text(
            encoding="utf-8"
        )
    )["categories"]
}
TREATMENT = ("contain_treatment", "treatment_type")
REPLICATES = ("technical_replicates", "biological_replicates")
FIELDS = ("seq_type", "sample_types", *TREATMENT, *REPLICATES, "study_category")


@dataclass
class Assessment:
    """Every assessed field has a local basis or a reason for requesting specific model output."""

    values: dict = field(default_factory=dict)
    evidence: dict = field(default_factory=dict)
    pending: dict = field(default_factory=dict)

    def record(self, name, value, reason):
        self.values[name] = value
        self.evidence[name] = reason

    def defer(self, names, reason):
        self.pending.update(dict.fromkeys(names, reason))


def _assay(result, samples, check, geo):
    strategies = {s.get("library_strategy", "").strip().casefold() for s in samples}
    supported = getattr(geo, "GEO_REPORTED_STRATEGIES", ())
    if check and check.get("status") == "matched" and check.get("coverage") == "complete":
        methods = set(check.get("strategies") or [])
        if methods and methods <= set(supported) and "OTHER" not in methods and check.get("evidence"):
            result.record(
                "seq_type",
                "; ".join(k for k in supported if k in methods),
                "Complete assay verification from eligibility screening",
            )
            return
    if (
        not check
        and hasattr(geo, "classify_seq_type")
        and strategies == {"rna-seq"}
        and all(geo.classify_seq_type(s) == geo.BULK_SEQ for s in samples)
    ):
        result.record("seq_type", "RNA-Seq", "GSM library strategy and bulk assay checks for all samples")
    elif (
        check
        or strategies - {""}
        or any(
            s.get("library_source")
            or re.search(
                r"\b(?:\w+[- ]?seq|sequencing|transcriptom\w+|cell ranger)\b",
                s.get("data_processing", ""),
                re.I,
            )
            for s in samples
        )
    ):
        result.defer(["seq_type"], "Sequencing method needs confirmation across all samples")


MODELS = {
    "organoid": r"organoids?",
    "xenograft": r"xenografts?|pdx",
    "spheroid": r"spheroids?",
    "skeletal_muscle": r"skeletal muscle|gastrocnemius",
    "immune_cells": r"immune cells?|[bt] cells?|lymphocytes?",
    "endothelial_cells": r"endothelial cells?",
}


def _materials(result, samples, geo):
    labels = set()
    has_source = False
    for sample in samples:
        text = " ".join(sample.get(k, "") for k in ("source_name", "characteristics"))
        has_source |= bool(
            sample.get("source_name")
            or re.search(r"\b(?:cell ?line|tissue|cell type|sample type|material|source)\s*:", text, re.I)
        )
        types = {name for name, pattern in MODELS.items() if re.search(rf"\b(?:{pattern})\b", text, re.I)}
        if geo is not None and hasattr(geo, "sample_has_cell_line") and geo.sample_has_cell_line(sample):
            types.add("cell_line")
        if not types and re.search(r"\b(?:biops(?:y|ies)|surgical specimens?|resected tissue)\b", text, re.I):
            types.add("biospecimen")
        labels.add(next(iter(types)) if len(types) == 1 else None)
    if None not in labels and len(labels) == 1:
        result.record("sample_types", labels.pop(), "Concordant material in every GSM")
    elif has_source or any(labels):
        result.defer(["sample_types"], "Mixed or uncertain sample material")


GENETIC = re.compile(
    r"\b(?:crispr|cas9|sirna|shrna|knock[- ]?down|knock[- ]?out|ko|kd|oe|over[- ]?expression|gene editing|genomic editing|"
    r"transfected with (?:si|sh)[-]?[a-z0-9-]+)\b",
    re.I,
)
CONTROL = re.compile(
    r"(?:none|mock(?: control)?|untreated|no treatment|(?:dmso )?vehicle(?: control)?|dmso)(?:,\s*\d+\s*h)?",
    re.I,
)
DRUG = re.compile(
    r"\b(?:dtag[a-z]*[- ]?\d+|drug treatment|pharmacological inhibitor|small[- ]molecule inhibitor)\b", re.I
)
MODALITIES = {
    "drug_treatment": DRUG.pattern,
    "chemotherapy": r"\bchemotherapy\b",
    "immunotherapy": r"\bimmunotherapy\b",
    "molecular_treatment": r"\bmolecular treatment\b",
}
EXPOSURE = re.compile(
    r"\b(?:received|treated with|exposed to|administered|therapy|chemotherapy|immunotherapy|"
    r"drug treatment|drug exposure|radiation|irradiated|pretreated)\b",
    re.I,
)


def _treatments(result, samples, design):
    observations = []
    outside = []
    for s in samples:
        outside.extend(s.get(k, "") for k in ("title", "description"))
        entries = re.split(r"\n|[,;](?=\s*[\w /_-]+:)", s.get("characteristics", ""))
        for entry in entries:
            key, sep, value = entry.partition(":")
            key = key.replace("_", " ").strip().casefold()
            if sep and key in ("treatment", "treatment group", "therapy", "drug", "neoadjuvant therapy"):
                observations.append(value.strip())
            else:
                outside.append(entry)
    types = set()
    ambiguous = False
    for value in observations:
        if CONTROL.fullmatch(value):
            continue
        if re.search(r"\b(?:no|not|without|resistant|induced|pretreatment|prior to)\b", value, re.I):
            ambiguous = True
            continue
        modes = {k for k, pattern in MODALITIES.items() if re.search(pattern, value, re.I)}
        if modes and not GENETIC.search(value):
            types.update(modes)
        elif (
            not GENETIC.search(value)
            or modes
            or EXPOSURE.search(value)
            or re.search(r"\b(?:plus|combination|co[- ]?treated|[unmµμ]M)\b|\+", value, re.I)
        ):
            ambiguous = True
    if ambiguous or (types and len(observations) != len(samples)):
        result.defer(TREATMENT, "Exposure or treatment modality needs clarification")
    elif types:
        result.record("contain_treatment", True, "Exposure reported in GSM treatment fields")
        result.record(
            "treatment_type",
            "; ".join(k for k in MODALITIES if k in types),
            "Explicit treatment modality or pharmacological agent",
        )
    elif EXPOSURE.search(design) or any(EXPOSURE.search(text) for text in outside):
        result.defer(TREATMENT, "Possible exposure outside structured treatment fields")
    elif observations or not any(re.search(r"\b(?:drug|treated|dose)\b", text, re.I) for text in outside):
        reason = "No qualifying exposure documented. Editing and RNA interference alone do not count"
        result.record("contain_treatment", False, reason)
        result.record("treatment_type", "not_reported", reason)


def _replication(result, samples, groups, design):
    donors = defaultdict(set)
    for sample in samples:
        ids = re.findall(
            r"(?:^|[,;\n])\s*(?:patient|donor|subject|animal)[ _]id\s*:\s*([^;,\n]+)",
            sample.get("characteristics", ""),
            re.I,
        )
        if len(ids) == 1 and ids[0].strip().casefold() not in {
            "",
            "unknown",
            "na",
            "n/a",
            "missing",
            "none",
            "not reported",
        }:
            donors[groups[sample["gsm"]]].add(ids[0].strip().casefold())
    for name, kind in zip(REPLICATES, (r"tech(?:nical)?", r"bio(?:l|logical)?")):
        marker = rf"\b{kind}[ _-]+rep(?:licate)?s?"
        numbered = re.compile(marker + r"[\s:#_-]*(\d+)\b", re.I)
        marker += r"\b"
        ids = defaultdict(set)
        for sample in samples:
            text = "\n".join(sample.get(k, "") for k in ("title", "characteristics", "description"))
            numbers = set(numbered.findall(text))
            if len(numbers) == 1:
                ids[groups[sample["gsm"]]].update(numbers)
        typed = any(len(numbers) >= 2 for numbers in ids.values())
        negated = re.search(
            rf"\b(?:no|without|one|single|1|zero|0|lack of)\s+{marker}|{marker}\s+(?:were )?not\b",
            design,
            re.I,
        )
        repeated = re.search(
            rf"\b(?:[2-9]|\d{{2,}}|two|three|four|five|six|multiple|several)\s+(?:independent\s+)?{marker}",
            design,
            re.I,
        )
        independent = name == "biological_replicates" and any(len(v) >= 2 for v in donors.values())
        if independent and not negated:
            result.record(name, "T", "Distinct reported biological unit IDs within a condition")
        elif typed and not negated:
            result.record(name, "T", "Distinct explicitly typed replicate IDs within a condition")
        elif (
            repeated
            and not negated
            and len(samples) >= 2
            and not re.search(
                r"\b(?:planned|intended|failed|excluded|pooled|unavailable|other stud(?:y|ies))\b",
                design,
                re.I,
            )
        ):
            result.record(name, "T", repeated.group(0) + " in the study design")
        elif (negated and (typed or repeated or independent)) or (
            not negated
            and (
                re.search(marker, design, re.I)
                or re.search(
                    r"\b(?:independent (?:cultures|animals|patients|donors)|different (?:patients|donors))\b"
                    if name == "biological_replicates"
                    else r"\b(?:resequenced|sequenced twice|duplicate libraries|same (?:rna|lysate|extract))\b",
                    design,
                    re.I,
                )
            )
        ):
            result.defer([name], "Study design needs interpretation of replicate evidence")
        elif negated and re.search(
            rf"\b(?:no|without|zero|0)\s+{marker}(?!\s+(?:(?:were|are)\s+)?(?:reported|described|specified|mentioned))",
            design,
            re.I,
        ):
            result.record(name, "F", "The study design explicitly excludes this replicate type")
        else:
            result.record(name, "", "Replication of this type is not established by the supplied metadata")


def _categories(result, study, samples, design):
    title = study.get("title") or ""
    summary = study.get("geo_summary") or ""
    # Restrict summary matches to explicit objectives. A topic mentioned in passing is not a category.
    focus = " ".join(
        [
            title,
            *[
                s
                for s in re.split(r"(?<=[.!?])\s+", summary)
                if re.search(
                    r"\b(?:investigates?|studies|examines?|assess(?:es)?|we studied|we tested)\b", s, re.I
                )
            ],
        ]
    )
    categories = {}
    if any(GENETIC.search(s.get("characteristics", "")) for s in samples) or re.search(
        r"\b(?:(?i:knock[- ]?(?:out|down)|gene regulation|gene editing|genomic editing|DNA repair|"
        r"molecular subtypes?)|[A-Z][A-Z0-9-]+\s+depletion)\b",
        title,
    ):
        categories["genes"] = "Genetic perturbation or gene regulation"
    if re.search(
        r"\b(?:cell (?:migration|cycle|adhesion|stress|differentiation)|invasion|"
        r"ribosome quality control|cellular senescence|apoptosis|cell states?)\b",
        focus,
        re.I,
    ):
        categories["cells"] = "Cellular process in the study objective"
    if result.values.get("contain_treatment"):
        categories["treatment"] = "Profiled treatment groups"
    if re.search(
        r"\b(?:adjacent normal|paired (?:tumou?rs?|normal)|patient cohort|primary and metastatic)\b",
        design,
        re.I,
    ):
        categories["clinical"] = "Patient or tissue comparison"
    if re.search(r"\b(?:hypoxia|dietary|microbial exposure|exercise)\b", title, re.I):
        categories["environment"] = "Environmental exposure in the title"
    if re.search(r"\b(?:culture conditions|model development|organoid models? (?:of|for))\b", title, re.I):
        categories["models"] = "Experimental model objective"
    if "contain_treatment" in result.pending or (not categories and (summary or len(title.split()) >= 3)):
        result.defer(["study_category"], "Study objectives need interpretation")
    elif categories:
        result.record(
            "study_category",
            "; ".join(v for k, v in CATEGORIES.items() if k in categories),
            " · ".join(categories.values()),
        )


def assess(study, samples, groups, *, check=None, geo=None):
    """Group membership is read-only. Study text can clarify annotations but never changes groups."""
    result = Assessment()
    design = " ".join(study.get(k) or "" for k in ("title", "geo_overall_design")).strip()
    _assay(result, samples, check, geo)
    _materials(result, samples, geo)
    context = design + " " + (study.get("geo_summary") or "")
    _treatments(result, samples, context)
    _replication(result, samples, groups, context)
    _categories(result, study, samples, design)
    return result
