"""Group explicitly labelled GEO samples before consulting study-level evidence."""

from collections import defaultdict
import json
import re
from threading import Lock

from . import annotations, conditions
from .evidence import normalize_quote

VERSION = "gsm-groups-v2"
SAMPLE_FIELDS = ("gsm", "title", "characteristics", "source_name", "description")
FIELDS = {
    **conditions.FIELDS,
    "disease state": "Disease state",
    "disease status": "Disease state",
    "tissue type": "Tissue type",
    "time": "Time",
    "concentration": "Dose",
}
ORDER = tuple(dict.fromkeys(FIELDS.values()))
# Do not treat specimen, donor, run or replicate identifiers as interventions.
IDENTIFIER = re.compile(
    r"(?:(?:biological|technical|bio|tech) )?(?:replicate|rep|batch|patient|donor|subject|individual|"
    r"sample|specimen|library|lane|run|pair|sequencing batch)(?: (?:id|number|no|name))?",
    re.I,
)
MISSING = {"", "n/a", "na", "unknown", "not applicable", "not provided", "not reported", "missing", "null"}
CODE = re.compile(
    r"(?:group|condition|patient|donor|subject|sample|batch|rep(?:licate)?|gsm|clone)?[ _-]*[a-z]{0,3}[ _-]*\d+",
    re.I,
)
REPLICATE = re.compile(
    r"[\s,_-]+(?:(?:biological|technical|bio|biol|tech)[ _-]+)?rep(?:licate)?[ #_-]*\d+$", re.I
)
SPECIMEN = re.compile(
    r"(?:(?:adjacent|matched) normal|normal|(?:primary |metastatic )?tumou?r)(?: tissue)?", re.I
)
TECHNICAL_LABEL = re.compile(
    r"(?:batch|patient|donor|subject|replicate|rep|lane|specimen|sample|clone)[\s_#-]*[a-z0-9-]+|"
    r".+\b(?:replicate|rep|batch|patient|donor|subject|sample)[ _-]*\d+|(?:group|condition)[ _-]*[a-z\d]{1,3}",
    re.I,
)


class Ambiguous(ValueError):
    """The available sample labels need a study-level check."""


def _characteristics(sample):
    record = {}
    for part in re.split(r"\n|[,;](?=\s*[\w /_-]+:)", sample["characteristics"]):
        name, sep, value = part.partition(":")
        name = normalize_quote(name.replace("_", " ")).casefold()
        if not sep or not name:
            if part.strip():
                raise Ambiguous("Unstructured sample characteristics.")
            continue
        if IDENTIFIER.fullmatch(name):
            continue
        key = FIELDS.get(name, name)
        value = normalize_quote(value)
        if record.setdefault(key, value) != value:
            raise Ambiguous(f"Conflicting {key} values for {sample['gsm']}.")
    return record


def _valid_label(field, value):
    if not value or len(value) > 300 or value[0] in "=+-@" or value.casefold() in MISSING:
        return False
    if field in ("Time", "Dose") and re.fullmatch(r"\d+(?:\.\d+)?", value):
        return True
    if field == "Treatment" and value.casefold() == "none":
        return True
    return not (
        conditions.OPAQUE.fullmatch(value)
        or CODE.fullmatch(value)
        or IDENTIFIER.fullmatch(value)
        or TECHNICAL_LABEL.fullmatch(value)
    )


def _genotypes(records, labels):
    """Keep clone IDs as evidence. Combine only same-target KOs with identical backgrounds."""
    targets = {}
    clones = defaultdict(set)
    backgrounds = {}
    for gsm, label in labels.items():
        match = conditions.TARGET_KO.fullmatch(label)
        if not match or not match[2]:
            targets[gsm] = label
            continue
        target = f"{match[1]} KO"
        background = {k: v for k, v in records[gsm].items() if k != "Genotype"}
        if backgrounds.setdefault(target, background) != background:
            raise Ambiguous("Numbered knockout clones have different sample characteristics.")
        clones[target].add(label)
        targets[gsm] = target
    if not clones:
        return labels
    if len(set(targets.values())) < 2 or any(len(v) < 2 or k in labels.values() for k, v in clones.items()):
        raise Ambiguous("Clone-level comparison needs the study design.")
    return targets


def _same_perturbation(genotype, treatment):
    """Sharing a partition alone does not mean two factors describe the same change."""
    if genotype == treatment or (genotype == "Parental" and treatment.casefold() == "none"):
        return True
    if re.search(r"\d\s*(?:[nuµμm]?M|mg|h|hr|min|days?)\b", treatment, re.I):
        return False
    if genotype == "Non-targeting control":
        return bool(re.search(r"\bnon[- ]?targeting\b", treatment, re.I))
    match = re.fullmatch(r"([\w.-]+) (knockdown|KO)", genotype, re.I)
    if not match:
        return False
    gene = re.escape(match[1])
    if match[2].casefold() == "knockdown":
        return bool(re.search(rf"\bsi[- ]?{gene}\b", treatment, re.I))
    return bool(
        re.search(rf"\b{gene}\b", treatment, re.I) and re.search(r"editing|knockout|\bKO\b", treatment, re.I)
    )


def _explicit_sample_labels(samples):
    """Use literal specimen or control terms only. Never guess a label from specimen codes."""
    candidates = {}
    for key in ("source_name", "title"):
        labels = {}
        for s in samples:
            value = REPLICATE.sub("", normalize_quote(s[key]))
            label = conditions.canonical(value)
            if SPECIMEN.fullmatch(value):
                label = value.casefold().replace("tumour", "tumor").capitalize()
            elif label not in conditions.POLICY["terms"]:
                break
            labels[s["gsm"]] = label
        if len(labels) == len(samples) and len(set(labels.values())) > 1:
            candidates[key] = labels
    if not candidates:
        raise Ambiguous("No unambiguous sample-level comparison.")
    key, labels = next(iter(candidates.items()))
    if any(other != labels for other in candidates.values()):
        raise Ambiguous("Sample sources and titles disagree.")
    if key == "title" and len({s["source_name"] for s in samples}) > 1:
        raise Ambiguous("Sample sources vary independently of the titles.")
    return labels, [key]


def _groups(samples):
    records = {s["gsm"]: _characteristics(s) for s in samples}
    axes = {}
    for key in sorted(set().union(*(r.keys() for r in records.values()))):
        values = {g: r.get(key, "") for g, r in records.items()}
        if key not in ORDER:
            if len(set(values.values())) > 1:
                raise Ambiguous(f"Additional varying sample attribute: {key}.")
            continue
        if not all(_valid_label(key, v) for v in values.values()):
            raise Ambiguous(f"Missing or coded values for {key}.")
        labels = {g: conditions.canonical(v) for g, v in values.items()}
        if key == "Genotype":
            labels = _genotypes(records, labels)
        axes[key] = labels

    varying = {k: axes[k] for k in ORDER if k in axes and len(set(axes[k].values())) > 1}
    if not varying:
        # A constant background (e.g. WT) cannot establish a uniform experimental condition.
        explicit = next((k for k in ("Condition", "Group", "Treatment") if k in axes), None)
        if not explicit:
            return _explicit_sample_labels(samples)
        if len({REPLICATE.sub("", s["title"]).strip() for s in samples}) > 1:
            raise Ambiguous("Uniform sample attributes but different sample titles.")
        if len({s["source_name"] for s in samples}) > 1:
            raise Ambiguous("Uniform sample attributes but different sources.")
        varying[explicit] = axes[explicit]

    selected = {}
    for key, row in varying.items():
        if key in ("Time", "Dose") and not selected:
            if "Treatment" not in axes:
                raise Ambiguous(f"{key} alone does not identify the experimental groups.")
            selected["Treatment"] = axes["Treatment"]
        if any(prev == row for prev in selected.values()):
            continue
        if any(set(prev.values()) == set(row.values()) for prev in selected.values()):
            raise Ambiguous(f"Conflicting assignments for {key}.")
        if key == "Treatment" and "Genotype" in selected:
            genotype = selected["Genotype"]
            if conditions.partition(row) == conditions.partition(genotype) and all(
                _same_perturbation(genotype[g], row[g]) for g in row
            ):
                continue
        selected[key] = row

    sources = {s["source_name"].casefold() for s in samples}
    vocabulary = {k: {v.casefold() for v in row.values()} for k, row in selected.items()}
    for s in samples:
        gsm = s["gsm"]
        labels = {values[gsm].casefold() for values in selected.values()}
        if len(sources) > 1 and conditions.canonical(s["source_name"]).casefold() not in labels:
            raise Ambiguous("Varying sample sources need the study design.")
        for key, row in selected.items():
            # A title explicitly naming a different group needs reconciliation.
            title = s["title"].casefold()
            if not title or re.search(rf"(?<!\w){re.escape(row[gsm].casefold())}(?!\w)", title):
                continue
            if any(
                re.search(rf"(?<!\w){re.escape(other)}(?!\w)", title)
                for other in vocabulary[key]
                if other != row[gsm].casefold()
            ):
                raise Ambiguous(f"Title and {key} disagree for {gsm}.")

    def label(gsm):
        if len(selected) == 1:
            return next(iter(selected.values()))[gsm]
        return " + ".join(f"{k}: {row[gsm]}" for k, row in selected.items())

    by_gsm = {g: label(g) for g in records}
    tuples = {g: tuple(row[g] for row in selected.values()) for g in records}
    if conditions.partition(by_gsm) != conditions.partition(tuples):
        raise Ambiguous("Distinct conditions would share a label.")
    return by_gsm, list(selected)


def group_samples(samples, expected):
    """Only the sample fields enter the decision. The expected count guards against incomplete rosters."""
    rows = [{k: str(s.get(k) or "").strip() for k in SAMPLE_FIELDS} for s in samples]
    if not rows or str(len(rows)) != str(expected):
        raise ValueError("A complete GSM roster is required for sample grouping.")
    if len({s["gsm"] for s in rows}) != len(rows) or any(not re.fullmatch(r"GSM\d+", s["gsm"]) for s in rows):
        raise ValueError("Sample accessions are missing, invalid or duplicated.")
    rows.sort(key=lambda s: int(s["gsm"][3:]))
    return _groups(rows)


class SampleFirst:
    """One lazily constructed fallback shared by workers. Local decisions never read an LLM cache."""

    def __init__(self, factory, *, enabled=True, geo=None, screened=None):
        self._factory = factory
        self._fallback = None
        self._lock = Lock()
        self.enabled = enabled
        self.geo = geo
        self.screened = screened or {}
        self.decisions = {}

    @property
    def provenance(self):
        return getattr(self._fallback, "provenance", [])

    @property
    def model(self):
        return getattr(self._fallback, "model", "")

    def _classifier(self):
        with self._lock:
            if self._fallback is None:
                self._fallback = self._factory()
            return self._fallback

    def classify_with_samples(self, study, samples):
        gse = study["gse"]
        if self.enabled:
            try:
                mapping, fields = group_samples(samples, study.get("sample_count"))
            except Ambiguous as exc:
                self.decisions[gse] = {"source": "fallback", "reason": str(exc)}
            except ValueError as exc:
                self.decisions[gse] = {"source": "invalid", "reason": str(exc)}
                raise
            else:
                decision = {"source": "samples", "fields": fields}
                self.decisions[gse] = decision
                assessment = annotations.assess(
                    study,
                    samples,
                    geo=self.geo,
                    check=self.screened.get(gse, {}).get("actual_strategy_check"),
                )
                decision["annotations"] = assessment.evidence
                if assessment.pending:
                    decision["model_fields"] = assessment.pending
                    supplied = self._classifier().classify_fields(study, samples, tuple(assessment.pending))
                    if set(supplied) != set(assessment.pending):
                        raise ValueError("The model did not return exactly the requested study fields.")
                    assessment.values.update(supplied)
                names = list(dict.fromkeys(mapping.values()))
                return {
                    **assessment.values,
                    "conditions": json.dumps(names, ensure_ascii=False),
                    "same_condition": len(names) == 1,
                    "n_of_conditions": len(names),
                    "samples_per_group": conditions.samples_per_group(names, mapping),
                    "condition_status": "resolved",
                    "condition_review_reason": "",
                }, mapping
        else:
            self.decisions[gse] = {"source": "full"}
        return self._classifier().classify_with_samples(study, samples)

    def classify_study(self, study, samples):
        return self.classify_with_samples(study, samples)[0]
