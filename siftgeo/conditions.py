"""Determine reported condition labels independently of inferred biological meaning."""

from collections import Counter
from itertools import combinations
import json
from pathlib import Path
import re

from .evidence import normalize_quote

POLICY = json.loads(
    (Path(__file__).resolve().parents[1] / "knowledge_base" / "condition_vocabulary.json").read_text(
        encoding="utf-8"
    )
)
TERMS = {alias: name for name, aliases in POLICY["terms"].items() for alias in aliases}
FIELDS = {alias: name for name, aliases in POLICY["fields"].items() for alias in aliases}
TARGET_KO = re.compile(r"([A-Za-z][\w.-]*)\s+(?:ko|knock[ -]?out)(\s*#\d+)?", re.I)
OPAQUE = re.compile(r"(?:[A-Z]\d+|[A-Z]|Pt|KD|[0-9]+|(?:group|fraction|sample|code)\s*[\w-]{1,3})", re.I)


def canonical(label):
    """Normalize exact aliases only. Keep targets and never strip dose or time qualifiers."""
    label = normalize_quote(label)
    if match := TARGET_KO.fullmatch(label):
        target = match[1]
        if target.lower() not in {"non", "not", "no"}:
            return f"{target} KO" + (match[2] or "").strip()
    return TERMS.get(label.casefold(), label)


def characteristics(sample):
    """Only unambiguous values in structured sample characteristics can anchor a label."""
    values = {}
    for entry in re.split(r"\n|[,;](?=\s*[\w /_-]+:)", sample.get("characteristics") or ""):
        key, sep, value = entry.partition(":")
        field = FIELDS.get(normalize_quote(key).casefold())
        value = normalize_quote(value)
        if field and sep and value:
            values.setdefault(field, set()).add(value)
    return {k: next(iter(v)) for k, v in values.items() if len(v) == 1}


def partition(mapping):
    """A partition is independent of labels, group order and sample order."""
    groups = {}
    for gsm, label in mapping.items():
        groups.setdefault(label, set()).add(gsm)
    return frozenset(frozenset(ids) for ids in groups.values())


def _known(label):
    match = TARGET_KO.fullmatch(label)
    return label in POLICY["terms"] or bool(match and match[1].casefold() not in {"no", "not", "non"})


def _explicit(label, records):
    """Require the same structured attribute to support every member of this group."""
    return _known(label) and any(
        all(canonical(record.get(key, "")) == label for record in records) for key in POLICY["fields"]
    )


def _axis_names_field(axis, key):
    names = POLICY["fields"][key] + POLICY["axis_aliases"].get(key, [])
    return any(re.search(rf"\b{re.escape(field)}\b", axis, re.I) for field in names)


def _conflicts(axis, row, records):
    for gsm, raw in row.items():
        label = canonical(raw)
        if not _known(label):
            continue
        for key, value in records[gsm].items():
            reported = canonical(value)
            if not _known(reported) or not _axis_names_field(axis, key):
                continue
            if label != reported and not re.fullmatch(re.escape(label) + r"#\d+", reported):
                return f"{gsm} has {key} {reported} but was assigned {label}."
    return ""


def _field_supported(key, labels, axes, assignments):
    """A matching partition alone is insufficient when unrelated factors are confounded."""
    fields = POLICY["fields"][key]
    for axis in axes:
        row = assignments[axis["axis"]]
        if partition(row) != partition(labels):
            continue
        if all(canonical(row[g]).casefold() == labels[g].casefold() for g in labels):
            return True
        if _axis_names_field(axis["axis"], key):
            return True
        if all(
            any(
                item["gsm"]
                and item["field"] == "characteristics"
                and item["quote"].partition(":")[0].strip().casefold() in fields
                for item in group["evidence"]
            )
            for group in axis["groups"]
        ):
            return True
    return False


def _genotype_conditions(records, axes, assignments, samples):
    """Map numbered KO clones to the reported target for a single genotype comparison.

    Keep clone IDs in the raw annotations and GSM characteristics. A clone contrast,
    a different treatment or another distinguishing factor precludes this projection.
    """
    if (
        len(axes) != 1
        or "clone" in axes[0]["axis"].casefold()
        or not _axis_names_field(axes[0]["axis"], "Genotype")
    ):
        return None
    axis = axes[0]
    row = assignments[axis["axis"]]
    groups = {}
    backgrounds = {}
    clones = {}
    for sample in samples:
        gsm = sample["gsm"]
        record = records[gsm]
        label = canonical(record.get("Genotype", ""))
        match = TARGET_KO.fullmatch(label)
        target = f"{match[1]} KO" if match and match[2] else label
        if not label or canonical(row[gsm]) not in (label, target):
            return None
        if groups.setdefault(row[gsm], target) != target:
            return None
        if label != target:
            other = {
                normalize_quote(entry)
                for entry in re.split(r"\n|[,;](?=\s*[\w /_-]+:)", sample.get("characteristics") or "")
                if entry.partition(":")[0].strip().casefold() != "genotype"
            }
            if backgrounds.setdefault(target, other) != other:
                return None
            clones.setdefault(target, set()).add(label)
    if len(set(groups.values())) < 2 or not any(len(ids) > 1 for ids in clones.values()):
        return None
    for contrast in axis["contrasts"]:
        if len({groups[name.strip()] for name in contrast["groups"]}) < len(contrast["groups"]):
            return None
    return {g: groups[row[g]] for g in records}


def _reported_labels(records, axes, assignments):
    """Use the smallest ordered set of GEO fields that reproduces every grouping exactly."""
    gsms = list(records)
    expected = partition({g: tuple(axis[g] for axis in assignments.values()) for g in gsms})
    fields = {}
    for key in POLICY["fields"]:
        if not all(key in record for record in records.values()):
            continue
        labels = {g: canonical(record[key]) for g, record in records.items()}
        if any(
            not label
            or len(label) > 300
            or label[0] in "=+-@"
            or OPAQUE.fullmatch(label)
            or label.casefold() in {"none", "na", "n/a", "unknown", "not reported", "missing"}
            for label in labels.values()
        ):
            continue
        if 1 < len(set(labels.values())) <= len(expected) and _field_supported(
            key, labels, axes, assignments
        ):
            fields[key] = labels
    for count in range(1, len(fields) + 1):
        for keys in combinations(fields, count):
            rows = {g: tuple(fields[k][g] for k in keys) for g in gsms}
            if partition(rows) != expected:
                continue
            if count == 1:
                return fields[keys[0]]
            combined = {g: " + ".join(f"{k}: {fields[k][g]}" for k in keys) for g in gsms}
            if partition(combined) == expected:
                return combined
    return None


def reported_conditions(axes, assignments, samples, *, model_only=False):
    """Separate recognizable author labels from interpretation of the underlying procedures."""
    records = {s["gsm"]: characteristics(s) for s in samples}
    reasons = []
    for axis in axes:
        if conflict := _conflicts(axis["axis"], assignments[axis["axis"]], records):
            return None, conflict
        for group in axis["groups"]:
            label = canonical(group["label"])
            # A familiar name alone cannot rescue an unsupported or contradictory mapping.
            explicit = not model_only and _explicit(label, [records[g] for g in group["gsms"]])
            meaning = group["interpretation"]
            if not explicit and (not meaning["interpretable"] or OPAQUE.fullmatch(label)):
                reason = meaning["reason"].strip() or "The group code needs a documented meaning."
                reasons.append(f"{axis['axis']} / {group['label']}: {reason}")
    if reasons:
        return None, "Unclear condition labels: " + "; ".join(reasons)

    if not model_only and (genotypes := _genotype_conditions(records, axes, assignments, samples)):
        return genotypes, ""
    # Match a complete structured representation to the validated GSM partition. Never
    # derive assignments from row order, sample numbers, or the model's preferred wording.
    if not model_only and (reported := _reported_labels(records, axes, assignments)):
        return reported, ""
    stable = {}
    for name, row in assignments.items():
        values = {g: canonical(value) for g, value in row.items()}
        if partition(values) != partition(row):
            return None, f"Standardization would merge distinct groups on {name}."
        stable[name] = values
    if len(stable) == 1:
        labels = next(iter(stable.values()))
        return {g: labels[g] for g in records}, ""
    return {g: " + ".join(f"{name.strip()}: {row[g]}" for name, row in stable.items()) for g in records}, ""


def named_factors(labels):
    """Read the canonical multi-factor labels produced by reported_conditions."""
    parsed = []
    for label in labels:
        parts = [part.partition(": ") for part in label.split(" + ")]
        if len(parts) < 2 or any(not name or not value for name, _, value in parts):
            return None
        fields = tuple(name for name, _, _ in parts)
        if len(set(fields)) != len(fields) or (parsed and fields != tuple(parsed[0])):
            return None
        parsed.append({name: value for name, _, value in parts})
    return parsed or None


def samples_per_group(labels, by_gsm):
    """Return a JSON array in condition order, counting each assigned accession once."""
    counts = Counter(by_gsm.values())
    if not counts or len(labels) != len(counts) or set(labels) != counts.keys():
        raise ValueError("Condition labels disagree with sample assignments.")
    return json.dumps([counts[label] for label in labels])


def label_factor_count(labels):
    """Recover the count from full condition labels when structured axes are unavailable."""
    if not labels:
        return None
    if len(set(labels)) == 1:
        return 0
    if rows := named_factors(labels):
        return sum(len({row[name] for row in rows}) > 1 for name in rows[0])
    # Inconsistent multi-axis labels cannot establish a reliable factor count.
    if any(" + " in label and ": " in label for label in labels):
        return None
    return 1


def uniform_label(result, samples):
    label = canonical(result["uniform_condition"])
    records = [characteristics(sample) for sample in samples]
    explicit = _explicit(label, records)
    if _known(label) and not explicit:
        for field in POLICY["fields"]:
            values = {canonical(record.get(field, "")) for record in records}
            if label in values and any(v != label and _known(v) for v in values):
                return None, f"Conflicting reported {field} labels for the shared condition {label}."
    meaning = result["uniform_interpretation"]
    if not explicit and (not meaning["interpretable"] or OPAQUE.fullmatch(label)):
        reason = meaning["reason"].strip() or "The group code needs a documented meaning."
        return None, f"Unclear condition label {label}: {reason}"
    return {sample["gsm"]: label for sample in samples}, ""


def interpretation_notes(annotations, samples):
    """Explain the limits of interpreting controls and clone-level sample identities."""
    source = {s["gsm"]: canonical(characteristics(s).get("Genotype", "")) for s in samples}
    notes = {}
    for gse, study in annotations.items():
        labels = study["conditions_by_gsm"]
        details = []
        if any(re.search(r"(?:^|: )MOCK(?:$| \+ )", v) for v in labels.values()):
            details.append(
                "MOCK is a reported group label. The label alone does not establish the control procedure."
            )
        clones = {}
        for gsm, label in labels.items():
            genotype = source.get(gsm, "")
            if TARGET_KO.fullmatch(genotype) and genotype.startswith(label + "#"):
                clones.setdefault(label, set()).add(genotype)
        for label, values in sorted(clones.items()):
            if len(values) > 1:
                details.append(
                    f"{', '.join(sorted(values))} share the {label} condition. The clone IDs remain in the sample records. This grouping alone does not establish biological replication."
                )
        if details:
            notes[gse] = " ".join(details)
    return notes
