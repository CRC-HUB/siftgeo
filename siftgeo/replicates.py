"""Study-level replication and RNA pooling."""

from collections import defaultdict
import re

# Version 3 uses GEO alone. Suggestive evidence remains in the assessment,
# but the table only reports a definitive answer for documented presence or absence.
VERSION = 3
FIELDS = ("technical_replicates", "biological_replicates")
FLAGS = {"confirmed": "T", "absent": "F", "probable": ""}
_REPLICATION = re.compile(
    r"\b(?:(?:biological|technical|independent|bio|tech)[ -]+rep(?:s|licates?|lication)?|"
    r"independent(?:ly)? (?:cultures?|preparations?|libraries|cultured|grown|sequenced)|"
    r"(?:sequenced|measured|prepared) (?:twice|in (?:duplicate|triplicate)))\b",
    re.I,
)
PROTOCOLS = {
    name: (f"{name}_ch1", f"{name}_ch2")
    for name in ("growth_protocol", "treatment_protocol", "extract_protocol")
}
# Select candidate passages, leaving the pooling decision to the evidence-checked review.
_POOL = re.compile(r"\b(?:pool(?:s|ed|ing)?|mix(?:ed|ing)?|combin(?:e|ed|ing)|merg(?:e|ed|ing))\b", re.I)
_MATERIAL = re.compile(
    r"\b(?:m?RNAs?|samples?|specimens?|tissues?|biopsies|cells?|cultures?|lysates?|"
    r"extracts?|replicates?|donors?|patients?|subjects?|animals?|mice|organoids?)\b",
    re.I,
)
_MULTIPLE = re.compile(
    r"\b(?:samples|specimens|tissues|biopsies|cultures|lysates|extracts|replicates|donors|"
    r"patients|subjects|animals|mice|organoids|m?RNAs|each (?:sample|replicate|donor|patient))\b",
    re.I,
)
# Do not connect a pooling verb to material on the other side of a different object.
_BOUNDARY = re.compile(
    r"[;:]|\b(?:RNA[- ]?seq|librar(?:y|ies)|reads?|lanes?|FASTQ|barcodes?|adapters?|primers?|reagents?|"
    r"plasmids?|vectors?|siRNAs?|shRNAs?|oligos?|buffers?|media|medium|serum|enzymes?|drugs?|inhibitors?|"
    r"transfection|master\s*mix)\b",
    re.I,
)
# A phrase like "libraries from different samples" still refers to finished libraries.
_SEQUENCING_SUBJECT = re.compile(
    r"\b(?:libraries|reads|lanes|FASTQ files)\s+(?:from|for|of)\b[^;:.]{0,80}?\b(?:were|are|was|is)\s*$",
    re.I,
)


def _pooling_candidate(text):
    """Find biological material near a pooling action, not a laboratory mixture."""
    if not _POOL.search(text):
        return False
    for action in _POOL.finditer(text):
        left = text[max(0, action.start() - 120) : action.start()]
        if _SEQUENCING_SUBJECT.search(left):
            continue
        before = _BOUNDARY.split(left)[-1]
        after = _BOUNDARY.split(text[action.end() : action.end() + 100], maxsplit=1)[0]
        verb = action[0].lower()
        material = _MATERIAL if verb.startswith("pool") else _MULTIPLE
        if verb == "mix" and re.search(r"\b(?:a|the|reaction|enzyme|master)\s+$", before, re.I):
            continue
        if re.match(r"\s+(?:containing|thoroughly|gently|well|by vortexing)\b", after, re.I):
            continue
        # For a pool of something, only its contents can establish biological input.
        if re.match(r"\s+of\b", after, re.I):
            before = ""
        if re.match(r"\s+with\b", after, re.I) and not _MULTIPLE.search(after):
            continue
        if material.search(before) or material.search(after):
            return True
    return False


def protocol_passages(samples):
    """Scan each shared protocol sentence once and retain its source GSMs."""
    excerpts = defaultdict(list)
    for sample in sorted(samples, key=lambda item: item["gsm"]):
        for field in PROTOCOLS:
            sentences = re.split(r"(?<=[.!?])\s+|\n+", sample.get(field) or "")
            for text in dict.fromkeys(sentence.strip() for sentence in sentences):
                if text:
                    excerpts[field, text].append(sample["gsm"])

    passages = {"pooling_protocols": [], "replication_protocols": [], "treatment_protocols": []}
    for (field, text), ids in excerpts.items():
        source = "all GSMs" if len(ids) == len(samples) else ", ".join(ids)
        line = f"{field} ({source}): {text}"
        if field == "treatment_protocol":
            passages["treatment_protocols"].append(line)
        # A pool's contributors alone cannot establish independent observations.
        if _pooling_candidate(text):
            key = "pooling_protocols"
        elif _REPLICATION.search(text):
            key = "replication_protocols"
        else:
            continue
        passages[key].append(line)
    return {key: "\n".join(lines) for key, lines in passages.items()}


def catalog_flags(details):
    """Project checked assessments only. A missing citation cannot establish absence."""
    return {
        field: FLAGS[assessment["present"]]
        if (assessment := details.get(field)) and assessment.get("evidence")
        else ""
        for field in FIELDS
    }


def display(value, version, *, probable=False):
    # In the legacy format F also covered missing evidence. Never reinterpret it as absence.
    if value == "T":
        return "Confirmed" if version == 2 else "Yes"
    if value == "F" and version in (1, 2, VERSION):
        return "No"
    if probable and version == 2:
        return "Probable"
    return "Unknown"


def review_details(annotation):
    """Unify the older nested pooling record and the current separate assessment."""
    details = dict(annotation.get("replicate_details", {}))
    if "pooling_details" in annotation:
        details["biological_pooling"] = annotation["pooling_details"]
    return details


def review_values(row, details, version):
    """Keep uncertain results out of the binary Atlas flags."""
    values = {
        field: display(row[field], version, probable=(details.get(field) or {}).get("present") == "probable")
        for field in FIELDS
        if field in row
    }
    if version in (2, VERSION) or "biological_pooling" in details:
        values["biological_pooling"] = pooling_label(details.get("biological_pooling"))
    return values


def pooling_label(pool):
    if not pool:
        return "Not reported"
    n = pool["libraries_per_condition"]
    if not n:
        return "Pooled"
    unit = "library" if n == 1 else "libraries"
    return f"Pooled ({n} {unit} per condition)"
