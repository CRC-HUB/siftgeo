"""Study-level replication, RNA pooling and provisional tissue pairing."""

import json
from collections import defaultdict
from pathlib import Path
import re

# Version 2 distinguishes confirmed, probable, absent and unknown replication.
VERSION = 2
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
    r"plasmids?|vectors?|siRNAs?|shRNAs?|oligos?|buffers?|media|medium|serum|enzymes?|"
    r"transfection|master\s*mix)\b",
    re.I,
)
# A phrase like "libraries from different samples" still refers to finished libraries.
_SEQUENCING_SUBJECT = re.compile(
    r"\b(?:libraries|reads|lanes|FASTQ files)\s+(?:from|for|of)\b[^;:.]{0,80}?\b(?:were|are|was|is)\s*$",
    re.I,
)
SOURCES = json.loads(
    (Path(__file__).resolve().parents[1] / "knowledge_base" / "replicate_sources.json").read_text(
        encoding="utf-8"
    )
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

    passages = {"pooling_protocols": [], "replication_protocols": []}
    for (field, text), ids in excerpts.items():
        # A pool's contributors alone cannot establish independent observations.
        if _pooling_candidate(text):
            key = "pooling_protocols"
        elif _REPLICATION.search(text):
            key = "replication_protocols"
        else:
            continue
        source = "all GSMs" if len(ids) == len(samples) else ", ".join(ids)
        passages[key].append(f"{field} ({source}): {text}")
    return {key: "\n".join(lines) for key, lines in passages.items()}


def protocol_evidence(samples):
    """Return only the passages eligible for RNA pooling assessment."""
    return protocol_passages(samples)["pooling_protocols"]


def display(value, version, *, probable=False):
    # In the legacy format F also covered missing evidence. Never reinterpret it as absence.
    if value == "T":
        return "Confirmed" if version == VERSION else "Yes"
    if value == "F" and version in (1, VERSION):
        return "No"
    if probable and version == VERSION:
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
    if version == VERSION or "biological_pooling" in details:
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


def possible_pairs(samples):
    """Suggest complete, one-to-one title matches across two explicit tissue classes.

    Never assign patient IDs. Reject collisions,
    missing counterparts, generic replicate numbers and inconsistent suffixes.
    """
    pairs = defaultdict(dict)
    suffixes = {}
    for sample in samples:
        title = (sample.get("title") or "").strip()
        match = re.fullmatch(
            r"((?:(?:S|P|PT|Patient|Subject|Case)[ _.-]?)?\d+)[ _.-]?(A|B|N|T|Normal|Tumou?r)", title, re.I
        )
        if match:
            prefix, suffix = match[1].upper(), match[2].upper()
        elif match := re.fullmatch(r"(N|T|Normal|Tumou?r)[ _.-]?(\d+)", title, re.I):
            prefix, suffix = match[2], match[1].upper()
        else:
            return {}
        tissues = set()
        for line in (sample.get("characteristics") or "").splitlines():
            key, _, value = line.partition(":")
            if key.strip().lower() not in {"tissue", "tissue type", "sample type", "disease state"}:
                continue
            if re.search(r"\bnon[- ]?tumou?r\b", value, re.I):
                tissues.add("normal")
                continue
            if re.search(r"\b(normal|healthy)\b", value, re.I):
                tissues.add("normal")
            if re.search(r"\b(tumou?r|carcinoma|adenocarcinoma|CRC)\b", value, re.I):
                tissues.add("tumor")
        if len(tissues) != 1:
            return {}
        tissue = tissues.pop()
        if (suffix in {"N", "NORMAL"} and tissue != "normal") or (
            suffix in {"T", "TUMOR", "TUMOUR"} and tissue != "tumor"
        ):
            return {}
        if tissue in pairs[prefix] or suffixes.setdefault(tissue, suffix) != suffix:
            return {}
        pairs[prefix][tissue] = title
    if len(pairs) < 2 or len(set(suffixes.values())) != 2 or any(len(pair) != 2 for pair in pairs.values()):
        return {}
    return dict(pairs)
