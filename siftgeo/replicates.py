"""Evidence for study-level replication and provisional tissue pairing for review."""

import json
from collections import defaultdict
from pathlib import Path
import re

VERSION = 1
FIELDS = ("technical_replicates", "biological_replicates")
SOURCES = json.loads(
    (Path(__file__).resolve().parents[1] / "knowledge_base" / "replicate_sources.json").read_text(
        encoding="utf-8"
    )
)


def display(value, version):
    # In the legacy format F also covered missing evidence. Never reinterpret it as absence.
    if value == "T":
        return "Yes"
    if value == "F" and version == VERSION:
        return "No"
    return "Unknown"


def possible_pairs(samples):
    """Suggest complete, one-to-one title matches across two explicit tissue classes.

    Never assign patient IDs or change the model's replicate decisions. Reject collisions,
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
