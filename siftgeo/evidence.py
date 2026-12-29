"""Recover contiguous GEO excerpts for the screening and annotation validators."""

import re
from urllib.parse import unquote, urlsplit


def _geo_source(citation):
    if citation["gsm"]:
        return "GEO sample"
    if citation["field"] in {
        "library_profiles",
        "assay_methods",
        "shared_growth_protocol",
        "pooling_protocols",
        "replication_protocols",
        "treatment_protocols",
    }:
        return "GEO sample summary"
    return "GEO series"


def annotation_evidence(result, plan, review=None):
    """Project the final checked claims, separating group membership from cited samples."""
    records = []

    def record(field, item, **context):
        item = item or {}
        records.append(
            {
                "annotation": field,
                "value": {**context, **{k: v for k, v in item.items() if k not in ("gsms", "evidence")}},
                "assigned_gsms": item.get("gsms", []),
                "citations": [
                    {**citation, "source": _geo_source(citation)} for citation in item.get("evidence", [])
                ],
            }
        )

    record(
        "conditions",
        {"evidence": result["condition_evidence"]},
        **{
            key: result[key]
            for key in (
                "same_condition",
                "uniform_condition",
                "condition_axes",
                "unclear_condition_reason",
                "uniform_interpretation",
                "condition_limitation",
            )
            if result.get(key)
        },
    )
    for factor in plan:
        record("factor_plan", factor)
    for axis in result["axes"]:
        for group in axis["groups"]:
            record("condition_group", group, axis=axis["axis"], basis=axis["basis"])
        for contrast in axis["contrasts"]:
            record("contrast", contrast, axis=axis["axis"])
    for field in ("seq_type", "study_category", "specimen_groups", "intervention_groups"):
        for item in result[field]:
            record(field, item)
    for field in ("cohort_only", "biological_pooling", "biological_replicates", "technical_replicates"):
        record(field, result[field])
    if review:
        record("factor_review", {key: review[key] for key in ("decision", "reason", "evidence")})
        for check in review.get("claim_checks", []):
            record("claim_check", check)
    return records


def sample_filenames(record):
    """Return only public per-GSM basenames. Never fetch the files or forward URLs."""
    names = {}
    for field, values in record.items():
        if not re.fullmatch(r"supplementary_file(?:_\d+)?", field):
            continue
        for value in values if isinstance(values, list) else [values]:
            if not isinstance(value, str):
                continue
            try:
                url = urlsplit(value.strip())
            except ValueError:
                continue
            if url.scheme:
                if url.scheme not in {"ftp", "http", "https"} or url.hostname != "ftp.ncbi.nlm.nih.gov":
                    continue
            elif url.netloc or "/" in url.path:
                continue
            name = unquote(url.path.rsplit("/", 1)[-1])
            if name.casefold() in {"", "none", ".", ".."} or re.search(r"[/\\?#\x00-\x1f]", name):
                continue
            names[name] = None
    return list(names)


def normalize_quote(text):
    return " ".join(text.split())


def characteristic_quotes(source, quote):
    """Recover separate labeled values from one GSM without manufacturing a joined quotation."""
    lines = [line.strip() for line in quote.splitlines() if line.strip()]
    originals = [line.strip() for line in source.splitlines() if line.strip()]
    if len(lines) <= 1:
        # An excerpt may not straddle a boundary between independent attributes.
        for line in originals:
            excerpt = source_evidence_quote(line, quote)
            if excerpt:
                return [excerpt]
        return []
    values = []
    for line in lines:
        key, _, value = line.partition(":")
        if not key.strip() or not value.strip():
            return []
        matching = [
            item for item in originals if normalize_quote(item).casefold() == normalize_quote(line).casefold()
        ]
        if not matching:
            return []
        values.append(line if line in matching else matching[0])
    return values


def source_evidence_quote(source, quote, *, allow_terminal_edit=True):
    """Recover the exact source excerpt, allowing only spacing, case and terminal punctuation differences."""
    # Prioritize a literal match if similar labels differ in case.
    if quote in source and any(c.isalnum() for c in quote):
        return quote
    # Keep offsets into GEO's original text so returned evidence is never model-generated.
    parts, spans = [], []
    previous_end = None
    for match in re.finditer(r"\S+", source):
        if previous_end is not None:
            parts.append(" ")
            spans.append((previous_end, match.start()))
        for offset, char in enumerate(match.group()):
            folded = char.casefold()
            parts.append(folded)
            start = match.start() + offset
            spans.extend([(start, start + 1)] * len(folded))
        previous_end = match.end()
    normalized = "".join(parts)
    candidate = normalize_quote(quote).casefold()
    if not any(char.isalnum() for char in candidate):
        return None
    position = normalized.find(candidate)
    if position >= 0:
        return source[spans[position][0] : spans[position + len(candidate) - 1][1]]
    if not allow_terminal_edit:
        return None
    # A model may turn an excerpt ending mid-sentence into a sentence, e.g. ',' into '.'.
    # Only remove trailing punctuation; require a word boundary at the end of the repaired match.
    repaired = candidate.rstrip(".,;:!?").rstrip()
    if repaired == candidate or not repaired:
        return None
    for match in re.finditer(re.escape(repaired), normalized):
        end = match.end()
        if end == len(normalized) or not normalized[end].isalnum():
            return source[spans[match.start()][0] : spans[end - 1][1]]
    return None
