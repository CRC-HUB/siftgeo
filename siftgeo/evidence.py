"""Recover contiguous GEO excerpts for the screening and annotation validators."""

import re
from urllib.parse import unquote, urlsplit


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
