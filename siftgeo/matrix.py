"""Validate a GEO NCBI count preview or a complete local gzip without loading it into RAM."""

import gzip
import hashlib
import re
from pathlib import Path

from .policy import CountEvidence


def inspect_matrix(stream, expected=None, *, preview_rows=None):
    inspected = hashlib.sha256()
    with gzip.GzipFile(fileobj=stream) as data:

        def line():
            raw = data.readline(4 * 1024 * 1024 + 1)
            inspected.update(raw)
            if len(raw) > 4 * 1024 * 1024:
                raise ValueError("Oversized NCBI count row")
            if raw and not raw.rstrip(b"\r\n"):
                raise ValueError("Blank row in count matrix")
            return raw.rstrip(b"\r\n").decode("utf-8-sig")

        header = line().split("\t")
        samples = header[1:]
        if (
            header[0] != "GeneID"
            or not samples
            or len(samples) != len(set(samples))
            or any(not re.fullmatch(r"GSM\d+", s) for s in samples)
        ):
            raise ValueError("Invalid or duplicate GSM identifiers in count header")
        seen = set()
        while preview_rows is None or len(seen) < preview_rows:
            row = line()
            if not row:
                break
            gene, *values = row.split("\t")
            if (
                not gene.isdecimal()
                or gene in seen
                or len(values) != len(samples)
                or any(not re.fullmatch(r"[0-9]+", v) for v in values)
            ):
                raise ValueError("Invalid gene identifier, sample width or integer count")
            seen.add(gene)
        if not seen:
            raise ValueError("The count matrix is empty")
    result = {"observed_samples": len(samples)}
    if preview_rows is not None:
        result["preview_sha256"] = inspected.hexdigest()
    if expected is not None:
        result.update(
            expected_samples=len(expected),
            missing_samples=sorted(set(expected) - set(samples)),
            extra_samples=sorted(set(samples) - set(expected)),
        )
        if expected and set(samples).isdisjoint(expected):
            raise ValueError("No matrix column matches this study")
    return result


def verify_file(path, gse, expected):
    with Path(path).open("rb") as stream:
        coverage = inspect_matrix(stream, expected)
        stream.seek(0)
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    return CountEvidence(
        gse=gse,
        unit="integer",
        status="present",
        source="ncbi_generated",
        feature_level="gene",
        filename=Path(path).name,
        level="matrix",
        sha256=digest,
        **coverage,
    )
