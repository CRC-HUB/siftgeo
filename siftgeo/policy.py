"""Decisions shared by the web app and the command-line runner. No network calls."""

from __future__ import annotations

import re
from typing import Literal
from urllib.parse import parse_qs, unquote, urlparse
from pydantic import BaseModel, ConfigDict, Field, model_validator


class SearchSpec(BaseModel):
    model_config = ConfigDict(extra="forbid", strict=True)
    species: str
    assay: str
    search_terms: list[str]
    library_source: list[str] = Field(default_factory=list)
    library_strategy: list[str] = Field(default_factory=list)
    limit: int = Field(10, ge=1, le=10_000)
    mode: Literal["discovery", "screening"] = "discovery"
    policy_version: Literal[1] = 1
    library_policy: Literal["all"] = "all"


def library_value(value):
    return re.sub(r"[\s_-]+", " ", value.casefold()).strip()


def library_match(records, filters, field_values, fields, missing_material):
    """A known mismatch outranks an incomplete record in any other sample."""
    missing = not records
    for record in records.values():
        for field, allowed in filters.items():
            values = {library_value(value) for value in field_values(record, fields[field]).splitlines()}
            reported = values - missing_material - {"not reported"}
            if reported - allowed:
                return "mismatch"
            if not reported or reported != values:
                missing = True
    return "unverified" if missing else "matched"


class CountEvidence(BaseModel):
    gse: str = Field(pattern=r"^GSE\d+$")
    unit: Literal["integer", "rsem_expected", "unknown"]
    status: Literal["present", "absent", "inconclusive", "lookup_failed"]
    absence_reason: Literal["normalized_only", "no_counts"] | None = None
    source: str = ""
    url: str = ""
    filename: str = ""
    detail: str = ""
    verification_issue: str = ""
    feature_level: Literal["gene", "transcript", "mixed", "unknown"] = "unknown"
    level: Literal["unverified", "preview", "matrix"] = "unverified"
    expected_samples: int | None = Field(None, ge=0)
    observed_samples: int | None = Field(None, ge=0)
    missing_samples: list[str] = Field(default_factory=list)
    extra_samples: list[str] = Field(default_factory=list)
    parser_version: Literal[1, 2] = 2
    checked_at: str | None = None
    unresolved_columns: list[str] = Field(default_factory=list)
    sample_files: dict[str, str] = Field(default_factory=dict)
    preview_sha256: str | None = Field(None, pattern=r"^[a-f0-9]{64}$")
    sha256: str | None = Field(None, pattern=r"^[a-f0-9]{64}$")

    @model_validator(mode="after")
    def consistent(self):
        if self.absence_reason and self.status != "absent":
            raise ValueError("Only confirmed absence can have an absence reason.")
        if (self.status == "present") != (self.unit != "unknown"):
            raise ValueError("Presence requires a known count type.")
        if self.level == "matrix" and not self.sha256:
            raise ValueError("A full matrix requires a checksum.")
        return self

    @classmethod
    def from_checks(cls, gse, result):
        raw = result.get("has_rna_seq_counts") is True
        rsem = result.get("has_rsem_expected_counts") is True
        if not (raw or rsem):
            incomplete = (
                any(result.get(k) not in (None, "not_available") for k in ("status", "rsem_status"))
                or result.get("has_rna_seq_counts") is None
                or result.get("has_rsem_expected_counts", False) is None
            )
            reason = None
            if (
                not incomplete
                and result["has_rna_seq_counts"] is False
                and result.get("has_rsem_expected_counts") is False
            ):
                reason = "normalized_only" if result.get("normalized_supplements_only") else "no_counts"
            return cls(
                gse=gse,
                unit="unknown",
                status="inconclusive" if incomplete else "absent",
                absence_reason=reason,
                verification_issue=result.get("verification_issue", ""),
                checked_at=result.get("checked_at"),
                detail=" ".join(filter(None, (result.get("detail"), result.get("rsem_detail")))),
            )
        prefix = "" if raw else "rsem_"
        url = result.get(prefix + "download_url") or ""
        parts = urlparse(url)
        filename = parse_qs(parts.query).get("file", [unquote(parts.path.rsplit("/", 1)[-1])])[0]
        detail = result.get(prefix + "detail") or ""
        if not raw and result.get("detail"):
            detail = f"{detail} Integer source checks. {result['detail']}".strip()
        return cls(
            gse=gse,
            unit="integer" if raw else "rsem_expected",
            status="present",
            source=result.get(prefix + "source") or "",
            url=url,
            filename=filename,
            detail=detail,
            level="preview",
            checked_at=result.get("checked_at"),
            **result.get("coverage", {}),
        )

    def as_row(self):
        labels = {
            "submitter_supplementary": "Supplementary file",
            "submitter_series_matrix": "Submitter Series Matrix",
            "ncbi_generated": "NCBI",
        }
        present = self.status == "present"
        estimated = self.unit == "rsem_expected"
        status = {
            "present": "estimated_count_candidate" if estimated else "raw_counts_reported",
            "inconclusive": "unverified",
            "lookup_failed": "lookup_failed",
            "absent": "not_available",
        }
        label = labels.get(self.source, "")
        if self.absence_reason == "normalized_only":
            label = "Normalized expression only"
        if estimated and self.source == "submitter_supplementary":
            label = "RSEM supplementary file"
        return {
            "raw_counts": "Available"
            if present
            else ("Not available" if self.status == "absent" else "Unverified"),
            "count_status": status[self.status],
            "count_terms": ("RSEM" if estimated else "RAW") if present else "",
            "count_evidence": label,
            "count_verification": self.model_dump(mode="json"),
        }


def classify_candidate(classifier, study, samples, strategies, *, check_raw_counts=True):
    options = {"check_raw_counts": check_raw_counts}
    if strategies:
        options["library_strategies"] = strategies
    return classifier.classify_relevance(study, samples, **options)
