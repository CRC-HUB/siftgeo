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


def _line_id(value):
    return re.sub(r" cells?$", "", value).replace(" ", "")


def concordant_crc_samples(payload, geo):
    """Ground a CRC cohort in every GSM and the Series design, never the title alone."""
    design = geo.normalize_seq_text(payload["overall_design"])
    if not design or not payload["samples"] or len(payload["samples"]) != payload["expected_sample_count"]:
        return None
    citations = []
    lines = set()
    context = [design, payload.get("title", "")]
    for sample in payload["samples"]:
        line, label = "", ""
        needs_line = False
        for item in sample["characteristics"].splitlines():
            key, _, value = item.partition(":")
            name, value = geo.normalize_seq_text(key), geo.normalize_seq_text(value)
            if name in geo.CELL_LINE_FIELDS:
                value = re.sub(r" cells?$", "", value)
                if line or not geo.CRC_KNOWN_CELL_LINE.fullmatch(value):
                    return None
                line = _line_id(value)
                label = item
            elif name in geo.CRC_SAMPLE_SITE_FIELDS:
                if not (
                    geo.CRC_SAMPLE_TUMOR_DESCRIPTION.fullmatch(value)
                    or value in {"colon", "rectum", "large intestine; colon", "cell line"}
                ):
                    return None
            elif (
                name == "cell type"
                and not geo.CRC_SAMPLE_TUMOR_DESCRIPTION.fullmatch(value)
                and (
                    value in {"epithelial", "epithelial cell", "epithelial cells", "cancer cells"}
                    or re.fullmatch(
                        r"(?:human )?(?:colorectal|colon|rectal) (?:cancer|(?:adeno)?carcinoma)"
                        r"(?: epithelial)? (?:cell lines?|cells?)",
                        value,
                    )
                )
            ):
                needs_line = True
            elif name in geo.CLINICAL_COHORT_FIELDS | geo.PRIMARY_CANCER_FIELDS | {
                "cell type",
                "primary diagnosis",
            }:
                if not (
                    geo.CRC_SAMPLE_TUMOR_DESCRIPTION.fullmatch(value)
                    or re.fullmatch(r"(?:human )?crc(?: cells?)?", value)
                ):
                    return None
                label = label or item
        source = geo.normalize_seq_text(sample["source_name"])
        if (
            not label
            or (needs_line and not line)
            or (
                source
                and not geo.CRC_SAMPLE_TUMOR_DESCRIPTION.fullmatch(source)
                and not (
                    line
                    and (
                        _line_id(source) == line
                        or source in {"colon", "rectum", "large intestine; colon", "cell line"}
                    )
                )
            )
        ):
            return None
        if line and any(
            _line_id(m[0]) != line
            for m in geo.CELL_LINE_NAME.finditer(
                geo.normalize_seq_text(
                    " ".join(sample.get(k, "") for k in ("title", "characteristics", "description"))
                )
            )
        ):
            return None
        lines.add(line)
        context.extend(
            sample.get(field, "") for field in ("title", "source_name", "characteristics", "description")
        )
        citations.append(
            {"gsm": sample["gsm"], "field": "characteristics", "quote": label, "role": "crc_cohort"}
        )
    if len(lines) > 1 and "" in lines:
        return None
    line = ", ".join(sorted(lines))
    text = geo.normalize_seq_text("\n".join(context))
    if any(p.search(text) for p in (geo.NON_CRC_CANCER, geo.NON_CRC_DISEASE, geo.CRC_SAMPLE_NON_TUMOR)):
        return None
    if re.search(
        r"\b(?:aml|hnscc|nsclc|scc23|polyp\w*|adenomas?|fap|co ?culture\w*|without|not|non crc)\b", text
    ):
        return None
    if any(_line_id(m[0]) not in lines for m in geo.CELL_LINE_NAME.finditer(text)):
        return None
    design_lines = {_line_id(m[0]) for m in geo.CELL_LINE_NAME.finditer(design)}
    if len(lines) > 1 and lines != design_lines:
        return None
    # Require a specimen or library context, not a mention of CRC as motivation.
    crc_material = re.search(
        rf"\b{geo.CRC_TOPIC_TERMS} (?:cells?|cell lines?|tissues?|tumou?rs?|samples?|biopsies)\b", design
    )
    named_material = line and re.search(
        rf"\b{re.escape(line)} (?:parental|cells?|cell lines?|(?:m?rna\s*seq(?:uencing)? )?libraries|samples?)\b",
        design,
    )
    if not (named_material or crc_material or (lines == design_lines and geo.RNA_SEQ.search(design))):
        return None
    citations.append(
        {"gsm": "", "field": "overall_design", "quote": payload["overall_design"], "role": "crc_cohort"}
    )
    return {"line": line, "evidence": citations}


# A matched RNA library can be the input for a separate footprinting experiment.
# Only remove explicit comparisons before checking for a competing assay.
_MATCHED_RNA = re.compile(
    r"\bmatched ribo seq rna libraries\b|\bmatched rna seq for ribosome profiling\b"
    r"|\brna seq libraries are matched to (?:\w+ ){0,6}ribosome profiling samples\b"
)


def expression_method_evidence(payload, geo):
    """Require independent RNA-seq, extraction and gene-count evidence for every library."""
    design = geo.normalize_seq_text(payload["overall_design"])
    citations = []
    for sample in payload["samples"]:
        protocol = sample["extract_protocol"]
        methods = geo.normalize_seq_text(protocol)
        processing = geo.normalize_seq_text(sample["data_processing"])
        text = geo.normalize_seq_text(" ".join([design, payload["title"], *sample.values()]))
        text = _MATCHED_RNA.sub("", text)
        # A whole-transcriptome library protocol and alignment can establish the
        # assay even when the submitter never mentions a downloadable count file.
        library = re.search(
            r"\b(?:m?rna|transcriptome)(?: \(mrna\))? librar(?:y|ies)\b|\btranscriptome sequencing\b",
            methods,
        )
        quantification = re.search(
            r"\b(?:gene(?: level)?(?: read)? counts?|featurecounts|htseq count|gene expression quantification)\b",
            processing,
        )
        aligned = re.search(r"\b(?:star|hisat2|aligned|mapped)\b", processing)
        direct = geo.RNA_SEQ.search(methods) and geo.RNA_SEQ.search(design) and quantification
        conventional = (
            library
            and (quantification or aligned)
            and (
                geo.RNA_SEQ.search(design)
                or "transcriptome profiling" in design
                or (quantification and "transcriptome sequencing" in methods)
            )
            and not re.search(r"\b(?:polysomes?|footprints?|spatial|targeted|amplicon)\b", text)
        )
        if (
            library_value(sample["library_strategy"]) != "rna seq"
            or library_value(sample["library_source"]) != "transcriptomic"
            or library_value(sample["library_selection"]) != "cdna"
            or library_value(sample["molecule"]) not in {"polya rna", "total rna", "mrna"}
            or not (direct or conventional)
            or not (
                geo.RNA_EXTRACTION.search(methods)
                or re.search(r"\btrizol\b[^.;]{0,70}\bextraction\b", methods)
                or re.search(r"\blys(?:ed|is)\b[^.;]{0,70}\btrizol\b", methods)
            )
            or any(
                p.search(text)
                for p in (
                    geo.BULK_DEFAULT_BLOCKER,
                    geo.RIBO_SEQ_METHOD,
                    geo.OTHER_RNA_METHOD,
                    geo.CELL_RESOLVED_CONTEXT,
                    geo.CELL_COUNTS,
                    geo.SINGLE_CELL_RNA,
                    geo.OTHER_FOOTPRINTING_ASSAY,
                    geo.SPATIAL_RNA_METHOD,
                )
            )
            or geo.classify_seq_type(sample, protocol, [design]) != geo.BULK_SEQ
        ):
            return None
        citations.append(
            {"strategy": "RNA-Seq", "gsm": sample["gsm"], "field": "extract_protocol", "quote": protocol}
        )
        citations.append(
            {
                "strategy": "RNA-Seq",
                "gsm": sample["gsm"],
                "field": "data_processing",
                "quote": sample["data_processing"],
            }
        )
    return citations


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
