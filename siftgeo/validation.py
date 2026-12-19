"""Offline assessment of automated screening in verified SiftGeo checkpoints."""

from collections import Counter, defaultdict
import csv
from datetime import date
from pathlib import Path
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, ValidationError

from . import runs
from .evidence import source_evidence_quote

BINARY = ("include", "exclude")
REVIEW = ("uncertain", "unverified")
OUTCOMES = (*BINARY, *REVIEW, "unscreened")


class Reference(BaseModel):
    """One independent assessment, bound to a study snapshot and eligibility settings."""

    model_config = ConfigDict(extra="forbid", str_strip_whitespace=True)
    gse: str = Field(pattern=r"^GSE[0-9]+$")
    source_sha256: str = Field(pattern=r"^[a-f0-9]{64}$")
    policy_sha256: str = Field(pattern=r"^[a-f0-9]{64}$")
    assay: str = Field(min_length=1)
    count_source: Literal[
        "ncbi_generated", "submitter_series_matrix", "submitter_supplementary", "none", "unknown"
    ]
    reference: Literal["include", "exclude", "review"]
    reviewer: str = Field(min_length=1)
    reviewed_on: date
    evidence: str = Field(min_length=1)


def identity(search, gse):
    config = search["run"].get("config") or {}
    policy = {
        "species": config.get("species"),
        "assay": config.get("assay"),
        "library_sources": sorted(search.get("library_sources", ())),
        "library_strategies": sorted(search.get("library_strategies", ())),
        "policy_version": config.get("policy_version", 1),
        "rubric": "siftgeo-eligibility-v1",
    }
    # Keep old verified-count reference sheets valid, never apply them to a different question.
    if search.get("check_raw_counts") is False:
        policy["check_raw_counts"] = False
    return {
        "gse": gse,
        "source_sha256": runs.source_id(search["metadata"].get(gse, {})),
        "policy_sha256": runs.fingerprint(policy),
    }


def write_sheet(archive, output):
    """Do not expose model decisions, reasons or manual overrides to the reviewer."""
    search, _ = runs.replay(archive)
    if search.get("pending_stage") or not search["candidates"]:
        raise ValueError("Finish retrieval for a nonempty candidate set before preparing a review sheet.")
    rows = [identity(search, g) for g in sorted(search["candidates"])]
    with Path(output).open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(Reference.model_fields))
        writer.writeheader()
        writer.writerows(rows)


def read_reference(path):
    labels = {}
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        fields = reader.fieldnames or []
        if sorted(fields) != sorted(Reference.model_fields):
            raise ValueError("Unexpected review columns. Use a sheet generated with review-sheet.")
        for data in reader:
            try:
                row = Reference.model_validate(data)
            except ValidationError as exc:
                issues = ", ".join(str(e["loc"][0]) for e in exc.errors() if e["loc"])
                raise ValueError(
                    f"Invalid or incomplete review on line {reader.line_num} ({issues})."
                ) from None
            if row.gse in labels:
                raise ValueError(f"Duplicate review for {row.gse}")
            labels[row.gse] = row
    if not labels:
        raise ValueError("No reviewed studies in this sheet.")
    return labels


def rate(numerator, denominator):
    return numerator / denominator if denominator else None


def metrics(pairs):
    """Score explicit decisions separately from referrals. Keep all denominators visible."""
    table = {label: dict.fromkeys(OUTCOMES, 0) for label in (*BINARY, "review")}
    for label, prediction in pairs:
        table[label][prediction] += 1
    pos, neg = table["include"], table["exclude"]
    tp, fn = pos["include"], pos["exclude"]
    fp, tn = neg["include"], neg["exclude"]
    decided = tp + tn + fp + fn
    binary = sum(pos.values()) + sum(neg.values())
    total = len(pairs)
    reviews = sum(row[k] for row in table.values() for k in REVIEW)
    screened = total - sum(row["unscreened"] for row in table.values())
    return {
        "n": total,
        "screened": screened,
        "confusion": table,
        "binary_references": binary,
        "binary_decisions": decided,
        "false_inclusions": fp,
        "false_exclusions": fn,
        "review_rate": rate(reviews, screened),
        "decision_coverage": rate(decided, binary),
        "accuracy_decided": rate(tp + tn, decided),
        "precision_decided": rate(tp, tp + fp),
        "sensitivity_decided": rate(tp, tp + fn),
        "specificity_decided": rate(tn, tn + fp),
        "correct_fraction_all_binary": rate(tp + tn, binary),
        "reference_review_auto_decided": sum(table["review"][k] for k in BINARY),
        "three_way_agreement": rate(tp + tn + sum(table["review"][k] for k in REVIEW), total),
    }


def _outcome(row):
    outcome = row.get("decision", "unscreened")
    if outcome not in OUTCOMES:
        raise ValueError("Unknown automated outcome in checkpoint")
    return outcome


def score(search, state, labels):
    """Evaluate the last automated attempt in each row, before curator edits."""
    candidates = set(search["candidates"])
    if set(labels) != candidates:
        raise ValueError(
            f"Review set mismatch. Missing {len(candidates - labels.keys())}, unexpected "
            f"{len(labels.keys() - candidates)}. Use the complete candidate set."
        )
    groups = {"assay": defaultdict(list), "count_source": defaultdict(list)}
    pairs = []
    differences = []
    for gse, label in sorted(labels.items()):
        if any(getattr(label, key) != value for key, value in identity(search, gse).items()):
            raise ValueError(f"{gse} metadata or eligibility settings changed. Obtain a fresh review.")
        prediction = _outcome(state.get("rows", {}).get(gse, {}))
        pair = label.reference, prediction
        pairs.append(pair)
        for field, buckets in groups.items():
            buckets[getattr(label, field).casefold()].append(pair)
        if prediction != label.reference:
            differences.append({"gse": gse, "reference": label.reference, "automated": prediction})
    return {
        "overall": metrics(pairs),
        **{
            f"by_{field}": {name: metrics(bucket) for name, bucket in sorted(buckets.items())}
            for field, buckets in groups.items()
        },
        "differences_and_referrals": differences,
    }


def _supported(metadata, citation):
    from scripts.api_scripts import fetch_geo_data as geo

    field = citation.get("field")
    gsm = citation.get("gsm")
    if gsm:
        record = metadata.get("records", {}).get(gsm, {})
        fields = geo.EXTRACT_PROTOCOLS if field == "extract_protocol" else geo.EXPORT_FIELDS.get(field, ())
        source = geo.field_values(record, fields)
    elif field in ("title", "summary", "overall_design"):
        source = "\n".join(geo.series_values(metadata.get("series", ""), field))
    else:
        return False
    return source_evidence_quote(source, citation.get("quote") or "") is not None


def audit(search, state):
    """Flag gaps for review. Presence of a citation does not certify its interpretation."""
    rows = state.get("rows", {})
    counts = Counter()
    flags = defaultdict(list)
    reasons = {
        e["gse"]: e.get("reason_code", "unknown")
        for e in state.get("history", [])
        if e["stage"] == "screening"
    }
    for gse in search["candidates"]:
        row = rows.get(gse, {})
        outcome = _outcome(row)
        counts[outcome] += 1
        if outcome == "unscreened":
            continue
        if not str(row.get("reason") or "").strip():
            flags["missing_reason"].append(gse)
        evidence = row.get("count_verification", {})
        skipped = state.get("check_raw_counts") is False and row.get("count_status") == "not_checked"
        if outcome == "include" and not skipped and evidence.get("status") != "present":
            flags["missing_count_verification"].append(gse)
        if outcome in BINARY and not (outcome == "exclude" and evidence.get("status") == "absent"):
            citations = row.get("evidence") or []
            method = row.get("actual_strategy_check") or {}
            if outcome == "exclude" and method.get("status") == "mismatch":
                citations = method.get("evidence") or []
            if not any(c.get("field") and (c.get("quote") or "").strip() for c in citations):
                flags["missing_citation"].append(gse)
            elif not all(_supported(search["metadata"].get(gse, {}), c) for c in citations):
                flags["unmatched_citation"].append(gse)
            if (
                outcome == "include"
                and search.get("library_strategies")
                and (
                    method.get("status") != "matched"
                    or not method.get("evidence")
                    or not all(_supported(search["metadata"].get(gse, {}), c) for c in method["evidence"])
                )
            ):
                flags["unsupported_method"].append(gse)
        if evidence.get("missing_samples"):
            flags["incomplete_matrix"].append(gse)
    return {
        "run_id": search["run"]["run_id"],
        "model": state.get("model"),
        "prompt_version": state.get("prompt_version"),
        "check_raw_counts": state.get("check_raw_counts", True),
        "candidates": len(search["candidates"]),
        "automated": {k: counts[k] for k in OUTCOMES},
        "manual_overrides_ignored": len(state.get("manual_decisions", {})),
        "discovery_skipped": dict(search.get("library_skipped", {})),
        "flags": dict(flags),
        "referrals": [
            {"gse": g, "decision": rows[g]["decision"], "reason_code": reasons.get(g, "unknown")}
            for g in search["candidates"]
            if rows.get(g, {}).get("decision") in REVIEW
        ],
    }


def evaluate(archive, reference=None, baseline=None):
    search, state = runs.replay(archive)
    result = {"schema_version": 1, "audit": audit(search, state)}
    if reference is None:
        if baseline:
            raise ValueError("A comparison requires an independent reference sheet.")
        return result
    labels = read_reference(reference)
    result["reference_sha256"] = runs.fingerprint([labels[g].model_dump(mode="json") for g in sorted(labels)])
    result["scores"] = score(search, state, labels)
    if baseline:
        previous, old = runs.replay(baseline)
        result["baseline"] = {"audit": audit(previous, old), "scores": score(previous, old, labels)}
        result["changes"] = [
            {"gse": g, "before": before, "after": after}
            for g in sorted(labels)
            if (before := _outcome(old.get("rows", {}).get(g, {})))
            != (after := _outcome(state.get("rows", {}).get(g, {})))
        ]
    return result
