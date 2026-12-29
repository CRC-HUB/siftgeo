"""Private, portable checkpoints. Replay renders tables without clients or credentials."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import platform
import subprocess
import uuid
import zipfile
from collections import Counter
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path
from tempfile import NamedTemporaryFile
from typing import Literal

from pydantic import BaseModel, ConfigDict

from . import catalog, replicates, workflow

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "local_rebuild_inputs" / "runs"


def utc():
    return datetime.now(timezone.utc).isoformat()


def serialize_set(value):
    if isinstance(value, (set, frozenset)):
        return sorted(value)
    raise TypeError(f"Unsupported checkpoint data type {type(value).__name__}")


def encode(obj, *, sort=True):
    return json.dumps(
        obj, ensure_ascii=False, allow_nan=False, sort_keys=sort, default=serialize_set, separators=(",", ":")
    ).encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fingerprint(obj):
    return digest(encode(obj))


def source_id(metadata):
    # Enriching an accession with SRA reads must not invalidate GEO clarifications.
    records = metadata.get("records", {})
    return fingerprint(
        [
            metadata.get("series"),
            {gsm: {k: v for k, v in record.items() if k != "sra"} for gsm, record in records.items()},
        ]
    )


@lru_cache(maxsize=1)
def environment():
    def git(*args):
        return subprocess.check_output(
            ["git", *args], cwd=ROOT, stderr=subprocess.DEVNULL, timeout=5, text=True
        ).strip()

    try:
        commit, dirty = git("rev-parse", "HEAD"), bool(git("--no-optional-locks", "status", "--porcelain"))
    except (OSError, subprocess.SubprocessError):
        commit = dirty = None
    code = {
        p.relative_to(ROOT).as_posix(): digest(p.read_bytes())
        for base in ("app", "siftgeo", "scripts")
        for p in (ROOT / base).rglob("*.py")
    }
    return {
        "commit": commit,
        "dirty": dirty,
        "python": platform.python_version(),
        "source_sha256": fingerprint(code),
        "lock_sha256": digest((ROOT / "uv.lock").read_bytes()),
    }


class Manifest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    schema_version: Literal[1] = 1
    policy_version: Literal[1] = 1
    catalog_version: Literal[2, 3, 4, 5, 6, 7, 8] = catalog.SCHEMA_VERSION
    run_id: uuid.UUID
    parent_id: uuid.UUID | None
    started: datetime
    updated: datetime
    status: Literal["discovery", "partial", "review", "complete"]
    environment: dict
    hashes: dict[str, str]


def begin(discovery, *, config=None, original=None, widgets=None, parent=None):
    discovery["run"] = {
        "run_id": str(uuid.uuid4()),
        "parent_id": parent,
        "started": discovery.get("retrieved_at", utc()) if not parent else utc(),
        "config": config,
        "original": original,
        "widgets": widgets or {},
    }


def record(state, stage, gse, before, after, *, reason="", reviewer=""):
    state.setdefault("history", []).append(
        {
            "time": utc(),
            "gse": gse,
            "stage": stage,
            "before": before,
            "after": after,
            "source_sha256": source_id(state.get("metadata", {}).get(gse, {})),
            "reviewer": reviewer or "local",
            "reason": reason,
        }
    )


def csv_bytes(rows, keys):
    out = io.StringIO(newline="")
    fields = list(keys) + sorted({name for row in rows for name in row} - set(keys))
    writer = csv.DictWriter(out, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow(
            {k: encode(v).decode() if isinstance(v, (dict, list, tuple)) else v for k, v in row.items()}
        )
    return out.getvalue().encode("utf-8")


def overlap_pending(search):
    return bool(search.get("pending_stage")) or search.get("overlap_status") in ("pending", "failed")


def _catalog_version(preview):
    if not preview:
        return catalog.SCHEMA_VERSION
    if "catalog_version" in preview:
        return preview["catalog_version"]
    if preview.get("specimen_version"):
        if preview["specimen_version"] == 1:
            return 4
        return 6 if any("n_of_factors" in row for row in preview["annotations"].values()) else 5
    return 3 if preview.get("intervention_version") else 2


def results(search, state, *, catalog_version=None):
    """Derive scientific exports from the retained inputs, never from downloaded CSVs."""
    rows, counts, included = [], [], []
    statuses = Counter()
    for gse in search["candidates"]:
        if gse in state.get("rows", {}):
            row = workflow.effective_screening_row(state, gse)
            if row["decision"] == "include":
                included.append(gse)
            if evidence := row.get("count_verification"):
                counts.append(evidence)
            rows.append({**row, "original_decision": state["rows"][gse]["decision"]})
        else:
            rows.append({"gse": gse, "decision": "unscreened"})
        statuses[rows[-1]["decision"]] += 1
    preview = state.get("catalog_preview")
    batches = state.get("batches", [])
    screen_only = (
        bool(batches) and batches[-1].get("auto_review") is False and not state.get("review_attempts")
    )
    studies, samples, reviews = [], [], []
    status = "discovery" if not state.get("rows") else "partial"
    ready = not statuses["unscreened"] and not statuses["unverified"] and not statuses["uncertain"]
    if preview and list(preview["accessions"]) == included and not state.get("changed_studies"):
        from scripts.api_scripts import fetch_geo_data as geo

        tables = workflow.review_tables(
            preview, state["metadata"], preview["condition_decisions"], geo, catalog.SAMPLE_FIELDS
        )
        studies, samples, reviews = tables["studies"], tables["samples"], tables["condition_reviews"]
        errors = preview.get("annotation_errors", {})
        for gse in included:
            if gse in errors:
                reviews.append({"GEO accession": gse, "Status": "annotation_failed", "Reason": errors[gse]})
            elif note := preview.get("interpretation_notes", {}).get(gse):
                reviews.append({"GEO accession": gse, "Status": "reported_label", "Reason": note})
        status = "complete" if ready and not tables["unresolved"] and not errors else "review"
    elif ready and rows and (not included or (screen_only and not preview)):
        status = "complete"
    if overlap_pending(search):
        # Keep the private draft and audit trail. Release final tables after the comparison.
        studies, samples = [], []
        if status == "complete":
            status = "partial"
    mappings = catalog.memberships(studies, samples, subset=True)
    overlap = search.get("read_overlap", {})
    summary = {
        "visited": len(search.get("visited", [])),
        "discovery": dict(Counter(s for _, s in search.get("visited", []))),
        "candidates": len(rows),
        "screening": dict(statuses),
        "studies": len(studies),
        "samples": len(samples),
        "memberships": len(mappings),
    }
    if "overlap_status" in search:
        summary["overlap_status"] = search["overlap_status"]
    if "check_raw_counts" in state:
        summary["check_raw_counts"] = state["check_raw_counts"]
    if search.get("audit_source"):
        summary["audit_source"] = search["audit_source"]
    if batches and "auto_review" in batches[-1]:
        summary["auto_review"] = batches[-1]["auto_review"]
    if "overlap_scope" in search:
        summary["overlap_scope"] = search["overlap_scope"]
        comparison = (
            search.get("overlap_candidates", [])
            if search["overlap_scope"] == "eligible"
            else search["candidates"]
        )
        summary["overlap_studies"] = len(comparison)
    if search.get("pending_stage"):
        summary["pending_stage"] = search["pending_stage"]
    coverage = overlap.get("summaries", [])
    if search.get("overlap_status") == "pending":
        coverage = [
            {"gse": g, "scope": scope, "status": "Pending"}
            for g in search.get("overlap_candidates", search["candidates"])
            for scope in ("New studies", "CRC Atlas")
        ]
    version = catalog_version or _catalog_version(preview)
    if version >= 8:
        fields = catalog.STUDY_FIELDS
    elif version == 7:
        fields = catalog.V7_STUDY_FIELDS
    else:
        fields = catalog.V2_STUDY_FIELDS
    exports = {
        "results/screening.csv": csv_bytes(rows, ["gse", "decision", "reason"]),
        "results/counts.csv": csv_bytes(counts, ["gse", "unit", "level", "status"]),
        "results/studies.csv": csv_bytes(studies, [k for k in fields if k != "comparisons"]),
        "results/studies_samples.csv": csv_bytes(samples, catalog.SAMPLE_FIELDS),
        "results/memberships.csv": csv_bytes(mappings, ["gse", "gsm", "condition", "queried"]),
        "results/conditions.csv": csv_bytes(reviews, ["GEO accession", "Status", "Reason"]),
        "results/overlap.csv": csv_bytes(overlap.get("pairs", []), ["gse", "matching_gse"]),
        "results/coverage.csv": csv_bytes(coverage, ["gse", "scope", "status"]),
        "results/reconciliation.json": encode(summary),
    }
    if preview:
        evidence = {
            gse: row["annotation_evidence"]
            for gse, row in preview["annotations"].items()
            if "annotation_evidence" in row
        }
        if evidence:
            exports["results/annotation_evidence.json"] = encode(evidence)
    if preview and any("factor_plan" in a for a in preview["annotations"].values()):
        # The plan records the model assessment, including studies held for review.
        plans = [
            {"gse": gse, "condition_status": annotation.get("condition_status", ""), **factor}
            for gse, annotation in sorted(preview["annotations"].items())
            for factor in annotation.get("factor_plan", [])
        ]
        exports["results/factors.csv"] = csv_bytes(
            plans, ["gse", "condition_status", "name", "kind", "role", "reason", "evidence"]
        )
    if preview and version >= 7:
        pooling = []
        for study in studies:
            gse = study["gse"]
            pool = preview["annotations"][gse].get("pooling_details")
            pooling.append(
                {
                    "gse": gse,
                    "biological_pooling": replicates.pooling_label(pool),
                    "evidence": pool["evidence"] if pool else [],
                }
            )
        exports["results/pooling.csv"] = csv_bytes(pooling, ["gse", "biological_pooling", "evidence"])
    if preview and version != 7 and preview.get("replicate_version") in (2, replicates.VERSION):
        replication = []
        for study in studies:
            gse = study["gse"]
            details = replicates.review_details(preview["annotations"][gse])
            replication.append(
                {
                    "gse": gse,
                    **replicates.review_values(study, details, preview["replicate_version"]),
                    "evidence": {key: value["evidence"] for key, value in details.items() if value},
                }
            )
        exports["results/replicates.csv"] = csv_bytes(
            replication, ["gse", *replicates.FIELDS, "biological_pooling", "evidence"]
        )
    return status, exports


def snapshot(discovery, state):
    run = discovery["run"]
    search = {
        k: v
        for k, v in discovery.items()
        if k not in ("metadata", "sra_lookup", "rejected_metadata", "cohort_metadata", "saved")
    }
    # Record only the relevant private records and the identity of the full index.
    if discovery.get("cohort_metadata") is not None:
        if "atlas_index_sha256" not in discovery:
            discovery["atlas_index_sha256"] = fingerprint(discovery["cohort_metadata"])
        search["atlas_index_sha256"] = discovery["atlas_index_sha256"]
    metadata = {k: discovery.get(k, {}) for k in ("metadata", "sra_lookup", "rejected_metadata", "saved")}
    # A monotonic clock reading is valid only in the live process. Persist batch durations instead.
    transient = {
        "chart_generation",
        "screen_timing",
        "history",
        "models",
        "_outcomes_requested_at",
        "_pending_review",
    }
    retained = {k: v for k, v in state.items() if k not in transient}
    for key in ("catalog_preview", "previous_preview"):
        if preview := retained.get(key):
            retained[key] = {
                k: v
                for k, v in preview.items()
                if k not in ("samples", "studies", "unresolved", "condition_reviews")
            }
    history = state.get("history", [])

    def lines(items):
        return b"".join(encode(x) + b"\n" for x in items)

    events = [{"gse": g, "stage": "discovery", "status": s} for g, s in search.get("visited", [])]
    events.extend(e for e in history if e["stage"] == "screening")
    if current := retained.get("catalog_preview"):
        for gse in current["accessions"]:
            events.append(
                {
                    "stage": "annotation",
                    "gse": gse,
                    "status": "annotation_failed"
                    if gse in current.get("annotation_errors", {})
                    else current["annotations"][gse].get("condition_status", ""),
                    "source_sha256": current.get("fingerprints", {}).get(gse),
                }
            )
    for gse in search["candidates"]:
        if gse not in state.get("rows", {}):
            events.append({"gse": gse, "stage": "screening", "status": "unscreened"})
    files = {
        "search.json": encode(search, sort=False),
        "inputs/records.json": encode(metadata, sort=False),
        "inputs/screening.json": encode(retained, sort=False),
        "decisions.jsonl": lines(events),
        "models/calls.jsonl": lines(state.get("models", [])),
        "reviews.jsonl": lines(e for e in history if e["stage"] != "screening"),
    }
    status, tables = results(search, retained)
    files.update(tables)
    version = _catalog_version(retained.get("catalog_preview"))
    manifest = Manifest(
        catalog_version=version,
        run_id=run["run_id"],
        parent_id=run["parent_id"],
        started=run["started"],
        updated=utc(),
        status=status,
        environment=environment(),
        hashes={name: digest(data) for name, data in files.items()},
    )
    files["manifest.json"] = encode(manifest.model_dump(mode="json"))
    return files


def _write_archive(target, files):
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED, compresslevel=2) as archive:
        for key, data in files.items():
            archive.writestr(key, data)


def download_bytes(discovery, state):
    """Build a portable checkpoint entirely in memory for the download button."""
    with io.BytesIO() as stream:
        _write_archive(stream, snapshot(discovery, state))
        return stream.getvalue()


def save(discovery, state, root=None):
    """Persist a command-line checkpoint, including interruption recovery."""
    files = snapshot(discovery, state)
    folder = (root or RUNS) / str(uuid.UUID(discovery["run"]["run_id"]))
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / "run.zip"
    with NamedTemporaryFile(dir=folder, delete=False) as stream:
        tmp = Path(stream.name)
    try:
        _write_archive(tmp, files)
        os.replace(tmp, target)
        (folder / "progress.jsonl").unlink(missing_ok=True)
    finally:
        tmp.unlink(missing_ok=True)
    return target


def replay(path, output=None):
    """Verify integrity and independently rebuild review tables in memory."""
    with zipfile.ZipFile(io.BytesIO(path) if isinstance(path, bytes) else path) as archive:
        if len(set(archive.namelist())) != len(archive.namelist()):
            raise ValueError("Duplicate run entries")
        manifest = Manifest.model_validate_json(archive.read("manifest.json"))
        required = {
            "search.json",
            "inputs/records.json",
            "inputs/screening.json",
            "decisions.jsonl",
            "models/calls.jsonl",
            "reviews.jsonl",
        }
        if (
            set(archive.namelist()) != set(manifest.hashes) | {"manifest.json"}
            or not required <= manifest.hashes.keys()
        ):
            raise ValueError("Missing or unexpected run files")
        files = {k: archive.read(k) for k in manifest.hashes}
        for name, data in files.items():
            if digest(data) != manifest.hashes[name]:
                raise ValueError(f"Checksum mismatch in {name}")
    search = json.loads(files["search.json"])
    state = json.loads(files["inputs/screening.json"])
    if search["run"]["run_id"] != str(manifest.run_id):
        raise ValueError("Run ID mismatch")
    status, tables = results(search, state, catalog_version=manifest.catalog_version)
    if (
        status != manifest.status
        or set(tables) | required != set(files)
        or any(files.get(k) != v for k, v in tables.items())
    ):
        raise ValueError("Rebuilt tables do not match the checkpoint")
    if output is not None:
        output = Path(output)
        if output.exists() and any(output.iterdir()):
            raise ValueError("Choose an empty output directory")
        output.mkdir(parents=True, exist_ok=True)
        for name, data in tables.items():
            (output / Path(name).name).write_bytes(data)

    def read_lines(key):
        return [json.loads(line) for line in files[key].splitlines()]

    search.update(json.loads(files["inputs/records.json"]))
    state["history"] = sorted(
        read_lines("reviews.jsonl") + [e for e in read_lines("decisions.jsonl") if "time" in e],
        key=lambda x: x["time"],
    )
    state["models"] = read_lines("models/calls.jsonl")
    if state.get("batches") and "timing" in state["batches"][-1]:
        state["screen_timing"] = state["batches"][-1]["timing"]
    for k in ("library_sources", "library_strategies"):
        search[k] = tuple(search.get(k, ()))
    search["library_skipped"] = Counter(search.get("library_skipped", {}))
    if "library_strategies" in state:
        state["library_strategies"] = tuple(state["library_strategies"])
    if "changed_studies" in state:
        state["changed_studies"] = set(state["changed_studies"])
    for key in ("catalog_preview", "previous_preview"):
        if preview := state.get(key):
            from scripts.api_scripts import fetch_geo_data as geo

            preview["accessions"] = tuple(preview["accessions"])
            if key == "catalog_preview" and not state.get("changed_studies"):
                preview.update(
                    workflow.review_tables(
                        preview, state["metadata"], preview["condition_decisions"], geo, catalog.SAMPLE_FIELDS
                    )
                )
    return search, state
