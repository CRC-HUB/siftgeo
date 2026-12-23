"""Compare independent annotation runs without model requests or catalog access."""

import csv
import io

from . import conditions, runs, workflow


def _snapshot(path):
    search, state = runs.replay(path)
    draft = state.get("catalog_preview")
    if not draft or state.get("changed_studies") or runs.overlap_pending(search):
        raise ValueError("A current review draft with completed overlap checks is required.")
    included = {
        gse
        for gse in search["candidates"]
        if gse in state["rows"] and workflow.effective_screening_row(state, gse)["decision"] == "include"
    }
    if not included or list(draft["accessions"]) != [g for g in search["candidates"] if g in included]:
        raise ValueError("The draft does not cover the current eligible studies.")
    if any(draft["fingerprints"][g] != runs.source_id(state["metadata"][g]) for g in included):
        raise ValueError("The review draft is stale. Refresh it before comparing annotations.")
    status, files = runs.results(search, state)
    digests = {
        name: runs.digest(files["results/" + name + ".csv"])
        for name in ("studies", "studies_samples", "memberships", "conditions")
    }
    labels = {gse: {} for gse in included}
    for row in csv.DictReader(io.StringIO(files["results/memberships.csv"].decode("utf-8"))):
        labels[row["gse"]][row["gsm"]] = row["condition"]
    studies = {s["gse"]: s for s in draft["studies"]}
    snapshot = {}
    for gse in sorted(included):
        annotation = draft["annotations"].get(gse, {})
        snapshot[gse] = {
            "source": runs.source_id(state["metadata"][gse]),
            "status": annotation.get("condition_status", "annotation_failed"),
            "error": draft.get("annotation_errors", {}).get(gse),
            "review": draft.get("condition_decisions", {}).get(gse),
            "annotation": annotation,
            "study": studies.get(gse, {}),
            "labels": labels[gse],
        }
    return {
        "run_id": search["run"]["run_id"],
        "parent_id": search["run"].get("parent_id"),
        "catalog_sha256": runs.fingerprint(draft["existing_samples"]),
        "policy": draft.get("condition_policy"),
        "grouping_version": draft.get("grouping_version", "full"),
        "intervention_version": draft.get("intervention_version"),
        "specimen_version": draft.get("specimen_version"),
        "vocabulary_sha256": draft.get("vocabulary_sha256"),
        "status": status,
        "studies": len(studies),
        "samples": len(draft["samples"]),
        "table_sha256": digests,
    }, snapshot


def _changed(left, right):
    return sorted(key for key in left.keys() | right.keys() if left.get(key) != right.get(key))


def compare_annotations(archives):
    """Report field, assignment and byte-level differences relative to the first run."""
    if len(archives) < 2:
        raise ValueError("Provide at least two independent checkpoints.")
    baseline, reference = _snapshot(archives[0])
    report = {"runs": [baseline], "differences": [], "matching_tables": {}}
    ids = {baseline["run_id"]}
    for archive in archives[1:]:
        current, rows = _snapshot(archive)
        if current["run_id"] in ids:
            raise ValueError("Each checkpoint must have a distinct run ID.")
        ids.add(current["run_id"])
        if rows.keys() != reference.keys() or any(
            row["source"] != reference[gse]["source"] for gse, row in rows.items()
        ):
            raise ValueError("Different studies or GEO metadata. Repeat annotation on the same inputs.")
        report["runs"].append(current)
        for gse, row in rows.items():
            ref = reference[gse]
            if ref == row:
                continue
            fields = _changed(ref["study"], row["study"])
            changed_labels = _changed(ref["labels"], row["labels"])
            before = ref["annotation"].get("specimens_by_gsm", {})
            after = row["annotation"].get("specimens_by_gsm", {})
            report["differences"].append(
                {
                    "run_id": current["run_id"],
                    "gse": gse,
                    "statuses": [ref["status"], row["status"]],
                    "annotation_fields": _changed(ref["annotation"], row["annotation"]),
                    "study_fields": fields,
                    "study_value_changes": {
                        key: [ref["study"][key], row["study"][key]]
                        for key in fields
                        if key in ref["study"] and key in row["study"]
                    },
                    "manual_review_changed": ref["review"] != row["review"],
                    "annotation_error_changed": ref["error"] != row["error"],
                    "changed_sample_labels": changed_labels,
                    "specimen_changes": {
                        gsm: {
                            field: [before.get(gsm, {}).get(field), after.get(gsm, {}).get(field)]
                            for field in _changed(before.get(gsm, {}), after.get(gsm, {}))
                        }
                        for gsm in _changed(before, after)
                    },
                    "sample_label_changes": {
                        gsm: [ref["labels"].get(gsm), row["labels"].get(gsm)] for gsm in changed_labels
                    },
                    "group_membership_changed": conditions.partition(ref["labels"])
                    != conditions.partition(row["labels"]),
                }
            )
    report["same_catalog_snapshot"] = all(
        run["catalog_sha256"] == baseline["catalog_sha256"] for run in report["runs"]
    )
    report["matching_tables"] = {
        name: all(run["table_sha256"][name] == digest for run in report["runs"])
        for name, digest in baseline["table_sha256"].items()
    }
    return report
