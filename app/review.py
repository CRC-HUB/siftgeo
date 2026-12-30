"""Readable views of a validated draft. Never change the underlying catalog rows."""

from collections import defaultdict
import json
from math import prod
import re

import streamlit as st

from siftgeo import catalog, conditions, replicates


def render_annotation_evidence(preview):
    """Inspect a single model assessment, including studies held for clarification."""
    annotations = preview.get("annotations", {})
    available = [gse for gse, row in annotations.items() if row.get("annotation_evidence")]
    if not available:
        return
    with st.expander("GEO evidence for annotations"):
        gse = st.selectbox("Study evidence", available, index=None, key="annotation_evidence_gse")
        if not gse:
            return
        st.caption(
            "Model assessment before manual edits. A cited sample may represent a whole group. "
            "A sample summary combines fields from GEO sample records."
        )
        rows = []
        for item in annotations[gse]["annotation_evidence"]:
            value = " · ".join(
                f"{key.replace('_', ' ')} = {v if isinstance(v, str) else json.dumps(v, ensure_ascii=False)}"
                for key, v in item["value"].items() if v is not None and v != ""
            )
            for citation in item["citations"] or [{}]:
                rows.append(
                    {
                        "Annotation": item["annotation"].replace("_", " ").capitalize(),
                        "Assessment": value or "No assessment",
                        "Source": citation.get("source", "No citation"),
                        "Cited record": citation.get("gsm") or (gse if citation.get("source") == "GEO series" else ""),
                        "Field": citation.get("field", ""),
                        "Quotation": citation.get("quote", ""),
                        "Assigned samples": ", ".join(item["assigned_gsms"]),
                    }
                )
        st.dataframe(rows, hide_index=True, width="stretch")


def study_reason(reason):
    """Translate internal claim paths for display only, retaining the model's explanation."""
    def describe(match):
        field, index, support = match.groups()
        name = field.removesuffix("_groups").replace("_", " ")
        if index is not None:
            name += f" group {int(index) + 1}"
        problem = "Insufficient evidence" if support == "insufficient" else "Conflicting evidence"
        return f"{problem} for {name}. "

    return re.sub(r"\b([a-z_]+)(?:\[(\d+)\])? \((insufficient|contradicted)\):\s*", describe, reason)


def correction_summary(repair, final):
    """Describe one request separately from the study's latest outcome."""
    issues = repair["issues"]
    corrected = repair["outcome"] == "Corrected"
    kinds = {"assignment" if issue.get("source_field") == "gsm" else "citation" for issue in issues}
    label = repair["outcome"]
    if corrected:
        if len(kinds) > 1:
            label = "Citations and assignments corrected"
        elif kinds == {"assignment"}:
            label = "Sample assignment corrected" if len(issues) == 1 else "Sample assignments corrected"
        else:
            label = "Citation corrected" if len(issues) == 1 else "Citations corrected"

    details = []
    for issue in issues:
        field = re.split(r"[.\[]", issue["path"], maxsplit=1)[0]
        subject = "Condition groups" if field == "axes" else field.replace("_", " ").capitalize()
        if issue["reason"] == "No citation from a sample in this group":
            group = {
                "intervention_groups": "the intervention group",
                "specimen_groups": "the specimen group",
                "axes": "the condition group",
            }.get(field, "the group")
            if corrected:
                details.append(f"SiftGeo added and verified a missing GEO citation from a sample in {group}.")
            else:
                details.append(f"A citation from a sample in {group} was missing.")
        else:
            details.append(f"{subject} — {issue['reason'].rstrip('.')}.")
    status = final["outcome"]
    if status == "In tables":
        if final.get("reason", "").startswith("Provisional ("):
            details.append("Confirm the provisional conditions in Review tables.")
        elif corrected:
            details.append("No further action is needed for this correction.")
    elif final.get("reason"):
        details.append(study_reason(final["reason"]))
    return {
        "Study": repair["gse"],
        "Correction": label,
        "Final study status": status,
        "Time (s)": round(repair["seconds"], 2),
        "Details": " ".join(dict.fromkeys(details)),
    }


def render_citation_repairs(history, outcomes):
    """Keep internal paths in the checkpoint and count each request once."""
    final = {row["gse"]: row for row in outcomes}
    rows = [
        correction_summary(repair, final.get(repair["gse"], {"outcome": "Unavailable"}))
        for item in history
        for repair in item.get("citation_repairs", [])
    ]
    if not rows:
        return
    with st.expander(f"Review corrections ({len(rows)})"):
        event = st.dataframe(
            rows, hide_index=True, width="stretch", on_select="rerun", selection_mode="single-row",
            column_order=["Study", "Correction", "Final study status", "Time (s)"],
            column_config={"Time (s)": st.column_config.NumberColumn(format="%.2f")},
        )
        selected = event.selection.rows
        if len(rows) > 1 and not selected:
            st.caption("Select a correction to see what changed and why the study has its current status.")
        else:
            row = rows[selected[0] if selected else 0]
            st.text(row["Details"])


def _short_value(field, value):
    """Keep qualifiers in the legend and restore them in-line if needed to distinguish groups."""
    if field.casefold() == "polysome fraction":
        return re.sub(r"\s+\([^()]+\)$", "", value)
    if field.casefold() != "treatment":
        return value
    short = re.sub(r"\s+\([^()]+\)$", "", value)
    short = re.sub(r",\s*\d+(?:\.\d+)?\s*(?:h|hr|hours?|min|days?)$", "", short, flags=re.I)
    short = re.sub(r"^\d+(?:\.\d+)?\s*(?:[pnuµμm]?M|mg/mL|µg/mL)\s+", "", short)
    return re.sub(r"^(\S+) vehicle$", r"\1", short, flags=re.I) or value


def factor_groups(labels):
    """Split named factors only when every condition has the same unambiguous structure."""
    parsed = conditions.named_factors(labels)
    if not parsed or "Samples" in parsed[0]:
        return None
    fields = tuple(parsed[0])

    aliases = {}
    notes = []
    for field in fields:
        values = dict.fromkeys(row[field] for row in parsed)
        short = {value: _short_value(field, value) for value in values}
        if len({v.casefold() for v in short.values()}) != len(short):
            short = {v: v for v in values}
        aliases[field] = short
        notes.extend(f"{v} = {k}" for k, v in short.items() if k != v)
    rows = [{field: aliases[field][value] for field, value in row.items()} for row in parsed]
    names = [" · ".join(row.values()) for row in rows]
    if len(set(names)) != len(labels):
        return None
    # Multiplication implies every combination exists. Never imply an unobserved arm.
    summary = "  |  ".join(names)
    if prod(len(values) for values in aliases.values()) == len(labels):
        summary = " × ".join("(" + ", ".join(values.values()) + ")" for values in aliases.values())
    return dict(summary=summary, labels=dict(zip(labels, names)), rows=rows, notes=notes)


def experiment_groups(labels, annotation):
    """Keep independent conditions separate, even when controls share a name."""
    if annotation.get("condition_status") != "resolved":
        return None
    experiments = defaultdict(list)
    for item in annotation.get("factor_plan", []):
        if item["role"] == "primary" and (name := item.get("experiment", "").strip()):
            experiments[name].append(item["name"])
    if len(experiments) < 2:
        return None
    rows = []
    for label in labels:
        matches = [name for name in experiments if label.startswith(name + " — ")]
        if not matches:
            return None
        name = max(matches, key=len)
        rows.append(
            {
                "Experiment": name,
                "Factors": ", ".join(experiments[name]),
                "Condition": label.removeprefix(name + " — "),
            }
        )
    return dict(
        summary="  |  ".join(labels),
        labels={v: v for v in labels},
        rows=rows,
        notes=[],
        experiments=len(experiments),
    )


def display_rows(studies, samples, groups):
    """Use compact labels consistently, including study-specific labels of shared GSMs."""
    study_rows = []
    for study in studies:
        info = groups.get(study["gse"])
        summary = info["summary"] if info else " · ".join(json.loads(study["conditions"]))
        if info and study.get("samples_per_group") and len(set(json.loads(study["samples_per_group"]))) > 1:
            # A product shorthand does not specify the order of unequal group sizes.
            summary = "  |  ".join(info["labels"].values())
        study_rows.append(dict(study, conditions=summary))

    def short(gse, label):
        return groups[gse]["labels"].get(label, label) if gse in groups else label

    if not groups:
        return study_rows, samples
    sample_rows = []
    for sample in samples:
        ids = json.loads(sample["gse_ids"])
        label = sample["condition"]
        if len(ids) == 1:
            label = short(ids[0], label)
        elif any(g in groups for g in ids):
            mapping = json.loads(label or "{}")
            label = json.dumps({g: short(g, v) for g, v in mapping.items()}, ensure_ascii=False)
        sample_rows.append(dict(sample, condition=label))
    return study_rows, sample_rows


def _review_columns(rows):
    profile = {}
    if "specimen_types" in rows[0]:
        profile = {
            "specimen_types": st.column_config.TextColumn(
                "Specimens",
                help="Material profiled across all samples. Unresolved indicates missing or conflicting evidence.",
            ),
            "n_specimen_types": st.column_config.NumberColumn(
                "Types", help="Distinct specimen types identified, excluding unresolved samples."
            ),
            "multiple_specimen_types": st.column_config.TextColumn(
                "Multiple types",
                help="Yes means at least two types were identified. No requires all samples to share one known type.",
            ),
            "anatomical_sites": "Collection sites",
            "experimental_models": "Models",
            **({"cell_compartments": "Cell compartments"} if "cell_compartments" in rows[0] else {}),
        }
    elif "specimen_type" in rows[0]:
        profile = {
            "specimen_type": "Specimen",
            "anatomical_site": "Collection site",
            "experimental_model": "Model",
            **({"cell_compartment": "Cell compartment"} if "cell_compartment" in rows[0] else {}),
            "biological_material": "Reported material",
        }
    if "treatment_status" not in rows[0]:
        return profile
    return {
        **profile,
        "intervention_type": st.column_config.TextColumn(
            "Intervention type",
            help="Gene perturbation covers changes to DNA or gene expression. The Method column "
            "distinguishes knockout, knockdown, overexpression and other methods. "
            "Treatment status is recorded separately. "
            "No intervention means the comparison has no experimental manipulation. "
            "Unknown means the available evidence is insufficient.",
        ),
        "intervention_method": st.column_config.TextColumn("Method"),
        "intervention_target": st.column_config.TextColumn(
            "Target, agent or marker",
            help="Reported gene targets, agents, sorting markers and reporters. See individual samples for each comparison.",
        ),
        "treatment_status": st.column_config.TextColumn(
            "Treatment status",
            help="Present means a treatment was documented. Absent requires explicit "
            "evidence of no treatment. Not reported means information is missing. Unclear means the evidence "
            "is ambiguous or conflicting. Gene perturbation alone does not establish treatment.",
        ),
        "treatment_type": st.column_config.TextColumn("Treatment type"),
    }


def _display_exposure(row):
    if "treatment_status" not in row:
        return row
    shown = {k: v for k, v in row.items() if k != "contain_treatment"}
    for key in ("treatment_status", "treatment_type"):
        value = shown[key]
        if value.startswith("{"):
            continue
        if key == "treatment_type" and value in ("none_reported", "not_reported"):
            shown[key] = "Unspecified" if row["treatment_status"] == "present" else ""
        else:
            shown[key] = "; ".join(part.replace("_", " ").capitalize() for part in value.split("; "))
    return shown


def _with_group_sizes(studies, samples):
    """Compute missing counts for old drafts, leaving their archived exports intact."""
    if all(row.get("samples_per_group") for row in studies):
        return studies
    assignments = defaultdict(dict)
    for link in catalog.memberships(studies, samples, subset=True):
        assignments[link["gse"]][link["gsm"]] = link["condition"]
    return [
        dict(
            row,
            samples_per_group=conditions.samples_per_group(
                json.loads(row["conditions"]), assignments[row["gse"]]
            ),
        )
        for row in studies
    ]


@st.fragment
def render_tables(preview, hidden):
    samples = preview["samples"]
    studies = _with_group_sizes(preview["studies"], samples)
    groups = {}
    for row in studies:
        labels = json.loads(row["conditions"])
        annotation = preview.get("annotations", {}).get(row["gse"], {})
        if details := experiment_groups(labels, annotation) or factor_groups(labels):
            groups[row["gse"]] = details
    full = bool(groups) and st.toggle(
        "Show full condition labels",
        value=False,
        key="review_full_conditions",
        help="Switch between short labels and the full text in the saved study and sample tables.",
    )
    shown, sample_rows = (studies, samples) if full else display_rows(studies, samples, groups)
    studies_tab, samples_tab = st.tabs(["Studies", "Samples"])
    with studies_tab:
        study_rows = [_display_exposure({k: v for k, v in row.items() if k not in hidden}) for row in shown]
        for row, original in zip(study_rows, studies, strict=True):
            if "n_of_factors" not in row:
                # Display older drafts without mutating the saved rows or their exports.
                row["n_of_factors"] = conditions.label_factor_count(json.loads(original["conditions"]))
            if "multiple_specimen_types" in row:
                row.pop("sample_types", None)
                row["multiple_specimen_types"] = {True: "Yes", False: "No", None: "Unresolved"}[
                    row["multiple_specimen_types"]
                ]
            row["samples_per_group"] = ", ".join(map(str, json.loads(original["samples_per_group"])))
            annotation = preview.get("annotations", {}).get(row["gse"], {})
            details = replicates.review_details(annotation)
            row.update(replicates.review_values(row, details, preview.get("replicate_version")))
        replication = {
            "biological_replicates": st.column_config.TextColumn(
                "Biological replicates",
                help="Independent biological units measured separately within a condition. "
                "Yes requires documented replication. No requires explicit absence. "
                "Unknown means evidence is missing, incomplete or conflicting.",
            ),
            "technical_replicates": st.column_config.TextColumn(
                "Technical replicates",
                help="Repeated measurements of the same biological material under the same condition. "
                "Yes requires documented replication. No requires explicit absence. "
                "Unknown means evidence is missing, incomplete or conflicting.",
            ),
            "biological_pooling": st.column_config.TextColumn(
                "RNA pooling",
                help="RNA combined before library preparation. Each pool contributes "
                "one biological observation, regardless of how many samples went into it.",
            ),
        }
        columns = {k: v for k, v in replication.items() if k in study_rows[0]}
        columns.update(_review_columns(study_rows))
        leading = ["gse", "n_of_conditions", "n_of_factors", "conditions", "samples_per_group", *columns]
        st.dataframe(
            study_rows,
            hide_index=True,
            width="stretch",
            column_order=leading + [k for k in study_rows[0] if k not in leading],
            column_config={
                "gse": "Study",
                "n_of_conditions": "Groups",
                "n_of_factors": st.column_config.NumberColumn(
                    "Factors",
                    format="%d",
                    help="Primary factors defining the groups. Other roles are in the checkpoint’s factors.csv. Genotype and treatment "
                    "count as two factors even if some combinations are missing. A shared condition has zero.",
                ),
                "conditions": st.column_config.TextColumn("Conditions", width="large"),
                "samples_per_group": st.column_config.TextColumn(
                    "Samples per group",
                    help="GEO samples (GSMs) in condition order. For crossed factors, see the breakdown below. "
                    "These counts do not establish biological independence.",
                ),
                **columns,
            },
        )
        for row in study_rows:
            gse = row["gse"]
            # Historical checkpoints can contain publication context. Never fetch it.
            source = preview.get("replicate_sources", {}).get(gse)
            pairs = preview.get("possible_pairs", {}).get(gse)
            if pairs:
                message = f"{gse} · Sample labels suggest {len(pairs)} tumor–normal pairs."
                if source and source.get("reported_pairs"):
                    message += f" The publication reports {source['reported_pairs']} pairs."
                st.warning(message + " Verify patient IDs before paired analysis.")
            if source:
                st.caption(f"{gse} · [Publication from earlier run]({source['url']}) · {source['excerpt']}")
            if pairs:
                with st.expander(f"Check possible pairs for {gse}"):
                    st.caption(
                        "These matches use sample titles and tissue labels. No patient IDs were assigned."
                    )
                    st.dataframe(
                        list(pairs.values()),
                        hide_index=True,
                        width="stretch",
                        column_config={"normal": "Normal sample", "tumor": "Tumor sample"},
                    )
        if groups:
            gse = (
                next(iter(groups)) if len(groups) == 1 else st.selectbox("Condition breakdown", list(groups))
            )
            info = groups[gse]
            study = next(row for row in studies if row["gse"] == gse)
            sizes = json.loads(study["samples_per_group"])
            experiments = f" · {info['experiments']} experiments" if "experiments" in info else ""
            st.markdown(f"**{gse}**{experiments} · {len(info['rows'])} conditions · {sum(sizes)} samples")
            st.dataframe(
                [dict(row, Samples=size) for row, size in zip(info["rows"], sizes, strict=True)],
                hide_index=True,
                width="stretch",
            )
            for note in info["notes"]:
                st.caption(note)
    with samples_tab:
        sample_rows = [_display_exposure(row) for row in sample_rows]
        columns = _review_columns(sample_rows)
        leading = ["gsm", "condition", *columns]
        st.dataframe(
            sample_rows,
            hide_index=True,
            width="stretch",
            column_order=leading + [k for k in sample_rows[0] if k not in leading],
            column_config={"condition": st.column_config.TextColumn("Condition", width="medium"), **columns},
        )
