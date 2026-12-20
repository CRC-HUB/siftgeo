"""Readable views of a validated draft. Never change the underlying catalog rows."""

from collections import Counter
import json
from math import prod
import re

import streamlit as st

from siftgeo import catalog, replicates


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
    if not labels:
        return None
    parsed = []
    for label in labels:
        parts = [part.partition(": ") for part in label.split(" + ")]
        if len(parts) < 2 or any(not name or not value for name, _, value in parts):
            return None
        fields = tuple(name for name, _, _ in parts)
        if len(set(fields)) != len(fields) or "Samples" in fields or (parsed and fields != tuple(parsed[0])):
            return None
        parsed.append({name: value for name, _, value in parts})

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


def display_rows(studies, samples, groups):
    """Use compact labels consistently, including study-specific labels of shared GSMs."""
    study_rows = []
    for study in studies:
        info = groups.get(study["gse"])
        summary = info["summary"] if info else " · ".join(json.loads(study["conditions"]))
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
    if "treatment_status" not in rows[0]:
        return {}
    return {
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


@st.fragment
def render_tables(preview, hidden):
    studies, samples = preview["studies"], preview["samples"]
    groups = {}
    for row in studies:
        if details := factor_groups(json.loads(row["conditions"])):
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
        for row in study_rows:
            for key in replicates.FIELDS:
                if key in row:
                    row[key] = replicates.display(row[key], preview.get("replicate_version"))
        columns = _review_columns(study_rows)
        leading = ["gse", "n_of_conditions", "conditions", *columns]
        st.dataframe(
            study_rows,
            hide_index=True,
            width="stretch",
            column_order=leading + [k for k in study_rows[0] if k not in leading],
            column_config={
                "gse": "Study",
                "n_of_conditions": "Groups",
                "conditions": st.column_config.TextColumn("Conditions", width="large"),
                **columns,
                **{
                    key: st.column_config.TextColumn(
                        key.replace("_", " ").capitalize(),
                        help="Yes means documented. No requires explicit evidence of absence. "
                        "Unknown means the sources are insufficient or conflicting.",
                    )
                    for key in ("technical_replicates", "biological_replicates")
                    if key in study_rows[0]
                },
            },
        )
        for row in study_rows:
            gse = row["gse"]
            source = preview.get("replicate_sources", {}).get(gse)
            pairs = preview.get("possible_pairs", {}).get(gse)
            if pairs:
                message = f"{gse} · Sample labels suggest {len(pairs)} tumor–normal pairs."
                if source and source.get("reported_pairs"):
                    message += f" The publication reports {source['reported_pairs']} pairs."
                st.warning(message + " Verify patient IDs before paired analysis.")
            if source:
                st.caption(f"{gse} · [Replication evidence]({source['url']}) · {source['excerpt']}")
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
            counts = Counter(
                row["condition"]
                for row in catalog.memberships(studies, samples, subset=True)
                if row["gse"] == gse
            )
            st.markdown(f"**{gse}** · {len(info['rows'])} conditions · {sum(counts.values())} samples")
            st.dataframe(
                [dict(row, Samples=counts[label]) for label, row in zip(info["labels"], info["rows"])],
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
