"""Readable views of a validated draft. Never change the underlying catalog rows."""

from collections import Counter
import json
from math import prod
import re

import streamlit as st

from siftgeo import catalog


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


def render_timing(details):
    """Distinguish the annotation wall time from overlapping study tasks."""
    rows = []
    for item in details:
        source = "Cached" if item["cached"] else "OpenAI" if item["requests"] else "Local"
        rows.append(
            {
                "Study": item["gse"],
                "Source": source if not item["failed"] else source + " (failed)",
                "Model calls": item["requests"],
                "Seconds": round(item["elapsed"], 2),
            }
        )
    st.caption(
        "Study times can overlap. Cached annotations use no model calls. A citation repair adds one call."
    )
    st.dataframe(rows, hide_index=True, width="stretch")


@st.fragment
def render_tables(preview, hidden):
    studies, samples = preview["studies"], preview["samples"]
    groups = {}
    for row in studies:
        if details := factor_groups(json.loads(row["conditions"])):
            groups[row["gse"]] = details
    full = bool(groups) and st.toggle(
        "Show full condition labels",
        key="review_full_conditions",
        help="Switch between short labels and the full text in the saved study and sample tables.",
    )
    shown, sample_rows = (studies, samples) if full else display_rows(studies, samples, groups)
    studies_tab, samples_tab = st.tabs(["Studies", "Samples"])
    with studies_tab:
        study_rows = [{k: v for k, v in row.items() if k not in hidden} for row in shown]
        leading = ["gse", "n_of_conditions", "conditions"]
        st.dataframe(
            study_rows,
            hide_index=True,
            width="stretch",
            column_order=leading + [k for k in study_rows[0] if k not in leading],
            column_config={
                "gse": "Study",
                "n_of_conditions": "Groups",
                "conditions": st.column_config.TextColumn("Conditions", width="large"),
            },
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
        st.dataframe(
            sample_rows,
            hide_index=True,
            width="stretch",
            column_order=["gsm", "condition", *(k for k in sample_rows[0] if k not in ("gsm", "condition"))],
            column_config={"condition": st.column_config.TextColumn("Condition", width="medium")},
        )
