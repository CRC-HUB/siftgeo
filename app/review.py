"""Readable views of a validated draft. Never change the underlying catalog rows."""

from collections import Counter
import json
from math import prod
import re

import streamlit as st

from siftgeo import catalog, review_timing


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


def seconds(value):
    if value is None:
        return "—"
    if 0 < value < 0.01:
        return "<0.01 s"
    if value >= 60:
        minutes, rest = divmod(round(value), 60)
        return f"{minutes} min {rest:02d} s"
    return f"{value:.2f} s"


def render_history(attempts, preview):
    """Pool summaries only in this Streamlit session. Each checkpoint keeps its own attempts."""
    records = st.session_state.setdefault("_review_time_history", {})
    for item in attempts:
        records[item["started"] or item["id"]] = item
    if not records:
        return
    history = list(records.values())
    if attempts:
        latest = attempts[-1]
        text = f"**Review preparation time** · {seconds(latest['elapsed'])}"
        if latest["status"] != "Complete":
            text += f" · {latest['status']}"
        if latest["cached"] is not None:
            if latest.get("local"):
                text += f" · {latest['local']} of {latest['studies']} processed locally"
                if latest["cached"]:
                    text += f" · {latest['cached']} cached"
            else:
                text += f" · {latest['cached']} of {latest['studies']} cached"
            text += f" · {latest['calls']} model call" + ("" if latest["calls"] == 1 else "s")
        st.markdown(text)
        if latest.get("log_unavailable"):
            st.warning("The local timing log could not be updated. This session still has the measurement.")
        with st.expander("Review preparation time breakdown"):
            st.caption(
                f"Catalog lookup {seconds(latest['catalog'])} · Annotation {seconds(latest['annotation'])} · "
                f"Table assembly {seconds(latest['tables'])}"
            )
            timing = (preview or {}).get("timings", {})
            if timing.get("started") == latest["started"] and timing.get("studies"):
                render_timing(timing["studies"])
            if latest["status"] in ("Failed", "Cancelled") and preview:
                st.caption("The tables below are from the previous preparation.")

    with st.expander(f"Review timing history ({len(history)})"):
        if attempts:
            typical = [
                f"{source} {seconds(value)} ({n} run{'s' if n != 1 else ''})"
                for source, n, value in review_timing.typical_times(history, latest)
            ]
            if typical:
                studies = "study" if latest["studies"] == 1 else "studies"
                samples = "sample" if latest["samples"] == 1 else "samples"
                st.markdown(
                    f"**Median for {latest['studies']} {studies} and {latest['samples']} {samples}** · "
                    + " · ".join(typical)
                )
        st.caption(
            "This session and any restored runs. Medians compare completed preparations "
            "with the same model and batch size. Mixed runs are listed separately."
        )
        rows = [
            {
                "Started (UTC)": h["started"][:19].replace("T", " ") if h["started"] else "Earlier draft",
                "Source": h["source"],
                "Total (s)": round(h["elapsed"], 3),
                "Studies": h["studies"],
                "Samples": h["samples"],
                "Local": h.get("local"),
                "Cached": h["cached"],
                "Model calls": h["calls"],
                "Repairs": h["repairs"],
                "Status": h["status"],
                "Model": h["model"],
            }
            for h in reversed(history)
        ]
        st.dataframe(rows, hide_index=True, width="stretch")
        st.download_button(
            "Download review timings (CSV)",
            data=review_timing.history_csv(history),
            file_name="siftgeo_review_timings.csv",
            mime="text/csv",
            on_click="ignore",
        )


def render_timing(details):
    """Distinguish the annotation wall time from overlapping study tasks."""
    rows = []
    for item in details:
        source = "Cached" if item["cached"] else "OpenAI" if item["requests"] else "Local"
        if item.get("local"):
            source = "Local"
        rows.append(
            {
                "Study": item["gse"],
                "Source": source if not item["failed"] else source + " (failed)",
                "Model calls": item["requests"],
                "Seconds": round(item["elapsed"], 3) if item["elapsed"] is not None else None,
            }
        )
    st.caption(
        "Study times can overlap. Cached annotations use no model calls. A citation repair adds one call."
    )
    st.dataframe(rows, hide_index=True, width="stretch")


def render_grouping(preview):
    decisions = preview.get("grouping", {})
    if not decisions:
        return
    if any("annotations" in d for d in decisions.values()):
        st.caption(
            "Replicate flags describe the evidence in GEO. T means documented, F means the records "
            "do not establish that type of replication. Blank fields are unresolved."
        )
    with st.expander("How groups were assigned"):
        for gse in preview["accessions"]:
            decision = decisions.get(gse, {})
            if decision.get("source") == "samples":
                detail = "Sample metadata · " + ", ".join(decision["fields"])
            elif decision.get("source") == "fallback":
                detail = "Study-level check · " + decision["reason"]
            elif decision.get("source") == "invalid":
                detail = decision["reason"]
            else:
                detail = "Full study annotation"
            st.text(f"{gse} · {detail}")
            if decision.get("annotations") or decision.get("model_fields"):
                for name, reason in decision.get("annotations", {}).items():
                    st.text(f"    {name.replace('_', ' ').capitalize()} · {reason}")
                for name, reason in decision.get("model_fields", {}).items():
                    st.text(f"    {name.replace('_', ' ').capitalize()} · Model check · {reason}")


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
