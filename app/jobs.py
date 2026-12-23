"""Streamlit controls for a session-owned SiftGeo operation."""

from time import perf_counter

import streamlit as st

from siftgeo import runs
from siftgeo.execution import Job

JOB = "_active_workflow_job"


def save_inputs():
    """Keep the editable controls when Streamlit discards another page's widgets."""
    st.session_state["saved_workspace_inputs"] = {
        k: v
        for k, v in st.session_state.items()
        if k.startswith("search_")
        or k
        in (
            "study_source",
            "audit_gse_input",
            "crc_relevance_limit",
            "crc_check_raw_counts",
            "crc_auto_review",
            "reviewer",
            "show_crc_screening_rationale",
        )
    }


def restore_inputs():
    for key, value in st.session_state.get("saved_workspace_inputs", {}).items():
        if key not in st.session_state:
            st.session_state[key] = value


def start(operation, *, defer_checkpoint=False, cancel=None):
    if JOB in st.session_state:
        return
    save_inputs()

    def execute(job):
        discovery, state = operation(job)
        # A screen saves its final timing once the app queues the outcome chart.
        return discovery, state, None if defer_checkpoint else runs.download_bytes(discovery, state)

    st.session_state[JOB] = Job(execute, cancel=cancel)
    st.rerun()


@st.fragment(run_every=1.5)
def _monitor(job):
    if job.future.done():
        st.rerun()
    message, candidates = job.snapshot()
    st.subheader(f"Background work · {perf_counter() - job.started:.0f} s elapsed")
    st.write(message)
    if candidates:
        st.dataframe({"gse": candidates}, hide_index=True, width="stretch")
        st.download_button(
            "Download candidate list",
            "gse\n" + "\n".join(candidates) + "\n",
            "geo_new_candidates.csv",
            "text/csv",
            on_click="ignore",
        )
    if st.button("Cancel after current requests", key="cancel_job", disabled=job.cancel.is_set()):
        job.cancel.set()
    if job.cancel.is_set():
        st.info("Finishing requests already in progress. Completed studies stay in this session.")
    st.button("Refresh progress", key="refresh_job")


def active(discovery_key, screening_key):
    job = st.session_state.get(JOB)
    if job is None:
        return False
    if not job.future.done():
        _monitor(job)
        return True
    del st.session_state[JOB]
    try:
        discovery, state, checkpoint = job.future.result()
    except Exception as error:
        st.error(f"Background work stopped. {error}")
        return False
    st.session_state[discovery_key] = discovery
    if state:
        st.session_state[screening_key] = state
    st.session_state["checkpoint_bytes"] = checkpoint
    for warning in job.warnings:
        st.warning(warning)
    if job.cancel.is_set():
        st.info("Work stopped. Completed studies are available in this session and its optional download.")
    return False
