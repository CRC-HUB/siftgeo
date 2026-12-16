"""Streamlit controls for a session-owned SiftGeo operation."""

import streamlit as st

from siftgeo import runs
from siftgeo.execution import Job

JOB = "_active_workflow_job"


def start(operation):
    if JOB in st.session_state:
        return
    st.session_state["saved_workspace_inputs"] = {
        k: v
        for k, v in st.session_state.items()
        if k.startswith("search_") or k in ("crc_relevance_limit", "reviewer", "show_crc_screening_rationale")
    }
    st.session_state["visited_workflow_guide"] = True

    def execute(job):
        discovery, state = operation(job)
        return discovery, state, runs.save(discovery, state)

    st.session_state[JOB] = Job(execute)
    st.rerun()


@st.fragment(run_every=1.5)
def _monitor(job):
    if job.future.done():
        st.rerun()
    message, candidates = job.snapshot()
    st.subheader("Background work")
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
        st.info("Finishing requests already in progress and saving completed studies.")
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
        discovery, state, path = job.future.result()
    except Exception as error:
        st.error(f"Background work stopped. {error}")
        return False
    st.session_state[discovery_key] = discovery
    if state:
        st.session_state[screening_key] = state
    st.session_state["checkpoint_path"] = path
    for warning in job.warnings:
        st.warning(warning)
    if job.cancel.is_set():
        st.info("Work stopped. Completed studies were saved to the private checkpoint.")
    return False
