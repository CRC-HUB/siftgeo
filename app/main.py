"""SiftGeo: accession discovery and study eligibility screening."""

import csv
import os
import zipfile
from http.client import HTTPException
from io import StringIO
import json
from pathlib import Path
import sys
from threading import Event
from time import perf_counter, time

import pandas as pd
import streamlit as st
import yaml


APP_ROOT = Path(__file__).resolve().parent
REPO_ROOT = APP_ROOT.parent
sys.path.insert(0, str(REPO_ROOT / "scripts" / "api_scripts"))
import fetch_geo_data as geo  # noqa: E402
import llm_crc_relevance as relevance  # noqa: E402
import supabase_catalog  # noqa: E402
import supp_file_checker  # noqa: E402
import metadata_cache  # noqa: E402
from siftgeo import workflow, runs, screening, review_timing, interventions, specimens, catalog, factors  # noqa: E402
from siftgeo.workflow import effective_screening_row  # noqa: E402
from siftgeo.clients import AtlasRepository, OpenAIClient  # noqa: E402
from siftgeo.execution import STUDY_WORKERS, session_storage  # noqa: E402
from siftgeo.cache import CacheRepository, COUNT_CACHE_MAX_AGE  # noqa: E402, F401
from siftgeo.policy import library_match  # noqa: E402
from . import landing, jobs, review  # noqa: E402
from .search_progress import SearchProgress  # noqa: E402
from .screening_results import (  # noqa: E402
    RUN_SELECTION, SELECTION_NAME, current_preview, filter_outcome, outcome_chart, run_chart,
    run_outcomes, selected_outcome,
)
from fetch_geo_data import (  # noqa: E402
    DEFAULT_SEARCH_CONFIG,
    GEO_LIBRARY_SOURCES,
    build_search_query,
    resolve_library_filter,
    validate_search_config,
)


# NCBI's public GEO Series types: https://www.ncbi.nlm.nih.gov/geo/summary/
# The discovery script accepts one Series type per search.
GEO_SERIES_TYPES = (
    "Expression profiling by high throughput sequencing",
    "Expression profiling by array",
    "Expression profiling by genome tiling array",
    "Expression profiling by SAGE",
    "Expression profiling by MPSS",
    "Expression profiling by RT-PCR",
    "Expression profiling by SNP array",
    "Genome variation profiling by array",
    "Genome variation profiling by genome tiling array",
    "Genome variation profiling by high throughput sequencing",
    "Genome variation profiling by SNP array",
    "Genome binding/occupancy profiling by array",
    "Genome binding/occupancy profiling by genome tiling array",
    "Genome binding/occupancy profiling by high throughput sequencing",
    "Genome binding/occupancy profiling by SNP array",
    "Methylation profiling by array",
    "Methylation profiling by genome tiling array",
    "Methylation profiling by high throughput sequencing",
    "Methylation profiling by SNP array",
    "Protein profiling by protein array",
    "Protein profiling by Mass Spec",
    "SNP genotyping by SNP array",
    "Non-coding RNA profiling by array",
    "Non-coding RNA profiling by genome tiling array",
    "Non-coding RNA profiling by high throughput sequencing",
    "Third-party reanalysis",
    "Other",
)
NATIVE_STRATEGIES = geo.GEO_REPORTED_STRATEGIES
STRATEGY_KEY = "search_strategy_native"
STRATEGY_RECOMMENDATIONS = Path(__file__).resolve().with_name("library_strategy_recommendations.yaml")
SHOW_ALL_STRATEGIES_KEY = "search_show_all_strategies"
DEFAULT_LIMIT = 10
DISCOVERY_RESULT_KEY = "discovery_result"
DISCOVERY_ERROR_KEY = "discovery_error"
RELEVANCE_RESULT_KEY = "crc_relevance_results"
RELEVANCE_LIMIT_KEY = "crc_relevance_limit"
CHECK_COUNTS_KEY = "crc_check_raw_counts"
AUTO_REVIEW_KEY = "crc_auto_review"
STUDY_SOURCES = {"search": "GEO search", "list": "GSE list", "atlas": "CRC Atlas cohort"}
OTHER_SCREEN_KEY = "crc_other_screen"
RELEVANCE_WORKERS = STUDY_WORKERS


def discovery_geo_records(gse, _pace):
    """Read only the Series and Sample attributes retained for this search session."""
    return workflow.read_geo_records(geo, gse, _pace)


def study_library_match(records, filters):
    return library_match(records, filters, geo.field_values, geo.EXPORT_FIELDS, geo.MISSING_MATERIAL)


def discover_candidates(query, *, limit=DEFAULT_LIMIT, library_sources=(), library_strategies=(),
                        on_progress=None, on_candidates=None, defer_overlap=False, run_options=None, cancel=None,
                        manual_accessions=(), manual_only=False):
    return workflow.discover(query, geo=geo, atlas=AtlasRepository(supabase_catalog),
        read_records=discovery_geo_records, populate=metadata_cache.populate, complete=completed_studies,
        limit=limit, library_sources=library_sources, library_strategies=library_strategies,
        workers=RELEVANCE_WORKERS, on_progress=on_progress, on_candidates=on_candidates,
        defer_overlap=defer_overlap, run_options=run_options, cancel=cancel,
        manual_accessions=manual_accessions, manual_only=manual_only)


def read_overlap_counts(result, candidate_count):
    """Count candidate studies, rather than study pairs or comparison failures."""
    missing = candidate_count - result['candidate_verified']
    overlapping = (len({pair['gse'] for pair in result['pairs'] if pair['scope'] == 'CRC Atlas'})
                   if result['cohort_available'] else None)
    return missing, overlapping


def retrieval_controls(discovery):
    pending = discovery.get("pending_stage")
    status = discovery.get("overlap_status")
    if pending:
        st.warning("Discovery paused. Continue retrieval before screening. Completed records will be reused.")
        label = "Continue discovery"
    elif status == "awaiting_screening":
        if discovery.get("defer_overlap"):
            st.info("Read overlap can be checked for included studies after screening.")
        else:
            st.info("SRA overlap will be checked automatically for included studies after screening.")
        label = "Check all candidates now"
    elif status == "pending":
        if discovery.get("overlap_scope") == "eligible":
            st.caption("Check read overlap to enable final exports.")
        else:
            st.info("Screen first to check only included studies, or check all candidates now.")
        label = "Check read overlap"
    elif status in ("failed", "unavailable") or any(v.get("reason") for v in discovery.get("sra_lookup", {}).values()):
        label = "Retry read overlap"
    else:
        return
    if st.button(label, key="finish_retrieval"):
        state = st.session_state.get(RELEVANCE_RESULT_KEY, {})
        def finish(job=None):
            if job:
                job.update("Retrieving missing records" if pending else "Checking read overlap")
            found = workflow.finish_retrieval(discovery, state, geo=geo, atlas=AtlasRepository(supabase_catalog),
                read_records=discovery_geo_records, cache=metadata_cache, cancel=job.cancel if job else None)
            return found, state
        if st.session_state.get("search_background"):
            jobs.start(finish)
        try:
            with st.spinner(label):
                st.session_state[DISCOVERY_RESULT_KEY], _ = finish()
            checkpoint(state)
            st.rerun()
        except (OSError, HTTPException, ValueError, KeyError, TypeError) as error:
            st.error(f"Retrieval could not finish. {error}")


def render_read_overlap(discovery):
    result = discovery.get('read_overlap')
    if result is None:
        return
    total = len(discovery.get('overlap_candidates', discovery['candidates']))
    scope = 'included' if discovery.get('overlap_scope') == 'eligible' else 'new'
    missing, overlapping = read_overlap_counts(result, total)
    with st.container(key='read_overlap_panel'):
        section_header('Sequencing read overlap')
        first, second = st.columns(2)
        first.metric('New studies with missing ReadHash', f'{missing:,}',
                     help='Studies with at least one missing or unverifiable sample or run ReadHash.')
        second.metric('New studies overlapping CRC Atlas', f'{overlapping:,}' if overlapping is not None else 'Unavailable',
                      help='Distinct new studies sharing at least one exact, nonempty SRA ReadHash with a saved study.')
        st.caption(f'Among {total:,} {scope} studies. A study can count in both categories. '
                   'Overlap is based on available exact run hashes, not individual reads.')
        if overlapping is None:
            if discovery.get('overlap_status') == 'failed':
                st.warning("The Atlas read failed. Retry to complete the comparison.")
            else:
                st.info("The Atlas SRA index is unavailable. Atlas overlap remains unknown.")
        else:
            st.caption(f"Atlas metadata coverage: {result['cohort_verified']:,}/{result['cohort_studies']:,} studies fully verified. "
                       'Zero detected matches does not guarantee that missing hashes do not overlap.')


def render_discovery_results(result):
    with st.expander(f"Matching studies · {len(result['candidates']):,} new", key="discovery_results_panel"):
        found, skipped = st.columns(2)
        found.metric("New studies found", f"{len(result['candidates']):,}")
        skipped.metric("Saved studies skipped", f"{len(result['excluded']):,}")
        if filtered := result.get('library_skipped'):
            st.caption(f"Library filters skipped {filtered['mismatch']:,} studies with nonmatching values "
                       f"and {filtered['unverified']:,} with incomplete sample metadata.")
        if result["candidates"]:
            manual = set(result.get("manual_accessions", ())).intersection(result["candidates"])
            if manual:
                st.caption("Added by accession · " + ", ".join(g for g in result["candidates"] if g in manual))
            else:
                st.caption(f"{len(result['candidates']):,} of {result['limit']:,} requested")
            st.dataframe({"gse": result["candidates"]}, hide_index=True, width="stretch", height="auto")
            st.download_button("Download new accessions (CSV)",
                               data="gse\n" + "\n".join(result["candidates"]) + "\n",
                               file_name="geo_new_candidates.csv", mime="text/csv",
                               icon=":material/download:", on_click="ignore")
        else:
            st.info("No new GSE accessions matched the selected query.")
        if result["excluded"]:
            with st.expander("View saved accessions skipped during this search"):
                st.dataframe({"gse": result["excluded"]}, hide_index=True, width="stretch", height=250)


def clear_relevance_state():
    st.session_state.pop("condition_research", None)
    for key in (RELEVANCE_RESULT_KEY, RELEVANCE_LIMIT_KEY, CHECK_COUNTS_KEY, AUTO_REVIEW_KEY, OTHER_SCREEN_KEY):
        st.session_state.pop(key, None)


def screen_raw_counts(gse, pace, *, series=None, records=None, review_preview=None):
    return CacheRepository(supp_file_checker, relevance, clock=time).verify(
        gse, pace, series=series, records=records, review_preview=review_preview)


def completed_studies(items, process, stop):
    return workflow.completed_studies(items, process, stop, RELEVANCE_WORKERS)


def checkpoint(state):
    discovery = st.session_state.get(DISCOVERY_RESULT_KEY)
    if discovery and "run" in discovery:
        st.session_state.pop("checkpoint_bytes", None)
        try:
            st.session_state["checkpoint_bytes"] = runs.download_bytes(discovery, state)
        except (ValueError, TypeError, KeyError, OSError, csv.Error) as error:
            st.warning(f"Checkpoint download could not be prepared. Keep this session open. {error}")


def start_screen_timer(selected=None):
    # Capture the exact batch at click time, before switching pages or setting up the model.
    if selected is None:
        st.session_state["_retry_click"] = perf_counter()
    else:
        batch = selected[:st.session_state[RELEVANCE_LIMIT_KEY]]
        st.session_state["_launch_screen"] = (
            perf_counter(), batch, st.session_state[AUTO_REVIEW_KEY], st.session_state[CHECK_COUNTS_KEY]
        )


def screen_relevance_candidates(selected, classifier, state, *, library_strategies=(), library_sources=(),
                                discovery=None, requested_at=None, auto_review=False):
    if state.get("model") and state["model"] != classifier.model:
        st.error("The screening model changed. Restore the previous GEO_LLM_MODEL or start a new run.")
        return
    overlap_message = "Eligibility checks finished. Checking sequencing read overlap…"
    def execute(report, on_overlap, cancel=None):
        cancel = cancel or Event()
        with screening.automatic_review(state, enabled=auto_review and requested_at is not None,
                                        geo=geo, catalog=supabase_catalog, cancel=cancel,
                                        workers=RELEVANCE_WORKERS, requested_at=requested_at) as on_accepted:
            screening.screen(selected, classifier, state, geo=geo, relevance=relevance,
                             discovery_geo_records=discovery_geo_records, screen_raw_counts=screen_raw_counts,
                             library_strategies=library_strategies, library_sources=library_sources,
                             discovery=discovery, completed_studies=completed_studies, report=report,
                             refresh=metadata_cache.refresh_overlap, cancel=cancel, on_overlap=on_overlap,
                             on_accepted=on_accepted)
        if requested_at is not None:
            state["batches"][-1]["auto_review"] = auto_review
            state["_outcomes_requested_at"] = requested_at
            if cancel is not None and cancel.is_set():
                state["batches"][-1]["interrupted"] = True
        return discovery, state

    if discovery and st.session_state.get("search_background") is True:
        def background(job):
            def update(n, warning):
                job.update(f"Screened {n:,} of {len(selected):,} studies", warning=warning)
            return execute(update, lambda: job.update(overlap_message), job.cancel)
        jobs.start(background, defer_checkpoint=requested_at is not None)

    progress = st.progress(0, text="Checking study eligibility and count availability..."
                           if state.get("check_raw_counts", True) else "Checking study eligibility...")
    def report(completed, warning):
        st.session_state[RELEVANCE_RESULT_KEY] = state
        if warning:
            st.warning(warning)
        progress.progress(completed / len(selected), text=f"Screened {completed:,} of {len(selected):,} selected studies")
    try:
        execute(report, lambda: progress.progress(1.0, text=overlap_message))
    finally:
        progress.empty()
        if "_outcomes_requested_at" not in state:
            checkpoint(state)
        st.session_state[RELEVANCE_RESULT_KEY] = state


def finish_screen_timer(state):
    """Stop once per button press, including background handoff. Never time later filter clicks."""
    started = state.pop("_outcomes_requested_at", None)
    if started is None:
        return
    if state["rows"]:
        state["screen_timing"]["outcomes_elapsed"] = perf_counter() - started
    return True


def screening_rationale(row):
    """Show the decisive reason, with supporting GEO evidence kept separate."""
    prefix = {'include': 'Reason for inclusion', 'exclude': 'Reason for exclusion',
              'uncertain': 'Reason for review', 'unverified': 'Reason unverified'}[row['decision']]
    reason = row['reason'].strip()
    return f'{prefix}: {reason}'


def render_uncertain_review(candidates, state, *, expanded=False):
    uncertain = [gse for gse in candidates if state['rows'].get(gse, {}).get('decision') == 'uncertain']
    if not uncertain:
        return
    with st.expander('Review uncertain studies', expanded=expanded):
        st.caption('Review the original reason and choose whether to include or exclude a study. ' +
                   ('Inclusion still requires verified counts and subsequent condition annotation.'
                    if state.get('check_raw_counts', True) else 'Count availability is unchecked in this screen.'))
        gse = st.selectbox('Study to review', uncertain, key='crc_manual_review_study')
        original = state['rows'][gse]
        current = effective_screening_row(state, gse)['decision']
        st.text(screening_rationale(original))
        st.caption(f'Current decision: {current}.')
        st.link_button('Open GEO record', f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}')
        can_include = workflow.can_manually_include(state, gse)
        review_reason = st.text_input("Review reason or citation (optional)", key=f"review_reason_{gse}")
        chosen = None
        with st.container(horizontal=True, gap="small"):
            if st.button('Include study', key='crc_manual_include', disabled=not can_include or current == 'include'):
                chosen = 'include'
            if st.button('Exclude study', key='crc_manual_exclude', disabled=current == 'exclude'):
                chosen = 'exclude'
            if st.button('Reset to uncertain', key='crc_manual_reset', disabled=current == 'uncertain'):
                chosen = 'uncertain'
        if chosen is not None:
            decisions = state.setdefault('manual_decisions', {})
            if chosen == 'uncertain':
                decisions.pop(gse, None)
            else:
                decisions[gse] = chosen
            runs.record(state, "eligibility", gse, current, chosen, reason=review_reason,
                        reviewer=st.session_state.get("reviewer", ""))
            old_preview = state.pop("catalog_preview", None)
            if old_preview:
                state["previous_preview"] = old_preview
            discovery = st.session_state.get(DISCOVERY_RESULT_KEY)
            if workflow.plan_overlap(discovery, state):
                with st.spinner("Checking read overlap for included studies"):
                    metadata_cache.refresh_overlap(discovery, geo.sample_request_pacer())
            checkpoint(state)
            st.session_state[RELEVANCE_RESULT_KEY] = state
            st.rerun()


def screening_workspace(discovery, library_strategies, check_counts, *, draft=False):
    """Share retrieved GEO data, but keep each mode's decisions, reviews and eligible set separate."""
    policy = screening.policy_versions(relevance, library_strategies, check_raw_counts=check_counts)
    active = st.session_state.get(RELEVANCE_RESULT_KEY)
    if active:
        active.setdefault("check_raw_counts", True)  # Earlier checkpoints always verified counts.
    switched = active is not None and active.get("check_raw_counts", True) != check_counts
    state, overlap = st.session_state.get(OTHER_SCREEN_KEY, (None, {})) if switched else (active, {})
    if state is None or any(state.get(key) != value for key, value in policy.items()):
        if state and discovery.get("frozen"):
            st.error("This checkpoint uses a different screening policy. Review its offline results or refresh discovery.")
            return None
        state = {**policy, 'rows': {}, 'metadata': {}, 'manual_decisions': {}}
        overlap = {}
    if switched:
        if draft and active["rows"] and not state["rows"]:
            # Keep the displayed run, its overlap check and download together until screening starts.
            st.session_state[OTHER_SCREEN_KEY] = (state, overlap)
            return state
        previous = {}
        if discovery.get("overlap_scope") == "eligible":
            keys = ("overlap_candidates", "read_overlap", "overlap_status", "atlas_index_sha256")
            previous = {key: discovery.pop(key) for key in keys if key in discovery}
            discovery.update(overlap or {"overlap_status": "awaiting_screening"})
        st.session_state[OTHER_SCREEN_KEY] = (active, previous)
    st.session_state[RELEVANCE_RESULT_KEY] = state
    discovery["check_raw_counts"] = check_counts
    if switched:
        checkpoint(state)
    return state


def render_screening_details(timing, wait, stages, check_counts, times):
    if wait is not None:
        st.caption("Measured from the app receiving the click until it queues the chart. "
                   "Network delivery and browser rendering can add time.")
    if "eligibility_elapsed" in timing:
        overlap = timing.get("overlap_elapsed")
        overlap_time = f"{overlap:.1f} s" if overlap is not None else "skipped"
        phases = (f"Eligibility checks {timing['eligibility_elapsed']:.1f} s "
                  f"· Read overlap {overlap_time}")
        if wait is not None:
            other = max(0, wait - timing['eligibility_elapsed'] - (overlap or 0))
            phases += f" · App setup and results {other:.1f} s"
        st.caption(phases)
    count_time = f"{stages.get('counts', 0):.1f} s" if check_counts else "skipped"
    st.caption(f"Eligibility work for {timing['completed']} studies, summed across parallel workers "
               f"· GEO metadata {stages.get('metadata', 0):.1f} s · Count verification "
               f"{count_time} · Eligibility assessment {stages.get('relevance', 0):.1f} s")
    if "model_limit" in timing:
        st.markdown(f"**OpenAI requests** · {stages.get('model_calls', 0)} calls "
                    f"· {stages.get('model_cache_hits', 0)} cached eligibility results "
                    f"· Up to {timing['model_limit']} simultaneous requests")
        st.caption(f"Client setup {stages.get('model_setup', 0):.2f} s "
                   f"· Waiting for a slot {stages.get('model_wait', 0):.2f} s "
                   f"· API responses {stages.get('model_response', 0):.2f} s "
                   f"· {stages.get('input_tokens', 0):,} input tokens "
                   f"· {stages.get('output_tokens', 0):,} output tokens")
        st.caption(f"{stages.get('model_corrections', 0)} evidence corrections "
                   f"· {stages.get('exclusion_rechecks', 0)} exclusion rechecks "
                   f"· {stages.get('transport_retries', 0)} API retries "
                   f"· {stages.get('rate_limits', 0)} rate limit responses. "
                   "API time includes retry delays. These totals are part of the work above.")
    if any(times.values()):
        st.caption("Latest attempt per study, in seconds. Times exclude waiting for a worker. "
                   "A blank stage was skipped.")
        breakdown = pd.DataFrame.from_dict(times, orient="index").reindex(
            columns=["elapsed", "metadata", "counts", "relevance"])
        breakdown.columns = ["Total", "GEO metadata", "Count checks", "Eligibility"]
        if len(breakdown) > 20:
            st.caption("Showing the 20 slowest studies. The review CSV includes all timings.")
        st.table(breakdown.nlargest(20, "Total").style.format("{:.2f}", na_rep=""))
        if any(t.get("model_calls") for t in times.values()):
            st.markdown("**OpenAI usage by study**")
            usage = pd.DataFrame.from_dict(
                {g: t for g, t in times.items() if t.get("model_calls")}, orient="index"
            ).reindex(columns=["model_calls", "model_setup", "model_wait", "model_response", "input_tokens",
                               "output_tokens", "model_corrections", "transport_retries", "rate_limits"])
            usage.columns = ["Calls", "Setup (s)", "Wait (s)", "API (s)", "Input tokens", "Output tokens",
                             "Corrections", "Retries", "HTTP 429"]
            st.dataframe(usage.sort_values("API (s)", ascending=False).round(2))


def render_relevance_screen(discovery, *, library_strategies=()):
    """An explicit, separately billable step; never publish to curated CSVs."""
    candidates = discovery['candidates']
    if not candidates:
        return
    if not screening.supports_screening(discovery):
        st.info("Discovery is available for this assay. The current count verifier supports expression profiling by high throughput sequencing only.")
        return
    with st.container(key="crc_relevance_panel"):
        audit = bool(discovery.get("audit_source"))
        batch, counts, review_option = st.columns([1, 1.2, 1.5], vertical_alignment="bottom")
        limit = batch.number_input("Studies to screen", min_value=1, max_value=len(candidates),
                                   value=len(candidates) if audit else min(25, len(candidates)),
                                   step=1, key=RELEVANCE_LIMIT_KEY, width=320)
        if CHECK_COUNTS_KEY not in st.session_state:
            active = st.session_state.get(RELEVANCE_RESULT_KEY, {})
            st.session_state[CHECK_COUNTS_KEY] = active.get("check_raw_counts", discovery.get("check_raw_counts", True))
        check_counts = counts.checkbox("Verify raw count availability", key=CHECK_COUNTS_KEY,
                                   help="Require verified integer or RSEM expected counts. Turn off to skip file "
                                        "previews and count-related model questions. Switching modes keeps separate "
                                        "results in this session. Downloads match the displayed results.")
        st.session_state.setdefault(AUTO_REVIEW_KEY, discovery.get("auto_review", not audit))
        auto_review = review_option.checkbox("Automatically prepare review tables", key=AUTO_REVIEW_KEY,
                                             help="Start annotating each study as soon as it passes screening. Leave off to prepare "
                                                  "tables later from Results. New annotations can incur OpenAI charges.")
        state = screening_workspace(discovery, library_strategies, check_counts, draft=True)
        if state is None:
            return
        displayed = st.session_state[RELEVANCE_RESULT_KEY]
        if displayed["check_raw_counts"] == check_counts:
            discovery["auto_review"] = auto_review
        state["parallel_design"] = review_option.checkbox(
            "Parallel Luna design check", value=state.get("parallel_design", False),
            key=f"parallel_design_{check_counts}",
            help="Experimental. During review table preparation, Luna independently groups the samples "
                 "alongside the full annotation. Each fresh annotation costs one extra request. Disagreements "
                 "can trigger a further paid review. Switching modes requires fresh annotations for that mode.")
        rows = state['rows']
        pending = [gse for gse in candidates if gse not in rows]
        manual = set(discovery.get("manual_accessions", ()))
        pending.sort(key=lambda gse: gse not in manual)
        if limit < len(pending) and manual.intersection(pending):
            st.caption("Studies added by accession are screened first.")
        if pending:
            work = "Screening and review" if auto_review else "Screening"
            st.caption(f"{min(limit, len(pending)):,} of {len(pending):,} remaining · {work} can incur OpenAI charges.")
        elif rows:
            st.caption("Screening complete.")
        if not rows and displayed["rows"]:
            st.caption("The Results page keeps your last screening until you run this mode.")
        elif OTHER_SCREEN_KEY in st.session_state and st.session_state[OTHER_SCREEN_KEY][0].get("rows"):
            st.caption("Switch the checkbox back to see the other screening results from this search.")
        with st.container(horizontal=True, vertical_alignment="center"):
            label = "Screen & prepare review tables" if auto_review else "Screen studies"
            st.button(label, key="check_crc_relevance", type="primary", disabled=not pending,
                      icon=":material/fact_check:", on_click=start_screen_timer, args=(pending,),
                      help="A proposed CRC exclusion gets a second assessment. Invalid evidence can trigger "
                           "one correction per study. Disputed factors can trigger one additional Luna review "
                           "during annotation. Luna can retry once if the annotation reaches its output limit. "
                           "Each extra request is billable.")
            if displayed["rows"]:
                st.page_link(results_page(), label="View results", icon=":material/arrow_forward:")


def render_screen_results(discovery, state, library_strategies):
    candidates = discovery["candidates"]
    check_counts = state["check_raw_counts"]
    rows = state["rows"]
    retry = [gse for gse in candidates if rows.get(gse, {}).get("decision") == "unverified"]
    auto_review = discovery.get("auto_review", not discovery.get("audit_source"))
    retry_help = "Retry screening and prepare tables for newly accepted studies." if auto_review else "Retry screening only."
    if retry and st.button("Retry unverified studies", key="retry_unverified", on_click=start_screen_timer,
                           help=retry_help + " Model requests can incur charges."):
        requested_at = st.session_state.pop("_retry_click", None)
        try:
            classifier = relevance.OpenAICRCRelevanceClassifier.from_env()
            limit = st.session_state.get(RELEVANCE_LIMIT_KEY, 25)
            screen_relevance_candidates(retry[:limit], classifier, state, library_strategies=library_strategies,
                                        library_sources=discovery.get("library_sources", ()), discovery=discovery,
                                        requested_at=requested_at, auto_review=auto_review)
        except (OSError, ValueError) as error:
            st.error(f"Retry could not start: {error}")
    decisions = [effective_screening_row(state, gse) for gse in candidates if gse in rows]
    timing_area = st.container()
    event = st.altair_chart(outcome_chart(decisions), width="stretch",
                            key=f"screening_outcomes_{check_counts}_{state.get('chart_generation', 0)}",
                            on_select="rerun", selection_mode=SELECTION_NAME)
    save_batch = finish_screen_timer(state)
    times = {attempt["gse"]: attempt.get("timing", {}) for attempt in state.get("history", [])
             if attempt["stage"] == "screening"}
    if timing := state.get('screen_timing'):
        stages = timing['stages']
        batches = state.get("batches", [])
        wait = timing.get("outcomes_elapsed")
        if wait is not None:
            label = f"**Screening time** · {wait:.1f} s"
            if len(batches) > 1:
                label += " in the latest batch"
                if all("outcomes_elapsed" in batch.get("timing", {}) for batch in batches):
                    total = sum(batch["timing"]["outcomes_elapsed"] for batch in batches)
                    label += f" · {total:.1f} s across {len(batches)} batches"
            timing_area.markdown(label)
        elif "eligibility_elapsed" in timing:
            timing_area.markdown(f"**Processing time** · {timing['elapsed']:.1f} s · Display time unavailable")
        else:
            timing_area.markdown(f"**Eligibility checks only** · {timing['elapsed']:.1f} s · "
                                 "This batch did not record the full wait.")
        details = timing_area.expander("Screening time breakdown", key="screen_time_details",
                                       on_change="rerun")
        if details.open:
            with details:
                render_screening_details(timing, wait, stages, check_counts, times)
    # Queue the chart and its timing before building the in-memory download.
    if save_batch:
        checkpoint(state)
    outcome = selected_outcome(event)
    if outcome and st.button("Show all studies", key="clear_screening_outcome", type="tertiary"):
        state['chart_generation'] = state.get('chart_generation', 0) + 1
        st.session_state[RELEVANCE_RESULT_KEY] = state
        st.rerun()
    show_rationale = st.toggle("Show screening rationale", key="show_crc_screening_rationale",
                               help="Show each decision and its supporting GEO evidence.")
    fields = ['gse', 'decision']
    if library_strategies:
        fields.extend(('library_strategy_match', 'matching_gsm', 'actual_strategy_match', 'actual_strategies'))
    fields.extend(('raw_counts', 'count_evidence', 'feature_level', 'screen_seconds'))
    if any(row["decision"] in ("uncertain", "unverified") for row in decisions):
        fields.insert(2, "verification_issue")
    review_fields = [*fields, 'reason']
    if library_strategies:
        review_fields.append('actual_strategy_reason')
    table = []
    for row in decisions:
        values = {key: row[key] for key in ('gse', 'decision')}
        values['reason'] = screening_rationale(row)
        proof = row.get('count_verification', {})
        values["feature_level"] = proof.get("feature_level", "unknown") if proof.get("status") == "present" else ""
        values["screen_seconds"] = times.get(row["gse"], {}).get("elapsed")
        if "verification_issue" in fields:
            values["verification_issue"] = ""
            if row["decision"] in ("uncertain", "unverified"):
                issue = row["reason"]
                if row.get("count_status") in ("lookup_failed", "unverified"):
                    issue = proof.get("verification_issue") or proof.get("detail") or issue
                values["verification_issue"] = " ".join(issue.split())
        if library_strategies:
            check = row.get('strategy_check', {})
            default_status = ('Not checked' if row.get('raw_counts') == 'Not available'
                              or row.get('screening_method') == 'sample_exclusion_v1' else 'unverified')
            actual = row.get('actual_strategy_check', {})
            values.update(library_strategy_match=check.get('status', default_status),
                          matching_gsm=check.get('gsm', ''),
                          actual_strategy_match=actual.get('status', default_status),
                          actual_strategies='; '.join(actual.get('strategies', [])),
                          actual_strategy_reason=actual.get('reason', ''),
                          actual_strategy_evidence=json.dumps(actual.get('evidence', []), ensure_ascii=False))
        values.update(raw_counts=row.get('raw_counts', 'Not checked'),
                      count_evidence=row.get('count_evidence', ''))
        table.append(values)
    visible_rows = filter_outcome(table, outcome)
    heading = outcome or "All screened studies"
    st.markdown(f"**{heading} ({len(visible_rows):,})**")
    for visible in visible_rows:
        proof = rows[visible['gse']].get('count_verification', {})
        expected, observed = proof.get('expected_samples'), proof.get('observed_samples')
        if visible['decision'] == 'include' and None not in (expected, observed) and expected != observed:
            st.warning(f"{visible['gse']} passed screening, but the count preview has {observed} columns "
                       f"for {expected} GEO samples. Check the column-to-sample mapping before analysis.")
    row_styles = {
        'include': 'background-color: #e1f2e7; color: #216547',
        'exclude': 'background-color: #fbe8e9; color: #8b2835',
        'uncertain': 'background-color: #fff3cd; color: #745800',
        'unverified': 'background-color: #fff3cd; color: #745800',
    }
    visible_fields = review_fields if show_rationale else fields
    styled_table = pd.DataFrame(visible_rows, columns=visible_fields).style.apply(
        lambda row: [row_styles.get(row['decision'], '')] * len(row), axis=1,
    )
    st.dataframe(styled_table, hide_index=True, width="stretch", height=min(440, 38 + 35 * max(1, len(visible_rows))), column_config={
        'library_strategy_match': 'Reported strategy match', 'matching_gsm': 'Matching reported GSM',
        'actual_strategy_match': 'Actual strategy match', 'actual_strategies': 'Inferred strategies',
        'actual_strategy_reason': 'Actual strategy rationale',
        'raw_counts': st.column_config.TextColumn(
            'Counts', help='Available includes verified raw integer counts and RSEM expected counts. '
                           'Not checked means count verification was turned off or skipped after an early exclusion.',
        ),
        'count_evidence': 'Count evidence', 'reason': 'Screening rationale',
        'feature_level': st.column_config.TextColumn(
            'Feature level', help='Check transcript or mixed counts separately before gene-level analysis.'),
        'screen_seconds': st.column_config.NumberColumn('Time (s)', format='%.2f'),
        'verification_issue': st.column_config.TextColumn('Why review is needed', width='large'),
    })
    if show_rationale and visible_rows:
        with st.expander("Study rationale and GEO evidence"):
            gse = st.selectbox("Study", [row['gse'] for row in visible_rows], key="crc_rationale_study")
            row = rows[gse]
            effective = effective_screening_row(state, gse)
            st.text(screening_rationale(effective))
            attempts = row.get('screening_attempts', [])
            if len(attempts) > 1 or any(item.get('validation_error') for item in attempts):
                for item in attempts:
                    label = {'screen': 'Initial assessment', 'repair': 'Evidence correction',
                             'recheck': 'Exclusion recheck'}[item['stage']]
                    detail = ' · '.join(str(value) for value in (label, item.get('decision'),
                                       item.get('reason'), item.get('validation_error'), item.get('error')) if value)
                    st.text(detail)
            if row.get('screening_method') == 'sample_exclusion_v1':
                st.caption(f"Stopped at sample {row['samples_checked']} in the disease check. "
                           "Skipped count verification and model assessment.")
            elif row.get('screening_method') == 'sample_design_v1':
                st.caption("The sample characteristics and overall design agree. SiftGeo verified the "
                           "cell line identities locally and did not use the study summary for eligibility.")
            if effective['decision'] != row['decision']:
                st.caption(f'Original screening: {screening_rationale(row)}')
            if proof := row.get("count_verification"):
                st.caption(f"Count type and verification level · {proof['unit']} · {proof['level']}")
                if proof["missing_samples"]:
                    st.warning("Missing matrix columns for " + ", ".join(proof["missing_samples"]))
                if proof["unresolved_columns"]:
                    st.caption("Author column labels require manual mapping to GSM accessions.")
                st.text(proof["detail"])
            evidence = row.get('evidence', [])
            if evidence:
                st.dataframe([
                    {'Accession': item['gsm'] or gse, 'GEO field': item['field'].replace('_', ' '),
                     'Excerpt': item['quote']} for item in evidence
                ], hide_index=True, width="stretch", column_config={
                    'Excerpt': st.column_config.TextColumn(width='large'),
                })
            else:
                st.caption("No GEO evidence was recorded for this decision.")
            if actual := row.get('actual_strategy_check'):
                st.markdown("**Actual sequencing strategy evidence**")
                st.caption(f"{actual['status'].capitalize()}: {actual['reason']}")
                if actual['evidence']:
                    st.dataframe([
                        {'Strategy': item['strategy'], 'Accession': item['gsm'] or gse,
                         'GEO field': item['field'].replace('_', ' '), 'Excerpt': item['quote']}
                        for item in actual['evidence']
                    ], hide_index=True, width="stretch", column_config={
                        'Excerpt': st.column_config.TextColumn(width='large'),
                    })
    render_uncertain_review(candidates, state, expanded=outcome == 'Needs review')
    accepted = [row['gse'] for row in decisions if row['decision'] == 'include']
    if accepted:
        pending_overlap = runs.overlap_pending(discovery)
        st.download_button("Download accepted accessions (CSV)", disabled=pending_overlap,
                           help="Check read overlap in Run details to enable this download." if pending_overlap else None,
                           data="gse\n" + "\n".join(accepted) + "\n",
                           file_name="geo_crc_relevant_candidates.csv" if check_counts else "geo_crc_candidates_counts_unchecked.csv",
                           mime="text/csv", on_click="ignore")
    audit = StringIO(newline='')
    stage_fields = ['metadata_seconds', 'counts_seconds', 'relevance_seconds', 'model_setup_seconds', 'model_wait_seconds',
                    'model_response_seconds', 'model_calls', 'input_tokens', 'output_tokens',
                    'model_corrections', 'exclusion_rechecks', 'transport_retries', 'rate_limits', 'model_cache_hits']
    audit_fields = [*review_fields, *stage_fields, 'check_raw_counts', 'decision_source', 'automated_decision', 'automated_reason',
                    'count_verification', 'cohort_evidence', 'screening_attempts']
    if library_strategies:
        audit_fields.append('actual_strategy_evidence')
    writer = csv.DictWriter(audit, fieldnames=audit_fields)
    writer.writeheader()
    writer.writerows({**row, 'decision_source': 'manual' if row['decision'] != rows[row['gse']]['decision'] else 'automated',
                      **{k: times.get(row['gse'], {}).get(k.removesuffix('_seconds')) for k in stage_fields},
                      'check_raw_counts': check_counts, 'automated_decision': rows[row['gse']]['decision'],
                      'automated_reason': rows[row['gse']]['reason'],
                      'count_verification': json.dumps(rows[row['gse']].get("count_verification", {})),
                      'screening_attempts': json.dumps(rows[row['gse']].get("screening_attempts", [])),
                      'cohort_evidence': json.dumps(rows[row['gse']].get("evidence", []))}
                     for row in table)
    st.download_button("Download screening review (CSV)", data=audit.getvalue(),
                       file_name="geo_crc_relevance_review.csv", mime="text/csv", on_click="ignore")

    # Only the just-finished button press can start a billable review.
    if save_batch and accepted:
        batch = state["batches"][-1]
        return batch.get("auto_review", False) and not batch["interrupted"] and not set(accepted).isdisjoint(batch["selected"])
    return False


def prepare_catalog_preview(included, retained, classifier, *, previous=None, history=None, audit=False, pipeline=None):
    progress = st.progress(0, text="Preparing study annotations and sample rows...")
    def report(n):
        progress.progress(n / len(included), text=f"Processed {n:,} of {len(included):,} studies")
    try:
        return screening.prepare_catalog_preview(included, retained, classifier, previous=previous,
            geo=geo, catalog=supabase_catalog, atlas=None if audit else AtlasRepository(supabase_catalog), report=report,
            workers=RELEVANCE_WORKERS, history=history, pipeline=pipeline)
    finally:
        progress.empty()


def condition_review_tables(preview, retained, decisions):
    return workflow.review_tables(preview, retained, decisions, geo, supabase_catalog.SAMPLE_FIELDS)


def render_condition_review(preview, retained):
    with st.expander("Studies requiring condition review"):
        st.dataframe([{**item, "Reason": review.study_reason(item["Reason"])}
                      for item in preview['condition_reviews']], hide_index=True, width="stretch")
        gse = st.selectbox('Study for condition review', [row['GEO accession'] for row in preview['condition_reviews']],
                           key='condition_review_study')
        st.link_button('View study in GEO', f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}')
        decisions = dict(preview['condition_decisions'])
        previous = decisions.get(gse, {})
        unresolved = gse in preview['unresolved']
        annotation = preview['annotations'][gse]
        research_key = (gse, preview['fingerprints'][gse], annotation.get('condition_review_reason'))
        if st.button("Look for published evidence", key=f"research_condition_{gse}", disabled=not unresolved,
                     help="Optional paid OpenAI request with up to two web searches. Sends the GEO "
                          "accession and review reason. No change to sample assignments.") and unresolved:
            try:
                with st.spinner("Checking published evidence…"):
                    note = geo.make_condition_classifier('review').investigate_hold(gse, annotation)
                st.session_state["condition_research"] = (research_key, note)
            except (OSError, ValueError) as exc:
                st.session_state.pop("condition_research", None)
                st.error(str(exc))
        research = st.session_state.get("condition_research")
        with st.container():
            if unresolved and research and research[0] == research_key:
                st.caption("Web findings for manual review. Verify citations before applying a clarification.")
                st.text(research[1])
        if annotation.get('claim_review_required'):
            st.info('A cited sample annotation needs verification. Editing condition labels alone cannot resolve it.')
        elif st.toggle('Clarify sample conditions', key=f'clarify_conditions_{gse}'):
            records = retained[gse]['records']
            rows = [{'GSM': gsm, 'Sample title': geo.field_values(record, geo.EXPORT_FIELDS['title']),
                     'Condition': previous.get('conditions_by_gsm', {}).get(gsm, '')} for gsm, record in records.items()]
            form_key = f"{gse}_{previous.get('status', 'review')}"
            archived = preview.get("archived_reviews", {}).get(gse)
            if archived and archived["source"] != preview["fingerprints"][gse]:
                form_key += "_" + preview["fingerprints"][gse][:12]
                st.warning("The GEO evidence changed. Review this study's assignments and citation again.")
            with st.form(f'condition_form_{form_key}'):
                st.caption('Give each sample a descriptive condition. Use the same wording for samples in the same group.')
                edited = st.data_editor(rows, disabled=['GSM', 'Sample title'], hide_index=True, width='stretch',
                                        key=f'condition_assignments_{form_key}')
                source = st.text_area('Source and evidence defining these conditions', value=previous.get('source', ''),
                                      key=f'condition_source_{form_key}')
                if st.form_submit_button('Apply clarification'):
                    decisions[gse] = {'status': 'clarified', 'source': source.strip(),
                                      'conditions_by_gsm': {row['GSM']: row.get('Condition') for row in edited}}
        with st.container(horizontal=True, gap='small'):
            if st.button('Exclude from draft', key=f'exclude_condition_{gse}', disabled=previous.get('status') == 'excluded'):
                decisions[gse] = {'status': 'excluded'}
            if st.button('Reset condition review', key=f'reset_condition_{gse}', disabled=not previous):
                decisions.pop(gse)
        if decisions != preview['condition_decisions']:
            try:
                updated = condition_review_tables(preview, retained, decisions)
            except ValueError as error:
                st.error(str(error))
            else:
                state = st.session_state[RELEVANCE_RESULT_KEY]
                runs.record(state, "conditions", gse, preview["condition_decisions"].get(gse), decisions.get(gse),
                            reason=decisions.get(gse, {}).get("source", "Condition review"),
                            reviewer=st.session_state.get("reviewer", ""))
                preview.get("archived_reviews", {}).pop(gse, None)
                preview.update(updated)
                checkpoint(state)
                st.rerun()


def render_catalog_preview(candidates, state, *, auto_prepare, updates):
    pipeline = state.pop("_pending_review", None)
    if pipeline is not None and not auto_prepare:
        pipeline.stop()
        screening.collect_provenance(state, pipeline.classifier)
        pipeline = None
    included = tuple(gse for gse in candidates if gse in state['rows']
                     and effective_screening_row(state, gse)['decision'] == 'include')
    if not included:
        st.info("No accepted studies to annotate.")
        return

    with st.container(key="catalog_preview_panel"):
        discovery = st.session_state[DISCOVERY_RESULT_KEY]
        audit = bool(discovery.get("audit_source"))
        preview = state.get('catalog_preview')
        parallel = state.get("parallel_design", False)
        if preview and preview.get("parallel_design", False) != parallel:
            st.info("The displayed draft uses a different design check. Prepare the tables again to apply the change.")
        history = review_timing.history_for(state)
        action = st.empty()
        def prepare_button():
            label = "Retry annotations" if preview and preview.get("annotation_errors") else "Prepare review tables"
            return action.button(label, key="prepare_catalog_preview", icon=":material/table_view:",
                                 help="Reuses validated annotations. New OpenAI requests can incur charges.")

        ready = (preview and preview["accessions"] == included and not state.get("changed_studies")
                 and preview.get("parallel_design", False) == parallel
                 and not preview.get("annotation_errors") and preview.get("intervention_version") == interventions.MODEL_VERSION
                 and preview.get("specimen_version") == specimens.VERSION
                 and preview.get("catalog_version") == catalog.SCHEMA_VERSION
                 and preview.get("grouping_version") == factors.VERSION
                 and "annotations" in preview and all("conditions_by_gsm" in row for row in preview["annotations"].values()))
        if auto_prepare or (not ready and prepare_button()):
            classifier = None
            try:
                if pipeline is not None and pipeline.error:
                    raise ValueError(pipeline.error)
                classifier = pipeline.classifier if pipeline is not None else geo.make_condition_classifier('review')
                if pipeline is None and parallel:
                    classifier.parallel_design = True
                if st.session_state.get("search_background") is True:
                    def background(job):
                        job.update(f"Preparing review tables for {len(included):,} studies")
                        try:
                            prepared = screening.prepare_catalog_preview(
                                included, state["metadata"], classifier, geo=geo, catalog=supabase_catalog,
                                atlas=None if audit else AtlasRepository(supabase_catalog), workers=RELEVANCE_WORKERS,
                                previous=preview or state.get("previous_preview"), cancel=job.cancel, history=history,
                                pipeline=pipeline,
                                report=lambda n: job.update(f"Processed {n:,} of {len(included):,} studies"))
                            if prepared is not None:
                                state["catalog_preview"] = prepared
                                state.pop("changed_studies", None)
                                state.pop("previous_preview", None)
                        except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
                            state.setdefault("annotation_failures", []).append({"error": str(error), "time": runs.utc()})
                            job.update("Review preparation failed", warning=f"Could not prepare the review tables. {error}")
                        finally:
                            screening.collect_provenance(state, classifier)
                        return discovery, state
                    jobs.start(background, cancel=pipeline.cancel if pipeline is not None else None)
                with updates, st.spinner("Preparing review tables", show_time=True):
                    preview = prepare_catalog_preview(included, state['metadata'], classifier, audit=audit,
                                                      previous=preview or state.get("previous_preview"), history=history,
                                                      pipeline=pipeline)
            except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
                screening.collect_provenance(state, classifier)
                state.setdefault("annotation_failures", []).append({"error": str(error), "time": runs.utc()})
                checkpoint(state)
                updates.error(f"Could not prepare the review tables. {error}")
                if auto_prepare:
                    prepare_button()
            else:
                screening.collect_provenance(state, classifier)
                if not preview.get("annotation_errors"):
                    action.empty()
                elif auto_prepare:
                    prepare_button()
                state['catalog_preview'] = preview
                state.pop('changed_studies', None)
                state.pop("previous_preview", None)
                checkpoint(state)
                st.session_state[RELEVANCE_RESULT_KEY] = state

        if current_preview(state, included):
            if (duration := preview.get("timings", {}).get("screen_to_tables")) is not None:
                st.caption(f"Screening and review · {duration:.1f} s total")
            if preview.get("intervention_version") != interventions.MODEL_VERSION:
                st.info("This draft uses earlier intervention rules. Preparing the tables again applies "
                        "the current rules and may incur model charges.")
            elif "specimen_version" not in preview:
                st.info("This draft predates sample-level specimen labels. Preparing the tables again "
                        "adds them and may incur model charges.")
            elif preview.get("catalog_version") == 7:
                st.info("This draft has no replicate assessments. Preparing the tables again adds them "
                        "and may incur model charges.")
            elif preview.get("grouping_version") != factors.VERSION:
                st.info("This draft uses earlier grouping rules. Preparing it again may incur model charges.")
            if history and history[-1]["status"] in ("Failed", "Cancelled"):
                st.warning("The latest preparation did not finish. These tables are from the previous draft.")
            if errors := preview.get('annotation_errors'):
                updates.warning(f"Some annotations failed ({len(errors)}). Open Review tables to inspect or retry them.")
                st.dataframe([{"GEO accession": gse, "Annotation error": reason} for gse, reason in errors.items()],
                             hide_index=True, width="stretch")
                if partial := preview.get("partial_annotations"):
                    with st.expander("Validated fields from incomplete annotations"):
                        st.caption("Read-only. These studies stay out of the draft until the full annotation passes.")
                        selected = st.selectbox("Incomplete study", list(partial), key="partial_review_study")
                        st.json(partial[selected], expanded=False)
            if notes := preview.get("interpretation_notes"):
                provisional = [g for g, note in notes.items() if note.startswith("Provisional (")]
                if provisional:
                    st.warning("Provisional conditions need confirmation for " + ", ".join(provisional)
                               + ". See the evidence below before using these groups.")
                with st.expander("Reported condition labels and interpretation"):
                    for accession, note in notes.items():
                        st.caption(f"{accession} · {note}")
            condition_notice = st.empty()
            if preview['unresolved']:
                count = len(preview['unresolved'])
                label = "study was" if count == 1 else "studies were"
                condition_notice.warning(f"{count:,} {label} held for review. Confirm conditions for all samples before including these studies.")
            if preview['condition_reviews']:
                render_condition_review(preview, state['metadata'])
            review.render_annotation_evidence(preview)
            if not preview['studies']:
                st.info("No validated study rows are ready for review.")
                return
            hidden = geo.RETIRED_STUDY_FIELDS.union({'count_status', 'count_terms'})
            review.render_tables(preview, hidden)
        elif preview:
            st.info("Prepare the tables again to see the current study annotations.")


def load_strategy_recommendations(path=STRATEGY_RECOMMENDATIONS):
    """Load a local, editable knowledge map and resolve it to native GEO values."""
    with path.open(encoding="utf-8-sig") as stream:
        mapping = yaml.safe_load(stream)
    if not isinstance(mapping, dict):
        raise ValueError(f"{path}: expected a mapping of library sources to strategy selectors.")
    recommendations = {}
    for source, selectors in mapping.items():
        if source not in GEO_LIBRARY_SOURCES:
            raise ValueError(f"{path}: unknown library source {source!r}.")
        if selectors is None:
            continue
        if not isinstance(selectors, list) or not selectors:
            raise ValueError(f"{path}: {source} requires a nonempty selector list or null.")
        recommendations[source] = frozenset(resolve_library_filter(path, "library_strategy", selectors))
    return recommendations


def recommended_strategies(sources, recommendations):
    """Use the union of selected sources; don't narrow uncurated combinations."""
    if not sources or any(source not in recommendations for source in sources):
        return None
    return frozenset().union(*(recommendations[source] for source in sources))


def assay_label(assay):
    """Resolve a CLI assay spelling to its Streamlit option without changing the recorded query."""
    return next((value for value in GEO_SERIES_TYPES if value.casefold() == assay.casefold()), assay)


def widget_defaults(config_path=DEFAULT_SEARCH_CONFIG):
    """Read the real search defaults without changing the configuration file."""
    with config_path.open(encoding="utf-8-sig") as stream:
        raw = yaml.safe_load(stream)
    resolved = validate_search_config(raw, config_path)
    assay = assay_label(resolved["assay"])
    defaults = {
        "search_species": resolved["species"],
        "search_experiment_type": assay,
        "search_terms": resolved["search_terms"],
        "search_library_source": resolved.get("library_source", []),
        STRATEGY_KEY: list(resolved.get("library_strategy", [])),
        SHOW_ALL_STRATEGIES_KEY: False,
        "search_limit": resolved.get("limit", DEFAULT_LIMIT),
    }
    return defaults


def draft_configuration(values, *, accession=None):
    """Build a YAML-compatible draft and validate it with the discovery script."""
    terms = [accession] if accession else list(dict.fromkeys(term.strip() for term in values["search_terms"] if term.strip()))
    draft = {
        "species": values["search_species"].strip(),
        "assay": values["search_experiment_type"],
        "search_terms": terms,
        "library_source": list(values["search_library_source"]),
        "library_strategy": list(values[STRATEGY_KEY]),
    }
    return draft, validate_search_config(draft)


def configuration_yaml(draft, limit):
    # Retain the human-readable limit alongside the machine-readable setting.
    return (
        "# GEO discovery configuration — preview only\n"
        f"# GEOsift maximum new studies: {limit}\n"
        + yaml.safe_dump({**draft, "limit": limit, "mode": "discovery", "library_policy": "all",
                          "policy_version": 1}, sort_keys=False, allow_unicode=True)
    )


def source_label(value):
    return "Viral RNA" if value == "VIRAL RNA" else value.capitalize()


def section_header(title, scope=None):
    # These labels are static, not user-supplied HTML.
    badge = f'<span class="scope-tag">{scope}</span>' if scope else ''
    st.markdown(
        '<div class="section-heading">'
        f'<h2>{title}</h2>{badge}</div>',
        unsafe_allow_html=True,
    )


def results_page():
    return st.Page(render_results, title="Results", url_path="screening_results")


def render():
    st.set_page_config(
        page_title="SiftGeo | CRC Study Atlas",
        page_icon="🧬",
        layout="wide",
        initial_sidebar_state="collapsed",
    )
    st.html(APP_ROOT / "app.css")

    search_page = st.Page(render_workspace, title="Search", default=True)

    def render_guide():
        # Search and results can run without loading the walkthrough.
        from .how_it_works import render as show_guide

        show_guide(search_page)

    guide_page = st.Page(render_guide, title="How it works", url_path="how-it-works")
    results = results_page()
    page = st.navigation([search_page, results, guide_page], position="hidden")
    with st.container(key="sift_discovery"):
        with st.container(horizontal=True, vertical_alignment="center",
                          horizontal_alignment="distribute", key="sift_header"):
            st.html(landing.WORDMARK, width="content")
            with st.container(horizontal=True, width="content", vertical_alignment="center", key="sift_links"):
                st.page_link(search_page)
                st.page_link(results)
                st.page_link(guide_page)
                st.html(landing.ATLAS_LINK, width="content")
        if page.url_path == guide_page.url_path:
            page.run()
            return
        if jobs.active(DISCOVERY_RESULT_KEY, RELEVANCE_RESULT_KEY):
            return
        jobs.restore_inputs()
        load_checkpoint()
        # A background batch can finish while the researcher is on another page.
        finished = "_outcomes_requested_at" in st.session_state.get(RELEVANCE_RESULT_KEY, {})
        if page.url_path != results.url_path and ("_launch_screen" in st.session_state or finished):
            jobs.save_inputs()
            st.switch_page(results)
        page.run()
        jobs.save_inputs()


def restore_workspace(path):
    result, state = runs.replay(path)
    old = result["run"]
    runs.begin(result, config=old["config"], original=old["original"], widgets=old["widgets"], parent=old["run_id"])
    result["frozen"] = True
    widgets = old["widgets"]
    if not widgets and old["config"]:
        config = old["config"]
        widgets = {"search_species": config["species"], "search_terms": config["search_terms"],
                   "search_limit": config["limit"], "search_experiment_type": assay_label(config["assay"]),
                   "search_library_source": config["library_source"],
                   "search_strategy_native": config["library_strategy"], SHOW_ALL_STRATEGIES_KEY: True}
        result["run"]["widgets"] = widgets
    # Older checkpoints may have selected whole strategy families. Their resolved
    # config records the precise values used by discovery, including any narrowing.
    if old["config"] and ("search_strategy_categories" in widgets or "search_strategy_subcategories" in widgets):
        widgets = {**widgets, STRATEGY_KEY: list(old["config"]["library_strategy"])}
        widgets.pop("search_strategy_categories", None)
        widgets.pop("search_strategy_subcategories", None)
        result["run"]["widgets"] = widgets
    state.pop("_outcomes_requested_at", None)
    if source := result.get("audit_source"):
        st.session_state["study_source"] = source
        if source == "list":
            st.session_state["audit_gse_input"] = "\n".join(result["candidates"])
    for key, value in widgets.items():
        if key.startswith("search_"):
            st.session_state[key] = value
    st.session_state[DISCOVERY_RESULT_KEY] = result
    if state.get("rows"):
        st.session_state[RELEVANCE_RESULT_KEY] = state
    checkpoint(state)


def load_checkpoint():
    if (path := os.getenv("SIFTGEO_RESUME")) and not st.session_state.get("resume_loaded"):
        try:
            restore_workspace(path)
        except (ValueError, OSError, TypeError, KeyError, zipfile.BadZipFile) as error:
            st.error(f"Could not resume the verified run. {error}")
            st.stop()
        st.session_state["resume_loaded"] = True


def render_workspace():
    with st.container(key="sift_workspace"):
        landing.render_intro()
        with st.container(key="sift_query"):
            source = st.radio("Study source", list(STUDY_SOURCES), format_func=STUDY_SOURCES.get, horizontal=True,
                              key="study_source", label_visibility="collapsed")
            if source != "search":
                render_audit(source)
                return
            search = render_search_form()
        if search is not None:
            with st.container(key="sift_results"):
                render_search_results(*search)


def render_audit(source):
    """Load an explicit roster without keyword discovery, catalog exclusion or paid calls."""
    current = st.session_state.get(DISCOVERY_RESULT_KEY)
    if source == "list":
        text = st.text_area("GEO Series IDs or links", key="audit_gse_input", height=100,
                            placeholder="GSE138202, GSE88945, GSE207398",
                            help="Separate IDs or NCBI GEO links with spaces, commas, semicolons or new lines. "
                                 "Duplicates are screened once, in input order.")
        label = "Load GSE list"
    else:
        label = "Load CRC Atlas cohort"
    st.caption("CRC screening uses public GEO metadata, including for saved studies. CRC Atlas stays unchanged.")
    with st.container(horizontal=True, vertical_alignment="center"):
        load = st.button(label, key="load_audit", icon=":material/playlist_add:",
                         help="Start a new run. Download the current checkpoint first to keep it.")
        st.checkbox("Run in background", key="search_background",
                    help="Show progress and allow cancellation during screening and annotation.")
    if load:
        try:
            ids = AtlasRepository(supabase_catalog).saved() if source == "atlas" else workflow.study_accessions(text)
            result = workflow.audit_selection(ids, source)
            data = runs.download_bytes(result, {})
        except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
            st.error(f"Studies could not be loaded. {error}")
            return
        clear_relevance_state()
        st.session_state.pop(DISCOVERY_ERROR_KEY, None)
        st.session_state[DISCOVERY_RESULT_KEY] = current = result
        st.session_state["checkpoint_bytes"] = data
    if not current or current.get("audit_source") != source:
        return
    if source == "list":
        try:
            matches = workflow.study_accessions(text) == current["candidates"]
        except ValueError:
            matches = False
        if not matches:
            st.info("The IDs changed. Load the new list before screening.")
            return
    with st.expander(f"Loaded studies · {len(current['candidates']):,}"):
        st.dataframe({"gse": current["candidates"]}, hide_index=True, width="stretch", height="auto")
    render_relevance_screen(current)


def checkpoint_download(result):
    if data := st.session_state.get("checkpoint_bytes"):
        st.download_button("Download private checkpoint", data=data,
                           file_name=f"siftgeo-{result['run']['run_id']}.zip",
                           mime="application/zip", on_click="ignore")


def run_record(result):
    if source := result.get("audit_source"):
        st.caption(f"{STUDY_SOURCES[source]} · Read-only screening · {len(result['candidates']):,} studies")
    with st.expander("Run record and reviewer"):
        st.text_input("Reviewer ID (optional)", key="reviewer")
        st.caption("Private checkpoint with metadata, model responses and review evidence. Save before refreshing.")
        checkpoint_download(result)


def discovery_details(result):
    """Keep discovery-only downloads and optional all-candidate checks off the screening form."""
    if result and result.get("pending_stage"):
        st.info("Discovery paused. Continue discovery on the Search page.")
    elif not result or screening.supports_screening(result):
        st.info("No screening results yet. Screen studies on the Search page to see them here.")
    if result:
        with st.expander("Discovery details"):
            checkpoint_download(result)
            if result["candidates"] and not result.get("audit_source") and not result.get("pending_stage"):
                retrieval_controls(result)
                render_read_overlap(result)


def render_overall_results(rows, samples, state):
    in_tables = sum(row['outcome'] == 'In tables' for row in rows)
    if in_tables:
        st.markdown(f"**{in_tables:,} studies** · {samples:,} samples in review tables")
    elif any(row['outcome'] == 'Awaiting tables' for row in rows):
        st.caption("Accepted studies are awaiting review tables.")
    generation = st.session_state.get("run_chart_generation", 0)
    event = st.altair_chart(run_chart(rows), width="stretch",
                            key=f"run_outcomes_{state['check_raw_counts']}_{generation}",
                            on_select="rerun", selection_mode=RUN_SELECTION)
    outcome = selected_outcome(event, RUN_SELECTION)
    if not outcome:
        st.caption("Each study is counted once. Select a bar to see its studies.")
        return
    selected = [row for row in rows if row['outcome'] == outcome]
    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown(f"**{outcome} ({len(selected):,})**")
        if st.button("Clear selection", key="clear_run_outcome", type="tertiary"):
            st.session_state["run_chart_generation"] = generation + 1
            st.rerun()
    if selected:
        st.dataframe([{**row, "reason": review.study_reason(row["reason"])} for row in selected],
                     column_order=["gse", "reason"], hide_index=True, width="stretch",
                     column_config={"gse": "Study", "reason": st.column_config.TextColumn(
                         "Study title or interpretation note" if outcome == "In tables" else "Reason",
                         width="large")})


def render_results():
    result = st.session_state.get(DISCOVERY_RESULT_KEY)
    state = st.session_state.get(RELEVANCE_RESULT_KEY)
    request = st.session_state.pop("_launch_screen", None)
    if not result or not state:
        discovery_details(result)
        return
    strategies = result.get("library_strategies", ())
    check_counts = state.get("check_raw_counts", True)
    if request:
        requested_at, selected, auto_review, check_counts = request
        try:
            classifier = relevance.OpenAICRCRelevanceClassifier.from_env()
        except (OSError, ValueError) as error:
            st.error(f"Study screening could not start: {error}")
            request = None
            check_counts = state.get("check_raw_counts", True)
    state = screening_workspace(result, strategies, check_counts)
    if state is None:
        return
    if request:
        result["auto_review"] = auto_review
        with st.spinner("Screening studies", show_time=True):
            screen_relevance_candidates(selected, classifier, state, library_strategies=strategies,
                                        library_sources=result.get("library_sources", ()), discovery=result,
                                        requested_at=requested_at, auto_review=auto_review)
    if not state["rows"]:
        if finish_screen_timer(state):
            checkpoint(state)
        discovery_details(result)
        return
    with st.container(key="sift_workspace"):
        landing.results_intro(len(state["rows"]), len(result["candidates"]), state["check_raw_counts"])
        updates = st.container()
        overall, outcomes, tables, details = st.tabs(["Overall run", "Screening", "Review tables", "Run details"])
        with outcomes:
            auto = render_screen_results(result, state, strategies)
        with tables:
            render_catalog_preview(result["candidates"], state, auto_prepare=auto, updates=updates)
        # Render last so automatic preparation and manual retries appear on the same page load.
        outcomes_by_study, sample_count = run_outcomes(result["candidates"], state)
        with overall:
            render_overall_results(outcomes_by_study, sample_count, state)
        with details:
            run_record(result)
            review.render_citation_repairs(state.get("review_attempts", []), outcomes_by_study)
            retrieval_controls(result)
            render_read_overlap(result)


def matches_search(result, query, limit, sources, strategies):
    if result.get("audit_source"):
        return False
    if (result.get("library_sources"), result.get("library_strategies")) != (sources, strategies):
        return False
    config = result.get("run", {}).get("config")
    if result.get("manual_only"):
        return (config["species"] == st.session_state["search_species"].strip()
                and assay_label(config["assay"]) == st.session_state["search_experiment_type"])
    saved_query = result["query"]
    if result.get("frozen") and config and saved_query == build_search_query(config):
        saved_query = build_search_query({**config, "assay": assay_label(config["assay"])})
    return (saved_query, result.get("limit")) == (query, limit)


def warm_screening_client(config):
    if screening.supports_screening({"run": {"config": config}}):
        try:
            api_key, _ = relevance.OpenAICRCRelevanceClassifier.credentials()
        except (OSError, ValueError):
            # Discovery remains usable if the local model configuration cannot be read.
            return
        if api_key:
            OpenAIClient.for_session(api_key).warm_up()


def add_study(value, query, limit):
    gse = workflow.study_accession(value)
    current = st.session_state.get(DISCOVERY_RESULT_KEY)
    if current and current.get("audit_source"):
        raise ValueError("Use GSE list to change your study list, or run a new GEO search first.")
    draft, config = draft_configuration(st.session_state, accession=gse)
    sources = tuple(sorted(config["library_source"]))
    strategies = tuple(sorted(config["library_strategy"]))
    if current:
        if gse in current["candidates"]:
            raise ValueError(f"{gse} is already in this run.")
        if current.get("frozen") or current.get("pending_stage"):
            raise ValueError("Start a live search or finish discovery before adding a study.")
        if not matches_search(current, query, limit, sources, strategies):
            raise ValueError("The search settings changed. Restore them to add to this run or start a new search.")
    settings = dict(config={**config, "limit": 1}, original={**draft, "limit": 1},
                    widgets={k: v for k, v in st.session_state.items() if k.startswith("search_")})
    warm_screening_client(config)
    found = discover_candidates(build_search_query(config), limit=1, library_sources=sources,
                                library_strategies=strategies, run_options=settings,
                                defer_overlap=current["defer_overlap"] if current else st.session_state["search_defer_overlap"],
                                manual_accessions=(gse,), manual_only=True)
    if gse not in found["candidates"]:
        status = dict(found["visited"]).get(gse)
        if status == "saved":
            raise ValueError(f"{gse} is already saved in CRC Atlas.")
        if status == "mismatch":
            raise ValueError(f"{gse} has samples that do not match the selected library filters.")
        if status == "unverified":
            raise ValueError(f"Could not verify the sample metadata for {gse}. Check the library filters or retry.")
        raise ValueError(f"Could not find a public {gse} record matching the selected organism and experiment type.")
    updated = workflow.append_study(current, found, geo) if current else found
    state = st.session_state.get(RELEVANCE_RESULT_KEY, {}) if current else {}
    # Build the portable checkpoint before replacing a working session.
    data = runs.download_bytes(updated, state)
    if not current:
        clear_relevance_state()
    st.session_state.pop(DISCOVERY_ERROR_KEY, None)
    st.session_state[DISCOVERY_RESULT_KEY] = updated
    st.session_state["checkpoint_bytes"] = data
    return gse, len(updated["metadata"][gse]["records"])


def render_search_form():
    try:
        defaults = widget_defaults()
        recommendations = load_strategy_recommendations()
    except (OSError, ValueError, yaml.YAMLError) as error:
        st.error(f"Cannot load the search configuration or recommendation map: {error}")
        st.stop()

    def reset_defaults():
        st.session_state.pop("saved_workspace_inputs", None)
        st.session_state.pop("study_accession", None)
        st.session_state["search_background"] = False
        st.session_state["search_defer_overlap"] = True
        st.session_state.pop("checkpoint_bytes", None)
        for key, value in defaults.items():
            st.session_state[key] = list(value) if isinstance(value, list) else value
        st.session_state.pop(DISCOVERY_RESULT_KEY, None)
        st.session_state.pop(DISCOVERY_ERROR_KEY, None)
        clear_relevance_state()

    for key, value in defaults.items():
        if key not in st.session_state:
            st.session_state[key] = list(value) if isinstance(value, list) else value

    with st.container(key="gse_panel"):
        terms = st.session_state["search_terms"]
        summary = "Colorectal cancer" if terms and terms[0].lower() == "colorectal cancer" else "Search terms"
        suffix = "keyword" if len(terms) == 1 else "keywords"
        with st.expander(f"{summary} · {len(terms)} {suffix}", expanded=not terms, icon=":material/manage_search:",
                         key="keyword_panel"):
            st.multiselect(
                "Search terms", options=defaults["search_terms"], key="search_terms",
                accept_new_options=True, placeholder="Add a term and press Enter",
                help="GEO matches any of these terms, subject to the filters below.",
            )
        organism, assay, maximum = st.columns([1.15, 2.25, 1], gap="medium")
        with organism:
            st.text_input("Species / organism", key="search_species", placeholder="Homo sapiens")
        with assay:
            choices = tuple(dict.fromkeys((*GEO_SERIES_TYPES, defaults["search_experiment_type"])))
            st.selectbox("Experiment type", choices, key="search_experiment_type")
        with maximum:
            limit = st.number_input(
                "Study limit", min_value=1, max_value=10000, step=1, key="search_limit",
                help="Maximum number of new studies after skipping those already in CRC Atlas.",
            )
        source, strategy = st.columns(2, gap="medium")
        sources = source.multiselect(
            "Library source", GEO_LIBRARY_SOURCES, key="search_library_source",
            format_func=source_label, placeholder="Any source",
            help="Every sample must match one of the selected sources.",
        )
        recommended = recommended_strategies(sources, recommendations)
        with strategy:
            field = st.container()
            show_all = recommended is None or st.checkbox("Show all strategies", key=SHOW_ALL_STRATEGIES_KEY)
            selected = st.session_state[STRATEGY_KEY]
            options = [s for s in NATIVE_STRATEGIES if show_all or s in recommended or s in selected]
            field.multiselect("Exact GEO library strategy", options, key=STRATEGY_KEY,
                              placeholder="Any strategy",
                              help="Every sample must match a selected strategy. Leave empty for any strategy.")
            if not show_all and (extra := [s for s in selected if s not in recommended]):
                st.warning("Existing selections outside the recommendations: " + ", ".join(extra))

    direct, settings, preview = st.columns(3, gap="small")
    query = None
    search_error = None
    with preview.popover("Search preview", icon=":material/code:", width="stretch"):
        try:
            draft, resolved = draft_configuration(st.session_state)
        except ValueError as error:
            if not any(term.strip() for term in st.session_state["search_terms"]):
                st.caption("Add a search term to run a keyword search, or add a study by GEO accession above.")
            else:
                search_error = str(error)
        else:
            sources = resolved.get("library_source", [])
            strategies = resolved.get("library_strategy", [])
            metrics = st.columns(3)
            metrics[0].metric("Phrases", len(resolved["search_terms"]))
            metrics[1].metric("Sources", len(sources) if sources else "Any")
            metrics[2].metric("Strategies", len(strategies) if strategies else "Any")

            query_tab, yaml_tab = st.tabs(["Entrez query", "YAML settings"])
            export = configuration_yaml(draft, limit)
            query = build_search_query(resolved)
            with query_tab:
                st.caption("GEO Series query · [NCBI Series types](https://www.ncbi.nlm.nih.gov/geo/summary/)")
                st.code(query, language=None, wrap_lines=True)
                st.markdown("**Sample-level library filters**")
                st.markdown("Library source")
                st.caption(", ".join(map(source_label, sources)) if sources else "Any — no source filter")
                st.markdown("Library strategy")
                st.caption(", ".join(strategies) if strategies else "Any — no strategy filter")
            with yaml_tab:
                st.caption("Configuration for the GEO discovery script.")
                st.code(export, language="yaml", wrap_lines=True)

            st.download_button("Export configuration (YAML)", data=export, file_name="geo_search.yaml",
                               mime="application/yaml", icon=":material/download:", width="stretch",
                               on_click="ignore", help="Download a draft without modifying the project's YAML.")

    if search_error is not None:
        st.warning(search_error)
    with settings.popover("Execution options", icon=":material/tune:", width="stretch"):
        st.caption("Save a private checkpoint from Results before refreshing.")
        st.checkbox("Run in background", key="search_background",
                    help="Monitor or cancel discovery, read checks, screening and annotation while they run.")
        st.session_state.setdefault("search_defer_overlap", True)
        st.checkbox("Defer read overlap until export", key="search_defer_overlap",
                    help="Screen and prepare review tables first. Check read overlap in Results → Run details before exporting. "
                         "Clear this option before searching to run the check automatically after screening.")
    with direct.popover("Add a study", icon=":material/add:", width="stretch"):
        st.caption("The current organism, experiment type and library filters apply.")
        with st.form("add_study_form", border=False):
            value = st.text_input("GEO Series ID or link", key="study_accession", placeholder="GSE138202", max_chars=512)
            add = st.form_submit_button("Add study", key="add_study", width="stretch")
        if add:
            try:
                with st.spinner("Checking GEO and CRC Atlas…"):
                    gse, size = add_study(value, query, limit)
            except (OSError, HTTPException, ValueError, KeyError, TypeError, csv.Error) as error:
                st.error(f"Study not added. {error}")
            else:
                st.success(f"Added {gse} with {size:,} sample{'s' if size != 1 else ''}.")
        if st.session_state.get(DISCOVERY_RESULT_KEY, {}).get("manual_accessions"):
            st.caption("Run GEO search starts a new list. Use Add study to keep adding to this one.")
    with st.container(horizontal=True, vertical_alignment="center", key="sift_search_actions"):
        run_search = st.button("Run GEO search", key="run_search", type="primary",
                               icon=":material/search:", disabled=query is None)
        st.button("Reset defaults", key="reset_search", type="tertiary", on_click=reset_defaults)

    if query is None:
        current = st.session_state.get(DISCOVERY_RESULT_KEY)
        if not current or not current.get("manual_only"):
            return
        try:
            _, manual_config = draft_configuration(st.session_state, accession=current["manual_accessions"][0])
        except ValueError:
            return
        sources = manual_config["library_source"]
        strategies = manual_config["library_strategy"]
    library_sources = tuple(sorted(sources))
    library_strategies = tuple(sorted(strategies))
    progress = SearchProgress(with_library_filters=bool(library_sources or library_strategies)) if run_search else None
    return query, limit, library_sources, library_strategies, progress


def render_search_results(query, limit, library_sources, library_strategies, progress):
    search_parameters = (query, limit, library_sources, library_strategies)
    if progress is not None:
        st.session_state.pop("checkpoint_bytes", None)
        st.session_state.pop(DISCOVERY_RESULT_KEY, None)
        st.session_state.pop(DISCOVERY_ERROR_KEY, None)
        clear_relevance_state()
        try:
            draft, resolved = draft_configuration(st.session_state)
            warm_screening_client(resolved)
            settings = dict(config={**resolved, "limit": limit}, original={**draft, "limit": limit},
                            widgets={k:v for k,v in st.session_state.items() if k.startswith("search_")})
            options = dict(limit=limit, library_sources=library_sources, library_strategies=library_strategies,
                           run_options=settings, defer_overlap=st.session_state.get("search_defer_overlap", False))
            if st.session_state.get("search_background"):
                def background(job):
                    def update(stage, **counts):
                        job.update(f"{stage.capitalize()} - {counts['matched']:,} candidates, {counts['checked']:,} checked")
                    def show(ids):
                        job.update("Candidate list available", candidates=ids)
                    return discover_candidates(query, **options, on_progress=update,
                                               on_candidates=show, cancel=job.cancel), {}
                jobs.start(background)
            early = st.empty()
            def show_candidates(ids):
                early.dataframe({"gse": ids}, hide_index=True, width="stretch", height="auto")
            try:
                st.session_state[DISCOVERY_RESULT_KEY] = discover_candidates(
                    query, **options, on_progress=progress.update, on_candidates=show_candidates)
            finally:
                early.empty()
            checkpoint({})
        except (OSError, HTTPException, ValueError, KeyError, TypeError, csv.Error) as error:
            progress.stop()
            st.session_state[DISCOVERY_ERROR_KEY] = (search_parameters, str(error))

    error = st.session_state.get(DISCOVERY_ERROR_KEY)
    if error and error[0] == search_parameters:
        st.error(f"GEO discovery failed. {error[1]}")
    result = st.session_state.get(DISCOVERY_RESULT_KEY)
    if result and not result.get("audit_source"):
        if matches_search(result, *search_parameters):
            render_discovery_results(result)
            if result.get("pending_stage"):
                # Replace the pause notice and its button together when screening becomes available.
                with st.container():
                    retrieval_controls(result)
            else:
                render_relevance_screen(result, library_strategies=library_strategies)
        else:
            st.info("Your search parameters have changed. Run GEO search again to refresh the results.")


def run():
    try:
        st.secrets.get("SUPABASE_DATABASE_URL")
    except FileNotFoundError:
        pass
    with session_storage(st.session_state.setdefault("_siftgeo_cache", {})):
        render()
