"""SiftGeo: accession discovery and study eligibility screening."""

import csv
import os
import zipfile
from http.client import HTTPException
from io import StringIO
import json
from pathlib import Path
import sys
from time import time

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
from siftgeo import workflow, runs, screening  # noqa: E402
from siftgeo.workflow import effective_screening_row  # noqa: E402
from siftgeo.clients import AtlasRepository  # noqa: E402
from siftgeo.cache import CacheRepository, COUNT_CACHE_MAX_AGE  # noqa: E402, F401
from siftgeo.policy import library_match  # noqa: E402
from . import landing, how_it_works, jobs  # noqa: E402
from .search_progress import SearchProgress  # noqa: E402
from .screening_results import (  # noqa: E402
    SELECTION_NAME, filter_outcome, outcome_chart, selected_outcome,
)
from fetch_geo_data import (  # noqa: E402
    DEFAULT_SEARCH_CONFIG,
    GEO_LIBRARY_SOURCES,
    GEO_LIBRARY_STRATEGY_GROUPS,
    build_search_query,
    normalize_seq_text,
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
MAJOR_CATEGORIES = tuple(GEO_LIBRARY_STRATEGY_GROUPS)
SUBCATEGORY_PARENTS = {
    group: category
    for category, groups in GEO_LIBRARY_STRATEGY_GROUPS.items()
    for group in groups
}
NATIVE_STRATEGIES = geo.GEO_REPORTED_STRATEGIES
STRATEGY_KEYS = (
    "search_strategy_categories",
    "search_strategy_subcategories",
    "search_strategy_native",
)
STRATEGY_RECOMMENDATIONS = Path(__file__).resolve().with_name("library_strategy_recommendations.yaml")
SHOW_ALL_STRATEGIES_KEY = "search_show_all_strategies"
ALL_STRATEGY_SELECTORS = dict(zip(STRATEGY_KEYS, (
    MAJOR_CATEGORIES, tuple(SUBCATEGORY_PARENTS), NATIVE_STRATEGIES,
)))
DEFAULT_LIMIT = 10
DISCOVERY_RESULT_KEY = "discovery_result"
DISCOVERY_ERROR_KEY = "discovery_error"
RELEVANCE_RESULT_KEY = "crc_relevance_results"
RELEVANCE_LIMIT_KEY = "crc_relevance_limit"
RELEVANCE_WORKERS = 6


def discovery_geo_records(gse, _pace):
    """Read only the Series and Sample attributes retained for this search session."""
    return workflow.read_geo_records(geo, gse, _pace)


def study_library_match(records, filters):
    return library_match(records, filters, geo.field_values, geo.EXPORT_FIELDS, geo.MISSING_MATERIAL)


def discover_candidates(query, *, limit=DEFAULT_LIMIT, library_sources=(), library_strategies=(),
                        on_progress=None, on_candidates=None, defer_overlap=False, run_options=None, cancel=None):
    return workflow.discover(query, geo=geo, atlas=AtlasRepository(supabase_catalog),
        read_records=discovery_geo_records, populate=metadata_cache.populate, complete=completed_studies,
        limit=limit, library_sources=library_sources, library_strategies=library_strategies,
        workers=RELEVANCE_WORKERS, on_progress=on_progress, on_candidates=on_candidates,
        defer_overlap=defer_overlap, run_options=run_options, cancel=cancel)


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
        st.info("SRA overlap will be checked automatically for included studies after screening.")
        label = "Check all candidates now"
    elif status == "pending":
        st.info("Read overlap is pending. Screening can proceed. Check overlap before exporting accepted studies.")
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
    with st.container(key="discovery_results_panel"):
        section_header("Discovery results")
        found, skipped = st.columns(2)
        found.metric("New studies found", f"{len(result['candidates']):,}")
        skipped.metric("Saved studies skipped", f"{len(result['excluded']):,}")
        if filtered := result.get('library_skipped'):
            st.caption(f"Library filters skipped {filtered['mismatch']:,} studies with nonmatching values "
                       f"and {filtered['unverified']:,} with incomplete sample metadata.")
        if result["candidates"]:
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
    for key in (RELEVANCE_RESULT_KEY, RELEVANCE_LIMIT_KEY):
        st.session_state.pop(key, None)


def screen_raw_counts(gse, pace, *, series=None, records=None, review_preview=None):
    return CacheRepository(supp_file_checker, relevance, clock=time).verify(
        gse, pace, series=series, records=records, review_preview=review_preview)


def completed_studies(items, process, stop):
    return workflow.completed_studies(items, process, stop, RELEVANCE_WORKERS)


def checkpoint(state):
    discovery = st.session_state.get(DISCOVERY_RESULT_KEY)
    if discovery and "run" in discovery:
        st.session_state.pop("checkpoint_path", None)
        try:
            st.session_state["checkpoint_path"] = runs.save(discovery, state)
        except (ValueError, TypeError, KeyError, OSError, csv.Error) as error:
            st.warning(f"Checkpoint could not be saved. Keep this session open. {error}")


def screen_relevance_candidates(selected, classifier, state, *, library_strategies=(), library_sources=(), discovery=None):
    if state.get("model") and state["model"] != classifier.model:
        st.error("The screening model changed. Restore the previous GEO_LLM_MODEL or start a new run.")
        return
    def execute(report, cancel=None):
        screening.screen(selected, classifier, state, geo=geo, relevance=relevance,
                         discovery_geo_records=discovery_geo_records, screen_raw_counts=screen_raw_counts,
                         library_strategies=library_strategies, library_sources=library_sources,
                         discovery=discovery, completed_studies=completed_studies, report=report,
                         refresh=metadata_cache.refresh_overlap, cancel=cancel)
        return discovery, state

    if discovery and st.session_state.get("search_background") is True:
        def background(job):
            def update(n, warning):
                job.update(f"Screened {n:,} of {len(selected):,} studies", warning=warning)
            return execute(update, job.cancel)
        jobs.start(background)

    progress = st.progress(0, text="Checking study eligibility and count availability...")
    def report(completed, warning):
        st.session_state[RELEVANCE_RESULT_KEY] = state
        if warning:
            st.warning(warning)
        progress.progress(completed / len(selected), text=f"Screened {completed:,} of {len(selected):,} selected studies")
    try:
        execute(report)
    finally:
        progress.empty()
        checkpoint(state)
        st.session_state[RELEVANCE_RESULT_KEY] = state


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
        st.caption('Review the original reason and choose whether to include or exclude a study. '
                   'Inclusion still requires verified counts and subsequent condition annotation.')
        gse = st.selectbox('Study to review', uncertain, key='crc_manual_review_study')
        original = state['rows'][gse]
        current = effective_screening_row(state, gse)['decision']
        st.text(screening_rationale(original))
        st.caption(f'Current decision: {current}.')
        st.link_button('Open GEO record', f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}')
        can_include = original.get('raw_counts') == 'Available' and gse in state['metadata']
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


def render_relevance_screen(discovery, *, library_strategies=()):
    """An explicit, separately billable step; never publish to curated CSVs."""
    candidates = discovery['candidates']
    if not candidates:
        return
    if not screening.supports_screening(discovery):
        st.info("Discovery is available for this assay. The current count verifier supports expression profiling by high throughput sequencing only.")
        return
    # Incompatible results must not be reused under a different selection policy.
    policy = screening.policy_versions(relevance, library_strategies)
    state = st.session_state.get(RELEVANCE_RESULT_KEY)
    if state is None or any(state.get(key) != value for key, value in policy.items()):
        if state and discovery.get("frozen"):
            st.error("This checkpoint uses a different screening policy. Review its offline results or refresh discovery.")
            return
        state = {**policy, 'rows': {}, 'metadata': {}, 'manual_decisions': {}}
        st.session_state[RELEVANCE_RESULT_KEY] = state
    rows = state['rows']
    with st.container(key="crc_relevance_panel"):
        section_header("Study eligibility screening")
        limit = st.number_input("Studies to screen in this run", min_value=1, max_value=len(candidates),
                                value=min(25, len(candidates)), step=1, key=RELEVANCE_LIMIT_KEY, width=320)
        show_rationale = st.toggle("Show screening rationale", key="show_crc_screening_rationale",
                                   help="Show the short reason for each decision and supporting GEO evidence.")
        pending = [gse for gse in candidates if gse not in rows]
        st.caption(f"{len(pending):,} candidates available; up to {min(limit, len(pending)):,} will be screened in this run.")
        st.caption("Assess colorectal relevance and verify count availability" +
                   (", reported library strategy and actual sequencing method." if library_strategies else "."))
        if st.button("Screen study eligibility (LLM)", key="check_crc_relevance", type="primary", disabled=not pending,
                     icon=":material/fact_check:"):
            try:
                classifier = relevance.OpenAICRCRelevanceClassifier.from_env()
            except (OSError, ValueError) as error:
                st.error(f"Study screening could not start: {error}")
            else:
                with st.spinner("Screening studies", show_time=True):
                    screen_relevance_candidates(pending[:limit], classifier, state, library_strategies=library_strategies,
                                                library_sources=discovery.get('library_sources', ()), discovery=discovery)
        retry = [gse for gse in candidates if rows.get(gse, {}).get("decision") == "unverified"]
        if retry and st.button("Retry unverified studies", key="retry_unverified",
                               help="Recheck failed lookups. Uncached model requests can incur charges."):
            try:
                classifier = relevance.OpenAICRCRelevanceClassifier.from_env()
                screen_relevance_candidates(retry[:limit], classifier, state, library_strategies=library_strategies,
                                            library_sources=discovery.get("library_sources", ()), discovery=discovery)
            except (OSError, ValueError) as error:
                st.error(f"Retry could not start: {error}")
        if rows:
            times = {event["gse"]: event.get("timing", {}) for event in state.get("history", [])
                     if event["stage"] == "screening"}
            if timing := state.get('screen_timing'):
                stages = timing['stages']
                batches = state.get("batches", [])
                if len(batches) > 1 and all("timing" in batch for batch in batches):
                    total = sum(batch["timing"]["elapsed"] for batch in batches)
                    st.markdown(f"**Screening time** · {total:.1f} s across {len(batches)} batches "
                                f"· {timing['elapsed']:.1f} s in the latest batch")
                else:
                    st.markdown(f"**Screening time** · {timing['elapsed']:.1f} s")
                with st.expander("Screening time breakdown"):
                    st.caption(f"Latest batch of {timing['completed']} studies. Time summed across parallel workers "
                               f"· GEO metadata {stages.get('metadata', 0):.1f} s · Count verification "
                               f"{stages.get('counts', 0):.1f} s · Eligibility assessment {stages.get('relevance', 0):.1f} s")
                    if any(times.values()):
                        st.caption("Latest attempt per study, in seconds. Times exclude waiting for a worker. "
                                   "A blank stage was skipped.")
                        breakdown = pd.DataFrame.from_dict(times, orient="index").reindex(
                            columns=["elapsed", "metadata", "counts", "relevance"])
                        breakdown.columns = ["Total", "GEO metadata", "Count checks", "Eligibility"]
                        if len(breakdown) > 20:
                            st.caption("Showing the 20 slowest studies. The review CSV includes all timings.")
                        st.table(breakdown.nlargest(20, "Total").style.format("{:.2f}", na_rep=""))
            decisions = [effective_screening_row(state, gse) for gse in candidates if gse in rows]
            st.markdown("**Screening outcomes**")
            st.caption(f"{len(decisions):,} of {len(candidates):,} candidates assessed. Select a bar to view its studies.")
            event = st.altair_chart(outcome_chart(decisions), width="stretch",
                                    key=f"screening_outcomes_{state.get('chart_generation', 0)}",
                                    on_select="rerun", selection_mode=SELECTION_NAME)
            outcome = selected_outcome(event)
            if outcome and st.button("Show all studies", key="clear_screening_outcome", type="tertiary"):
                state['chart_generation'] = state.get('chart_generation', 0) + 1
                st.session_state[RELEVANCE_RESULT_KEY] = state
                st.rerun()
            st.caption("Yellow includes uncertain studies and studies that could not be verified. Only accepted studies with verified counts advance.")
            fields = ['gse', 'decision']
            if library_strategies:
                fields.extend(('library_strategy_match', 'matching_gsm', 'actual_strategy_match', 'actual_strategies'))
            fields.extend(('raw_counts', 'count_evidence', 'feature_level', 'screen_seconds'))
            if any(row["decision"] == "unverified" for row in decisions):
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
                    if row["decision"] == "unverified":
                        issue = row["reason"]
                        if row.get("count_status") in ("lookup_failed", "unverified"):
                            issue = proof.get("verification_issue") or proof.get("detail") or issue
                        values["verification_issue"] = " ".join(issue.split())
                if library_strategies:
                    check = row.get('strategy_check', {})
                    default_status = 'Not checked' if row.get('raw_counts') == 'Not available' else 'unverified'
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
                    'Counts', help='Available includes verified raw integer counts and RSEM expected counts.',
                ),
                'count_evidence': 'Count evidence', 'reason': 'Screening rationale',
                'feature_level': st.column_config.TextColumn(
                    'Feature level', help='Check transcript or mixed counts separately before gene-level analysis.'),
                'screen_seconds': st.column_config.NumberColumn('Time (s)', format='%.2f'),
                'verification_issue': st.column_config.TextColumn('Verification issue', width='large'),
            })
            if show_rationale and visible_rows:
                with st.expander("Study rationale and GEO evidence"):
                    gse = st.selectbox("Study", [row['gse'] for row in visible_rows], key="crc_rationale_study")
                    row = rows[gse]
                    effective = effective_screening_row(state, gse)
                    st.text(screening_rationale(effective))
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
                st.download_button("Download accepted accessions (CSV)", disabled=runs.overlap_pending(discovery),
                                   data="gse\n" + "\n".join(accepted) + "\n", file_name="geo_crc_relevant_candidates.csv",
                                   mime="text/csv", on_click="ignore")
            audit = StringIO(newline='')
            stage_fields = ['metadata_seconds', 'counts_seconds', 'relevance_seconds']
            audit_fields = [*review_fields, *stage_fields, 'decision_source', 'automated_decision', 'automated_reason',
                            'count_verification', 'cohort_evidence']
            if library_strategies:
                audit_fields.append('actual_strategy_evidence')
            writer = csv.DictWriter(audit, fieldnames=audit_fields)
            writer.writeheader()
            writer.writerows({**row, 'decision_source': 'manual' if row['decision'] != rows[row['gse']]['decision'] else 'automated',
                              **{k: times.get(row['gse'], {}).get(k.removesuffix('_seconds')) for k in stage_fields},
                              'automated_decision': rows[row['gse']]['decision'],
                              'automated_reason': rows[row['gse']]['reason'],
                              'count_verification': json.dumps(rows[row['gse']].get("count_verification", {})),
                              'cohort_evidence': json.dumps(rows[row['gse']].get("evidence", []))}
                             for row in table)
            st.download_button("Download screening review (CSV)", data=audit.getvalue(),
                               file_name="geo_crc_relevance_review.csv", mime="text/csv", on_click="ignore")

    render_catalog_preview(candidates, state)


def prepare_catalog_preview(included, retained, classifier, *, previous=None):
    progress = st.progress(0, text="Preparing study annotations and sample rows...")
    def report(n):
        progress.progress(n / len(included), text=f"Processed {n:,} of {len(included):,} studies")
    try:
        return screening.prepare_catalog_preview(included, retained, classifier, previous=previous,
            geo=geo, catalog=supabase_catalog, atlas=AtlasRepository(supabase_catalog), report=report,
            workers=RELEVANCE_WORKERS)
    finally:
        progress.empty()


def condition_review_tables(preview, retained, decisions):
    return workflow.review_tables(preview, retained, decisions, geo, supabase_catalog.SAMPLE_FIELDS)


def render_condition_review(preview, retained):
    with st.expander("Studies requiring condition review"):
        st.dataframe(preview['condition_reviews'], hide_index=True, width="stretch")
        gse = st.selectbox('Study for condition review', [row['GEO accession'] for row in preview['condition_reviews']],
                           key='condition_review_study')
        st.link_button('View study in GEO', f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}')
        decisions = dict(preview['condition_decisions'])
        previous = decisions.get(gse, {})
        if st.toggle('Clarify sample conditions', key=f'clarify_conditions_{gse}'):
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


def render_catalog_preview(candidates, state):
    included = tuple(gse for gse in candidates if gse in state['rows']
                     and effective_screening_row(state, gse)['decision'] == 'include')
    if not included:
        return

    with st.container(key="catalog_preview_panel"):
        section_header("Review studies and samples", "DRAFT")
        st.caption("The draft includes eligible studies with identifiable sample conditions. "
                   "Each uncached annotation uses a billable OpenAI request and may use one additional "
                   "request to repair missing or invalid citations.")
        preview = state.get('catalog_preview')
        if st.button("Prepare review tables (LLM)", key="prepare_catalog_preview", icon=":material/table_view:"):
            classifier = None
            try:
                classifier = geo.make_condition_classifier('llm')
                if st.session_state.get("search_background") is True:
                    discovery = st.session_state[DISCOVERY_RESULT_KEY]
                    def background(job):
                        try:
                            prepared = screening.prepare_catalog_preview(
                                included, state["metadata"], classifier, geo=geo, catalog=supabase_catalog,
                                atlas=AtlasRepository(supabase_catalog), workers=RELEVANCE_WORKERS,
                                previous=preview or state.get("previous_preview"), cancel=job.cancel,
                                report=lambda n: job.update(f"Processed {n:,} of {len(included):,} studies"))
                            if prepared is not None:
                                state["catalog_preview"] = prepared
                                state.pop("changed_studies", None)
                                state.pop("previous_preview", None)
                        finally:
                            screening.collect_provenance(state, classifier)
                        return discovery, state
                    jobs.start(background)
                with st.spinner("Preparing review tables", show_time=True):
                    preview = prepare_catalog_preview(included, state['metadata'], classifier, previous=preview or state.get("previous_preview"))
            except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
                screening.collect_provenance(state, classifier)
                state.setdefault("annotation_failures", []).append({"error": str(error), "time": runs.utc()})
                checkpoint(state)
                st.error(f"Could not prepare the review tables. {error}")
            else:
                screening.collect_provenance(state, classifier)
                state['catalog_preview'] = preview
                state.pop('changed_studies', None)
                state.pop("previous_preview", None)
                checkpoint(state)
                st.session_state[RELEVANCE_RESULT_KEY] = state

        if (preview and not state.get('changed_studies') and preview['accessions'] == included and 'annotations' in preview
                and all('conditions_by_gsm' in row for row in preview['annotations'].values())):
            if timing := preview.get('timings'):
                st.markdown(f"**Review preparation time** · {timing['elapsed']:.1f} s")
                with st.expander("Review preparation time breakdown"):
                    st.caption(f"Catalog lookup {timing['catalog']:.1f} s · Annotation {timing['annotation']:.1f} s · "
                               f"Table assembly {timing['tables']:.1f} s")
            if errors := preview.get('annotation_errors'):
                st.warning("Some annotations failed. These studies remain eligible but are missing from the draft. "
                           "Preparing the tables again retries failed studies and reuses validated cached annotations.")
                st.dataframe([{"GEO accession": gse, "Annotation error": reason} for gse, reason in errors.items()],
                             hide_index=True, width="stretch")
            if notes := preview.get("interpretation_notes"):
                with st.expander("Reported condition labels and interpretation", expanded=True):
                    for accession, note in notes.items():
                        st.caption(f"{accession} · {note}")
            if preview['unresolved']:
                count = len(preview['unresolved'])
                label = "study was" if count == 1 else "studies were"
                st.warning(f"{count:,} {label} held for review because GEO metadata could not establish interpretable conditions for all samples.")
            if preview['condition_reviews']:
                render_condition_review(preview, state['metadata'])
            if not preview['studies']:
                st.info("No validated study rows are ready for review.")
                return
            st.caption("Review the proposed study and sample rows below.")
            studies_tab, samples_tab = st.tabs(["Studies", "Samples"])
            with studies_tab:
                hidden = geo.RETIRED_STUDY_FIELDS.union({'count_status', 'count_terms'})
                study_rows = [
                    {field: value for field, value in row.items() if field not in hidden}
                    for row in preview['studies']
                ]
                st.dataframe(study_rows, hide_index=True, width="stretch")
            with samples_tab:
                st.dataframe(preview['samples'], hide_index=True, width="stretch",
                             column_order=['gsm', 'condition', *(field for field in preview['samples'][0]
                                                               if field not in ('gsm', 'condition'))])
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


def strategy_selector_options(recommended, current_values):
    """Narrow menus at all levels while preserving previously chosen selectors."""
    if recommended is None:
        return ALL_STRATEGY_SELECTORS.copy(), []
    visible_groups = {
        group for groups in GEO_LIBRARY_STRATEGY_GROUPS.values()
        for group, strategies in groups.items() if recommended.intersection(strategies)
    }
    visible_categories = {SUBCATEGORY_PARENTS[group] for group in visible_groups}
    visible = dict(zip(STRATEGY_KEYS, (visible_categories, visible_groups, recommended)))
    options, retained = {}, []
    for key, all_values in ALL_STRATEGY_SELECTORS.items():
        selected = set(current_values.get(key, ()))
        options[key] = tuple(value for value in all_values if value in visible[key] or value in selected)
        retained.extend(value for value in all_values if value in selected and value not in visible[key])
    return options, retained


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
        **{key: [] for key in STRATEGY_KEYS},
        SHOW_ALL_STRATEGIES_KEY: False,
        "search_limit": resolved.get("limit", DEFAULT_LIMIT),
    }
    # Preserve the original granularity of any saved strategy selectors.
    selector_levels = {
        normalize_seq_text(value): (key, value)
        for key, values in zip(STRATEGY_KEYS, (MAJOR_CATEGORIES, SUBCATEGORY_PARENTS, NATIVE_STRATEGIES))
        for value in values
    }
    saved = raw.get("library_strategy") or []
    for selector in [saved] if isinstance(saved, str) else saved:
        key, label = selector_levels[normalize_seq_text(selector)]
        if label not in defaults[key]:
            defaults[key].append(label)
    return defaults


def draft_configuration(values):
    """Build a YAML-compatible draft and validate it with the discovery script."""
    terms = list(dict.fromkeys(term.strip() for term in values["search_terms"] if term.strip()))
    categories, groups, exact = (values[key] for key in STRATEGY_KEYS)
    selected_exact = set(exact)
    narrowed_groups = {group for group_map in GEO_LIBRARY_STRATEGY_GROUPS.values()
                       for group, strategies in group_map.items() if selected_exact.intersection(strategies)}
    narrowed_categories = {SUBCATEGORY_PARENTS[group] for group in set(groups) | narrowed_groups}
    selectors = [*(category for category in categories if category not in narrowed_categories),
                 *(group for group in groups if group not in narrowed_groups), *exact]
    draft = {
        "species": values["search_species"].strip(),
        "assay": values["search_experiment_type"],
        "search_terms": terms,
        "library_source": list(values["search_library_source"]),
        "library_strategy": selectors,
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


def render():
    st.set_page_config(
        page_title="SiftGeo | CRC Study Atlas",
        page_icon="🧬",
        layout="wide",
        initial_sidebar_state="collapsed",
    )
    st.html(APP_ROOT / "app.css")

    search_page = st.Page(render_workspace, title="Search", default=True)
    guide_page = st.Page(lambda: how_it_works.render(search_page), title="How it works", url_path="how-it-works")
    page = st.navigation([search_page, guide_page], position="hidden")
    with st.container(key="sift_discovery"):
        with st.container(horizontal=True, vertical_alignment="center",
                          horizontal_alignment="distribute", key="sift_header"):
            st.html(landing.WORDMARK, width="content")
            with st.container(horizontal=True, width="content", vertical_alignment="center", key="sift_links"):
                st.page_link(search_page)
                st.page_link(guide_page)
                st.html(landing.ATLAS_LINK, width="content")
        if page.url_path == guide_page.url_path:
            st.session_state["visited_workflow_guide"] = True
        page.run()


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
    for key, value in widgets.items():
        if key.startswith("search_"):
            st.session_state[key] = value
    st.session_state[DISCOVERY_RESULT_KEY] = result
    if state.get("rows"):
        st.session_state[RELEVANCE_RESULT_KEY] = state
    checkpoint(state)


def render_workspace():
    if jobs.active(DISCOVERY_RESULT_KEY, RELEVANCE_RESULT_KEY):
        return
    if (path := os.getenv("SIFTGEO_RESUME")) and not st.session_state.get("resume_loaded"):
        try:
            restore_workspace(path)
        except (ValueError, OSError, TypeError, KeyError, zipfile.BadZipFile) as error:
            st.error(f"Could not resume the verified run. {error}")
            st.stop()
        st.session_state["resume_loaded"] = True
    # Streamlit removes page-specific widgets when navigating. Keep the editable
    # settings so opening the guide mid-review preserves the researcher's work.
    if st.session_state.pop("visited_workflow_guide", False):
        for key, value in st.session_state.get("saved_workspace_inputs", {}).items():
            if key not in st.session_state:
                st.session_state[key] = value
    with st.container(key="sift_workspace"):
        with st.container(key="sift_query"):
            st.html(landing.SEARCH_INTRO)
            search = render_search_form()
        if search is not None:
            with st.container(key="sift_results"):
                render_search_results(*search)
        with st.container(key="sift_guide"):
            landing.render_guide()
    review_controls = {RELEVANCE_LIMIT_KEY, "show_crc_screening_rationale", "crc_manual_review_study",
                       "crc_rationale_study"}
    st.session_state["saved_workspace_inputs"] = {
        key: value for key, value in st.session_state.items()
        if key.startswith("search_") or key in review_controls
    }


def render_search_form():
    try:
        defaults = widget_defaults()
        recommendations = load_strategy_recommendations()
    except (OSError, ValueError, yaml.YAMLError) as error:
        st.error(f"Cannot load the search configuration or recommendation map: {error}")
        st.stop()

    def reset_defaults():
        st.session_state["search_background"] = False
        st.session_state["search_defer_overlap"] = False
        for key, value in defaults.items():
            st.session_state[key] = list(value) if isinstance(value, list) else value
        st.session_state.pop(DISCOVERY_RESULT_KEY, None)
        st.session_state.pop(DISCOVERY_ERROR_KEY, None)
        clear_relevance_state()

    for key, value in defaults.items():
        if key not in st.session_state:
            st.session_state[key] = list(value) if isinstance(value, list) else value

    with st.container(key="gse_panel"):
        st.multiselect(
            "Search terms", options=defaults["search_terms"], key="search_terms",
            accept_new_options=True, placeholder="Add a search term and press Enter",
            help="Search terms are joined with OR. Organism and experiment type are applied as AND filters.",
        )
        organism, assay, maximum = st.columns([1.15, 2.25, 1], gap="medium")
        with organism:
            st.text_input("Species / organism", key="search_species", placeholder="Homo sapiens")
        with assay:
            choices = tuple(dict.fromkeys((*GEO_SERIES_TYPES, defaults["search_experiment_type"])))
            st.selectbox("Experiment type", choices, key="search_experiment_type")
        with maximum:
            limit = st.number_input(
                "Maximum new studies", min_value=1, max_value=10000, step=1, key="search_limit",
                help="Maximum number of new GEO accessions returned after skipping studies already in CRC Atlas.",
            )

    with st.expander("Library filters", expanded=False, key="gsm_panel"):
        st.caption("Run GEO search checks the reported library source and strategy for every sample. "
                   "Only studies matching all selected fields appear in discovery results.")
        sources = st.multiselect(
            "Library source", GEO_LIBRARY_SOURCES, key="search_library_source",
            format_func=source_label, placeholder="Any library source",
            help="Select one or more reported GSM library sources. Leave blank for no source filter.",
        )
        st.markdown("**Library strategy**")
        show_all = st.checkbox("Show all strategies", key=SHOW_ALL_STRATEGIES_KEY,
                               help="Display the entire GEO vocabulary, including values outside the curated recommendations.")
        recommended = recommended_strategies(sources, recommendations)
        narrowed = recommended is not None and not show_all
        menu_values = recommended if narrowed else None
        options, retained = strategy_selector_options(menu_values, st.session_state)
        if narrowed:
            st.caption(f"**{len(recommended)} of {len(NATIVE_STRATEGIES)} strategies recommended** for your selected sources. "
                       "Knowledge-based guidance, not an NCBI compatibility rule.")
        elif show_all:
            st.caption(f"All {len(NATIVE_STRATEGIES)} strategies are available; recommendations are overridden.")
        elif sources:
            st.caption(f"A selected source has no curated recommendation. All {len(NATIVE_STRATEGIES)} strategies remain available.")
        else:
            st.caption(f"Choose a library source to narrow recommendations. All {len(NATIVE_STRATEGIES)} strategies are available.")
        if retained:
            st.warning("Existing selections outside the recommendations have been retained: " + ", ".join(retained) + ".")
        st.caption("An exact strategy narrows its subcategory, and a subcategory narrows its major category. "
                   "Selections in separate branches are alternatives.")
        categories, groups = st.columns(2)
        with categories:
            st.multiselect("Major category", options[STRATEGY_KEYS[0]], key=STRATEGY_KEYS[0],
                           placeholder="Choose a major category")
        with groups:
            st.multiselect("Subcategory", options[STRATEGY_KEYS[1]], key=STRATEGY_KEYS[1],
                           placeholder="Choose a subcategory",
                           help="Choose a biological subcategory, such as Conventional RNA-seq.")
        st.multiselect("Exact GEO library strategy", options[STRATEGY_KEYS[2]], key=STRATEGY_KEYS[2],
                       placeholder="Choose individual strategies, e.g. RNA-Seq or scRNA-seq")
        browse_values = recommended if narrowed else set(NATIVE_STRATEGIES)
        browse_rows = [
            {"Category": category, "Subcategory": group,
             "Reported strategy": ", ".join(value for value in strategies if value in browse_values)}
            for category, group_map in GEO_LIBRARY_STRATEGY_GROUPS.items()
            for group, strategies in group_map.items()
            if browse_values.intersection(strategies)
        ]
        with st.expander(f"Browse {len(browse_values)} recommended strategies" if narrowed
                         else f"Browse all {len(NATIVE_STRATEGIES)} strategies"):
            st.caption(f"{len({row['Category'] for row in browse_rows})} major categories · {len(browse_rows)} subcategories")
            st.table(browse_rows)

    query = None
    search_error = None
    with st.expander("Search preview", expanded=False, key="review_panel"):
        try:
            draft, resolved = draft_configuration(st.session_state)
        except ValueError as error:
            search_error = str(error)
            if not any(term.strip() for term in st.session_state["search_terms"]):
                search_error = "Add at least one search term to run GEO discovery."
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
    with st.expander("Execution options"):
        st.checkbox("Run in background", key="search_background",
                    help="Monitor or cancel discovery, read checks, screening and annotation while they run.")
        st.checkbox("Check read overlap manually", key="search_defer_overlap",
                    help="By default, SRA runs after eligibility screening for included studies. "
                         "Select this to check all candidates on demand before export.")
    with st.container(horizontal=True, vertical_alignment="center", key="sift_search_actions"):
        run_search = st.button("Run GEO search", key="run_search", type="primary",
                               icon=":material/search:", disabled=query is None)
        st.button("Reset defaults", key="reset_search", type="tertiary", on_click=reset_defaults)
    if query is None:
        return
    library_sources = tuple(sorted(sources))
    library_strategies = tuple(sorted(strategies))
    progress = SearchProgress(with_library_filters=bool(library_sources or library_strategies)) if run_search else None
    return query, limit, library_sources, library_strategies, progress


def render_search_results(query, limit, library_sources, library_strategies, progress):
    search_parameters = (query, limit, library_sources, library_strategies)
    if progress is not None:
        st.session_state.pop(DISCOVERY_RESULT_KEY, None)
        st.session_state.pop(DISCOVERY_ERROR_KEY, None)
        clear_relevance_state()
        try:
            draft, resolved = draft_configuration(st.session_state)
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
    if result:
        saved_query = result["query"]
        config = result.get("run", {}).get("config")
        if result.get("frozen") and config and saved_query == build_search_query(config):
            saved_query = build_search_query({**config, "assay": assay_label(config["assay"])})
        if (saved_query, result.get("limit"), result.get("library_sources"),
                result.get("library_strategies")) == search_parameters:
            render_discovery_results(result)
            with st.expander("Run record and reviewer"):
                st.text_input("Reviewer ID (optional)", key="reviewer")
                st.caption("Keep the checkpoint private. It includes retained metadata, model responses and curator evidence.")
                download = st.empty()
            overlap_panel = st.container()
            if not result.get("pending_stage"):
                render_relevance_screen(result, library_strategies=library_strategies)
            with overlap_panel:
                retrieval_controls(result)
                render_read_overlap(result)
            if (path := st.session_state.get("checkpoint_path")) and path.is_file():
                download.download_button("Download private checkpoint", data=path.read_bytes(),
                                         file_name=f"siftgeo-{path.parent.name}.zip",
                                         mime="application/zip", on_click="ignore")
        else:
            st.info("Your search parameters have changed. Run GEO search again to refresh the results.")


def run():
    try:
        st.secrets.get("SUPABASE_DATABASE_URL")
    except FileNotFoundError:
        pass
    render()
