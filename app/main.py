"""SiftGeo: accession discovery and study eligibility screening."""

import csv
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import contextmanager, suppress
from hashlib import sha256
from http.client import HTTPException
from io import StringIO
from itertools import islice
import json
from pathlib import Path
import re
import sys
from tempfile import NamedTemporaryFile
from threading import Event
from time import perf_counter, time
from urllib.error import HTTPError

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
from . import landing, how_it_works  # noqa: E402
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
SCREENING_RESULT_VERSION = 3
RAW_COUNT_RESULT_VERSION = 5
COUNT_CACHE_MAX_AGE = 24 * 60 * 60
COUNT_METADATA_FIELDS = ("supplementary_file", "data_processing", "library_strategy", "title", "description")
RAW_COUNT_SOURCES = {
    'submitter_supplementary': 'Supplementary file',
    'submitter_series_matrix': 'NCBI',
    'ncbi_generated': 'NCBI',
}


def discovery_geo_records(gse, _pace):
    """Read only the Series and Sample attributes retained for this search session."""
    series, records = geo.fetch_series_and_samples(gse, _pace)
    return geo.retain_series_metadata(series), records


def library_value(value):
    return re.sub(r'[\s_-]+', ' ', value.casefold()).strip()


def study_library_match(records, filters):
    """Every GSM must report an allowed value for every selected field."""
    missing = not records
    for record in records.values():
        for field, allowed in filters.items():
            values = {library_value(value) for value in geo.field_values(record, geo.EXPORT_FIELDS[field]).splitlines()}
            reported = values - geo.MISSING_MATERIAL - {'not reported'}
            if reported - allowed:
                return 'mismatch'
            if not reported or reported != values:
                missing = True
    return 'unverified' if missing else 'matched'


def discover_candidates(query, *, limit=DEFAULT_LIMIT, library_sources=(), library_strategies=(), on_progress=None):
    """Collect unique, unsaved GEO studies that satisfy the active sample filters."""
    seen = set()
    excluded = []
    candidates = []
    metadata = {}
    checked = 0

    def report(stage):
        if on_progress is not None:
            on_progress(stage, seen=len(seen), saved=len(excluded), checked=checked, matched=len(candidates))

    report('catalog')
    saved = supabase_catalog.saved_studies()
    if any(not geo.GSE.fullmatch(value) for value in saved):
        raise ValueError("The existing catalog contains an invalid GSE accession.")

    def unsaved_accessions():
        for accession in geo.search_accessions(query):
            if accession in seen:
                continue
            seen.add(accession)
            if accession in saved:
                excluded.append(accession)
                report('geo')
            else:
                yield accession

    pending = unsaved_accessions()
    filters = {field: {library_value(value) for value in values} for field, values in
               (('library_source', library_sources), ('library_strategy', library_strategies)) if values}
    skipped = Counter()
    report('geo')
    pace = geo.sample_request_pacer()
    if filters:

        def check(gse):
            try:
                series, records = discovery_geo_records(gse, pace)
            except HTTPError as error:
                if error.code in (404, 410):
                    return 'unverified', None
                raise
            except ValueError:
                return 'unverified', None  # GEO could not provide the complete sample list.
            return study_library_match(records, filters), {'series': series, 'records': records}

        with ThreadPoolExecutor(max_workers=RELEVANCE_WORKERS) as pool:
            while len(candidates) < limit:
                report('geo')
                batch = list(islice(pending, min(RELEVANCE_WORKERS, limit - len(candidates))))
                if not batch:
                    break
                report('libraries')
                for gse, (status, retained) in zip(batch, pool.map(check, batch)):
                    checked += 1
                    if status == 'matched':
                        candidates.append(gse)
                        metadata[gse] = retained
                    else:
                        skipped[status] += 1
                    report('libraries')
    else:
        for accession in islice(pending, limit):
            candidates.append(accession)
            report('geo')
    result = {"query": query, "limit": limit, "excluded": excluded, "candidates": candidates,
              "library_sources": library_sources, "library_strategies": library_strategies,
              "library_skipped": skipped, "metadata": metadata, "sra_lookup": {}}
    if candidates:
        metadata_cache.populate(result, pace, report, discovery_geo_records, completed_studies)
    report('results')
    return result


def render_read_overlap(discovery):
    result = discovery.get('read_overlap')
    if result is None:
        return
    with st.container(key='read_overlap_panel'):
        section_header('Sequencing read overlap')
        st.caption('Exact, nonempty SRA ReadHash matches between different studies. Coverage is based on '
                   'distinct run read hashes, not the proportion of individual sequencing reads. Flags are for review.')
        st.caption(f"Verified candidate metadata: {result['candidate_verified']:,} of {len(discovery['candidates']):,} studies.")
        if not result['cohort_available']:
            st.info('CRC Atlas comparison is unverified. The stored SRA metadata index is unavailable.')
        else:
            st.caption(f"Verified Atlas metadata: {result['cohort_verified']:,} of {result['cohort_studies']:,} studies.")
        summary = pd.DataFrame(result['summaries'])
        st.dataframe(summary, hide_index=True, width='stretch', column_config={
            'gse': 'GSE', 'scope': 'Compared against', 'status': 'Overlap status',
            'matching_studies': 'Matching GSEs', 'known_hashes': 'Distinct known hashes',
            'coverage_verified': 'Full comparison coverage', 'verified_samples': 'Verified GSMs',
        })
        unverified = []
        for gse, study in discovery['metadata'].items():
            if study.get('error'):
                unverified.append({'GSE': gse, 'GSM': '', 'Reason': 'GEO metadata retrieval failed.'})
            for gsm, record in study.get('records', {}).items():
                check = record.get('sra', {})
                if check.get('status') != 'verified':
                    unverified.append({'GSE': gse, 'GSM': gsm, 'Reason': check.get('reason') or 'SRA verification incomplete.'})
        if unverified:
            with st.expander('Unverified candidate metadata'):
                st.dataframe(unverified, hide_index=True, width='stretch')
        pairs = result['pairs']
        if not pairs:
            st.caption('No identical nonempty read hashes were detected in the available metadata.')
            return
        st.warning(f'{len(pairs):,} study pairs share one or more identical read hashes. Review these before combining datasets.')
        st.dataframe([{
            'GSE': pair['gse'], 'Matching GSE': pair['matching_gse'], 'Scope': pair['scope'],
            'Overlap status': pair['status'], 'Shared hashes': pair['shared_hashes'],
            'GSE hash coverage': f"{pair['shared_hashes']}/{pair['left_hashes']}",
            'Matching GSE hash coverage': f"{pair['shared_hashes']}/{pair['right_hashes']}",
            'GSE matching runs': f"{pair['left_matching_runs']}/{pair['left_runs']}",
            'Matching GSE matching runs': f"{pair['right_matching_runs']}/{pair['right_runs']}",
        } for pair in pairs], hide_index=True, width='stretch')
        with st.expander('Matching samples and sequencing runs'):
            choice = st.selectbox('Study pair', range(len(pairs)), key='read_overlap_pair',
                                  format_func=lambda i: f"{pairs[i]['gse']} / {pairs[i]['matching_gse']} ({pairs[i]['scope']})")
            pair = pairs[choice]
            st.dataframe([{
                'ReadHash': match['read_hash'],
                pair['gse']: '; '.join(f'{gsm} / {run}' for gsm, run in match['left']),
                pair['matching_gse']: '; '.join(f'{gsm} / {run}' for gsm, run in match['right']),
            } for match in pair['matches']], hide_index=True, width='stretch')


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


def count_metadata_fingerprint(gse, series, records):
    samples = {gsm: {field: record.get(field, []) for field in COUNT_METADATA_FIELDS}
               for gsm, record in records.items()}
    content = json.dumps((RAW_COUNT_RESULT_VERSION, gse, series, samples), sort_keys=True)
    return sha256(content.encode("utf-8")).hexdigest()


def read_verified_count_cache(path, fingerprint):
    try:
        saved = json.loads(path.read_text(encoding="utf-8"))
        age = time() - saved["verified_at"]
        counts = saved["counts"]
        if (saved["fingerprint"] == fingerprint and 0 <= age < COUNT_CACHE_MAX_AGE
                and counts["raw_counts"] == "Available" and counts["count_evidence"]
                and all(isinstance(counts[field], str) for field in geo.COUNT_FIELDS)):
            return {field: counts[field] for field in ('raw_counts', *geo.COUNT_FIELDS)}
    except (OSError, ValueError, TypeError, KeyError):
        pass
    return None


def save_verified_count_cache(path, fingerprint, counts):
    staged = None
    with suppress(OSError):
        try:
            path.parent.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile("w", encoding="utf-8", dir=path.parent, delete=False) as stream:
                staged = Path(stream.name)
                json.dump({"fingerprint": fingerprint, "verified_at": time(), "counts": counts}, stream)
            staged.replace(path)
        finally:
            if staged is not None:
                staged.unlink(missing_ok=True)


def screen_raw_counts(gse, pace, *, series=None, records=None, review_preview=None):
    cache_path = None
    fingerprint = None
    if series is not None and records is not None and geo.GSE.fullmatch(gse):
        cache_path = supp_file_checker.COUNT_CACHE_DIR / f"{gse}.json"
        fingerprint = count_metadata_fingerprint(gse, series, records)
        cached = read_verified_count_cache(cache_path, fingerprint)
        if cached is not None:
            return cached

    try:
        result = supp_file_checker.check_rna_seq(gse, pace, verify_rsem=True, review_preview=review_preview,
                                                 series_metadata=series, sample_records=records,
                                                 infer_sample_counts=True)
    except supp_file_checker.LOOKUP_ERRORS:
        return {'raw_counts': 'Not available', 'count_status': 'lookup_failed',
                'count_terms': '', 'count_evidence': ''}
    if result.get('has_rna_seq_counts') is True:
        counts = {'raw_counts': 'Available', 'count_status': 'raw_counts_reported',
                  'count_terms': 'RAW', 'count_evidence': RAW_COUNT_SOURCES.get(result.get('source'), '')}
    elif result.get('has_rsem_expected_counts') is True:
        source = result.get('rsem_source')
        evidence = 'RSEM supplementary file' if source == 'submitter_supplementary' else RAW_COUNT_SOURCES.get(source, '')
        counts = {'raw_counts': 'Available', 'count_status': 'estimated_count_candidate',
                  'count_terms': 'RSEM', 'count_evidence': evidence}
    else:
        return {'raw_counts': 'Not available', 'count_status': 'needs_review',
                'count_terms': '', 'count_evidence': ''}

    if cache_path is not None and counts['count_evidence']:
        save_verified_count_cache(cache_path, fingerprint, counts)
    return counts


@contextmanager
def measure_stage(timings, stage):
    started = perf_counter()
    try:
        yield
    finally:
        timings[stage] = perf_counter() - started


def completed_studies(items, process, stop):
    """Refill available worker slots without queuing the whole run."""
    pending = iter(items)
    active = {}
    with ThreadPoolExecutor(max_workers=RELEVANCE_WORKERS) as pool:
        try:
            while True:
                if not stop.is_set():
                    for item in islice(pending, RELEVANCE_WORKERS - len(active)):
                        active[pool.submit(process, item)] = item
                if not active:
                    break
                finished, _ = wait(active, return_when=FIRST_COMPLETED)
                for future in finished:
                    yield active.pop(future), future.result()
        finally:
            stop.set()


def screen_relevance_candidates(selected, classifier, state, *, library_strategies=(), library_sources=(), discovery=None):
    pace = geo.sample_request_pacer()
    stop = Event()
    started = perf_counter()
    study_timings = {gse: {} for gse in selected}
    criteria = {'check_raw_counts': True}
    if library_strategies:
        criteria['library_strategies'] = library_strategies
    # A running Streamlit session can retain the previous module during deployment.
    prepare_cached = getattr(relevance, 'candidate_study_and_samples', None)
    cached = discovery.setdefault('metadata', {}) if discovery is not None else {}

    def screen_candidate(gse):
        if stop.is_set():
            return None
        try:
            with measure_stage(study_timings[gse], 'metadata'):
                retained = cached.get(gse, {})
                if retained.get('records') and prepare_cached is not None:
                    series, records = retained['series'], retained['records']
                    study, samples = prepare_cached(gse, series, records)
                elif (library_sources or library_strategies) and prepare_cached is not None:
                    series, records = discovery_geo_records(gse, pace)
                    cached[gse] = {'series': series, 'records': records}
                    study, samples = prepare_cached(gse, series, records)
                else:
                    study, samples, series, records = relevance.fetch_candidate_metadata(gse, pace)
                    series = geo.retain_series_metadata(series)
                    cached[gse] = {'series': series, 'records': records}
        except (OSError, HTTPException, ValueError, KeyError) as error:
            warning = None
            if isinstance(error, (OSError, HTTPException)):
                stop.set()
                warning = "GEO retrieval failed. Run GEO search again once connectivity is restored."
            return {'decision': 'unverified', 'reason': f'Metadata retrieval: {error}'}, None, warning

        if stop.is_set():
            return None
        with measure_stage(study_timings[gse], 'counts'):
            counts = screen_raw_counts(gse, pace, series=series, records=records,
                                       review_preview=classifier.review_count_preview)
        if counts['raw_counts'] != 'Available':
            reason = ('Count verification failed.' if counts['count_status'] == 'lookup_failed'
                      else 'No raw integer counts or RSEM expected counts were verified.')
            return {'decision': 'exclude', 'reason': reason, **counts}, None, None
        if stop.is_set():
            return None
        try:
            with measure_stage(study_timings[gse], 'relevance'):
                decision = classifier.classify_relevance(study, samples, **criteria)
        except relevance.CRCRelevanceValidationError as error:
            return {'decision': 'unverified', 'reason': str(error), **counts}, None, "Invalid study response. Marked unverified."
        except (OSError, ValueError) as error:
            stop.set()
            return {'decision': 'unverified', 'reason': str(error), **counts}, None, "CRC classification failed. Stopped starting new studies."

        metadata = None
        if decision['decision'] in ('include', 'uncertain'):
            study = {**study, **{field: counts[field] for field in geo.COUNT_FIELDS}}
            metadata = {'study': study, 'samples': samples, 'series': series, 'records': records}
        return {**decision, **counts}, metadata, None

    progress = st.progress(0, text="Checking study eligibility and count availability…")
    completed = 0
    try:
        for gse, result in completed_studies(selected, screen_candidate, stop):
            if result is None:
                continue
            decision, metadata, warning = result
            state['rows'][gse] = {'gse': gse, **decision}
            state.setdefault('manual_decisions', {}).pop(gse, None)
            previous = state['metadata'].pop(gse, None)
            if metadata is not None:
                state['metadata'][gse] = metadata
            if metadata != previous:
                state.pop('catalog_preview', None)
            st.session_state[RELEVANCE_RESULT_KEY] = state
            if warning:
                st.warning(f"{gse} · {warning}")
            completed += 1
            progress.progress(completed / len(selected), text=f"Screened {completed:,} of {len(selected):,} selected studies")
    finally:
        progress.empty()
    totals = Counter()
    for timings in study_timings.values():
        totals.update(timings)
    state['screen_timing'] = {'elapsed': perf_counter() - started, 'stages': totals, 'completed': completed}
    if discovery is not None and 'read_overlap' in discovery:
        metadata_cache.refresh_overlap(discovery, pace)
    st.session_state[RELEVANCE_RESULT_KEY] = state


def screening_rationale(row):
    """Show the decisive reason, with supporting GEO evidence kept separate."""
    prefix = {'include': 'Reason for inclusion', 'exclude': 'Reason for exclusion',
              'uncertain': 'Reason for review', 'unverified': 'Reason unverified'}[row['decision']]
    reason = row['reason'].strip()
    return f'{prefix}: {reason}'


def effective_screening_row(state, gse):
    """Apply manual review without replacing the original screening evidence."""
    row = state['rows'][gse]
    manual = state.get('manual_decisions', {}).get(gse)
    if row['decision'] != 'uncertain' or manual not in ('include', 'exclude'):
        return row
    if manual == 'include' and (row.get('raw_counts') != 'Available' or gse not in state['metadata']):
        return row
    reason = 'Manually included after review.' if manual == 'include' else 'Manually excluded after review.'
    return {**row, 'decision': manual, 'reason': reason}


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
            state.pop('catalog_preview', None)
            st.session_state[RELEVANCE_RESULT_KEY] = state
            st.rerun()


def render_relevance_screen(discovery, *, library_strategies=()):
    """An explicit, separately billable step; never publish to curated CSVs."""
    candidates = discovery['candidates']
    if not candidates:
        return
    # Discard session results when screening criteria or count verification rules change.
    prompt_version = relevance.STRATEGY_PROMPT_VERSION if library_strategies else relevance.PROMPT_VERSION
    prompt_version += relevance.RAW_COUNT_PROMPT_SUFFIX
    state = st.session_state.get(RELEVANCE_RESULT_KEY)
    if (state is None or state.get('prompt_version') != prompt_version
            or state.get('library_strategies', ()) != library_strategies
            or state.get('screening_result_version') != SCREENING_RESULT_VERSION
            or state.get('raw_count_result_version') != RAW_COUNT_RESULT_VERSION):
        state = {'prompt_version': prompt_version, 'library_strategies': library_strategies,
                 'screening_result_version': SCREENING_RESULT_VERSION, 'raw_count_result_version': RAW_COUNT_RESULT_VERSION,
                 'rows': {}, 'metadata': {}, 'manual_decisions': {}}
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
        if rows:
            if timing := state.get('screen_timing'):
                stages = timing['stages']
                st.markdown(f"**Screening time** · {timing['elapsed']:.1f} s")
                with st.expander("Screening time breakdown"):
                    st.caption(f"Time summed across parallel studies · GEO metadata {stages['metadata']:.1f} s · "
                               f"Count verification {stages['counts']:.1f} s · Eligibility assessment {stages['relevance']:.1f} s")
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
            fields.extend(('raw_counts', 'count_evidence'))
            review_fields = [*fields, 'reason']
            if library_strategies:
                review_fields.append('actual_strategy_reason')
            table = []
            for row in decisions:
                values = {key: row[key] for key in ('gse', 'decision')}
                values['reason'] = screening_rationale(row)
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
            })
            if show_rationale and visible_rows:
                with st.expander("Study rationale and GEO evidence"):
                    gse = st.selectbox("Study", [row['gse'] for row in visible_rows], key="crc_rationale_study")
                    row = rows[gse]
                    effective = effective_screening_row(state, gse)
                    st.text(screening_rationale(effective))
                    if effective['decision'] != row['decision']:
                        st.caption(f'Original screening: {screening_rationale(row)}')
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
                st.download_button("Download accepted accessions (CSV)",
                                   data="gse\n" + "\n".join(accepted) + "\n", file_name="geo_crc_relevant_candidates.csv",
                                   mime="text/csv", on_click="ignore")
            audit = StringIO(newline='')
            audit_fields = [*review_fields, 'decision_source', 'automated_decision', 'automated_reason']
            if library_strategies:
                audit_fields.append('actual_strategy_evidence')
            writer = csv.DictWriter(audit, fieldnames=audit_fields)
            writer.writeheader()
            writer.writerows({**row, 'decision_source': 'manual' if row['decision'] != rows[row['gse']]['decision'] else 'automated',
                              'automated_decision': rows[row['gse']]['decision'],
                              'automated_reason': rows[row['gse']]['reason']} for row in table)
            st.download_button("Download screening review (CSV)", data=audit.getvalue(),
                               file_name="geo_crc_relevance_review.csv", mime="text/csv", on_click="ignore")

    render_catalog_preview(candidates, state)


def prepare_catalog_preview(included, retained, classifier, *, previous=None):
    """Build the proposed study and sample rows from the retained GEO records."""
    started = perf_counter()
    timings = {}
    records_by_study = {gse: retained[gse]['records'] for gse in included}
    included_samples = {gsm for records in records_by_study.values() for gsm in records}
    with measure_stage(timings, 'catalog'):
        saved, existing_samples = supabase_catalog.preview_inputs(included, included_samples)
    already_saved = saved.intersection(included)
    if already_saved:
        raise ValueError(f"These studies are already in the catalog ({', '.join(sorted(already_saved))}). Run discovery again.")

    catalog_fields = [field for field in supabase_catalog.STUDY_FIELDS if field != 'comparisons' and field not in geo.RETIRED_STUDY_FIELDS]
    study_fields = list(dict.fromkeys([*catalog_fields, *geo.FIELDS[:7], *geo.COUNT_FIELDS, *geo.FIELDS[7:]]))

    def annotate(gse):
        study = dict(retained[gse]['study'])
        sample_metadata = [
            {'gsm': gsm, **{field: geo.field_values(record, keys) for field, keys in geo.EXPORT_FIELDS.items()}}
            for gsm, record in records_by_study[gse].items()
        ]
        study['contain_cell_lines'] = study['contain_cell_lines'] or any(map(geo.sample_has_cell_line, sample_metadata))
        annotation, by_gsm = classifier.classify_with_samples(study, sample_metadata)
        study.update(annotation)
        return {**{field: study.get(field, '') for field in study_fields}, 'conditions_by_gsm': by_gsm}

    by_gse = {}
    progress = st.progress(0, text="Preparing study annotations and sample rows…")
    try:
        with measure_stage(timings, 'annotation'):
            for gse, study in completed_studies(included, annotate, Event()):
                by_gse[gse] = study
                completed = len(by_gse)
                progress.progress(completed / len(included), text=f"Annotated {completed:,} of {len(included):,} studies")
    finally:
        progress.empty()

    merge_started = perf_counter()
    preview = {'accessions': included, 'annotations': by_gse, 'existing_samples': existing_samples, 'timings': timings}
    decisions = {}
    if previous:
        for gse, decision in previous.get('condition_decisions', {}).items():
            if gse in by_gse and previous['annotations'][gse] == by_gse[gse]:
                decisions[gse] = decision
    preview.update(condition_review_tables(preview, retained, decisions))
    timings['tables'] = perf_counter() - merge_started
    timings['elapsed'] = perf_counter() - started
    return preview


def condition_review_tables(preview, retained, decisions):
    """Rebuild the draft from the original annotation and catalog snapshot after each review."""
    accepted, reviews = [], []
    for gse in preview['accessions']:
        study = preview['annotations'][gse]
        if study.get('condition_status') == 'review' or not study['conditions']:
            decision = decisions.get(gse, {})
            status = decision.get('status', 'review')
            review = {'GEO accession': gse, 'Status': status, 'Reason': study.get('condition_review_reason')
                      or 'Experimental conditions could not be established for all samples.'}
            reviews.append(review)
            if status != 'clarified':
                continue
            mapping = decision['conditions_by_gsm']
            if set(mapping) != set(retained[gse]['records']) or not mapping or len(mapping) != int(study['sample_count']):
                raise ValueError(f'{gse} needs a condition for every expected GSM.')
            if not decision['source'].strip():
                raise ValueError('Cite the source that defines these conditions.')
            review['Curator evidence'] = decision['source']
            if any(not isinstance(label, str) or not label.strip() for label in mapping.values()):
                raise ValueError('Enter a condition for every sample.')
            labels = list(dict.fromkeys(label.strip() for label in mapping.values()))
            study = {**study, 'conditions_by_gsm': {gsm: value.strip() for gsm, value in mapping.items()},
                     'condition_status': 'resolved', 'condition_review_reason': '', 'same_condition': len(labels) == 1,
                     'conditions': json.dumps(labels, ensure_ascii=False), 'n_of_conditions': len(labels)}
        accepted.append(study)
    accepted_records = {study['gse']: retained[study['gse']]['records'] for study in accepted}
    accepted_samples = {gsm for records in accepted_records.values() for gsm in records}
    # The catalog merger enriches rows in place. Start from the snapshot so an undo also removes GSM memberships.
    existing_samples = {gsm: dict(row) for gsm, row in preview['existing_samples'].items()}
    sample_fields, merged_samples = geo.merge_accepted_sample_rows(
        supabase_catalog.SAMPLE_FIELDS, existing_samples, accepted, accepted_records,
        source="Supabase catalog",
    )
    samples = [{field: row.get(field, '') for field in sample_fields}
               for row in merged_samples if row['gsm'] in accepted_samples]
    study_rows = [{k: v for k, v in row.items() if k != 'conditions_by_gsm'} for row in accepted]
    return {'studies': study_rows, 'samples': samples, 'condition_reviews': reviews, 'condition_decisions': decisions,
            'unresolved': [row['GEO accession'] for row in reviews if row['Status'] == 'review']}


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
                preview.update(updated)
                st.rerun()


def render_catalog_preview(candidates, state):
    included = tuple(gse for gse in candidates if gse in state['rows']
                     and effective_screening_row(state, gse)['decision'] == 'include')
    if not included:
        return

    with st.container(key="catalog_preview_panel"):
        section_header("Review studies and samples", "DRAFT")
        st.caption("Prepare the study and sample tables for studies that passed eligibility screening and have identifiable sample conditions. Each uncached study annotation uses a billable OpenAI request.")
        preview = state.get('catalog_preview')
        if st.button("Prepare review tables (LLM)", key="prepare_catalog_preview", icon=":material/table_view:"):
            try:
                classifier = geo.make_condition_classifier('llm')
                with st.spinner("Preparing review tables", show_time=True):
                    preview = prepare_catalog_preview(included, state['metadata'], classifier, previous=preview)
            except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
                st.error(f"Could not prepare the review tables. {error}")
            else:
                state['catalog_preview'] = preview
                st.session_state[RELEVANCE_RESULT_KEY] = state

        if (preview and preview['accessions'] == included and 'annotations' in preview
                and all('conditions_by_gsm' in row for row in preview['annotations'].values())):
            if timing := preview.get('timings'):
                st.markdown(f"**Review preparation time** · {timing['elapsed']:.1f} s")
                with st.expander("Review preparation time breakdown"):
                    st.caption(f"Catalog lookup {timing['catalog']:.1f} s · Annotation {timing['annotation']:.1f} s · "
                               f"Table assembly {timing['tables']:.1f} s")
            if preview['unresolved']:
                count = len(preview['unresolved'])
                label = "study was" if count == 1 else "studies were"
                st.warning(f"{count:,} {label} held for review because GEO metadata could not establish interpretable conditions for all samples.")
            if preview['condition_reviews']:
                render_condition_review(preview, state['metadata'])
            if not preview['studies']:
                st.info("No studies have resolved sample conditions.")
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


def widget_defaults(config_path=DEFAULT_SEARCH_CONFIG):
    """Read the real search defaults without changing the configuration file."""
    with config_path.open(encoding="utf-8-sig") as stream:
        raw = yaml.safe_load(stream)
    resolved = validate_search_config(raw, config_path)
    assay = next(
        (value for value in GEO_SERIES_TYPES if value.casefold() == resolved["assay"].casefold()),
        resolved["assay"],
    )
    defaults = {
        "search_species": resolved["species"],
        "search_experiment_type": assay,
        "search_terms": resolved["search_terms"],
        "search_library_source": resolved.get("library_source", []),
        **{key: [] for key in STRATEGY_KEYS},
        SHOW_ALL_STRATEGIES_KEY: False,
        "search_limit": DEFAULT_LIMIT,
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
    # Record the GEOsift setting in a comment to keep the draft compatible with the CLI.
    return (
        "# GEO discovery configuration — preview only\n"
        f"# GEOsift maximum new studies: {limit}\n"
        + yaml.safe_dump(draft, sort_keys=False, allow_unicode=True)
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


def render_workspace():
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
            st.session_state[DISCOVERY_RESULT_KEY] = discover_candidates(
                query, limit=limit, library_sources=library_sources, library_strategies=library_strategies,
                on_progress=progress.update)
        except (OSError, HTTPException, ValueError, KeyError, TypeError, csv.Error) as error:
            progress.stop()
            st.session_state[DISCOVERY_ERROR_KEY] = (search_parameters, str(error))

    error = st.session_state.get(DISCOVERY_ERROR_KEY)
    if error and error[0] == search_parameters:
        st.error(f"GEO discovery failed. {error[1]}")
    result = st.session_state.get(DISCOVERY_RESULT_KEY)
    if result:
        if (result["query"], result.get("limit"), result.get("library_sources"),
                result.get("library_strategies")) == search_parameters:
            render_discovery_results(result)
            overlap_panel = st.container()
            render_relevance_screen(result, library_strategies=library_strategies)
            with overlap_panel:
                render_read_overlap(result)
        else:
            st.info("Your search parameters have changed. Run GEO search again to refresh the results.")


def run():
    try:
        st.secrets.get("SUPABASE_DATABASE_URL")
    except FileNotFoundError:
        pass
    render()
