"""GEOsift: accession discovery with optional LLM-based CRC relevance screening."""

import csv
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from http.client import HTTPException
from io import StringIO
from itertools import islice
from pathlib import Path
import sys
from threading import Event

import streamlit as st
import yaml


APP_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(APP_ROOT / "scripts" / "api_scripts"))
if __name__ == "__main__":
    try:
        st.secrets.get("SUPABASE_DATABASE_URL")
    except FileNotFoundError:
        pass
try:
    from crc_catalog_paths import ROOT
except FileNotFoundError as error:
    if __name__ != "__main__":
        raise
    st.error(str(error))
    st.stop()
import fetch_geo_data as geo  # noqa: E402
import llm_crc_relevance as relevance  # noqa: E402
import supabase_catalog  # noqa: E402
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
NATIVE_STRATEGIES = tuple(
    strategy
    for groups in GEO_LIBRARY_STRATEGY_GROUPS.values()
    for strategies in groups.values()
    for strategy in strategies
)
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
RELEVANCE_RETRY_KEY = "crc_relevance_retry"
RELEVANCE_WORKERS = 3


def discover_candidates(query, catalog_path=None, *, limit=DEFAULT_LIMIT):
    """Collect up to the requested number of unique, unsaved GSE accessions."""
    if catalog_path is None and supabase_catalog.enabled():
        saved = supabase_catalog.saved_studies()
    else:
        path = geo.STUDY_CATALOG if catalog_path is None else Path(catalog_path)
        saved = {value.strip().upper() for value in geo.read_catalog(path) if value.strip()}
    if any(not geo.GSE.fullmatch(value) for value in saved):
        raise ValueError("The existing catalog contains an invalid GSE accession.")
    seen = set()
    excluded = []
    candidates = []
    for accession in geo.search_accessions(query):
        if accession in seen:
            continue
        seen.add(accession)
        if accession in saved:
            excluded.append(accession)
            continue
        candidates.append(accession)
        if len(candidates) == limit:
            break
    return {"query": query, "limit": limit, "excluded": excluded, "candidates": candidates}


def render_discovery_results(result):
    with st.container(border=True, key="discovery_results_panel"):
        section_header("Discovery results", "ACCESSIONS ONLY")
        if result["candidates"]:
            st.caption(f"New candidates found · {len(result['candidates']):,} of {result['limit']:,} requested")
            st.dataframe({"gse": result["candidates"]}, hide_index=True, width="stretch", height=350)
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
    for key in (RELEVANCE_RESULT_KEY, RELEVANCE_LIMIT_KEY, RELEVANCE_RETRY_KEY):
        st.session_state.pop(key, None)


def screen_relevance_candidates(selected, classifier, state):
    pace = geo.sample_request_pacer()
    stop = Event()

    def screen_candidate(gse):
        if stop.is_set():
            return None
        try:
            study, samples, series, records = relevance.fetch_candidate_metadata(gse, pace)
        except (OSError, HTTPException, ValueError, KeyError) as error:
            warning = None
            if isinstance(error, (OSError, HTTPException)):
                stop.set()
                warning = "GEO retrieval failed. Stopped starting new studies. Retry after connectivity is restored."
            return {'decision': 'unverified', 'reason': f'Metadata retrieval: {error}'}, None, warning

        if stop.is_set():
            return None
        try:
            decision = classifier.classify_relevance(study, samples)
        except relevance.CRCRelevanceValidationError as error:
            return {'decision': 'unverified', 'reason': str(error)}, None, "Invalid study response. Marked unverified."
        except (OSError, ValueError) as error:
            stop.set()
            return {'decision': 'unverified', 'reason': str(error)}, None, "CRC classification failed. Stopped starting new studies."

        metadata = None
        if decision['decision'] == 'include':
            metadata = {'study': study, 'samples': samples, 'series': series, 'records': records}
        return decision, metadata, None

    progress = st.progress(0, text="Retrieving study metadata and screening for CRC relevance…")
    pending = iter(selected)
    active = {}
    completed = 0
    with ThreadPoolExecutor(max_workers=RELEVANCE_WORKERS) as pool:
        try:
            while True:
                if not stop.is_set():
                    for gse in islice(pending, RELEVANCE_WORKERS - len(active)):
                        active[pool.submit(screen_candidate, gse)] = gse
                if not active:
                    break

                finished, _ = wait(active, return_when=FIRST_COMPLETED)
                for future in finished:
                    gse = active.pop(future)
                    result = future.result()
                    if result is None:
                        continue
                    decision, metadata, warning = result
                    state['rows'][gse] = {'gse': gse, **decision}
                    if metadata is not None:
                        state['metadata'][gse] = metadata
                    st.session_state[RELEVANCE_RESULT_KEY] = state
                    if warning:
                        st.warning(f"{gse} · {warning}")
                    completed += 1
                    progress.progress(completed / len(selected), text=f"Screened {completed:,} of {len(selected):,} selected studies")
        finally:
            stop.set()
    progress.empty()


def render_relevance_screen(discovery):
    """An explicit, separately billable step; never publish to curated CSVs."""
    candidates = discovery['candidates']
    if not candidates:
        return
    # A changed eligibility policy must not leave stale exclusions in a live
    # browser session. The shared classifier can still reuse valid disk caches.
    state = st.session_state.get(RELEVANCE_RESULT_KEY)
    if state is None or state.get('prompt_version') != relevance.PROMPT_VERSION:
        state = {'prompt_version': relevance.PROMPT_VERSION, 'rows': {}, 'metadata': {}}
        st.session_state[RELEVANCE_RESULT_KEY] = state
    rows = state['rows']
    with st.container(border=True, key="crc_relevance_panel"):
        section_header("Check CRC relevance", "LLM SCREENING · NO CATALOG WRITES")
        st.caption("Optional step: retrieve complete GSE and GSM metadata in SOFT format, then screen the new candidates using the shared LLM classifier. No count checks or catalog writes are made here.")
        st.info("Eligible: CRC samples, healthy or normal colorectal samples, colorectal polyps, adenomas and FAP-derived colorectal samples. Independent unrelated disease or cancer cohorts remain excluded. Screening does not require invasive CRC.", icon=":material/info:")
        left, right = st.columns([1, 2], vertical_alignment="center")
        with left:
            limit = st.number_input("Studies to screen in this run", min_value=1, max_value=len(candidates),
                                    value=min(25, len(candidates)), step=1, key=RELEVANCE_LIMIT_KEY)
        with right:
            st.caption(f"Up to {RELEVANCE_WORKERS} studies run in parallel. Uncached studies with complete metadata use a billable OpenAI API request. Validated results are cached locally.")
        retry = st.checkbox("Retry previously unverified studies", key=RELEVANCE_RETRY_KEY,
                            help="Retry failed metadata or API requests; validated decisions are not repeated.")
        pending = [gse for gse in candidates if gse not in rows or (retry and rows[gse]['decision'] == 'unverified')]
        st.caption(f"{len(pending):,} candidates available; up to {min(limit, len(pending)):,} will be screened in this run.")
        if st.button("Check CRC relevance (LLM)", key="check_crc_relevance", type="primary", disabled=not pending,
                     icon=":material/fact_check:"):
            try:
                classifier = relevance.OpenAICRCRelevanceClassifier.from_env()
            except (OSError, ValueError) as error:
                st.error(f"CRC screening could not start: {error}")
            else:
                screen_relevance_candidates(pending[:limit], classifier, state)
        if rows:
            decisions = [rows[gse] for gse in candidates if gse in rows]
            counts = st.columns(4)
            for column, label, value in zip(counts, ("Included", "Excluded", "Uncertain", "Unverified"),
                                           ('include', 'exclude', 'uncertain', 'unverified')):
                column.metric(label, sum(row['decision'] == value for row in decisions))
            st.caption(f"{len(decisions):,} of {len(candidates):,} candidates assessed. Only validated 'include' decisions can advance to the next stage.")
            table = [{key: row[key] for key in ('gse', 'decision', 'reason')} for row in decisions]
            st.dataframe(table, hide_index=True, width="stretch", height=350)
            accepted = [row['gse'] for row in decisions if row['decision'] == 'include']
            if accepted:
                st.download_button("Download CRC-relevant accessions (CSV)",
                                   data="gse\n" + "\n".join(accepted) + "\n", file_name="geo_crc_relevant_candidates.csv",
                                   mime="text/csv", on_click="ignore")
            audit = StringIO(newline='')
            writer = csv.DictWriter(audit, fieldnames=['gse', 'decision', 'reason'])
            writer.writeheader()
            writer.writerows(table)
            st.download_button("Download screening review (CSV)", data=audit.getvalue(),
                               file_name="geo_crc_relevance_review.csv", mime="text/csv", on_click="ignore")

    render_catalog_preview(candidates, state)


def prepare_catalog_preview(included, retained, classifier):
    """Build the proposed study and sample rows from the retained GEO records."""
    records_by_study = {gse: retained[gse]['records'] for gse in included}
    included_samples = {gsm for records in records_by_study.values() for gsm in records}
    remote_catalog = supabase_catalog.enabled()
    if remote_catalog:
        saved, existing_samples = supabase_catalog.preview_inputs(included, included_samples)
        existing_fields = list(supabase_catalog.STUDY_FIELDS)
    else:
        existing_fields, existing_studies = geo.read_catalog_rows(geo.STUDY_CATALOG)
        saved = {row['gse'].strip().upper() for row in existing_studies}
    already_saved = saved.intersection(included)
    if already_saved:
        raise ValueError(f"These studies are already in the catalog ({', '.join(sorted(already_saved))}). Run discovery again.")

    studies = [dict(retained[gse]['study']) for gse in included]
    if remote_catalog:
        sample_fields, merged_samples = geo.merge_accepted_sample_rows(
            supabase_catalog.SAMPLE_FIELDS, existing_samples, studies, records_by_study,
            source="Supabase catalog",
        )
    else:
        sample_fields, merged_samples = geo.merge_accepted_samples(
            geo.SAMPLE_METADATA, studies, records_by_study, merge=True,
        )
    samples = [{field: row.get(field, '') for field in sample_fields}
               for row in merged_samples if row['gsm'] in included_samples]

    study_fields = list(dict.fromkeys([*existing_fields, *geo.FIELDS[:7], *geo.COUNT_FIELDS, *geo.FIELDS[7:]]))

    def annotate(study):
        sample_metadata = [
            {'gsm': gsm, **{field: geo.field_values(record, keys) for field, keys in geo.EXPORT_FIELDS.items()}}
            for gsm, record in records_by_study[study['gse']].items()
        ]
        study['contain_cell_lines'] = study['contain_cell_lines'] or any(map(geo.sample_has_cell_line, sample_metadata))
        study.update(classifier.classify_study(study, sample_metadata))
        return {field: study.get(field, '') for field in study_fields}

    annotated_studies = []
    progress = st.progress(0, text="Preparing study annotations and sample rows…")
    try:
        pending = iter(studies)
        with ThreadPoolExecutor(max_workers=RELEVANCE_WORKERS) as pool:
            while batch := list(islice(pending, RELEVANCE_WORKERS)):
                for study in pool.map(annotate, batch):
                    annotated_studies.append(study)
                    completed = len(annotated_studies)
                    progress.progress(completed / len(studies), text=f"Annotated {completed:,} of {len(studies):,} studies")
    finally:
        progress.empty()

    return {'accessions': included, 'studies': annotated_studies, 'samples': samples}


def render_catalog_preview(candidates, state):
    included = tuple(gse for gse in candidates if state['rows'].get(gse, {}).get('decision') == 'include')
    if not included:
        return

    with st.container(border=True, key="catalog_preview_panel"):
        section_header("Review studies and samples", "DRAFT")
        st.caption("Prepare the study and sample tables for the studies that passed CRC relevance. Each uncached study annotation uses a billable OpenAI request.")
        if st.button("Prepare review tables (LLM)", key="prepare_catalog_preview", icon=":material/table_view:"):
            try:
                classifier = geo.make_condition_classifier('llm')
                state['catalog_preview'] = prepare_catalog_preview(included, state['metadata'], classifier)
            except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
                st.error(f"Could not prepare the review tables. {error}")
            else:
                st.session_state[RELEVANCE_RESULT_KEY] = state

        preview = state.get('catalog_preview')
        if preview and preview['accessions'] == included:
            st.caption("Review the proposed rows below. Count-file and configured library eligibility checks are pending.")
            studies_tab, samples_tab = st.tabs(["Studies", "Samples"])
            with studies_tab:
                st.dataframe(preview['studies'], hide_index=True, width="stretch")
            with samples_tab:
                st.dataframe(preview['samples'], hide_index=True, width="stretch")
        elif preview:
            st.info("The included studies have changed. Prepare the tables again to see the current selection.")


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
    selectors = list(dict.fromkeys(value for key in STRATEGY_KEYS for value in values[key]))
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


def section_header(title, scope):
    # These labels are static, not user-supplied HTML.
    st.markdown(
        '<div class="section-heading">'
        f'<span class="section-title">{title}</span><span class="scope-tag">{scope}</span></div>',
        unsafe_allow_html=True,
    )


hosted_catalog_counts = st.cache_data(ttl=60, show_spinner=False)(supabase_catalog.counts)


def render():
    st.set_page_config(
        page_title="GEOsift | CRC Study Atlas",
        page_icon="🧬",
        layout="wide",
        initial_sidebar_state="collapsed",
    )
    if supabase_catalog.enabled():
        try:
            catalog_counts = hosted_catalog_counts()
        except OSError as error:
            st.error(str(error))
            st.stop()
        st.sidebar.caption(
            f"Supabase catalog · {catalog_counts['studies']:,} studies · {catalog_counts['samples']:,} samples",
        )
    st.markdown(
        """
        <style>
        .block-container {max-width: 1440px; padding-top: 2.25rem; padding-bottom: 3rem;}
        .atlas-kicker {font-size: .72rem; letter-spacing: .15em; font-weight: 750;
          color: #087f86; margin-bottom: .45rem;}
        .atlas-title {font-size: clamp(1.85rem, 3vw, 2.65rem); font-weight: 750;
          line-height: 1.13; letter-spacing: -.035em; margin: 0 0 .5rem;}
        .atlas-description {max-width: 780px; color: #64748b; font-size: .99rem;
          line-height: 1.5; margin-bottom: .15rem;}
        .preview-banner {display:flex; align-items:center; gap:.55rem; padding:.68rem .85rem;
          border:1px solid #b8e2dc; background:#ecf8f5; color:#11665c; border-radius:9px;
          font-size:.84rem; font-weight:600; margin: .15rem 0 .2rem;}
        .preview-dot {height:8px; width:8px; background:#169481; border-radius:50%; flex:none;}
        .section-heading {display:flex; align-items:center; gap:.55rem; flex-wrap:wrap; margin-bottom:.15rem;}
        .section-title {font-size:1.14rem; font-weight:700; letter-spacing:-.015em;}
        .scope-tag {font-size:.66rem; color:#52657a; border:1px solid #dce5ed; padding: 3px 7px;
          border-radius:99px; background:#f3f6fa; font-weight:650; margin-left:auto; white-space:nowrap;}
        .st-key-gse_panel, .st-key-gsm_panel, .st-key-review_panel, .st-key-discovery_results_panel, .st-key-crc_relevance_panel, .st-key-catalog_preview_panel {
          border-radius:14px; background:#ffffff;}
        [data-testid="stMetricValue"] {font-size:1.6rem; font-weight:650;}
        @media (max-width: 700px) {.block-container {padding-top: 1.2rem; padding-left: .85rem;
          padding-right:.85rem;} .scope-tag {margin-left:0;}}
        </style>
        """,
        unsafe_allow_html=True,
    )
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

    header, action = st.columns([5, 1], vertical_alignment="center")
    with header:
        st.markdown(
            '<div class="atlas-kicker">CRC STUDY ATLAS &nbsp;/&nbsp; DISCOVERY</div>'
            '<h1 class="atlas-title">GEOsift</h1>'
            '<div class="atlas-description">Discover new GEO Series accessions using your search criteria '
            'and exclude studies already saved in the CRC catalog.</div>',
            unsafe_allow_html=True,
        )
    with action:
        st.button("Reset defaults", key="reset_search", icon=":material/restart_alt:",
                  on_click=reset_defaults, width="stretch")
    st.markdown(
        '<div class="preview-banner"><span class="preview-dot"></span>'
        'Accession discovery followed by optional LLM CRC screening.</div>',
        unsafe_allow_html=True,
    )

    inputs, preview = st.columns([1.65, 1], gap="large")
    with inputs:
        with st.container(border=True, key="gse_panel"):
            section_header("Study search (GSE)", "REQUIRED · NCBI QUERY")
            st.caption("These fields build the initial GEO Series search.")
            organism, assay_col = st.columns([1, 1.8])
            with organism:
                st.text_input("Species / organism", key="search_species", placeholder="Homo sapiens",
                              help="One organism, matching the current discovery script.")
            with assay_col:
                choices = tuple(dict.fromkeys((*GEO_SERIES_TYPES, defaults["search_experiment_type"])))
                st.selectbox("Experiment type", choices, key="search_experiment_type",
                             help="One GEO Series type. The options follow NCBI's public Series types.")
            st.multiselect(
                "Search terms", options=defaults["search_terms"], key="search_terms",
                accept_new_options=True, placeholder="Type a disease-related phrase and press Enter",
                help="Add or remove phrases. The script combines them with OR across indexed GEO fields.",
            )
            st.caption("Terms are combined with **OR**; the organism and experiment type are combined with **AND**.")
            limit = st.number_input(
                "Maximum new studies", min_value=1, max_value=10000, step=1, key="search_limit", width=240,
                help="GEOsift stops when it reaches this many new accessions. Studies already saved are skipped.",
            )

        with st.container(border=True, key="gsm_panel"):
            section_header("Library filters (GSM)", "OPTIONAL · AFTER RETRIEVAL")
            st.caption("Configure later GSM-level screening. These filters are not applied to accession-only discovery.")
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
            st.caption("Select at any level. All selections are combined with OR and overlapping strategies are deduplicated.")
            if narrowed:
                st.caption("A category or subcategory still selects its full group. Choose exact values to select only individual recommended strategies.")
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
    with preview, st.container(border=True, key="review_panel"):
        section_header("Search preview", "NCBI DISCOVERY")
        st.caption("Preview your parameters. NCBI is queried only when you run the search.")
        try:
            draft, resolved = draft_configuration(st.session_state)
        except ValueError as error:
            st.warning(str(error))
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
                st.caption("GSE criteria · parameters sent to ESearch")
                st.code(query, language=None, wrap_lines=True)
                st.markdown("**GSM criteria · reserved for later screening**")
                st.markdown("Library source")
                st.caption(", ".join(map(source_label, sources)) if sources else "Any — no source filter")
                st.markdown("Library strategy")
                st.caption(", ".join(strategies) if strategies else "Any — no strategy filter")
                st.info("When both library filters are enabled, at least one same GSM must match both. "
                        "CRC relevance and cohort screening remain separate.", icon=":material/info:")
            with yaml_tab:
                st.caption("Compatible with the existing discovery script. The original YAML is unchanged.")
                st.code(export, language="yaml", wrap_lines=True)

            st.download_button("Export configuration (YAML)", data=export, file_name="geo_search.yaml",
                               mime="application/yaml", icon=":material/download:", width="stretch",
                               on_click="ignore", help="Download a draft without modifying the project's YAML.")

    run_search = st.button("Run GEO search", key="run_search", type="primary", icon=":material/search:",
                           width="stretch", disabled=query is None)
    if query is None:
        return
    search_parameters = (query, limit)
    if run_search:
        st.session_state.pop(DISCOVERY_RESULT_KEY, None)
        st.session_state.pop(DISCOVERY_ERROR_KEY, None)
        clear_relevance_state()
        with st.spinner("Searching GEO for new accessions..."):
            try:
                st.session_state[DISCOVERY_RESULT_KEY] = discover_candidates(query, limit=limit)
            except (OSError, HTTPException, ValueError, KeyError, TypeError, csv.Error) as error:
                st.session_state[DISCOVERY_ERROR_KEY] = (search_parameters, str(error))

    error = st.session_state.get(DISCOVERY_ERROR_KEY)
    if error and error[0] == search_parameters:
        st.error(f"GEO discovery failed. {error[1]}")
    result = st.session_state.get(DISCOVERY_RESULT_KEY)
    if result:
        if (result["query"], result.get("limit")) == search_parameters:
            render_discovery_results(result)
            render_relevance_screen(result)
        else:
            st.info("Your search parameters have changed. Run GEO search again to refresh the results.")

    st.caption("GEO Series type options: [NCBI GEO summary](https://www.ncbi.nlm.nih.gov/geo/summary/). "
               "Library vocabulary: the project's discovery script.")


if __name__ == "__main__":
    render()
