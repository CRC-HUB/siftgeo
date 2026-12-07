"""SiftGeo's read-only view of the saved study catalog."""

from html import escape
from urllib.parse import urlencode

import streamlit as st

import fetch_geo_data as geo
import supabase_catalog


STUDIES_PER_PAGE = 10


@st.cache_data(ttl=60, max_entries=8, show_spinner=False)
def local_overview(study_path, sample_path):
    _, studies = geo.read_catalog_rows(study_path)
    _, samples = geo.read_sample_export(sample_path)
    return studies, len(samples)


@st.cache_data(ttl=60, show_spinner=False)
def hosted_overview():
    return supabase_catalog.overview()


def render_hero(source, study_count=None, sample_count=None):
    if study_count is None:
        status, tone = "Catalog unavailable", "offline"
        study_value = sample_value = "—"
    else:
        status = "Connected to Supabase" if source == "supabase" else "Local CSV catalog"
        tone = "connected" if source == "supabase" else "local"
        study_value, sample_value = f"{study_count:,}", f"{sample_count:,}"

    st.html(f"""
        <header class="sift-hero">
          <div class="sift-hero__top">
            <div class="sift-hero__brand">SiftGeo <span>CRC Study Atlas</span></div>
            <div class="sift-hero__status sift-hero__status--{tone}">{status}</div>
          </div>
          <div class="sift-hero__metrics">
            <h1 class="sift-hero__primary"><span>{study_value}</span>Studies in your database</h1>
            <div class="sift-hero__secondary"><strong>{sample_value}</strong><span>Saved samples</span></div>
          </div>
        </header>
    """)


def study_table(studies):
    body = []
    for study in studies:
        accession = study["gse"]
        link = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?" + urlencode({"acc": accession})
        title = escape(study.get("title") or "Untitled study")
        experiment = escape(study.get("geo_experiment_type") or "—")
        sample_count = str(study["sample_count"]) if study.get("sample_count") is not None else ""
        samples = f"{int(sample_count):,}" if sample_count.isdecimal() else escape(sample_count or "—")
        body.append(
            f'<tr><td><div class="sift-study-title">{title}</div>'
            f'<a href="{escape(link, quote=True)}" target="_blank" rel="noopener noreferrer">'
            f'{escape(accession)}</a></td><td>{experiment}</td><td>{samples}</td></tr>'
        )
    return (
        '<div class="sift-study-scroll" role="region" aria-label="Saved GEO studies" tabindex="0">'
        '<table class="sift-study-table"><thead><tr><th scope="col">Study</th>'
        '<th scope="col">Experiment type</th><th scope="col">Samples</th></tr></thead>'
        f'<tbody>{"".join(body)}</tbody></table></div>'
    )


def render_catalog(studies):
    query = st.text_input(
        "Find a saved study", key="catalog_filter", placeholder="Search by accession or study title",
        on_change=lambda: st.session_state.update(catalog_page=0),
    ).strip().casefold()
    matches = [
        study for study in studies
        if query in study["gse"].casefold() or query in (study.get("title") or "").casefold()
    ]
    if not matches:
        st.info("No saved studies match your search." if query else "There are no saved studies yet.")
        return
    matches.sort(key=lambda study: (len(study["gse"]), study["gse"]), reverse=True)
    last_page = (len(matches) - 1) // STUDIES_PER_PAGE
    page = min(st.session_state.get("catalog_page", 0), last_page)
    st.session_state.catalog_page = page
    start = page * STUDIES_PER_PAGE
    stop = min(start + STUDIES_PER_PAGE, len(matches))

    st.html(study_table(matches[start:stop]))
    with st.container(horizontal=True, horizontal_alignment="distribute", vertical_alignment="center"):
        unit = "study" if len(matches) == 1 else "studies"
        st.caption(f"{start + 1:,}–{stop:,} of {len(matches):,} {unit}")
        if last_page:
            with st.container(horizontal=True, gap="small"):
                st.button(
                    "Previous", key="catalog_previous", icon=":material/chevron_left:", disabled=page == 0,
                    on_click=lambda: st.session_state.update(catalog_page=page - 1),
                )
                st.button(
                    "Next", key="catalog_next", icon=":material/chevron_right:", disabled=page == last_page,
                    on_click=lambda: st.session_state.update(catalog_page=page + 1),
                )
