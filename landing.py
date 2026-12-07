"""SiftGeo welcome page and live catalog totals."""

from base64 import b64encode
import csv
from pathlib import Path

import streamlit as st

import fetch_geo_data as geo
import supabase_catalog


ART_PATH = Path(__file__).resolve().parent / "assets" / "siftgeo-microscopy.webp"


@st.cache_data(ttl=60, max_entries=8, show_spinner=False)
def local_counts(study_path, sample_path):
    _, studies = geo.read_catalog_rows(study_path)
    _, samples = geo.read_sample_export(sample_path)
    return {"studies": len(studies), "samples": len(samples)}


@st.cache_data(ttl=60, show_spinner=False)
def hosted_counts():
    return supabase_catalog.counts()


@st.cache_data(show_spinner=False)
def microscopy_art():
    data = b64encode(ART_PATH.read_bytes()).decode("ascii")
    return '<img class="sift-welcome-art" alt="" src="data:image/webp;base64,' + data + '">'


def render(on_open):
    hosted = supabase_catalog.enabled()
    try:
        counts = hosted_counts() if hosted else local_counts(geo.STUDY_CATALOG, geo.SAMPLE_METADATA)
    except (OSError, ValueError, csv.Error) as error:
        counts = None
        message = str(error)

    if counts is None:
        status, tone = "Catalog unavailable", "offline"
        study_count = "—"
        samples = ""
    else:
        status, tone = ("Connected to Supabase", "connected") if hosted else ("Local catalog", "local")
        study_count = f"{counts['studies']:,}"
        samples = f"<p class='sift-sample-total'><strong>{counts['samples']:,}</strong> saved samples</p>"

    source = "your CRC Atlas database in Supabase" if hosted else "your local CRC Atlas catalog"
    with st.container(key="sift_welcome"):
        st.html(f"""
            <div class="sift-masthead">
              <div class="sift-brand"><span class="sift-mark" aria-hidden="true"></span>SiftGeo</div>
              <span class="sift-connection sift-connection--{tone}">{status}</span>
            </div>
        """)
        copy, art = st.columns([1, 1], gap="large", vertical_alignment="center")
        with copy, st.container(key="sift_welcome_copy"):
            st.html(f"""
                <div class="sift-welcome-intro">
                  <h1 class="sift-welcome-title">
                    <span class="sift-study-total">{study_count}</span>
                    studies in your CRC Atlas
                  </h1>
                  {samples}
                  <p class="sift-welcome-description">
                    SiftGeo checks new searches in the NCBI Gene Expression Omnibus (GEO)
                    against {source} and skips studies you already have.
                  </p>
                </div>
            """)
            if counts is None:
                st.error(message)
            st.button(
                "Open GEO discovery", key="open_discovery", icon=":material/arrow_forward:", type="primary",
                on_click=on_open,
            )
        with art:
            st.html(microscopy_art())
