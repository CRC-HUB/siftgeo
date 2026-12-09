"""SiftGeo welcome page and live catalog totals."""

import streamlit as st

import supabase_catalog


WORDMARK = """
<div class="sift-brand">
  <span class="sift-mark" aria-hidden="true"></span>
  <div>SiftGeo <small>Part of CRC-HUB</small></div>
</div>
"""


DISCOVERY_OVERVIEW = """
<div class="sift-overview">
  <section id="ncbi-discovery" class="sift-feature sift-feature--geo" aria-labelledby="sift-geo-heading">
    <div class="sift-feature-copy">
      <p class="sift-feature-label">NCBI Entrez API</p>
      <h2 id="sift-geo-heading">Find new studies in GEO</h2>
      <p>SiftGeo uses the NCBI Entrez API to search GEO by term, organism, and experiment
        type. When library filters are selected, SiftGeo checks each sample’s reported source
        and strategy before listing matching studies that are new to CRC Atlas.</p>
      <a class="sift-feature-link" href="https://www.ncbi.nlm.nih.gov/geo/info/geo_paccess.html"
        target="_blank" rel="noopener noreferrer">NCBI GEO API documentation <span aria-hidden="true">↗</span></a>
    </div>
    <div class="sift-geo-illustration" aria-hidden="true">
      <div class="sift-geo-filters">
        <span>Search terms</span><span>Organism</span><span>Experiment type</span>
      </div>
      <div class="sift-geo-step">
        <i class="sift-search-icon"></i>
        <div><strong>NCBI GEO</strong><small>Entrez search</small></div>
      </div>
      <div class="sift-geo-result"><strong>GSE</strong><span>Matching study accessions</span></div>
    </div>
  </section>
  <section class="sift-feature sift-feature--screen" aria-labelledby="sift-screen-heading">
    <div class="sift-feature-copy">
      <p class="sift-feature-label">LLM screening</p>
      <h2 id="sift-screen-heading">Screening for CRC relevance</h2>
      <p>Optional CRC screening uses a large language model (LLM) to review study and
        sample metadata. The screening filters out studies without eligible colorectal samples and
        studies that profile a separate non-CRC cancer or disease cohort.</p>
    </div>
    <div class="sift-screen-illustration">
      <div class="sift-screen-input" aria-hidden="true">
        <span>Study and sample metadata</span>
        <span class="sift-screen-model">LLM review</span>
      </div>
      <dl class="sift-screen-decisions">
        <div class="sift-decision--include"><dt><span aria-hidden="true">✓</span> Include</dt><dd>Eligible colorectal samples</dd></div>
        <div class="sift-decision--exclude"><dt><span aria-hidden="true">×</span> Exclude</dt><dd>Unrelated studies or separate disease cohorts</dd></div>
        <div class="sift-decision--uncertain"><dt><span aria-hidden="true">?</span> Uncertain</dt><dd>Too little evidence to decide</dd></div>
      </dl>
    </div>
  </section>
</div>
"""


@st.cache_data(ttl=60, show_spinner=False)
def hosted_counts():
    return supabase_catalog.counts()


def render(on_open):
    try:
        counts = hosted_counts()
    except OSError as error:
        counts = None
        message = str(error)

    if counts is None:
        status, tone = "Catalog unavailable", "offline"
        study_count = "—"
        samples = ""
    else:
        status, tone = "Connected to Supabase", "connected"
        study_count = f"{counts['studies']:,}"
        samples = f"<p class='sift-sample-total'><strong>{counts['samples']:,}</strong> saved samples</p>"

    with st.container(key="sift_welcome"):
        st.html(f"""
            <div class="sift-masthead">
              {WORDMARK}
              <div class="sift-masthead-controls">
                <label class="sift-motion">
                  <input type="checkbox" id="sift-motion-toggle">
                  <span class="sift-motion-default">Pause animations</span>
                  <span class="sift-motion-reduced">Play animations</span>
                </label>
                <span class="sift-connection sift-connection--{tone}">{status}</span>
              </div>
            </div>
        """)
        with st.container(key="sift_database_section"):
            copy, visual = st.columns([1, 1], gap="large", vertical_alignment="center")
            with copy, st.container(key="sift_welcome_copy"):
                st.html(f"""
                    <div class="sift-welcome-intro">
                      <h1 class="sift-welcome-title">
                        <span class="sift-study-total">{study_count}</span>
                        studies in CRC Atlas
                      </h1>
                      {samples}
                      <p class="sift-welcome-description">
                        SiftGeo uses the CRC Atlas database in Supabase to count saved
                        studies and skip duplicate GEO results.
                      </p>
                    </div>
                """)
                if counts is None:
                    st.error(message)
                with st.container(horizontal=True, vertical_alignment="center", key="sift_welcome_actions"):
                    st.button(
                        "Open GEO discovery", key="open_discovery", icon=":material/arrow_forward:", type="primary",
                        on_click=on_open,
                    )
                    st.link_button(
                        "Open CRC Atlas", "https://crc-study-atlas.onrender.com/", key="open_crc_atlas",
                        type="tertiary", icon=":material/north_east:", icon_position="right",
                    )
                st.html("""
                    <a class="sift-overview-link" href="#ncbi-discovery">
                      <span aria-hidden="true">↓</span> How discovery works
                    </a>
                """)
            with visual:
                st.html(f"""
                    <div class="sift-connection-visual sift-connection-visual--{tone}" aria-hidden="true">
                      <div class="sift-connection-node">
                        <div class="sift-node-icon"><span class="sift-mark"></span></div>
                        <strong>SiftGeo</strong><small>Discovery app</small>
                      </div>
                      <div class="sift-connection-track">
                        <span class="sift-packet sift-packet--request"></span>
                        <span class="sift-packet sift-packet--reply"></span>
                      </div>
                      <div class="sift-connection-node">
                        <div class="sift-node-icon sift-node-icon--catalog">
                          <span class="sift-database"></span>
                        </div>
                        <strong>CRC Atlas</strong><small>Supabase database</small>
                      </div>
                    </div>
                """)
        st.html(DISCOVERY_OVERVIEW)
