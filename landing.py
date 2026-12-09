"""Brand, catalog totals, and search guidance for the SiftGeo workspace."""

import streamlit as st

import supabase_catalog


WORDMARK = """
  <div class="sift-brand"><span class="sift-mark" aria-hidden="true"></span>
    <strong>SiftGeo</strong><span class="sift-affiliation">Part of CRC-HUB</span>
  </div>
"""

ATLAS_LINK = """
  <a class="sift-atlas-link" href="https://crc-study-atlas.onrender.com/" target="_blank" rel="noopener noreferrer">
    Open CRC Atlas <span aria-hidden="true">↗</span>
  </a>
"""

SEARCH_INTRO = """
<div class="sift-intro">
  <h1>Find studies in <em>GEO.</em></h1>
  <p>Find public datasets for colorectal cancer research. SiftGeo skips studies already in CRC Atlas.</p>
</div>
"""

REVIEW_GUIDE = """
<section class="sift-guide" aria-labelledby="sift-guide-title">
  <h2 id="sift-guide-title">After the search</h2>
  <dl>
    <dt>Review matching studies</dt>
    <dd>Download the new GEO accessions or select studies for colorectal cancer screening.</dd>
    <dt>Screen for CRC relevance</dt>
    <dd>Optional LLM screening checks study and sample descriptions. Review uncertain matches before including them.</dd>
    <dt>Prepare study and sample tables</dt>
    <dd>Review sample types, treatments, and experimental groups for eligible studies with verified counts.</dd>
  </dl>
  <a href="https://www.ncbi.nlm.nih.gov/geo/info/geo_paccess.html" target="_blank" rel="noopener noreferrer">
    GEO search documentation <span aria-hidden="true">↗</span>
  </a>
</section>
"""


@st.cache_data(ttl=60, show_spinner=False)
def hosted_counts():
    return supabase_catalog.counts()


def render_guide():
    try:
        counts = hosted_counts()
    except OSError as error:
        st.html('<h2 class="sift-catalog-title">CRC Atlas catalog</h2>')
        st.error(str(error))
    else:
        st.html(f"""
            <section class="sift-catalog" aria-labelledby="sift-catalog-title">
              <h2 id="sift-catalog-title" class="sift-catalog-title">CRC Atlas catalog</h2>
              <dl class="sift-totals">
                <div><dt>Saved studies</dt><dd>{counts['studies']:,}</dd></div>
                <div><dt>Saved samples</dt><dd>{counts['samples']:,}</dd></div>
              </dl>
            </section>
        """)
    st.html(REVIEW_GUIDE)
