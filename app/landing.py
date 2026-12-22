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

# The wave is decorative. Catalog totals always come from the connected Atlas.
BANNER = """
<section class="sift-banner">
  <h1>{title}</h1>
  <div class="sift-totals">{details}</div>
</section>
"""


def banner(title, details):
    st.html(BANNER.format(title=title, details=details))


@st.cache_data(ttl=60, show_spinner=False)
def hosted_counts():
    return supabase_catalog.counts()


def render_intro():
    try:
        counts = hosted_counts()
    except OSError as error:
        banner("Find studies in <em>GEO</em>", "")
        st.error(str(error))
    else:
        banner("Find studies in <em>GEO</em>", f"""
          <span>CRC Atlas catalog</span>
          <strong>{counts['studies']:,} studies · {counts['samples']:,} samples</strong>
        """)


def results_intro(screened, total, check_counts):
    mode = "Raw count verification on" if check_counts else "Raw counts unchecked"
    banner("Screening <em>results</em>",
           f"<span>{mode}</span><strong>{screened:,} of {total:,} studies screened</strong>")
