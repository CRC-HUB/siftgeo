"""Illustrated walkthrough of study discovery, screening, and curation."""

import streamlit as st


INTRO = """
<div class="sift-intro walkthrough-intro">
  <h1>How SiftGeo <em>works.</em></h1>
  <p>Follow an example RNA-seq study comparing colorectal tumors with adjacent normal tissue.</p>
</div>
"""

DISCOVER = """
<section class="walkthrough-scene" aria-labelledby="discover-title">
  <div class="walkthrough-copy">
    <h2 id="discover-title">Find a study to review.</h2>
    <p>Search GEO by term, organism, and experiment type. SiftGeo checks the matches against CRC Atlas
      and returns the studies missing from the catalog.</p>
    <p>Watch the live tracker as SiftGeo finds studies, checks selected sample libraries and retrieves
      metadata. In Execution options, choose Run in background to monitor or cancel long searches.</p>
    <p>For RNA-seq screening, SiftGeo checks read overlap for included studies after each batch.
      Choose Check all candidates now to compare the entire candidate list before screening.</p>
  </div>
  <figure class="walkthrough-figure">
    <figcaption>Example search results</figcaption>
    <div class="query-line"><span class="query-lens" aria-hidden="true"></span>colorectal cancer
      <span class="query-filter">Human · RNA-seq</span></div>
    <ul class="match-list">
      <li><span>Paired colorectal biopsies</span><strong class="result-new">New match</strong></li>
      <li><span>Colorectal organoids</span><strong>Already in Atlas</strong></li>
      <li><span>Tumor cell microarrays</span><strong>Outside filters</strong></li>
    </ul>
  </figure>
</section>
"""

SCREEN = """
<section class="walkthrough-scene" aria-labelledby="screen-title">
  <div class="walkthrough-copy">
    <h2 id="screen-title">Read the sample evidence.</h2>
    <p>Study eligibility screening reads the study design and sample descriptions. Here, the paired
      biopsies support including the study. When library strategies are selected, the LLM also compares
      the actual method described by the study and samples with those selections, rather than trusting
      the reported GEO strategy alone. Ambiguous evidence goes to manual review.</p>
    <p>SiftGeo checks for raw integer counts in author-supplied supplementary files first, then in the
      Series Matrix and finally in NCBI-generated counts. Verified RSEM expected counts are a fallback.
      Click the accepted, excluded or needs-review bar to see the studies in that outcome.</p>
  </div>
  <figure class="walkthrough-figure">
    <figcaption>Example screening evidence</figcaption>
    <blockquote class="evidence-quote">“RNA sequencing of paired
      <mark>primary colorectal tumor</mark> and <mark>adjacent normal tissue</mark>
      from the same patients.”</blockquote>
    <div class="evidence-outcome"><span class="outcome-tick" aria-hidden="true">✓</span>
      <span><strong>Include</strong> · Paired colorectal specimens</span></div>
  </figure>
</section>
"""

REVIEW = """
<section class="walkthrough-scene" aria-labelledby="review-title">
  <div class="walkthrough-copy">
    <h2 id="review-title">See which samples belong together.</h2>
    <p>For an eligible study, prepare draft tables at two levels. The study row describes the
      comparison. The sample rows identify the material and condition for each specimen.</p>
    <p>Review the assignments before reusing the data. When a condition cannot be resolved,
      the study is flagged for manual review.</p>
  </div>
  <figure class="walkthrough-figure">
    <figcaption>Example review tables</figcaption>
    <div class="study-record"><small>Study</small><strong>Paired colorectal biopsies</strong>
      <span>Primary tumor vs. adjacent normal tissue</span></div>
    <table class="sample-records"><thead><tr><th>Sample</th><th>Condition</th></tr></thead>
      <tbody><tr><td>Biopsy A</td><td>Primary tumor</td></tr>
      <tr><td>Biopsy B</td><td>Adjacent normal tissue</td></tr></tbody>
    </table>
  </figure>
</section>
"""


def render(search_page):
    st.html(INTRO)
    discover, screen, review = st.tabs(
        ["Discover studies", "Screen evidence", "Review tables"], key="workflow_chapters"
    )
    with discover:
        st.html(DISCOVER)
    with screen:
        st.html(SCREEN)
    with review:
        st.html(REVIEW)
        st.page_link(search_page, label="Open GEO search")
