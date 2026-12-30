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
    <p>GEO search finds new studies using keywords, organism, experiment type and library filters.
      GSE list screens the IDs or GEO links you paste. CRC Atlas cohort loads all saved studies.
      Both lists use public GEO records without changing the catalog.</p>
    <p>Watch the live tracker as SiftGeo finds studies, checks selected sample libraries and retrieves
      metadata. In Execution options, choose Run in background to monitor or cancel long searches.</p>
    <p>After screening, open Run details in Results to check read overlap before final export.
      For an early comparison of all candidates, open Discovery details in Results.</p>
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
    <p>The Atlas includes CRC patient blood, CRC metastases and colorectal specimens from people with
      Lynch syndrome or FAP. SiftGeo rechecks model-proposed CRC exclusions. Disagreements go to review.</p>
    <p>With <strong>Verify raw count availability</strong> selected, SiftGeo checks author-supplied files,
      the Series Matrix and NCBI-generated counts. Verified RSEM expected counts are a fallback.
      With the box cleared, screening uses metadata and labels counts <strong>Not checked</strong>.
      Each setting keeps its own results during the session.</p>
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
    <p>Screening opens Results. Automatic review starts annotating each accepted study while screening continues.
      With this option off, you can prepare the same tables later in the Review tables tab.
      Studies groups samples by their recorded biological characteristics and exposures. Each observed combination
      forms a group. Factors are the characteristics that distinguish groups, such as genotype and treatment.
      Each GEO sample counts once within its study. Samples shows the material, collection site
      and model for each sample.</p>
    <p>The review tables show genetic changes, cell sorting, reporter assays, cell differentiation,
      co-culture and environmental exposures. “No intervention” means the comparison has no
      experimental manipulation. “Unknown” means the evidence is insufficient. Treatment status is recorded separately.
      Missing treatment information is shown as “Not reported”.</p>
    <p>The model reads GEO study and sample records to assign groups, interventions, treatments,
      assay, material, study categories and RNA pooling. It assesses biological and technical
      replicates separately using GEO records. Only explicit evidence of absence gives “No”.
      Missing or inconclusive evidence gives “Unknown”. SiftGeo checks the quoted evidence
      and sample coverage. Unresolved conditions go to manual review.</p>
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
