# SiftGeo

SiftGeo helps colorectal cancer researchers find studies in the [Gene Expression Omnibus (GEO)](https://www.ncbi.nlm.nih.gov/geo/) and decide which ones to include in a review.

**[Open SiftGeo on Streamlit](https://siftgeo.streamlit.app/)** (private app) · [How it works](https://siftgeo.streamlit.app/how-it-works)

## Would you include this study?

A rectal cancer study lists RNA-Seq and provides read counts. It looks like a good fit for your bulk RNA-seq analysis. One detail in the study design changes that decision.

*This walkthrough uses ten fictional studies.*

Start with the terms below. Under **Library filters**, select **RNA-Seq** as the exact strategy, then choose **Run GEO search**. SiftGeo skips studies already in CRC Atlas.

![SiftGeo search for colorectal, colon and rectal cancer in humans, limited to ten new studies.](docs/images/search.jpg)

## Ten studies, four matches

Choose **Screen study eligibility (LLM)**. SiftGeo checks for usable counts and reads the study records to identify the samples and sequencing methods. Four studies pass, four are excluded and two need a closer look.

![The screening chart shows four accepted studies, four excluded studies and two that need review.](docs/images/outcomes.jpg)

## What the RNA-Seq label missed

Click the **Excluded** bar, turn on **Show screening rationale** and open **Study rationale and GEO evidence**.

The rectal cancer study, GSE900000006, used **both bulk and single-cell RNA sequencing**. Because this review requires bulk RNA-seq across all samples, SiftGeo excludes the study.

![The study design cites both bulk RNA sequencing and single-cell RNA sequencing, explaining the exclusion.](docs/images/evidence.jpg)

Use **Download screening review (CSV)** to share the decisions and their reasons with your team. Before combining studies, check which samples each file covers and whether its rows represent genes or transcripts.

*Searching GEO does not use OpenAI. Screening and preparing review tables can incur API charges.*

[Technical guide](docs/technical-guide.md) · [Validation guide](docs/validation.md)
