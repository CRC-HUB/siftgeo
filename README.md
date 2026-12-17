# SiftGeo

SiftGeo helps colorectal cancer researchers find studies in the [Gene Expression Omnibus (GEO)](https://www.ncbi.nlm.nih.gov/geo/) and see the evidence behind each screening decision.

[SiftGeo on Streamlit](https://siftgeo.streamlit.app/) (private app) · [How it works](https://siftgeo.streamlit.app/how-it-works)

## A promising match

A research team is looking for studies that used bulk RNA sequencing for every sample. SiftGeo finds ten candidates that aren’t yet in CRC Atlas. One rectal cancer study looks promising. Its GEO record lists RNA-Seq, and NCBI provides read counts.

*The screenshots illustrate ten [fictional studies](siftgeo/fixtures/eligibility-v1.yaml).*

![SiftGeo search for colorectal, colon and rectal cancer in humans, limited to ten new studies.](docs/images/search.jpg)

## What the RNA-Seq label missed

The study design reveals that GSE900000006 used **both bulk and single-cell RNA sequencing**. SiftGeo excludes the study and shows where the authors describe each method.

![The study design for GSE900000006 mentions both bulk RNA sequencing and single-cell RNA sequencing.](docs/images/evidence.jpg)

## Why two studies remain undecided

Of the ten fictional studies, SiftGeo accepts four and excludes four. The other two appear under **Needs review**. Neither advances to the shortlist.

![Screening outcomes for ten fictional studies. Four accepted, four excluded and two awaiting review.](docs/images/outcomes.jpg)

One study describes its method only as “expression profiling.” That leaves the team unsure whether every sample underwent bulk RNA sequencing.

The other reports normalized expression values (TPM). In this example, the file check leaves open whether a separate count file exists. When SiftGeo confirms that only normalized values are available, it excludes the study.

*Searching GEO does not use OpenAI. Screening and preparing review tables can incur API charges.*

[Technical guide](docs/technical-guide.md) · [Validation guide](docs/validation.md)
