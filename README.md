# SiftGeo

SiftGeo helps colorectal cancer researchers find studies in the [Gene Expression Omnibus (GEO)](https://www.ncbi.nlm.nih.gov/geo/) and see the evidence behind each screening decision.

[SiftGeo on Streamlit](https://siftgeo.streamlit.app/) (private app) · [How it works](https://siftgeo.streamlit.app/how-it-works)

## Ten studies, three matches

In a pilot search for human colorectal cancer studies, SiftGeo found ten candidates that weren’t yet in CRC Atlas. Every sample listed **RNA-Seq** as its library strategy. How many studies would pass screening for bulk RNA-seq?

The search below shows **Transcriptomic** as the library source and **RNA-Seq** as the exact strategy under **Transcriptomics**.

![SiftGeo search for ten human studies with Transcriptomic as the library source, Transcriptomics as the major category and RNA-Seq as the exact GEO library strategy.](docs/images/search.jpg)

SiftGeo checked the available count files and the study descriptions. **3 studies were included, 7 were excluded, and 0 needed review.**

![Pilot screening results for all ten studies. The chart shows 3 accepted, 7 excluded and 0 needing review.](docs/images/outcomes.jpg)

## What the RNA-Seq label can miss

A separate [fictional example](siftgeo/fixtures/eligibility-v1.yaml) shows why the study design matters. GSE900000006 lists RNA-Seq and has read counts, but the authors describe **both bulk and single-cell RNA sequencing**. SiftGeo highlights the evidence behind the exclusion.

![The study design for fictional study GSE900000006 mentions both bulk RNA sequencing and single-cell RNA sequencing.](docs/images/evidence.jpg)

*Searching GEO does not use OpenAI. Screening and preparing review tables can incur API charges.*

[Technical guide](docs/technical-guide.md) · [Validation guide](docs/validation.md)
