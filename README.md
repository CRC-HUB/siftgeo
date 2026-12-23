# SiftGeo

SiftGeo helps colorectal cancer researchers find studies in the [Gene Expression Omnibus (GEO)](https://www.ncbi.nlm.nih.gov/geo/) and see the evidence behind each screening decision.

[SiftGeo on Streamlit](https://siftgeo.streamlit.app/) (private app) · [How it works](https://siftgeo.streamlit.app/how-it-works)

## Ten studies, three matches

In a pilot search for human colorectal cancer studies, SiftGeo found ten candidates that weren’t yet in CRC Atlas. Every sample listed **RNA-Seq** as its library strategy. How many studies would pass screening for bulk RNA-seq?

The pilot used **Transcriptomic** as the library source and **RNA-Seq** as the exact strategy. The screenshot shows the earlier search layout.

![SiftGeo search for ten human studies with Transcriptomic as the library source, Transcriptomics as the major category and RNA-Seq as the exact GEO library strategy.](docs/images/search.jpg)

SiftGeo checked the available count files and the study descriptions. **3 studies were included, 7 were excluded, and 0 needed review.**

![Pilot screening results for all ten studies. The chart shows 3 accepted, 7 excluded and 0 needing review.](docs/images/outcomes.jpg)

## Why a leukemia study appeared in the search

The [GEO summary for GSE302061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE302061) mentions colon cancer because the broader project compared several cancer types. The RNA-seq series passed SiftGeo’s sequencing and count checks.

All ten sample records in this series identified **acute myeloid leukemia (AML)**. The researchers sequenced primary AML specimens and AML cell lines, so SiftGeo excluded the series from the colorectal cancer shortlist.

![SiftGeo’s screening rationale for GSE302061. All profiled samples were from acute myeloid leukemia.](docs/images/evidence.jpg)

Researchers can also screen a list of GSE IDs or revisit the saved CRC Atlas cohort. **Results** shows how many studies passed and why. Raw count verification and the preparation of study and sample tables are independent choices.

*Searching GEO does not use OpenAI. Screening and annotation can incur API charges.*

[Technical guide](docs/technical-guide.md) · [Validation guide](docs/validation.md)
