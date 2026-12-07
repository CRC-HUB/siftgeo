<p align="center">
  <img src="https://avatars.githubusercontent.com/u/365505490?v=4&amp;s=192" width="96" height="96" alt="CRC-HUB organization icon">
</p>

# SiftGeo

GEOsift is a local Streamlit app for discovering and reviewing new GEO studies. It uses Entrez ESearch and paginated ESummary to find accessions and skips studies already in `Geo_studies_metadata.csv`. Users can then screen studies for CRC relevance and preview the proposed study and sample rows in read-only tables.

SiftGeo uses the study and sample catalog maintained by [CRC Study Atlas (CRC_atlas)](https://github.com/CRC-HUB/CRC_atlas). For local use with CSVs, set `CRC_PLATFORM_ROOT` to the directory containing `Geo_studies_metadata.csv` and `geo_sample_metadata.csv`. SiftGeo can find both files automatically in a sibling `CRC_platform` folder.

From the SiftGeo checkout in PowerShell:

```powershell
$env:CRC_PLATFORM_ROOT = 'C:\path\to\CRC_platform'
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

The local preview opens at `http://127.0.0.1:8501` by default. Starting from this directory applies the app's isolated Streamlit theme and local-only server configuration.

## Deploy on Streamlit Community Cloud

The hosted app reads the Atlas study and sample tables from a private Supabase schema.
To validate and load the existing catalog, run these commands from the SiftGeo checkout.

```powershell
python -m pip install -r requirements.txt
python scripts/import_atlas_catalog.py "C:\path\to\CRC_platform" --check
python scripts/import_atlas_catalog.py "C:\path\to\CRC_platform" --create-reader
```

The import prompts for the Supabase administrator's Postgres connection URI and the
password for a new read-only `siftgeo_reader` login. It validates study and sample
accessions and their memberships, then imports both tables in a single transaction.
The seed import requires empty target tables.

Deploy `CRC-HUB/SiftGeo` from `main` using `app.py`. In Streamlit's app secrets,
set `SUPABASE_DATABASE_URL` to the Supabase session pooler URI for the
`siftgeo_reader.<project-ref>` user. Set `OPENAI_API_KEY` to enable CRC relevance
screening and review-table annotation. GEO accession search uses the Supabase catalog
and can run before the OpenAI key is configured.

## Run discovery

Set the GSE search fields and **Maximum new studies**, then select **Run GEO search** below the form. GEOsift skips studies already in the catalog and stops once it has the requested number of unique new accessions or reaches the end of the GEO results. You can download the returned accessions as a one-column CSV. Each search reads the current catalog and displays any network or catalog-read errors.

## Run CRC relevance screening

After discovery, choose the number of new candidates to screen and click **Check CRC relevance (LLM)**. The default review batch is 25, and the user can choose all candidates. GEOsift screens up to three studies in parallel through a shared GEO request pacer and updates progress as each result comes in. It retrieves the complete GSE/GSM records, sends only the public title, summary, design, sample titles, characteristics and source names to the shared `scripts/api_scripts/llm_crc_relevance.py` classifier, validates its evidence, and reports `include`, `exclude`, `uncertain` or `unverified`. The current policy permits CRC cohorts, healthy/normal colorectal samples, colorectal polyps and adenomas, and FAP-derived colorectal samples, including studies without invasive CRC. Independent unrelated disease and cancer cohorts remain excluded. Only `include` candidates can advance. Validated results are cached under `local_rebuild_inputs/llm_crc_relevance_cache/`. An invalid study-specific response is marked unverified and screening continues. An API or network failure stops new studies from starting, and requests already in progress can finish. A separate review and accepted-accession CSV can be downloaded; the curated catalogs are untouched. Retained accepted SOFT records can be reused in a later workflow stage.

The classifier uses the shared private `.env` in `CRC_platform` (`OPENAI_API_KEY`, optionally `GEO_LLM_MODEL`). Uncached complete studies use one billable API request for CRC relevance screening. Verified raw integer counts and RSEM expected counts both qualify in the **Counts** column. A gene-by-sample matrix of nonnegative integers can qualify as raw counts when its labels and GEO metadata give no indication of normalization or estimation. If the checker can't interpret a likely supplementary count table, it can make one additional billable request with up to six rows. The checker validates the columns identified by that request. Count verification reuses the GEO records fetched for screening. Verified results are cached on disk for up to 24 hours and rechecked when GEO metadata changes. Accession discovery itself uses no OpenAI calls. Screening skips candidates that already have a result in the current discovery run.

## Review proposed study and sample rows

After CRC screening, click **Prepare review tables (LLM)** to build tables for the studies marked **Included**. The **Studies** tab adds the six study annotations from [`llm_condition_classifier.py`](../scripts/api_scripts/llm_condition_classifier.py). The **Samples** tab uses the complete GSM records already retrieved during screening. Shared GSMs appear once with their merged study memberships and existing curated fields. The sample classification and cohort fields for new GSMs appear as `unresolved`.

Each uncached study annotation uses a billable OpenAI request. GEOsift keeps the preview in the current session and labels count-file and library eligibility checks as pending. The preview is read-only.

## Tests

With `CRC_PLATFORM_ROOT` set, run `python -m unittest -q test_app`. The app tests use mocked GEO and OpenAI responses.

## Controls

| Field | Meaning |
| --- | --- |
| Species / organism | The single organism sent in the GSE query. |
| Experiment type | One of the 27 [NCBI GEO Series types](https://www.ncbi.nlm.nih.gov/geo/summary/). |
| Search terms | Editable phrases combined with `OR`. Type a new phrase and press Enter. |
| Library source | Optional native GSM source values for later eligibility screening; not applied during discovery. |
| Library strategy | Optional major categories, subcategories, or exact native strategies for later eligibility screening; selections combine with `OR`. Source-aware recommendations narrow these menus. |
| Maximum new studies | The most new accessions GEOsift will return after skipping saved studies. Defaults to 10. |

The preview uses the validation and library taxonomy from `scripts/api_scripts/fetch_geo_data.py` and initializes from `scripts/api_scripts/geo_search.yaml`. If both GSM library fields are selected, a future eligible study must have at least one GSM satisfying both of them. Export downloads a compatible YAML draft with the GEOsift limit recorded as a comment.

## Knowledge-based strategy recommendations

[`library_strategy_recommendations.yaml`](library_strategy_recommendations.yaml) is an editable, local source-to-strategy map. It uses biological knowledge and the existing GEO vocabulary rather than a downloaded metadata cohort. These recommendations are not official NCBI constraints.

- Selecting a mapped source narrows the major category, subcategory, and exact strategy menus. Selecting multiple mapped sources shows the union of their recommendations.
- **Show all strategies** restores the entire vocabulary. With no source selected, or when any selected source lacks a curated recommendation, all strategies remain available.
- Selections already made outside the recommendation are retained and highlighted rather than silently deleted.
- The meaning of category and subcategory selections is unchanged: each still expands to its complete original group. Choose exact strategy values when you want to use only individual recommendations. Recommendations never automatically add a strategy filter.
- The underlying discovery configuration and same-GSM matching logic are unchanged; the recommendation setting is not included in the exported search YAML.
