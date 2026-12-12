<p align="center">
  <img src="https://img.shields.io/badge/Supabase-0B7A50?style=for-the-badge&amp;logo=supabase&amp;logoColor=white" alt="Supabase" height="28">
  <img src="https://img.shields.io/badge/Python-FFD43B?style=for-the-badge&amp;logo=python&amp;logoColor=306998" alt="Python" height="28">
  <img src="https://img.shields.io/badge/LLM-4F46E5?style=for-the-badge" alt="LLM" height="28">
</p>

<p align="center">
  <img src="https://avatars.githubusercontent.com/u/365505490?v=4&amp;s=384" alt="CRC-HUB logo" width="192" height="192">
</p>

# SiftGeo

SiftGeo uses a large language model (LLM) to screen GEO Series (GSE) records from the NCBI Gene Expression Omnibus for relevance to the disease under study. The current workflow focuses on colorectal cancer.

**Run GEO search** uses NCBI metadata only. It searches GEO DataSets by organism, experiment type, and terms, skips studies already in the catalog, and verifies selected library fields against every GSM before returning a GSE. Every sample must report an allowed value in each selected field. For example, selecting only `TRANSCRIPTOMIC` excludes a study containing a sample reported as `TRANSCRIPTOMIC SINGLE CELL`. Specific strategy selections narrow their parent groups. The search continues until it reaches the requested number of matches or exhausts the GEO results.

When a library strategy filter is selected, Study eligibility screening checks both the reported GEO strategy and the actual sequencing method in the same LLM request. The actual assessment uses study and sample descriptions, extraction and processing notes, and other independent method metadata rather than trusting the reported strategy alone. A confidently identified method outside the selected strategies excludes the study, even if its reported strategy matched. Missing or ambiguous methodological evidence is marked uncertain for manual review. The screening table and CSV retain the reported match, inferred strategies, actual match, rationale and supporting evidence. Without a selected strategy filter, no actual-method restriction is applied.

Actual-method evidence must still come from the cited GEO field. The validator recovers the original source excerpt when a model changes only capitalization, whitespace, or terminal punctuation. If a structured strategy-screening response fails validation, SiftGeo makes at most one corrective LLM request; persistent invalid results remain unverified. Failed responses, validation errors, and cited source fields are recorded in `local_rebuild_inputs/llm_crc_relevance_cache/validation_failures/` (or the configured screening cache directory), excluded from Git. On hosted deployments these local diagnostics may be lost when the runtime restarts.

Each accepted study's selected GEO attributes and linked SRA RunInfo records are retained for the current search session and reused during screening. The read-overlap summary counts new studies with missing or incomplete `ReadHash` metadata and distinct new studies sharing at least one identical nonempty hash with CRC Atlas. The counts may overlap; incomplete metadata does not erase known matches. Flags do not alter screening decisions. Comparing against CRC Atlas requires its private SRA metadata index to be populated.

For selected studies, SiftGeo helps build a standardized database of the biological metadata reported for each study and its samples. The review records capture sample types, biological material, cohort groups, treatments, and experimental conditions. At the study level, `sample_types` lists the profiled material and model types. Directly profiled patient specimens, including biopsies, use the label `biospecimen` when no more specific material or compartment is reported.

After study eligibility screening and raw integer or RSEM expected count verification, SiftGeo checks what each condition means and which samples belong to it. Resolved studies have `condition_status=resolved`, a JSON list in `conditions`, and its length in `n_of_conditions`. If a group code is undefined or samples cannot be matched to groups, SiftGeo leaves both fields blank and explains the issue in `condition_review_reason`. In **Studies requiring condition review**, you can open the GEO record, exclude the study from the draft, or clarify each sample’s condition and cite the source.

In the Samples table and paired CSV export, `condition` contains the sample's label from its study's `conditions` list. A sample shared by multiple studies stores its known labels in the same column as a JSON object keyed by GSE accession. GEO's original `source_name` remains available alongside it.

Screening outcomes are shown as an interactive bar chart: accepted (green), excluded (red), and needs review (yellow, including uncertain and unverified studies). Clicking a bar filters the results table to those studies; downloads continue to cover the full screening run. The manual review panel allows a user to include or exclude an uncertain study, or restore the original uncertain decision. Manual inclusion requires verified counts; condition annotation still applies. The screening review CSV records the effective decision and its source alongside the original automated decision and reason.

When preparing the review table, the LLM assigns each study to one or more of the six Atlas categories based on the research questions and the profiled samples. It reads the definitions from [study_categories.json](knowledge_base/study_categories.json) and records supporting GEO evidence for each assignment. The `study_category` column lists the names in catalog order, separated by semicolons.

SiftGeo reads the [CRC Study Atlas (CRC_atlas)](https://github.com/CRC-HUB/CRC_atlas) study and sample catalog in Supabase to show catalog totals, skip saved studies, and prepare review tables.

**[Open SiftGeo](https://siftgeo.streamlit.app/)** · [How it works](https://siftgeo.streamlit.app/how-it-works)

## Repository layout

- `app/` — Streamlit application, pages, styles, progress UI, and library strategy recommendations.
- `tests/` — offline regression tests for the app, condition classification, progress, and SRA overlap.
- `scripts/` — GEO, SRA, LLM, and Supabase backend modules and catalog utilities.
- `knowledge_base/` — study categories and supporting knowledge.
- `.streamlit/` — Streamlit configuration.
- `app.py` — small Streamlit entry point that launches `app/main.py` and keeps the existing deployment path compatible.

## Run locally

Set `SUPABASE_DATABASE_URL` to the read-only CRC Atlas Postgres connection string in the environment or in `.streamlit/secrets.toml`. Set `OPENAI_API_KEY` in the environment or in the app's `.env` file to enable AI screening. SiftGeo stores screening and count-verification caches under `local_rebuild_inputs/` in this checkout.

Run these commands from the SiftGeo checkout.

```powershell
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Open [the local app](http://127.0.0.1:8501/).

## Run tests

From the repository root, after installing the requirements:

```powershell
python -m unittest discover -v
```
