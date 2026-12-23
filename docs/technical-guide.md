# SiftGeo technical guide

[Back to the SiftGeo walkthrough](../README.md) · [Open the app](https://siftgeo.streamlit.app/)

## Discovery and screening

**GSE list** accepts one or more GSE IDs or NCBI GEO Series links separated by whitespace, commas or semicolons. SiftGeo validates the list and keeps the first occurrence of each ID. **CRC Atlas cohort** loads the current saved IDs in numeric order. Loading either list starts a new read-only run without model calls. It does not apply keyword search filters or skip saved studies.

Both modes default to CRC eligibility alone, with the entire list selected. A smaller batch screens the next pending studies. Screening retrieves public GEO metadata for the selected studies and retains those records for replay. An unprocessed study still needs a GEO lookup when its batch starts. A rescreen skips the Atlas read-overlap comparison and keeps any review draft separate from saved sample labels. The original Atlas records are unchanged.

**Verify raw count availability** and **Automatically prepare review tables** are independent. Both default to on for a new GEO search. With automatic preparation off, the Review tables tab offers a separate, potentially billable action. Count checks require an expression profiling by high throughput sequencing assay.

**Add a study** starts a list or adds one public Series to an existing live run. It accepts a GSE ID or an NCBI GEO Series link. The study must match the organism, experiment type and selected library filters and be absent from CRC Atlas. Keyword terms and the search limit apply only to **Run GEO search**, which starts a new list. Adding a study preserves earlier decisions and puts manually added studies first in the screening queue. Screening requires a separate action. Checkpoints retain the added accessions for replay and refresh.

**Run GEO search** reads GEO and the configured Atlas catalog. By default, the app waits for a manual read-overlap check before final export. With deferral turned off, RNA-seq screening checks included studies automatically and discovery-only assays check SRA during discovery. Model screening is a separate action. SiftGeo searches GEO DataSets by organism, experiment type, and terms, skips studies already in the catalog, and verifies selected library fields against every GSM before returning a GSE. Every sample must report an allowed value in each selected field. For example, selecting only `TRANSCRIPTOMIC` excludes a study containing a sample reported as `TRANSCRIPTOMIC SINGLE CELL`. The app offers exact GEO strategies. Earlier checkpoints reopen with the effective list of strategies from the original search. The search continues until it reaches the requested number of matches or exhausts the GEO results.

For a complete set of concordant CRC samples, screening uses the GSM characteristics and overall design and omits the Series summary. The original record remains available for replay. Each GSM must identify a cell line in the [cell-line reference](../scripts/api_scripts/crc_cell_lines.json) for local inclusion. For multiple lines the design must identify the same set. The evidence includes the exact characteristic of each GSM and the overall design. A title alone cannot establish eligibility. When a model supplies only a title citation, SiftGeo can add independently verified sample and design citations. Conflicting or incomplete sample evidence prevents this shortcut.

With a library strategy filter, screening checks both the reported GEO strategy and the actual sequencing method. Local RNA-Seq verification requires independent evidence from each sample's extraction, sequencing and processing metadata. Conventional transcriptome library preparation can be supported by read alignment or gene quantification. This method check does not establish that a count matrix is available. Mixed or unclear methods go to the model for assessment. A confidently identified method outside the selected strategies excludes the study, even if its reported strategy matched. Missing or ambiguous methodological evidence that remains unresolved is marked uncertain for manual review. The screening table and CSV retain the reported match, inferred strategies, actual match, rationale and supporting evidence. Without a selected strategy filter, no actual-method restriction is applied.

Screening version 9 retains shared sample defaults and preserves each GSM’s overrides. The model reviews all samples and returns concise evidence for each reported cohort and inferred sequencing method. When the complete sample list and design agree, the profiled samples take precedence over other models mentioned in the project summary. Conflicting evidence about a profiled specimen requires review.

SiftGeo compares every reported library strategy with the requested values. The model assesses the actual methods, coverage and supporting excerpts. SiftGeo computes the match from those methods and coverage, then validates the complete decision and citations. Checkpoints and exports retain both strategy checks. The eligibility request uses low reasoning effort with `gpt-6-luna`. Other models, count checks and study annotations keep their model defaults. Cache keys cover the original fields, request schema, instructions, model and reasoning settings.

Actual-method evidence must still come from the cited GEO field. The validator recovers the original source excerpt when a model changes only capitalization, whitespace, or terminal punctuation. If a structured strategy-screening response fails validation, SiftGeo makes at most one corrective LLM request. Persistent invalid results remain unverified. In Streamlit, failures remain in the session history and optional checkpoint. The command-line workflow can also write diagnostics under `local_rebuild_inputs/llm_crc_relevance_cache/validation_failures/`.

SiftGeo keeps selected GEO attributes and retrieved SRA RunInfo records in the private checkpoint. The read-overlap summary counts studies in the comparison with missing or incomplete `ReadHash` metadata and distinct new studies sharing at least one identical nonempty hash with CRC Atlas. The counts may overlap; incomplete metadata does not erase known matches. Flags do not alter screening decisions. Comparing against CRC Atlas requires its private SRA metadata index to be populated.

## Count verification

**Verify raw count availability** is selected by default. Clearing it skips supplementary file, Series Matrix and NCBI count lookups, count previews and count questions to the model. Colorectal relevance and selected library and method checks still apply. Studies can advance to review with counts marked **Not checked**. A study with only normalized data can qualify in this mode. Savings depend on file access time and how many additional studies require a model decision.

Switching the checkbox shows a separate set of decisions, timings and review tables for the same search. Switching alone starts no screening requests. Both sets stay in session memory. Each checkpoint and CSV download covers the selected mode. The screening review CSV records the setting in `check_raw_counts`. The command-line equivalent for a new screen is `screen RUN.zip --limit 10 --no-check-raw-counts`. Continuations and retries retain the checkpoint's mode.

Screening first checks the GEO samples for a clear disqualifying disease or primary cancer. It stops at the first decisive sample, records its GSM, field and exact excerpt, and skips count verification and the model assessment. The row shows **Not checked** for skipped checks. A study title, background mention, organ alone or conflicting sample labels cannot trigger this shortcut. Discovery still retrieves the sample metadata and applies the selected library filters.

When verification is enabled, SiftGeo checks for integer counts before the full eligibility assessment. It uses the first verified source in this order.

1. Author-supplied supplementary files, including files linked to individual samples.
2. Author-supplied Series Matrix.
3. NCBI-generated count matrix.

SiftGeo retains verified RSEM expected counts as a fallback until it has checked the integer sources. An integral value in an RSEM expected count column remains an estimate. SiftGeo does not round fractional values. For sample-specific files the checkpoint records the GSM-to-URL mapping in `sample_files`. A STAR ReadsPerGene file reports three strand options for one sample. Screening checks the values without choosing a strand, merging files or filling missing samples from a different source.

Verified raw integer counts or RSEM expected counts allow a study to proceed. When all sources rule out eligible counts, SiftGeo excludes the study. This includes deposits containing only normalized or transformed expression such as TPM, FPKM or log-transformed values. A separate verified count matrix, worksheet or column can still qualify a study.

If no source qualifies and a listed file is inaccessible, its units are ambiguous or its evidence conflicts, the study stays **Unverified** for review. Fractional or negative values alone cannot establish that a table is normalized. The screening export records the decision and reason. The checkpoint's `results/counts.csv` records the evidence from each source. Screening uses bounded previews. Full matrix verification is a separate step.

The Excel preview reads worksheet rows and shared text entries on demand within the existing download budget. A separate `Read_Count` column paired with the same sample's FPKM or TPM column can qualify after integer validation. Annotation columns such as `Family` are ignored. Failed file checks and missing evidence appear under **Verification issue**.

**Feature level** describes the row identifiers in the selected count source. The preview distinguishes gene, transcript, mixed and unknown levels. A study can pass screening with transcript counts. Check feature level and sample coverage before any gene-level integration. SiftGeo does not collapse transcript rows or merge separate matrices during screening.

**Screening time** measures the latest batch from the app receiving the screen or retry click until it queues the outcome chart. It includes setup, concurrent eligibility checks, automatic sequencing read overlap when applicable, and the wait for a background job to return. Network delivery and browser rendering can add time. SiftGeo builds the downloadable checkpoint after queuing the chart. Filtering outcomes leaves the recorded time unchanged. The cumulative time sums completed batch durations and excludes idle time between clicks. It is shown only when all batches recorded time to outcomes.

**Screening time breakdown** separates elapsed eligibility, read overlap and other app work from the sum of worker times. The latter can exceed elapsed time because studies run concurrently. The review CSV records the latest per-study timings, excluding time waiting for a study worker, with blank cells for skipped stages. In the checkpoint, `inputs/screening.json` records `eligibility_elapsed`, optional `overlap_elapsed`, total processing `elapsed` and, for app screens, `outcomes_elapsed` in seconds per batch. Older checkpoints with only the original `elapsed` measurement show eligibility time alone. Per-attempt study timings remain in `decisions.jsonl`.

During discovery for a supported assay, the app initializes the OpenAI client in the background without sending a request. The session reuses its client until the key changes. Each classifier retains a separate call history. The app builds the detailed timing tables only when the panel opens.

OpenAI usage includes count previews and eligibility requests. Client setup measures the remaining wait for initialization during screening. Slot wait measures time waiting for permission to send a request. API time includes network time, model processing and any SDK retry delays. Each corrective request counts as a new call. Transport retries and HTTP 429 responses have separate counters. Token totals use the usage returned by the API. The panel summarizes the most recent batch and lists the latest attempt for each study that called OpenAI. Reused eligibility decisions count as cache hits.

## Study and sample review

**Screen & prepare review tables** opens **Results**. Screening runs first. When the batch finishes with newly accepted studies, SiftGeo automatically sends the retained GEO study and sample metadata for each eligible study to the [review model](../scripts/api_scripts/llm_condition_classifier.py). One request covers group membership, the seven study fields below and sample interventions. The model reads the study title, design, summary, assay information and supplied GSM records. The app reuses matching validated answers from the current session. A new request is billable.

**Results** separates screening decisions, review tables and run details. Opening a tab or restoring a checkpoint starts no model requests. After cancellation, a manual inclusion or an annotation failure, the review tab offers a separate action to prepare or retry the tables. Screening time ends when the outcome chart is ready and excludes annotation time.

Python checks the response structure, cited excerpts and sample assignments. It counts the distinct condition labels, assembles the two tables and keeps curator decisions separate. A failed model response cannot be replaced by a local classification. The review step leaves search, count verification and eligibility decisions unchanged.

| Catalog fields | Evidence used |
| --- | --- |
| `seq_type` | The model assesses library profiles, experiment type, assay methods and study design. |
| `sample_types` | GSM material and model labels across the roster. Mixed or ambiguous materials can require interpretation. |
| `contain_treatment`, `treatment_type` | Reported exposures, agents and controls. Gene editing or RNA interference alone do not establish a qualifying treatment. |
| `biological_replicates`, `technical_replicates` | Independent biological units within a condition support biological replication. Repeat measurements of the same material under the same condition support technical replication. Sample counts, generic replicate numbers and sequencing lanes alone are insufficient. |
| `study_category` | Reported perturbations, exposures and study objectives mapped to the [catalog categories](../knowledge_base/study_categories.json). Multiple categories can apply. |

The review table displays **Yes** for documented replication, **No** for explicit absence and **Unknown** for insufficient or conflicting evidence. Both Yes and No require citations. New study exports retain the Atlas columns and encode these values as `T`, `F` and an empty field respectively. Earlier checkpoints used `F` for insufficient evidence. They display as Unknown and retain their original export values.

The model receives any [curated replication excerpt](../knowledge_base/replicate_sources.json) linked to the accession as a separate field. Only replicate calls can cite it. The excerpt participates in cache validation and the checkpoint retains its source. There is no automatic literature search. For [GSE138202](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138202), the [publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC6828701/) describes sequencing paired tissues from seven patients. GEO has eight apparent pairs. A complete one-to-one pattern in tumor and normal tissue labels triggers a review note. The app never creates patient IDs or confirms replication from that pattern alone.

The Streamlit app always requests the full review. The legacy search script defaults to `--condition-classifier llm` and retains `--condition-classifier sample-first` for reproducing older analyses.

The app numbers passages of up to 500 characters within each GEO field. The model selects passage IDs for each claim. SiftGeo restores the exact text, GSM and field in memory and checks whether that source is allowed for the claim. For example, a citation from a control sample cannot support a different group's intervention. An exact quote establishes the source of the evidence. It cannot independently verify the model's interpretation.

If a structured annotation has missing or invalid citations, SiftGeo can make one additional billable request for all affected citations together. SiftGeo specifies the exact evidence slots, claims and allowed sources. The response can supply only the requested excerpts. A citation to a valid member must stay with that GSM. A failed study citation may use a group member where the evidence rules permit it. Explicit contrasts still require the overall design. SiftGeo validates the entire patched annotation again. The original labels, group assignments and other valid evidence stay fixed.

Schema errors, contradictory assignments, refusals, incomplete responses and transport failures do not trigger a new annotation. The private checkpoint records attempts in `models/calls.jsonl`. The cache holds validated annotations only. Its key includes the model, input, schema, prompt version, correction instructions and condition vocabulary.

If a study still fails, its eligibility decision stays unchanged. The draft shows the accession and error separately and includes the other validated studies with resolved conditions. The run stays in review and `results/conditions.csv` records `annotation_failed`. Preparing the tables again reuses valid cached annotations and retries uncached studies. A failed annotation must pass validation before its sample conditions can be reviewed.

### Interventions and treatment

The model labels each GSM with its experimental interventions, methods, targets or agents, and treatment status. Each GSM belongs to exactly one intervention group and can have several interventions. A group can cite its own samples or relevant study fields. Only an unknown intervention with no reported treatment can omit evidence. The [table builder](../siftgeo/interventions.py) collects the distinct reported values at study level. Changing a condition manually leaves the model's intervention labels intact.

| Field | Meaning |
|---|---|
| `intervention_type` | Gene perturbation, pharmacological treatment, biological treatment, cell sorting, reporter assay, cell differentiation, co-culture, environmental exposure, microbial exposure or physical intervention. No intervention indicates a comparison without experimental manipulation. Unknown indicates insufficient evidence. |
| `intervention_method` | Gene perturbation covers changes to DNA and gene expression. The method distinguishes knockout, knock-in, gene editing, knockdown, overexpression and transcriptional squelching. |
| `intervention_target` | Recognized gene targets, agents, reporters and selection markers. Multiple values are summaries. Consult sample conditions to associate each target with an arm. |
| `treatment_status` | Present, absent, not reported or unclear. CSV values use lowercase with underscores. |
| `treatment_type` | Treatment modality where documented. The table shows Unspecified for a documented treatment of unknown type. |

A study shows **No intervention** when the model assigns that label to every sample. A comparison of unmanipulated tissue sources can qualify even if patient treatment history is unreported. **Unknown** means the model could not establish what intervention, if any, occurred. When only some samples have known interventions, the study lists those interventions and the Samples table preserves the uncertainty for each remaining GSM.

Older drafts replay with their original labels. Preparing the tables again requests the current model annotation. The cache key includes the intervention vocabulary, so a change in categories requires a fresh request.

A knockout or cell culture procedure can coexist with a drug treatment. A procedure alone does not establish whether the sample received treatment. MOCK, vehicle and non-targeting controls alone do not establish treatment absence. A mutation alone does not establish experimental gene editing.

The model assigns treatment once per group of samples sharing the same intervention and exposure. A group can have several documented modalities or a single status such as absent, unclear, unreported or present with unspecified modality. A separate cohort-only field captures exposure reported for the profiled cohort when the affected GSMs cannot be identified. It requires Series evidence. SiftGeo collects the distinct reported modalities for the study and checks for contradictions. One documented treated sample or a confirmed study-level exposure establishes presence, subject to conflicting evidence. Absence requires a supported absence label for every sample. Missing evidence gives `not_reported`, while conflicting or ambiguous evidence gives `unclear`. A study-level exposure is never copied to every sample. Shared samples use JSON maps keyed by study, as for conditions. The legacy `contain_treatment` export is true for present, false for absent, and blank otherwise.

### Study and sample fields

For selected studies, SiftGeo helps build a standardized database of the biological metadata reported for each study and its samples. The review records capture sample types, biological material, cohort groups, treatments, and experimental conditions. At the study level, `sample_types` lists the profiled material and model types. Directly profiled patient specimens, including biopsies, use the label `biospecimen` when no more specific material or compartment is reported.

After screening, SiftGeo checks which group each GSM belongs to separately from what the procedure involved. The versioned [condition vocabulary](../knowledge_base/condition_vocabulary.json) standardizes common labels including MOCK, vehicle, WT and KO. An unspecified control procedure can still have an identifiable group when every member has the same explicit label in a structured GEO field. A MOCK label alone does not establish the procedure. The draft explains that limitation and `results/conditions.csv` records it as `reported_label`. This informational row does not hold the study for review.

The model selects the condition factors and assigns samples. The app flags missing assignments, source conflicts and ambiguous labels for review. It never combines clone groups on its own. The model can group equivalent knockout clones by target when the design supports that grouping. Clone identities remain in the sample records. Shared group membership alone cannot establish biological replication.

Resolved studies have `condition_status=resolved`, a JSON list in `conditions`, and its length in `n_of_conditions`. If a group code is undefined or samples cannot be matched to groups, SiftGeo leaves both fields blank and explains the issue in `condition_review_reason`. In **Studies requiring condition review**, you can open the GEO record, exclude the study from the draft, or clarify each sample’s condition and cite the source.

In the Samples table and paired CSV export, `condition` contains the sample's label from its study's `conditions` list. A sample shared by multiple studies stores its known labels in the same column as a JSON object keyed by GSE accession. GEO's original `source_name` remains available alongside it.

The review screen displays short condition names. For conditions with several named factors, the breakdown lists each observed combination and its sample count. The multiplication sign appears only when all combinations are present. The legend retains dose, duration and fraction definitions. Different doses or times for the same treatment keep their distinguishing text. **Show full condition labels** restores the complete values in both tabs without calling the model. The saved run and catalog CSVs always retain the complete labels.

Review timing and grouping details stay in session memory and private checkpoints. Each preparation records the catalog lookup, annotation and table assembly times. Per-study measurements can overlap. A mixed attempt can combine cached results with new requests. Older runs may also include local processing. A partial source indicates that only some studies reached a request or cache lookup. The completion status is recorded separately.

The review screen shows progress during preparation and flags studies that need attention. If preparation fails or is cancelled and a previous draft is still visible, a warning identifies the older tables. Restoring a checkpoint or changing label display does not create another timing entry.

### Comparing annotation runs

`python -m siftgeo compare-annotations first/run.zip second/run.zip third/run.zip --output comparison.json` verifies the local archives and rebuilds their exports offline. It requires distinct run IDs, the same eligible studies and matching GEO records. The first run is the reference. The report compares the catalog snapshot, vocabulary hashes, review decisions, changed study fields and sample labels. It distinguishes a renamed group from a change in membership and compares the SHA-256 hashes of all four review tables. Keep this report with the private run files.

An offline replay checks whether saved decisions reconstruct the same tables. Testing fresh model responses requires separate uncached runs on fixed metadata with the same model and settings. Distinct run IDs alone cannot establish independent requests. Check the recorded calls and response IDs. Study categories can vary even when every condition assignment agrees.

The interactive chart shows accepted studies in green, excluded studies in red and studies needing review in yellow. Clicking a bar filters the results table. Downloads still cover the full screening run. A reviewer can include or exclude an uncertain study or restore its original decision. Manual inclusion requires verified counts only when count verification is enabled. Condition annotation still applies. The screening review CSV records the effective decision and its source alongside the original automated decision and reason.

During model annotation, the LLM assigns a study to one or more of the six Atlas categories based on the research questions and the profiled samples. It reads the definitions from [study_categories.json](../knowledge_base/study_categories.json) and records supporting GEO evidence for each assignment. The `study_category` column lists the names in catalog order, separated by semicolons.

SiftGeo reads the [CRC Study Atlas (CRC_atlas)](https://github.com/CRC-HUB/CRC_atlas) study and sample catalog in Supabase to show catalog totals, skip saved studies, and prepare review tables.

## Repository layout

- `app/` — Streamlit application, pages, styles, progress UI, and library strategy recommendations.
- `siftgeo/` — shared policy, discovery, screening, clients, matrix validation, catalog schema, checkpoints and CLI.
- `tests/` — offline regression tests for the app, condition classification, progress, and SRA overlap.
- `scripts/` — GEO, SRA, LLM, and Supabase backend modules and catalog utilities.
- `knowledge_base/` — study categories and supporting knowledge.
- `.streamlit/` — Streamlit configuration.
- `app.py` — small Streamlit entry point that launches `app/main.py` and keeps the existing deployment path compatible.

## Run locally

Run the commands in this guide from the repository root. The tested runtime is Python 3.13.5. Install the dependencies from the lock file in the checkout.

```powershell
uv python install 3.13.5
uv sync --locked
uv run --locked python -m streamlit run app.py
```

Set `SUPABASE_DATABASE_URL` to a read-only Atlas connection in the environment or Streamlit secrets. For the CLI use the environment. To enable model calls, set `OPENAI_API_KEY` and choose a structured-output model available to your account in `GEO_LLM_MODEL` in the environment or a private local `.env`. The existing default is preserved for compatibility. Confirm access before running a billable screen. HTTPX is the default Entrez transport. To opt into Bio.Entrez set `SIFTGEO_ENTREZ_BACKEND=biopython` and supply `NCBI_EMAIL`. An optional `NCBI_API_KEY` is supported on that backend.

For pip-only hosts, `python -m pip install -r requirements.txt` installs the exported runtime dependencies. Regenerate this file after updating `uv.lock` with `uv export --locked --no-dev --no-hashes --no-emit-project --output-file requirements.txt --quiet`.

Open [the local app](http://127.0.0.1:8501/).

## Execution options

The default search runs in the foreground. As soon as SiftGeo has applied the filters, the candidate list appears in GEO rank order. Records retrieved during filtering are reused. The two settings under **Execution options** are independent.

- **Run in background** keeps progress and a cancel button available during discovery, read checks, screening and annotation. Cancel stops new work. Requests already sent may finish and incur charges. Use **Continue discovery** to finish retrieval or **Screen & prepare review tables** for the remaining candidates. Running annotation again reuses the validated model cache. Background work runs in the current app process. A server restart can interrupt it.
- **Defer read overlap until export** is enabled by default in Streamlit. Screening and review can finish before SRA retrieval. Select **Check read overlap** after screening to compare only included studies and enable final exports. Selecting it before screening compares all candidates. Clear the option before a new search to run overlap automatically after eligibility screening. Changes in the included set invalidate its previous comparison. Prior SRA lookups can be reused. Pending checks and temporary Atlas read failures keep final exports on hold. Screening evidence and private checkpoints remain available. A missing optional Atlas index is reported as unavailable. Use **Retry read overlap** after a service issue is resolved.

Requests within each process share a 0.4 second NCBI start interval, six network slots and up to six OpenAI request slots. The process environment variable `SIFTGEO_MODEL_CONCURRENCY` accepts 1 through 6 for smaller quotas. The OpenAI SDK handles transient errors and rate limit retries. Concurrent requests for the same public GEO record share a single retrieval. Each run gets its own mutable records. Overlap checks process up to 100 studies per batch. The read-only Atlas adapter computes a revision from visible rosters, statuses and runs. On a cache miss it builds an inverted index from accession and hash fields. The process keeps one revision scoped to the database connection and role. Each search retains the revision and relevant comparison results.

## Record, replay and resume a search

Streamlit keeps run data, validated count and model caches, review timings and the optional checkpoint in the server's memory for the current session. It does not use the browser's HTTP cache or automatically read or write local run files. A new session starts with empty caches. Refreshing, closing the tab or restarting the server can lose unsaved work and require new paid requests. Command-line runs retain their separate disk caches and archives. Explicitly resuming a trusted archive loads its contents into a new session.

**Run record and reviewer** offers an optional reviewer ID and a private checkpoint download. The archive contains retained GEO/SRA records, catalog exclusions and relevant existing samples, screening decisions, model exchanges, review history, overlap coverage and derived CSVs. It omits the full private Atlas overlap index and records a digest when available. The manifest identifies the parent, code, lock, versions and file hashes. Keep downloaded archives private and out of Git. Open only trusted copies. Checksums detect changes but do not authenticate a sender.

To run a YAML file downloaded from the app, use the following commands. The first command prints the checkpoint path. Replace `RUN.zip` with that path. Each child command prints its own path. Screening, retries and annotation can incur model charges.

```powershell
uv run --locked python -m siftgeo discover geo_search.yaml --output hits.csv
uv run --locked python -m siftgeo screen RUN.zip --limit 10
uv run --locked python -m siftgeo screen RUN.zip --retry --limit 5
uv run --locked python -m siftgeo replay RUN.zip --output rebuilt
uv run --locked python -m siftgeo resume RUN.zip
uv run --locked python -m siftgeo refresh RUN.zip
```

- Exported YAML uses `mode: discovery` and an explicit candidate limit. All reported GSM library values must match the enabled filters. Missing information stays unverified. Discovery retains the visited order, skipped identifiers and original exclusions. The legacy `python scripts/api_scripts/fetch_geo_data.py search --config geo_search.yaml` command remains available and accepts `--exclude-csv` for local GSE exclusions.
- **Screen** retains the frozen search and recorded GEO metadata, then checks count sources and runs the same classifier as the app for pending candidates. Transport or validation failures are unverified. A retry preserves earlier attempts. Missing frozen GEO records require a refresh.
- **Replay** validates every file, reapplies recorded decisions and rebuilds the scientific tables offline. It verifies byte equality with the original tables before writing to an empty directory. It uses the recorded overlap results and model decisions. It does not call models, fetch remote files or rerun scientific inference.
- **Resume** starts a private loopback Streamlit server and opens a child of a trusted checkpoint. The original file remains unchanged. Continued screening can fetch count evidence and new annotation requests can read Atlas. **Refresh** runs discovery again and records changes in hits, order, exclusions and retained metadata. It keeps explicitly supplied exclusion lists fixed. Review new evidence before carrying over any decisions.
- The legacy paired catalog pipeline remains available through `--mode screening` or historical YAML without a mode. It targets accepted studies, supports the existing optional rules-based CRC gate and requires `--merge` to extend existing paired files. Use the discovery checkpoint path above for comparable app and CLI screening runs.

### Deferred checks and interruption recovery

```powershell
uv run --locked python -m siftgeo discover geo_search.yaml --defer-overlap
uv run --locked python -m siftgeo continue RUN.zip
uv run --locked python -m siftgeo recover local_rebuild_inputs/runs/RUN_ID/progress.jsonl
```

Use `continue` on a paused or deferred checkpoint. It creates a child archive. An interrupted selection repeats the live GEO query with the saved exclusions and reuses completed records for matching accessions. The returned order can change if GEO changes. Once selection has finished, continuation uses the saved list and fetches missing records. By default, `screen` checks overlap for included studies. Running `continue` before screening explicitly requests all candidates. With `discover --defer-overlap`, use `continue` to request the full comparison when ready.

During command-line retrieval and screening, SiftGeo writes a private, checksummed `progress.jsonl` alongside the run archive. A successful checkpoint replaces the temporary log with `run.zip`. If the process stops unexpectedly, use `recover` on the surviving log to create a child archive offline. A truncated final line is ignored. Completed records and screening decisions are preserved. Streamlit does not maintain this recovery log.

## Check evidence and interchange files

Eligibility screening stops looking for extra RSEM sources after it verifies integer counts. The standalone `scripts/api_scripts/supp_file_checker.py` retains the full source checks. The app and CLI reuse verified count evidence and confirmed absence for up to 24 hours. Negative entries require explicit absence of both integer and RSEM counts. Changes in retained GEO inputs, count policy, preview prompt, schema or model invalidate the entry. SRA enrichment leaves this key unchanged. Failed or inconclusive checks remain retryable. For NCBI previews, `preview_sha256` covers the inspected decompressed header and rows. The complete matrix has a separate checksum.

An available preview supports eligibility screening only. Count evidence distinguishes integer counts and estimated RSEM expected counts. Exact GSM columns are compared with the roster. Author labels that cannot be mapped directly need review. For a complete NCBI gzip, supply a CSV with one unique `gsm` per expected sample in that study.

```powershell
uv run --locked python -m siftgeo verify-matrix GSE12345 raw.tsv.gz --roster roster.csv
uv run --locked python scripts/import_atlas_catalog.py rebuilt/studies.csv --check
```

The matrix command checks the entire gzip, identifiers, row widths and integer values and reports missing and extra samples plus the file SHA-256. Keep this result with the downstream analysis. The Atlas validator accepts the legacy seed, the current Atlas directory or a complete paired export (`studies.csv` and `studies_samples.csv`). Schema v3 in `siftgeo/catalog.py` adds intervention fields to the study and sample exports. Existing v2 checkpoints replay with their original columns until a new draft is prepared. A draft with links to prior Atlas studies must be merged with those studies before a full seed check. The importer seeds empty tables only. The optional `crc_catalog.sample_sra_metadata` index must be populated and readable separately for hosted overlap comparisons. If unavailable, catalog coverage remains unknown.

## Validate decisions and measure performance

Use `uv run --locked python -m siftgeo benchmark` to run 18 frozen synthetic cases with cold and warm caches. Run `uv run --locked python -m siftgeo evaluate RUN.zip` to audit a trusted checkpoint offline. Accuracy scoring requires an independently completed review sheet. The [validation guide](validation.md) describes the cases, benchmark output, reviewer criteria and model comparisons.

## Run tests

Run the offline suite and static checks with `uv run --locked python -m pytest -q` and `uv run --locked ruff check .`. To enable local hooks use `uv run --locked pre-commit install`. The existing unittest entry point remains available.

```powershell
python -m unittest discover -v
```
