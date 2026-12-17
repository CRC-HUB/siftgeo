# SiftGeo technical guide

[Back to the SiftGeo walkthrough](../README.md) · [Open the app](https://siftgeo.streamlit.app/)

## Discovery and screening

**Run GEO search** reads GEO and the configured Atlas catalog. By default, the app waits until eligibility screening to query SRA for included studies. Discovery-only assays still check SRA during discovery. Model screening is a separate action. SiftGeo searches GEO DataSets by organism, experiment type, and terms, skips studies already in the catalog, and verifies selected library fields against every GSM before returning a GSE. Every sample must report an allowed value in each selected field. For example, selecting only `TRANSCRIPTOMIC` excludes a study containing a sample reported as `TRANSCRIPTOMIC SINGLE CELL`. Specific strategy selections narrow their parent groups. The search continues until it reaches the requested number of matches or exhausts the GEO results.

When a library strategy filter is selected, Study eligibility screening checks both the reported GEO strategy and the actual sequencing method in the same LLM request. The actual assessment uses study and sample descriptions, extraction and processing notes, and other independent method metadata rather than trusting the reported strategy alone. A confidently identified method outside the selected strategies excludes the study, even if its reported strategy matched. Missing or ambiguous methodological evidence is marked uncertain for manual review. The screening table and CSV retain the reported match, inferred strategies, actual match, rationale and supporting evidence. Without a selected strategy filter, no actual-method restriction is applied.

Actual-method evidence must still come from the cited GEO field. The validator recovers the original source excerpt when a model changes only capitalization, whitespace, or terminal punctuation. If a structured strategy-screening response fails validation, SiftGeo makes at most one corrective LLM request; persistent invalid results remain unverified. Failed responses, validation errors, and cited source fields are recorded in `local_rebuild_inputs/llm_crc_relevance_cache/validation_failures/` (or the configured screening cache directory), excluded from Git. On hosted deployments these local diagnostics may be lost when the runtime restarts.

SiftGeo keeps selected GEO attributes and retrieved SRA RunInfo records in the private checkpoint. The read-overlap summary counts studies in the comparison with missing or incomplete `ReadHash` metadata and distinct new studies sharing at least one identical nonempty hash with CRC Atlas. The counts may overlap; incomplete metadata does not erase known matches. Flags do not alter screening decisions. Comparing against CRC Atlas requires its private SRA metadata index to be populated.

## Count verification

Before disease screening, SiftGeo selects the first verified integer count source in this order.

1. Author-supplied supplementary files, including files linked to individual samples.
2. Author-supplied Series Matrix.
3. NCBI-generated count matrix.

SiftGeo retains verified RSEM expected counts as a fallback until it has checked the integer sources. An integral value in an RSEM expected count column remains an estimate. SiftGeo does not round fractional values. For sample-specific files the checkpoint records the GSM-to-URL mapping in `sample_files`. A STAR ReadsPerGene file reports three strand options for one sample. Screening checks the values without choosing a strand, merging files or filling missing samples from a different source.

Verified raw integer counts or RSEM expected counts allow a study to proceed. When all sources rule out eligible counts, SiftGeo excludes the study. This includes deposits containing only normalized or transformed expression such as TPM, FPKM or log-transformed values. A separate verified count matrix, worksheet or column can still qualify a study.

If no source qualifies and a listed file is inaccessible, its units are ambiguous or its evidence conflicts, the study stays **Unverified** for review. Fractional or negative values alone cannot establish that a table is normalized. The screening export records the decision and reason. The checkpoint's `results/counts.csv` records the evidence from each source. Screening uses bounded previews. Full matrix verification is a separate step.

The Excel preview reads worksheet rows and shared text entries on demand within the existing download budget. A separate `Read_Count` column paired with the same sample's FPKM or TPM column can qualify after integer validation. Annotation columns such as `Family` are ignored. Failed file checks and missing evidence appear under **Verification issue**.

**Feature level** describes the row identifiers in the selected count source. The preview distinguishes gene, transcript, mixed and unknown levels. A study can pass screening with transcript counts. Check feature level and sample coverage before any gene-level integration. SiftGeo does not collapse transcript rows or merge separate matrices during screening.

**Screening time breakdown** shows the latest attempt per study, excluding time in the queue. Study times overlap because workers run concurrently. The review CSV includes total, metadata, count-check and eligibility times in seconds. A blank stage was skipped. Private checkpoints retain timing per attempt in `decisions.jsonl` and per batch in `inputs/screening.json`. Older checkpoints remain replayable without timings.

## Study and sample review

SiftGeo checks each annotation against the cited study or sample field. It can recover the original excerpt when only spacing, capitalization or final punctuation differs. A paraphrase, a quote assembled from separate passages or a citation to the wrong sample still fails validation.

If a structured annotation has missing or invalid citations, SiftGeo can make one additional billable request for all affected citations together. SiftGeo specifies the exact evidence slots, claims and allowed sources. The response can supply only the requested excerpts. A citation to a valid member must stay with that GSM. A failed study citation may use a group member where the evidence rules permit it. Explicit contrasts still require the overall design. SiftGeo validates the entire patched annotation again. The original labels, group assignments and other valid evidence stay fixed.

Schema errors, contradictory assignments, refusals, incomplete responses and transport failures do not trigger a new annotation. The private checkpoint records attempts in `models/calls.jsonl`. The cache holds validated annotations only. Its key includes the model, input, schema, prompt version, correction instructions and condition vocabulary.

If a study still fails, its eligibility decision stays unchanged. The draft shows the accession and error separately and includes the other validated studies with resolved conditions. The run stays in review and `results/conditions.csv` records `annotation_failed`. Preparing the tables again reuses valid cached annotations and retries uncached studies. A failed annotation must pass validation before its sample conditions can be reviewed.

For selected studies, SiftGeo helps build a standardized database of the biological metadata reported for each study and its samples. The review records capture sample types, biological material, cohort groups, treatments, and experimental conditions. At the study level, `sample_types` lists the profiled material and model types. Directly profiled patient specimens, including biopsies, use the label `biospecimen` when no more specific material or compartment is reported.

After verifying counts, SiftGeo checks which group each GSM belongs to separately from what the procedure involved. The versioned [condition vocabulary](../knowledge_base/condition_vocabulary.json) standardizes common labels including MOCK, vehicle, WT and KO. An unspecified control procedure can still have an identifiable group when every member has the same explicit label in a structured GEO field. A MOCK label alone does not establish the procedure. The draft explains that limitation and `results/conditions.csv` records it as `reported_label`. This informational row does not hold the study for review.

Structured fields must match the comparison and reproduce the validated group memberships. The formatter keeps gene targets, doses, time points and fractions in the reported labels. For a single genotype comparison, numbered knockout clones of the same target can share a condition when the other sample characteristics match, another genotype is present and there is no contrast between the clones. The sample records and original annotations preserve clone identities. This grouping does not establish biological replication.

Resolved studies have `condition_status=resolved`, a JSON list in `conditions`, and its length in `n_of_conditions`. If a group code is undefined or samples cannot be matched to groups, SiftGeo leaves both fields blank and explains the issue in `condition_review_reason`. In **Studies requiring condition review**, you can open the GEO record, exclude the study from the draft, or clarify each sample’s condition and cite the source.

In the Samples table and paired CSV export, `condition` contains the sample's label from its study's `conditions` list. A sample shared by multiple studies stores its known labels in the same column as a JSON object keyed by GSE accession. GEO's original `source_name` remains available alongside it.

The review screen displays short condition names. For conditions with several named factors, the breakdown lists each observed combination and its sample count. The multiplication sign appears only when all combinations are present. The legend retains dose, duration and fraction definitions. Different doses or times for the same treatment keep their distinguishing text. **Show full condition labels** restores the complete values in both tabs without calling the model. The saved run and catalog CSVs always retain the complete labels.

**Review preparation time breakdown** separates the catalog lookup, annotation and assembly. Each study shows its elapsed time, whether it used a cached result, and the number of model calls including citation repairs. Studies can run concurrently, so their elapsed times overlap. New checkpoints retain these timings for later review.

### Comparing annotation runs

`python -m siftgeo compare-annotations first/run.zip second/run.zip third/run.zip --output comparison.json` verifies the local archives and rebuilds their exports offline. It requires distinct run IDs, the same eligible studies and matching GEO records. The first run is the reference. The report compares the catalog snapshot, vocabulary hashes, review decisions, changed study fields and sample labels. It distinguishes a renamed group from a change in membership and compares the SHA-256 hashes of all four review tables. Keep this report with the private run files.

An offline replay checks whether saved decisions reconstruct the same tables. Testing fresh model responses requires separate uncached runs on fixed metadata with the same model and settings. Distinct run IDs alone cannot establish independent requests. Check the recorded calls and response IDs. Study categories can vary even when every condition assignment agrees.

Screening outcomes are shown as an interactive bar chart: accepted (green), excluded (red), and needs review (yellow, including uncertain and unverified studies). Clicking a bar filters the results table to those studies; downloads continue to cover the full screening run. The manual review panel allows a user to include or exclude an uncertain study, or restore the original uncertain decision. Manual inclusion requires verified counts; condition annotation still applies. The screening review CSV records the effective decision and its source alongside the original automated decision and reason.

When preparing the review table, the LLM assigns each study to one or more of the six Atlas categories based on the research questions and the profiled samples. It reads the definitions from [study_categories.json](../knowledge_base/study_categories.json) and records supporting GEO evidence for each assignment. The `study_category` column lists the names in catalog order, separated by semicolons.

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

- **Run in background** keeps progress and a cancel button available during discovery, read checks, screening and annotation. Cancel stops new work. Requests already sent may finish and incur charges. Use **Continue discovery** to finish retrieval or **Screen study eligibility** for the remaining candidates. Running annotation again reuses the validated model cache. Background work runs in the current app process. A server restart can interrupt it.
- SiftGeo automatically checks read overlap after each screening batch that adds included studies. It reuses prior SRA lookups and updates the comparison after manual eligibility changes. If no studies are included, no overlap lookup is needed. Select **Check all candidates now** before screening for an early full comparison. **Check read overlap manually** puts the full comparison on hold until you select **Check read overlap**. Pending checks and temporary Atlas read failures keep final study, sample and membership exports on hold. Screening evidence and private checkpoints remain available. A missing optional Atlas index is reported as unavailable. Use **Retry read overlap** after an index or service issue is resolved.

Requests within each process share a 0.4 second NCBI start interval, six network slots and three OpenAI request slots. Concurrent requests for the same public GEO record share a single retrieval. Each run gets its own mutable records. Overlap checks process up to 100 studies per batch. The read-only Atlas adapter computes a revision from visible rosters, statuses and runs. On a cache miss it builds an inverted index from accession and hash fields. The process keeps one revision scoped to the database connection and role. Each search retains the revision and relevant comparison results.

## Record, replay and resume a search

Streamlit saves a private checkpoint under `local_rebuild_inputs/runs/<run-id>/run.zip` after discovery, screening batches and curator actions. Use **Run record and reviewer** to set the optional reviewer ID and download a copy before leaving a hosted session. A checkpoint contains retained GEO/SRA records, catalog exclusions and relevant existing samples, screening decisions, model exchanges, review history, overlap coverage and derived CSVs. It omits the full private Atlas overlap index and records a digest when available. The manifest identifies the parent, code, lock, versions and file hashes. Treat the archive like the source data. Use protected local storage, keep it out of Git, and open only trusted copies. Checksums detect changes but do not authenticate a sender. A hosted filesystem may be ephemeral.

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

During retrieval and screening, SiftGeo writes a private, checksummed `progress.jsonl` alongside the run archive. A successful checkpoint replaces the temporary log with `run.zip`. If the process stops unexpectedly, use `recover` on the surviving log to create a child archive offline. A truncated final line is ignored. Completed records and screening decisions are preserved. Use `resume`, `continue` or `screen` on the new archive as appropriate. Keep the log as private as the archive.

## Check evidence and interchange files

Eligibility screening stops looking for extra RSEM sources after it verifies integer counts. The standalone `scripts/api_scripts/supp_file_checker.py` retains the full source checks. The app and CLI reuse verified count evidence and confirmed absence for up to 24 hours. Negative entries require explicit absence of both integer and RSEM counts. Changes in retained GEO inputs, count policy, preview prompt, schema or model invalidate the entry. SRA enrichment leaves this key unchanged. Failed or inconclusive checks remain retryable. For NCBI previews, `preview_sha256` covers the inspected decompressed header and rows. The complete matrix has a separate checksum.

An available preview supports eligibility screening only. Count evidence distinguishes integer counts and estimated RSEM expected counts. Exact GSM columns are compared with the roster. Author labels that cannot be mapped directly need review. For a complete NCBI gzip, supply a CSV with one unique `gsm` per expected sample in that study.

```powershell
uv run --locked python -m siftgeo verify-matrix GSE12345 raw.tsv.gz --roster roster.csv
uv run --locked python scripts/import_atlas_catalog.py rebuilt/studies.csv --check
```

The matrix command checks the entire gzip, identifiers, row widths and integer values and reports missing and extra samples plus the file SHA-256. Keep this result with the downstream analysis. The Atlas validator accepts the legacy seed, the current Atlas directory or a complete paired export (`studies.csv` and `studies_samples.csv`). Schema v2 in `siftgeo/catalog.py` validates sample counts, memberships and per-study conditions. A draft with links to prior Atlas studies must be merged with those studies before a full seed check. The importer seeds empty tables only. The optional `crc_catalog.sample_sra_metadata` index must be populated and readable separately for hosted overlap comparisons. If unavailable, catalog coverage remains unknown.

## Validate decisions and measure performance

Use `uv run --locked python -m siftgeo benchmark` to run 18 frozen synthetic cases with cold and warm caches. Run `uv run --locked python -m siftgeo evaluate RUN.zip` to audit a trusted checkpoint offline. Accuracy scoring requires an independently completed review sheet. The [validation guide](validation.md) describes the cases, benchmark output, reviewer criteria and model comparisons.

## Run tests

Run the offline suite and static checks with `uv run --locked python -m pytest -q` and `uv run --locked ruff check .`. To enable local hooks use `uv run --locked pre-commit install`. The existing unittest entry point remains available.

```powershell
python -m unittest discover -v
```
