# Validate SiftGeo screening

Use the frozen benchmark to check code changes. Use independently reviewed labels to estimate screening accuracy. Both paths run offline. Neither requires a database login or an API key.

## 1. Check a release with frozen data

```powershell
uv run --locked python -m siftgeo benchmark --repeats 20 --workers 6 --output benchmark.json
```

The [versioned fixture](../siftgeo/fixtures/eligibility-v1.yaml) contains 18 fictional studies. One is already in the catalog, one fails the reported library filter and one lacks a reported method. Fifteen proceed to screening. The workflow receives the simulated provider observations. The benchmark holds back the expected results until the run has been saved and replayed.

| Expected screening outcome | Cases | Representative challenges |
|---|---:|---|
| Include | 5 | Colorectal cancer, healthy colon, adenoma with RSEM estimates, FAP after a timeout, metastasis with a missing matrix column |
| Exclude | 5 | Other cancer, colitis alone, mixed bulk and single-cell methods, confirmed count absence, unrelated tissue |
| Uncertain | 2 | Ambiguous assay or sample origin |
| Unverified | 3 | TPM, fractional values in an integer preview, or a fabricated citation rejected on both attempts |

The test uses real filtering, matrix and table validators, model response validation, cache reads, overlap comparison, screening, checkpoint generation and replay. GEO, SRA, Atlas and model responses are simulated. NCBI previews use small generated gzip matrices. The benchmark measures local workflow costs and policy behavior. Its agreement with scripted responses cannot establish live model accuracy or predict external service latency.

The integration suite also clarifies an unresolved condition, reconstructs the tables after restart and runs the Atlas importer in memory. It checks that five studies with six distinct samples produce seven memberships because a normal sample belongs to two studies. A known matching read hash remains visible when another sample lacks a hash.

### Compare performance

Each repetition starts in a new temporary directory. The cold run fills the validated count and model caches. The warm run uses the same cache with new providers and a new search. Verified counts and confirmed absence are reusable. Inconclusive checks and invalid model responses are retried. A separate untimed pair measures peak Python allocations with `tracemalloc`. This excludes native allocations and is distinct from total process memory.

The JSON records fixture and source fingerprints, dependency lock, Python version, OS, architecture, workers, individual timings in milliseconds, medians and nearest-rank p95. Candidate timing starts at discovery. Discovery includes candidate timing. Screening includes overlap comparison for the five included studies. Worker times sum across concurrent studies and can exceed elapsed screening time. Wall time runs from discovery through verified replay. The matrix byte counter covers generated gzip input only.

| Version 1 invariant | Cold | Warm |
|---|---:|---:|
| GEO metadata reads | 17 | 17 |
| Distinct SRA links | 6 | 6 |
| Studies excluded before count checks | 1 | 1 |
| Count reads including retries | 15 | 2 |
| Count cache hits | 0 | 12 |
| Simulated model requests | 12 | 2 |
| Model cache hits | 0 | 10 |

CI runs five pairs on Windows and Ubuntu and saves a synthetic JSON report for each OS. Unexpected results, missing cases, changed request counts or replay mismatches fail the check. Timing differences alone do not fail CI because shared runner load varies. For a latency comparison, use the same machine, inputs, worker count and Python environment. Record at least 20 repetitions for a meaningful p95. With five observations, nearest-rank p95 is the maximum. Review both the timings and the work performed before attributing a change to performance.

## 2. Audit an existing run

Use a trusted private checkpoint from a manual download or a command-line run. These commands write new files and refuse to overwrite an existing report. Replace `RUN.zip` with the checkpoint path. The optional output folder `local_rebuild_inputs` is excluded from Git.

```powershell
uv run --locked python -m siftgeo evaluate RUN.zip --output local_rebuild_inputs/audit.json
uv run --locked python -m siftgeo review-sheet RUN.zip --output local_rebuild_inputs/review.csv
```

The audit reports the latest automated decision for each candidate before manual edits. It counts discovery skips separately and flags missing reasons, unsupported inclusion evidence, unmatched source quotations, missing method support and incomplete matrix coverage. A recovered quotation establishes that the text was present. A reviewer still has to judge whether the text supports the interpretation. Confirmed count absence can justify an exclusion without a cohort citation.

**Uncertain** means that the available evidence leaves eligibility unresolved. **Unverified** covers failed lookups, inconclusive count evidence or a response that failed validation. Both go to review. **Unscreened** means there is no screening decision. None of these categories silently becomes an exclusion.

## 3. Obtain an independent reference

Choose a representative candidate set before inspecting predictions. Include known negatives and difficult cases. Keep related studies and shared samples together when separating development and held-out sets. Record the search protocol, library filters, study selection and review date. Evaluate separately on an untouched set after using examples to change prompts or rules.

Give the reviewer the blank sheet, study sources and eligibility criteria. Keep predictions and the run archive out of the review material. Where reviewers disagree, adjudicate using the source evidence and preserve the original assessments privately. Supply one final label per candidate. The software checks the fields and provenance bindings. Independence and reviewer qualifications require human verification.

| CSV field | What to enter |
|---|---|
| `gse`, `source_sha256`, `policy_sha256` | Leave the generated values unchanged. They identify the study, retained GEO metadata and screening settings. |
| `assay` | Use a consistent independent assay category such as `bulk RNA-seq`, `single-cell` or `mixed`. |
| `count_source` | Use `ncbi_generated`, `submitter_series_matrix`, `submitter_supplementary`, `none` or `unknown`. |
| `reference` | Use `include`, `exclude` or `review` for the final screening decision. |
| `reviewer`, `reviewed_on` | Enter a reviewer or panel ID and an ISO date in YYYY-MM-DD format. |
| `evidence` | Cite the decisive source, field, sample or file and explain the judgment. |

Apply the same cohort, actual assay and count requirements as the original search. Include eligible CRC, colorectal reference, polyp, adenoma and FAP studies when the profiled samples and qualifying counts support inclusion. Exclude confirmed disqualifying cohorts, methods outside the selection or established count absence. Use `review` for unresolved cases. An unsuccessful download alone cannot establish count absence. Keep all candidate rows, including those awaiting review. Save the completed CSV as UTF-8.

## 4. Score and compare decisions

```powershell
uv run --locked python -m siftgeo evaluate RUN.zip --reference local_rebuild_inputs/review.csv --output local_rebuild_inputs/scores.json
uv run --locked python -m siftgeo evaluate NEW.zip --reference local_rebuild_inputs/review.csv --baseline OLD.zip --output local_rebuild_inputs/comparison.json
```

Both checkpoints must match the reviewed candidate set, GEO evidence and selection settings. A model or prompt change is allowed. An unmatched study, changed metadata, repeated label or incomplete review fails the comparison. The report includes the reference digest, model and prompt identifiers, overall scores, breakdowns by independently labeled assay and count source, and individual discrepancies. Comparison reports include changed decisions. Store these reports privately.

- Read the confusion table with reference decisions as rows and automated outcomes as columns. A false inclusion is an automated inclusion of a reference exclusion. A false exclusion is the reverse.
- `accuracy_decided`, precision, sensitivity and specificity use only include/exclude pairs. `decision_coverage` is the fraction of binary reference cases with an automated binary decision. Always report these together. `correct_fraction_all_binary` counts all binary reference cases in its denominator, including referrals and unscreened studies.
- `review_rate` counts uncertain and unverified outcomes among screened studies. `three_way_agreement` groups those two outcomes as review and uses every reference row. Unscreened studies earn no agreement credit. The report also counts reference reviews that the workflow decided automatically.
- Rates range from 0 to 1. An undefined denominator produces JSON `null`. Small groups need more cases before drawing conclusions.

The score measures end-to-end screening among retrieved candidates. Discovery recall, scientific interpretation of citations, downstream count suitability and correctness of condition assignment require separate evidence.
