# SiftGeo technical guide

[Back to the SiftGeo walkthrough](../README.md) · [Open the app](https://siftgeo.streamlit.app/)

## Discovery and screening

**GSE list** accepts one or more GSE IDs or NCBI GEO Series links separated by whitespace, commas or semicolons. SiftGeo validates the list and keeps the first occurrence of each ID. **CRC Atlas cohort** loads the current saved IDs in numeric order. Loading either list starts a new read-only run without model calls. It does not apply keyword search filters or skip saved studies.

Both modes default to CRC eligibility alone, with the entire list selected. A smaller batch screens the next pending studies. Screening retrieves public GEO metadata for the selected studies and retains those records for replay. An unprocessed study still needs a GEO lookup when its batch starts. A rescreen skips the Atlas read-overlap comparison and keeps any review draft separate from saved sample labels. The original Atlas records are unchanged.

**Verify raw count availability** and **Automatically prepare review tables** are independent. Both default to on for a new GEO search. With automatic preparation off, the Review tables tab offers a separate, potentially billable action. Count checks require an expression profiling by high throughput sequencing assay.

**Add a study** starts a list or adds one public Series to an existing live run. It accepts a GSE ID or an NCBI GEO Series link. The study must match the organism, experiment type and selected library filters and be absent from CRC Atlas. Keyword terms and the search limit apply only to **Run GEO search**, which starts a new list. Adding a study preserves earlier decisions and puts manually added studies first in the screening queue. Screening requires a separate action. Checkpoints retain the added accessions for replay and refresh.

**Run GEO search** reads GEO and the configured Atlas catalog. By default, the app waits for a manual read-overlap check before final export. With deferral turned off, RNA-seq screening checks included studies automatically and discovery-only assays check SRA during discovery. Model screening is a separate action. SiftGeo searches GEO DataSets by organism, experiment type, and terms, skips studies already in the catalog, and verifies selected library fields against every GSM before returning a GSE. Every sample must report an allowed value in each selected field. For example, selecting only `TRANSCRIPTOMIC` excludes a study containing a sample reported as `TRANSCRIPTOMIC SINGLE CELL`. The app offers exact GEO strategies. Earlier checkpoints reopen with the effective list of strategies from the original search. The search continues until it reaches the requested number of matches or exhausts the GEO results.

In the Streamlit app the model assesses the profiled cohort from GEO metadata, including sample records, overall design and summary. A title alone cannot establish inclusion. Concordant cell-line names and individual disease terms no longer trigger local eligibility decisions. Python checks the returned identifiers, evidence sources and decision consistency.

With a library strategy filter, the model cites independent method evidence. SiftGeo compares the model's methods and the reported GEO strategies to the selected values. A confirmed mismatch excludes a study. Unresolved methods require review. Method evidence alone cannot establish count availability.

Screening prompt version 11 retains shared sample defaults and preserves each GSM’s overrides. The model reviews all samples and returns concise evidence for each reported cohort and inferred sequencing method. When the complete sample list and design agree, the profiled samples take precedence over other models mentioned in the project summary. Conflicting evidence about a profiled specimen requires review.

SiftGeo compares every reported library strategy with the requested values. The model assesses the actual methods, coverage and supporting excerpts. SiftGeo computes the match from those methods and coverage, then validates the complete decision and citations. Checkpoints and exports retain both strategy checks. Eligibility, initial full annotations and factor assessments use low reasoning effort with `gpt-6-luna`. Other models, count checks and integrity repairs keep their model defaults. Cache keys cover the original fields, request schema, instructions, model and reasoning settings.

Atlas eligibility includes confirmed CRC metastases, blood and blood products from documented CRC cohorts with appropriate controls, and colorectal samples from Lynch syndrome carriers. Lynch, FAP and healthy reference evidence are recorded separately. A primary cancer at another site or an unrelated disease cohort still disqualifies the series. Blood controls alone and host muscle from a toxicity study do not qualify. Downstream analyses must separately select suitable specimens, assays and pairs.

Evidence uses a GSM (empty for a Series citation), the field, role and exact source text. Separate labeled characteristics can be recovered from nonadjacent lines of the same GSM. Every supplied line must match. A citation failure allows one targeted Luna request across all eligibility passes. Luna can return only the reason and evidence for the affected cohort or method assessment. The decision, cohort flags, strategies and coverage stay fixed. An inconsistent decision, an invalid schema, a refusal or an incomplete response stays unverified.

A model-proposed CRC exclusion triggers a fresh assessment of the original metadata without the first answer. Disagreement goes to manual review. This check does not repeat count checks or method filters. With one repair and one recheck the limit is three eligibility requests per study. Persistent invalid evidence stays unverified. The rationale panel, screening CSV and optional private checkpoint preserve attempts and validation errors. Only validated outcomes enter the session cache. The CLI can also write diagnostics under `local_rebuild_inputs/llm_crc_relevance_cache/validation_failures/`.

SiftGeo keeps selected GEO attributes and retrieved SRA RunInfo records in the private checkpoint. The read-overlap summary counts studies in the comparison with missing or incomplete `ReadHash` metadata and distinct new studies sharing at least one identical nonempty hash with CRC Atlas. The counts may overlap; incomplete metadata does not erase known matches. Flags do not alter screening decisions. Comparing against CRC Atlas requires its private SRA metadata index to be populated.

## Count verification

**Verify raw count availability** is selected by default. Clearing it skips supplementary file, Series Matrix and NCBI count lookups, count previews and count questions to the model. Colorectal relevance and selected library and method checks still apply. Studies can advance to review with counts marked **Not checked**. A study with only normalized data can qualify in this mode. Savings depend on file access time and how many additional studies require a model decision.

Within the same session, moving between **Search** and **Results** keeps the screening decisions, timings and review tables available. If a new count setting has no results yet, **Results** keeps showing the last screening until the next one starts. Once both modes have results, the checkbox switches between them without making screening requests. The banner, checkpoint and CSV downloads match the displayed mode. Starting a new search, loading a new list or resetting the search replaces the current workspace. Download the private checkpoint before replacing it or refreshing the browser.

The screening review CSV records the setting in `check_raw_counts`. The command-line equivalent for a new screen is `screen RUN.zip --limit 10 --no-check-raw-counts`. Continuations and retries retain the checkpoint's mode.

Discovery applies the selected library filters. If count verification is enabled, the file checks can exclude studies without qualifying counts before the model assesses eligibility. With verification disabled, counts display **Not checked**. Each remaining complete study needs a model assessment or an identical validated result in the session cache.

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

**Screen & prepare review tables** opens **Results**. As each study passes screening, SiftGeo queues its retained GEO study and sample metadata for the [review model](../scripts/api_scripts/llm_condition_classifier.py). Screening continues for the other studies. Both stages share the same OpenAI request limit. The review request covers group membership, the three specimen fields, study annotations and sample interventions. The model reads the study title, design, summary, assay information and supplied GSM records. The app reuses matching validated answers from the current session. A new request is billable.

**Results** separates screening decisions, review tables and run details. Opening a tab or restoring a checkpoint starts no model requests. After cancellation, a manual inclusion or an annotation failure, the review tab offers a separate action to prepare or retry the tables. Screening time ends when the outcome chart is ready. Review can already be underway. The two elapsed times overlap. The Review tables tab reports a single total from the screening click through table assembly, including the handoff between stages.

Python checks the response structure, cited excerpts and sample assignments. It counts the distinct condition labels, assembles the two tables and keeps curator decisions separate. A failed model response cannot be replaced by a local classification. The review step leaves search, count verification and eligibility decisions unchanged.

| Catalog fields | Evidence used |
| --- | --- |
| `seq_type` | The model assesses library profiles, experiment type, assay methods and study design. |
| `specimen_type`, `anatomical_site`, `experimental_model` | Each GSM receives three separate labels from the same review request. Resolved groups require a citation from a member sample. |
| `specimen_types`, `n_specimen_types`, `multiple_specimen_types` | The study summary counts distinct identified specimen types across the sample roster. |
| `contain_treatment`, `treatment_type` | Reported exposures, agents and controls. Gene editing or RNA interference alone do not establish a qualifying treatment. |
| `samples_per_group` | SiftGeo counts assigned GEO samples (GSMs) in the same order as the study's `conditions` array. |
| `study_category` | Reported perturbations, exposures and study objectives mapped to the [catalog categories](../knowledge_base/study_categories.json). Multiple categories can apply. |

**Samples per group** appears beside Conditions. For example, three control samples and two treated samples appear as **3, 2** and export as `[3, 2]` in `studies.csv`. Each GSM counts once within each study. A manual clarification updates the counts. These totals do not establish biological independence or technical replication.

RNA pooling records whether the authors report combining biological inputs before library preparation. A documented library count per condition is shown when available. A single pooled library gives one observation for that condition even if multiple independent cultures contributed RNA. Pooling indexed libraries for sequencing is a different step.

New checkpoints store pooling and supporting citations in `results/pooling.csv`. The review request includes protocol sentences that mention pooling near biological material. Less specific verbs such as mixing or combining require evidence of multiple biological inputs. The filter skips routine reagent mixes and sequencing library pooling, and preserves source wording, including negation. The model assesses whether the excerpt actually documents RNA pooling. Only the RNA pooling field may cite these protocol excerpts. Older checkpoints reproduce their original exports.

The same review request assesses **Biological replicates** and **Technical replicates** independently. Biological replication requires independent units measured separately under a comparable condition. Technical replication means repeated measurement of the same biological material under the same condition. Either may apply to just one part of a study. All automatic annotations use the supplied GEO records. Replicate assessments can cite sample records, study design, assay methods and relevant protocol excerpts. Generic sample numbering, read pairs and sequencing lanes alone do not establish replication.

**Yes** requires direct evidence for at least one condition. **No** requires explicit evidence of absence across the profiled assay. **Unknown** covers missing, incomplete or conflicting information and does not block review tables. A suggestive assessment remains available as `probable` in the evidence. The Atlas flags in `studies.csv` use T, F and blank respectively. The displayed labels and citations appear in `results/replicates.csv`. Older checkpoints retain their original labels and any embedded publication context.

Established cell lines have **Not applicable** for collection site. Other models retain the documented site or **Unresolved**. In mixed studies the site summary lists only applicable samples, and individual GSM rows retain their own site values.

**GEO evidence for annotations** shows the final model assessment before manual edits, including studies held for clarification. Each entry identifies the cited series, sample or summary of GEO sample fields. Group members are listed separately from the samples actually cited. Empty citation lists mean no quotation was supplied. The checkpoint includes the same records by study in `results/annotation_evidence.json`, including second assessments when performed. Curator decisions remain separate. An optional manual web investigation cannot change the automatic assessment.

The Streamlit app always requests the full review. The legacy search script defaults to `--condition-classifier llm` and retains `--condition-classifier sample-first` for reproducing older analyses. The [condition vocabulary](../knowledge_base/condition_vocabulary.json) supplies terms and field aliases for legacy grouping and label formatting. SiftGeo records its version and fingerprint in review drafts.

The app numbers passages of up to 500 characters within each GEO field. The model selects passage IDs for each claim. SiftGeo restores the exact text, GSM and field in memory and checks whether that source is allowed for the claim. For example, a citation from a control sample cannot support a different group's intervention. An exact quote establishes the source of the evidence. It cannot independently verify the model's interpretation.

Direct GSM labels can establish observed conditions across a complete sample roster. Every group needs a citation from one of its own members. Inferred mappings and design-only groups need overall-design evidence. Optional statistical contrasts without usable citations are omitted from the draft.

A structured sample field can identify a control alongside named experimental groups even when the Series design omits the control. The label alone does not establish the procedure, genotype or treatment history. SiftGeo keeps explicit outcome categories such as Ineligible when the same characteristic and value appear for every member. It does not infer a reason or recode the category as a negative outcome. Conflicting labels still require review.

The app checks the allowed evidence fields for each claim. Treatment protocols can support interventions and secondary time, dose or treatment details. They cannot assign experimental groups. The model decides how to interpret treatment history, culture origin, clone identifiers, cell-line background, thresholds, shared exposures and conflicting metadata.

The review model can select only the supplied GSM identifiers and sample set keys. Provisional explanations require individual GSM identifiers. SiftGeo expands sets before checking coverage. It collapses identical factor and axis definitions, redundant empty copies of a populated axis and repeated assignments to the same cited specimen profile. Different labels or assignments require a model decision.

Each annotation can make one billable integrity repair request to GPT-6 Luna. It receives the affected claims, allowed passages and relevant samples. For a missing or repeated GSM, Luna can choose among existing groups with a known experiment roster. It can revise a flagged claim using evidence, withdraw a redundant citation or explicitly omit unsupported background context. SiftGeo applies all changes before removing groups emptied by reassignment and rechecking coverage. The same specimen rules apply during generation and correction. An established cell line has no collection site. A primary culture uses Primary cells and retains the reported site or Unresolved.

Every intervention group needs a citation from a member sample's title, characteristics, description or source name, except an unknown intervention with no reported treatment. A shared protocol may add context. The model evaluates what the passage supports. The integrity checks verify the source, quotation and membership.

If a mapped primary factor has no corresponding axis, has conflicting definitions or appears to cover only a subset, Luna can reconstruct the complete condition design from the original records. The same route is available when an isolated condition assignment cannot be repaired within the proposed groups. This uses the existing factor assessment allowance. The model must submit a complete cited replacement or request human review. It cannot approve the broken design or edit unrelated annotations. An explicit unresolved scientific conflict stays in condition review even when a corrected design resolves other factors. Invalid responses and failed integrity checks remain annotation errors.

By default, one full Luna annotation runs per uncached study. After integrity checks, Luna can perform one further billable assessment of disputed experimental factors. The first model reports whether the supplied records support competing sample assignments or factor designs. Either issue triggers assessment, as do provisional assignments and unexplained conflicts. A missing key, a limitation on interpretation or a literal group code alone does not. Stable group codes retain their limitations. When the model explicitly says a conflict requires new information and already holds the study for that conflict, the study stays on hold without another call. The annotation record retains the routing decision and whether a second assessment was requested.

SiftGeo derives the screening, count preview and full annotation response formats from strict Pydantic models in `siftgeo/llm_contracts.py`. The application adds study-specific constraints for passage numbers and sample identifiers. It still checks the source text, sample membership, coverage and consistency after decoding. An exact quotation alone cannot establish that the model interpreted it correctly.

In annotation version 48, Luna can report a genetic negative control directly. For example, a documented non-targeting shRNA becomes `Gene perturbation` with method `Control shRNA` and an empty target. A generic control label alone does not establish the procedure. A concurrent drug remains a separate intervention. These rules apply during annotation and correction.

When Luna confirms mixed groups and marks uncertainty as `interpretation_only`, SiftGeo preserves the observed labels, the sample assignments and a note explaining the ambiguity. Sample coverage and member citations are still required. This exception cannot establish inferred memberships or release a study held for contradictory assignments.

An ordinary gene perturbation alone no longer triggers a second request. Luna checks gene claims during a design assessment or after an intervention repair. Primary cultures still trigger assessment. An explicit `claim_conflict` also routes cited specimen and intervention groups, replication, pooling and cohort treatment claims for verification. Each requested claim gets a separate verdict and evidence. A group verdict requires a citation from one of its members. If Luna reports insufficient or contradictory evidence, the study stays under review even if Luna approves the condition design. A condition-only edit cannot release a disputed annotation. Technical failures such as missing verdicts remain annotation errors.

The adjudicator gets a 4,096-token output budget for small designs. For larger designs this grows to 2,048 plus 32 tokens per sample per axis. The budget adds 128 tokens per requested claim and respects the configured maximum. SiftGeo uses the larger axis count of the available proposals and budgets for at least one axis. A truncated verdict is an annotation error. The application records the failure and keeps it out of the validated cache.

The reviewer receives the original indexed GEO records and proposed assignments with separate instructions. It can approve the draft with its limitations, replace only the condition fields with cited assignments, or hold the study for a curator. It cannot change CRC eligibility, exposures, specimens or replicate annotations. Invalid reviews do not enter the cache. A standard Luna annotation uses at most four model requests including one output-limit retry, one integrity repair and one factor assessment. Review timing counts these separately. Transport retries are independent.

The optional **Parallel Luna design check** applies to automatic and manual review preparation. Each uncached study starts one extra low-effort Luna request on the same indexed metadata, without seeing the full annotation. Both calls share the existing request limit. The independent response covers experimental design only. It cannot fill a gap in a failed full annotation. The two modes use separate cache keys.

SiftGeo compares condition status, usability, uniform labels, primary factor kinds and assessments, and the sets of GSMs in each level. It ignores ordering and axis names. A shared level label moving between groups also counts as a difference. Two entirely different labels on the same partition can pass this structural comparison. Agreement alone cannot establish biological accuracy.

Differences or actionable disputes from either reader trigger one Luna adjudication with the validated proposals and source records. If the independent answer fails validation, the reviewer checks the original proposal against GEO without seeing the invalid alternative. The same integrity checks apply to corrections. The parallel path uses at most five requests per study before transport retries. The private request history records independent calls and comparisons separately from citation repairs.

With at least eight samples, the optional set ID `@0` represents the full roster. With at least 20 samples, additional IDs represent exact matches to a source name shared by at least two samples or a characteristic line shared by at least three. SiftGeo marks groups of sets from one field that cover every GSM exactly once. Luna chooses whether to use these sets. SiftGeo expands them into GSM lists before checking overlap, membership and citations. The initial request keeps every GSM. If the index would exceed the input budget, the request uses the original records alone.

Mixed assays can retain a supported strategy alongside a distinct OTHER assay with its own evidence. For mixed library profiles, short extraction protocols can clarify fraction names. Shared methods alone cannot assign samples to groups.

**Review tables** separates failed annotations from completed annotations that need a condition decision. Independently validated sections of an incomplete response appear in a read-only panel. They stay out of the study and sample exports and the validated cache. A manual retry can incur a new model request. A conflict or missing group key still needs evidence before a study can enter the draft.

**Run details** shows one row per correction request, its duration and the study’s current status from **Overall run**. A single request can address several issues. The explanation appears below the row or, for multiple requests, when a row is selected. **Citation corrected** means the quotation passed the evidence checks. A later assessment can still hold the study for review. The private checkpoint keeps the original issues and correction paths.

These details stay in the session and its optional private checkpoint. They do not appear in the scientific tables or aggregate timing CSV. Cached results do not count as new corrections. Older timings without correction details retain their original totals.

Luna starts a full annotation with an output budget of 8,192 tokens or 32 tokens per sample, whichever is larger, subject to the configured maximum (16,000 by default). If the API explicitly reports an incomplete response caused by the output limit, SiftGeo discards the partial answer and requests one fresh, compact annotation with the full configured budget. Both attempts are billable. The retry uses the same input and schema. A second incomplete response leaves the study out of the draft. Schema errors, refusals, other incomplete responses and transport failures do not trigger a new annotation. The private checkpoint records attempts in `models/calls.jsonl`. The cache holds validated annotations only. Its key includes the model, input, schema, prompt version, correction instructions and condition vocabulary.

If a study still fails, its eligibility decision stays unchanged. The draft shows the accession and error separately and includes the other validated studies with resolved conditions. The run stays in review and `results/conditions.csv` records `annotation_failed`. Preparing the tables again reuses valid cached annotations and retries uncached studies. A failed annotation must pass validation before its sample conditions can be reviewed.

### Interventions and treatment

The model labels each GSM with its experimental interventions, methods, targets or agents, and treatment status. Each GSM belongs to exactly one intervention group and can have several interventions. A group can cite its own samples or relevant study fields. Only an unknown intervention with no reported treatment can omit evidence. The [table builder](../siftgeo/interventions.py) collects the distinct reported values at study level. Changing a condition manually leaves the model's intervention labels intact.

| Field | Meaning |
|---|---|
| `intervention_type` | Gene perturbation, vehicle control, pharmacological treatment, biological treatment, cell sorting, reporter assay, cell differentiation, co-culture, environmental exposure, microbial exposure or physical intervention. No intervention indicates a comparison without experimental manipulation. Unknown indicates insufficient evidence. |
| `intervention_method` | Gene perturbation covers changes to DNA and gene expression. The method distinguishes knockout, knock-in, gene editing, knockdown, overexpression and transcriptional squelching. |
| `intervention_target` | Recognized gene targets, agents, reporters and selection markers. Multiple values are summaries. Consult sample conditions to associate each target with an arm. |
| `treatment_status` | Present, absent, not reported or unclear. CSV values use lowercase with underscores. |
| `treatment_type` | Treatment modality where documented. The table shows Unspecified for a documented treatment of unknown type. |

A study shows **No intervention** when the model assigns that label to every sample. A comparison of unmanipulated tissue sources can qualify even if patient treatment history is unreported. **Unknown** means the model could not establish what intervention, if any, occurred. When only some samples have known interventions, the study lists those interventions and the Samples table preserves the uncertainty for each remaining GSM.

For example, a study can compare naturally occurring genotypes in patient tumors. When the design establishes an observational comparison and a sample record identifies the relevant specimen, SiftGeo can report **No intervention** with treatment status **Not reported**. That combination makes no claim about care before collection. The initial annotation, citation correction and targeted assessment use this distinction for each experiment. An explicit claim of absent treatment still requires evidence. If exposure defines the comparison, missing or contradictory arm assignments still require review.

Older drafts replay with their original labels. Preparing the tables again requests the current model annotation. The cache key includes the intervention vocabulary, so a change in categories requires a fresh request.

A knockout or cell culture procedure can coexist with a drug treatment. A procedure alone does not establish whether the sample received treatment. MOCK, vehicle and non-targeting controls alone do not establish treatment absence. A mutation alone does not establish experimental gene editing.

A **vehicle control** receives the carrier without the active drug under study. The [condition vocabulary](../knowledge_base/condition_vocabulary.json) supplies this definition to the model during annotation, correction and review. A sample labeled Control can belong to the vehicle arm when the protocol explicitly links the two. A shared protocol alone cannot identify the arm of an individual sample. Untreated controls and samples receiving active drug in the same carrier remain distinct. A discrepancy about a shared exposure duration can be recorded as a limitation when it leaves group membership clear.

The model assigns treatment once per group of samples sharing the same intervention and exposure. A group can have several documented modalities or a single status such as absent, unclear, unreported or present with unspecified modality. A separate cohort-only field captures exposure reported for the profiled cohort when the affected GSMs cannot be identified. It requires Series evidence. SiftGeo collects the distinct reported modalities for the study and checks for contradictions. One documented treated sample or a confirmed study-level exposure establishes presence, subject to conflicting evidence. Absence requires a supported absence label for every sample. Missing evidence gives `not_reported`, while conflicting or ambiguous evidence gives `unclear`. A study-level exposure is never copied to every sample. Shared samples use JSON maps keyed by study, as for conditions. The legacy `contain_treatment` export is true for present, false for absent, and blank otherwise.

### Study and sample fields

The app classifies the material actually profiled in each sample. A colon biopsy and plasma from the same participant yield **Tissue** and **Liquid biopsy**. Two RNA extraction protocols applied to the same tissue still yield one specimen type. An organoid derived from a colon biopsy is **3D culture** with model **Organoid**. Its collection site is **Colon** when documented. SiftGeo preserves the reported `biological_material` separately.

The model assigns each GSM once using the [specimen vocabulary](../siftgeo/specimens.py). Each field can remain **Unresolved** independently. The Studies table derives `specimen_types`, `anatomical_sites` and `experimental_models` from these assignments. A shared GSM stores its labels by GSE in the sample export. The legacy `sample_types` column remains in exports for compatibility.

SiftGeo groups samples within each experiment by the biological states, materials and exposures documented in their GEO characteristics, titles, sources and descriptions. Each observed combination defines one group. The model uses the Series design to interpret codes and identify intended contrasts. Donor IDs, replicate numbers, technical identifiers and incidental demographics do not create groups. An unknown value does not define a new biological group.

The factor count describes the distinct varying properties that define the groups. For example, if subtype A occurs only in primary tumors and subtype B occurs in primary and metastatic tumors, there are three observed groups and two grouping factors. This does not establish that the authors tested both factors or that their effects can be estimated separately. A vehicle, A, B and A+B design has two exposure factors and four observed groups. A vehicle and three alternative drugs have one treatment factor and four groups. A fixed mixture is one intervention.

For matched specimens, the model compares recurring codes across subjects. If descriptions and filenames identify consistent specimen groups but their tissue meanings conflict, the draft can preserve literal codes with an interpretation note. Those codes require confirmation before use in a tissue comparison.

The factor inventory in `results/factors.csv` records each variable’s role, assessment, rationale and evidence. Only mapped and reported-only primary factors enter the condition labels and factor count. Reported-only labels preserve the original arm codes without asserting a mechanism. Missing or conflicting comparisons stay in the inventory and review notes. Blocking, secondary and technical variables provide context.

Draft groups may be provisional when an identifier increments with replicate number or a sample-specific file code corroborates an otherwise disputed label. The model evaluates the design and sample records. The app shows affected GSMs and the model's explanation under **Reported condition labels and interpretation**. These drafts count as resolved for table generation and still need scientific confirmation. A complete swap of two arms or a missing sample key should stay under review. Supplementary filenames are optional context, omitted if they would exceed the request limit. The annotation step downloads no files.

Web search is off during annotation and retries. For an unresolved study, **Look for published evidence** sends the accession and review reason to OpenAI for a separate paid request with up to two web tool calls. Findings are advisory and temporary. A curator must still check the sources and enter a cited clarification before the study enters the draft.

A draft requires complete membership in every retained factor within each experiment. Conflicts reported by the model remain in review. A measured tissue difference may support a tissue comparison even if response is missing. The model must explicitly select the usable factors. Python checks coverage and formats the combinations it receives.

The review distinguishes donor-derived primary cultures from established lines. **Primary culture** uses **Primary cells** and retains the collection site when documented. **Cell line** uses **Cultured cells** with site **Not applicable**. Freshly isolated cells can be **Direct specimen**. Organoids, spheroids, engineered tissue and xenografts have separate model labels.

The review includes relevant GSM growth protocol passages for specimen evidence only. When a protocol is repeated across tissue and culture samples, SiftGeo supplies it as shared context. A copied passage alone cannot establish culture for a tissue source. The model can report **Unresolved** while retaining the condition assignments. A study with unresolved models and no confirmed line has a blank cell-line flag.

`n_specimen_types` excludes unresolved labels. **Multiple types** is **Yes** when at least two distinct types are documented and **No** when every sample has the same known type. Otherwise it displays **Unresolved** and exports a blank flag. A zero count means no specimen type could be established. These labels describe the samples and do not change eligibility.

For each accepted study, the model identifies sample groups and records the procedure separately. The draft keeps the assigned labels and any model-reported interpretation limits. For example, MOCK can identify a group even when the procedure is unclear.

The model selects the condition factors and assigns samples. The app flags missing assignments, source conflicts and ambiguous labels for review. It never combines clone groups on its own. The model can group equivalent knockout clones by target when the design supports that grouping. Clone identities remain in the sample records. Shared group membership alone cannot establish biological replication.

Resolved studies have `condition_status=resolved`, a JSON list in `conditions`, and its length in `n_of_conditions`. If a group code is undefined or samples cannot be matched to groups, SiftGeo leaves both fields blank and explains the issue in `condition_review_reason`. In **Studies requiring condition review**, you can open the GEO record, exclude the study from the draft, or clarify each sample’s condition and cite the source.

The review request records the experimental design in `results/factors.csv` inside the optional run checkpoint. Each entry gives the variable, role, rationale and evidence. Primary factors use the citations for their sample groups when no separate citation is supplied. Secondary variables provide context, blocking variables describe matching or batches, and technical variables describe measurement details. Only primary variables define the observed conditions. A technical or blocking variable can still matter in downstream statistical analysis.

SiftGeo asks for the factor inventory and sample groups together. The model distinguishes a target from reagents that implement it, an experimental dose from a concentration used for selection, and a deliberately compared model from a background cell line. These decisions depend on the study design. Cell lines ordinarily describe background unless the study compares them. The model decides whether separate experiments are needed. Python preserves the resulting groups.

Technical assay factors can cite assay methods and library information. A shared exposure can be recorded in treatment metadata even when it does not distinguish groups.

The factor inventory describes the model proposal and automated checks before any manual changes. Earlier checkpoints retain their original exports.

**Independent experiments.** When a series contains distinct comparisons on separate sets of samples, the model names the experiment for each primary factor. The factors in one experiment must cover the same samples. Each GSM must belong to exactly one experiment, and together the experiments must cover the full study. Unexplained gaps and overlaps require review. Treatment and specimen annotations still cover the whole study.

The condition breakdown shows each experiment, its factors, observed conditions and sample counts. Experiment names prefix condition labels, so identical control names stay distinct. The checkpoint's `results/factors.csv` records the experiment alongside each factor. This grouping describes the reported study design and does not establish statistical independence.

A separate experiment can contain one shared condition, such as a baseline cell panel alongside a patient tissue comparison. Its single observed group must have member evidence and no contrasts. It contributes no within-experiment variation. If all experiments are uniform, the experiment identity itself distinguishes groups. The app never assigns leftover GSMs to a baseline by default.

The model interprets numeric thresholds and units. Python neither allocates samples by measurement nor changes the model's group boundaries. A complete roster does not guarantee a correct biological interpretation.

**Factors** (`n_of_factors` in studies.csv) counts the variables defining the sample groups across experiments. Two genotypes crossed with two treatments give two factors and up to four observed groups. A uniform study has zero varying factors. Unresolved assignments have no count. Only condition-defining variables count, so sample identifiers, replicate numbers and secondary comparisons are excluded. For manually clarified and older records, SiftGeo counts the varying fields in consistently structured labels and treats a single list of distinct group names as one factor. Older checkpoint exports keep their original columns.

In the Samples table and paired CSV export, `condition` contains the sample's label from its study's `conditions` list. A sample shared by multiple studies stores its known labels in the same column as a JSON object keyed by GSE accession. GEO's original `source_name` remains available alongside it.

The review screen displays short condition names. For conditions with several named factors, the breakdown lists each observed combination and its sample count. The multiplication sign appears only when all combinations are present. The legend retains dose, duration and fraction definitions. Different doses or times for the same treatment keep their distinguishing text. **Show full condition labels** restores the complete values in both tabs without calling the model. The saved run and catalog CSVs always retain the complete labels.

Review timing and grouping details stay in session memory and private checkpoints. Each preparation records the catalog lookup, annotation and table assembly times. Per-study measurements can overlap. A mixed attempt can combine cached results with new requests. Older runs may also include local processing. A partial source indicates that only some studies reached a request or cache lookup. The completion status is recorded separately.

The review screen shows progress during preparation and flags studies that need attention. If preparation fails or is cancelled and a previous draft is still visible, a warning identifies the older tables. Restoring a checkpoint or changing label display does not create another timing entry.

### Comparing annotation runs

`python -m siftgeo compare-annotations first/run.zip second/run.zip third/run.zip --output comparison.json` verifies the local archives and rebuilds their exports offline. It requires distinct run IDs, the same eligible studies and matching GEO records. The first run is the reference. The report compares the catalog snapshot, vocabulary hashes, review decisions, changed study fields and sample labels. The `specimen_changes` entry lists changed fields for each GSM, even when the study totals match. The report distinguishes a renamed group from a change in membership and compares the SHA-256 hashes of all four review tables. Keep this report with the private run files.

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

SiftGeo disables Streamlit source file watching and reruns on save. Navigation and widget interactions still rerun the app. After a code update, download a checkpoint before restarting the server to pick up changes. Restarting clears in-memory results.

Set `SUPABASE_DATABASE_URL` to a read-only Atlas connection in the environment or Streamlit secrets. For the CLI use the environment. To enable model calls, set `OPENAI_API_KEY` and choose a structured-output model available to your account in `GEO_LLM_MODEL` in the environment or a private local `.env`. The existing default is preserved for compatibility. Confirm access before running a billable screen. HTTPX is the default Entrez transport. To opt into Bio.Entrez set `SIFTGEO_ENTREZ_BACKEND=biopython` and supply `NCBI_EMAIL`. An optional `NCBI_API_KEY` is supported on that backend.

For pip-only hosts, `python -m pip install -r requirements.txt` installs the exported runtime dependencies. Regenerate this file after updating `uv.lock` with `uv export --locked --no-dev --no-hashes --no-emit-project --output-file requirements.txt --quiet`.

Open [the local app](http://127.0.0.1:8501/).

## Execution options

The default search runs in the foreground. As soon as SiftGeo has applied the filters, the candidate list appears in GEO rank order. Records retrieved during filtering are reused. The two settings under **Execution options** are independent.

- **Run in background** keeps progress and a cancel button available during discovery, read checks, screening and annotation. Cancel stops new work. Requests already sent may finish and incur charges. Use **Continue discovery** to finish retrieval or **Screen & prepare review tables** for the remaining candidates. Running annotation again reuses the validated model cache. Background work runs in the current app process. A server restart can interrupt it.
- **Defer read overlap until export** is enabled by default in Streamlit. Screening and review can finish before SRA retrieval. After screening, open **Results → Run details** and select **Check read overlap** to compare the included studies and enable final exports. For an earlier comparison of all GEO candidates, open **Results → Discovery details** before screening. Clear the option before a new search to run overlap automatically after eligibility screening. Changes in the included set invalidate its previous comparison. Prior SRA lookups can be reused. Pending checks and temporary Atlas read failures keep final exports on hold. Screening evidence and private checkpoints remain available. A missing optional Atlas index is reported as unavailable. Use **Retry read overlap** after a service issue is resolved.

Streamlit uses eight workers per study pool by default. The process environment variable `SIFTGEO_STUDY_WORKERS` sets the pool size. Screening and automatic review can overlap, but all sessions and pools in the process share a single OpenAI request ceiling. `SIFTGEO_MODEL_CONCURRENCY` sets that ceiling, with a default of twelve. Both settings accept integers from 1 through 12 and are read at process startup. Smaller quotas may require lower values. The OpenAI SDK handles transient errors and rate limit retries.

NCBI requests share a 0.4 second start interval and six network slots. Concurrent requests for the same public GEO record share a single retrieval. Each run gets its own mutable records. Overlap checks process up to 100 studies per batch. The read-only Atlas adapter computes a revision from visible rosters, statuses and runs. On a cache miss it builds an inverted index from accession and hash fields. The process keeps one revision scoped to the database connection and role. Each search retains the revision and relevant comparison results.

## Record, replay and resume a search

Streamlit keeps run data, validated count and model caches, review timings and the optional checkpoint in the server's memory for the current session. It does not use the browser's HTTP cache or automatically read or write local run files. A new session starts with empty caches. Refreshing, closing the tab or restarting the server can lose unsaved work and require new paid requests. Command-line runs retain their separate disk caches and archives. Explicitly resuming a trusted archive loads its contents into a new session.

After screening, **Results → Run details → Run record and reviewer** offers an optional reviewer ID and a private checkpoint download. Before screening, a checkpoint is available under **Results → Discovery details**. The archive contains retained GEO/SRA records, catalog exclusions and relevant existing samples, screening decisions, model exchanges, review history, overlap coverage and derived CSVs. It omits the full private Atlas overlap index and records a digest when available. The manifest identifies the parent, code, lock, versions and file hashes. Keep downloaded archives private and out of Git. Open only trusted copies. Checksums detect changes but do not authenticate a sender.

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

The matrix command checks the entire gzip, identifiers, row widths and integer values and reports missing and extra samples plus the file SHA-256. Keep this result with the downstream analysis. The Atlas validator accepts the legacy seed, the current Atlas directory or a complete paired export (`studies.csv` and `studies_samples.csv`). Schema v6 adds the factor count to the v5 specimen, collection site and model fields. Only v4 reviews include the cell compartment field. The importer checks study summaries against sample assignments. Existing v2 through v5 checkpoints replay with their original columns until a new draft is prepared. A draft with links to prior Atlas studies must be merged with those studies before a full seed check. The importer seeds empty tables only. The optional `crc_catalog.sample_sra_metadata` index must be populated and readable separately for hosted overlap comparisons. If unavailable, catalog coverage remains unknown.

## Validate decisions and measure performance

Use `uv run --locked python -m siftgeo benchmark` to run 18 frozen synthetic cases with cold and warm caches. Run `uv run --locked python -m siftgeo evaluate RUN.zip` to audit a trusted checkpoint offline. Accuracy scoring requires an independently completed review sheet. The [validation guide](validation.md) describes the cases, benchmark output, reviewer criteria and model comparisons.

For independent annotation review, `uv run --locked python -m siftgeo evaluate-annotations RUN.zip REFERENCES.json` scores the original proposals before curator edits. Supply a JSON array with one object per reviewed study. Each object contains `gse`, `source_sha256` from the study fingerprint in the preview, `reviewer`, `reviewed_on` (YYYY-MM-DD), `evidence` and `conditions_by_gsm`. Map every GSM to a nonempty label or use null for the entire mapping when the study should be held. An optional `intervention_methods` map supplies exact method labels for selected GSMs. The report distinguishes identical group membership from exact label matches. A swap of entire group names leaves membership unchanged. Holds and errors remain visible. Frozen cases test software behavior. Biological accuracy requires independent review.

## Run tests

Run the offline suite and static checks with `uv run --locked python -m pytest -q` and `uv run --locked ruff check .`. To enable local hooks use `uv run --locked pre-commit install`. The existing unittest entry point remains available.

```powershell
python -m unittest discover -v
```
