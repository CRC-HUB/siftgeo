"""Search GEO studies, export sample metadata, and download GEO files.

Examples, run from CRC_platform:
  python scripts/api_scripts/fetch_geo_data.py search --config scripts/api_scripts/geo_search.yaml --limit 10
  python scripts/api_scripts/fetch_geo_data.py search --audit --input Geo_studies_metadata.csv
  python scripts/api_scripts/fetch_geo_data.py search --audit --accession-file studies.txt --output audit.csv
  python scripts/api_scripts/fetch_geo_data.py files GSE350441
  python scripts/api_scripts/fetch_geo_data.py files GSE350441 --download-counts
  python scripts/api_scripts/fetch_geo_data.py files --classify-csv catalog.csv
  python scripts/api_scripts/fetch_geo_data.py samples GSE350441
  python scripts/api_scripts/fetch_geo_data.py download GSE350441 GSE350442

Configured search adds eligible GSEs and their complete GSM metadata to the
paired study and sample CSVs, using the records already retrieved for screening.
The files command lists links by default. Count candidates are identified by
filenames and metadata and can include normalized values. The samples command
writes one row per GSM with BioSample accessions and biological material.
Use samples --merge --output CSV to add study samples to an existing table,
or samples --biosample-only to backfill BioSample fields by GSM.
Use search --classify-conditions to review LLM study annotations, or --cell-lines-only for the independent cell-line flag.
The download command supports batches, a manifest, and disk and file size limits.
"""

# Inputs and outputs by command
#   search finds studies through NCBI Entrez using geo_search.yaml or another
#   YAML file supplied with --config. It can also retrieve a list of GSEs
#   or audit an existing catalog, or enrich it with GEO study designs or experiment types.
#   samples takes GSEs or a catalog CSV. It writes one row per unique GSM in
#   geo_sample_metadata_by_gse.csv by default and keeps a SQLite checkpoint.
#   With --merge, its output is an existing CSV to update by GSM.
#   With --biosample-only, it enriches the GSMs already saved in the sample CSV.
#   With --seq-type-only, it labels saved GSMs using GEO methods, Series titles, and study designs.
#   files takes one GSE and lists supplementary and series matrix links. Its
#   flags can screen one GSE or a catalog for count evidence, or download files.
#   download takes GSEs or a CSV and saves files with download_manifest.csv.
#   The app's Study Files view imports the GEO lookup and file-listing helpers.
#
# Functions
#   GEO requests and file listing
#     request_geo_text fetches GEO SOFT text with retries.
#     geo_metadata validates the requested series record.
#     secure_url validates file links and converts supported FTP URLs to HTTPS.
#     extract_files collects supplementary links and related records.
#     series_matrices lists matrix files, including platform-specific matrices.
#     classify_counts screens filenames and notes for count evidence.
#     classify_csv screens a catalog and saves progress to the output CSV.
#     download_file saves an individual file without replacing an existing one.
#     run_files checks arguments and dispatches the files workflow.
#   Sample metadata
#     read_catalog loads the GSE column from a CSV.
#     parse_samples parses GEO SOFT fields for the expected GSM accessions.
#     fetch_study retrieves the GSE and verifies that all its GSMs were returned.
#     field_values merges distinct nonblank values for an exported field.
#     cached_biosamples resolves and checkpoints batches of BioSample records.
#     classify_seq_type uses sample assay metadata and study designs to assign sequencing types.
#     read_sample_export loads an existing sample CSV and checks its GSM identifiers.
#     export_samples combines checkpoint records and writes one row per GSM.
#     backfill_biosamples enriches the GSMs already in a sample CSV.
#     export_study_samples queues pending studies and updates the checkpoint.
#     run_samples validates the sample export arguments.
#   Study search and enrichment
#     load_search_config validates the YAML discovery settings.
#     build_search_query combines the settings into an Entrez query.
#     read_catalog_rows reads catalog records and validates the GSE column.
#     fetch_geo_series retrieves one validated series record.
#     series_values reads one named field from that series record.
#     entrez_json calls NCBI E-utilities for JSON responses.
#     search_accessions yields GSEs from paginated Entrez search results.
#     study_row builds a catalog row from the series record.
#     enrich_overall_design adds GEO study designs to an existing CSV.
#     enrich_experiment_types fills GEO experiment types for selected rows.
#     screen_study applies the same eligibility rules to discovery and catalog audits.
#     retrieve_studies fills the requested quota of eligible studies.
#     save_results writes a new catalog or merges updates into an existing one.
#     run_search selects catalog retrieval or enrichment.
#   Bulk downloads
#     selected_studies resolves GSE inputs and exclusions.
#     sample_files verifies expected GSMs and finds sample-level supplementary files.
#     archive identifies the conventional GSE_RAW.tar series archive.
#     discover collects file listings and series matrix candidates for one GSE.
#     destination validates filenames and assigns paths within each study folder.
#     ranged_blocks streams large files using validated HTTP byte ranges.
#     download_bulk_file transfers one file with disk and size limits.
#     download_studies coordinates listings, transfers, and manifest entries.
#     run_download validates download arguments and starts the batch.
#     StorageLimit and FileSizeLimit report why a transfer could not proceed.
#   Command line
#     main registers the four subcommands and dispatches the selected handler.

import argparse
import gzip
import csv
import html
import hashlib
import json
import os
import re
import shutil
import sqlite3
import sys
import time
from collections import Counter, defaultdict
from contextvars import ContextVar
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import closing, nullcontext
from html.parser import HTMLParser
from http.client import HTTPException
from io import BytesIO
from itertools import islice
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryDirectory
from threading import Lock
from urllib.error import HTTPError, URLError
from urllib.parse import unquote, urlencode, urlparse, urlunparse
from urllib.request import Request, urlopen
import xml.etree.ElementTree as ET
import zlib

APP_ROOT = Path(__file__).resolve().parents[2]
if str(APP_ROOT) not in sys.path:  # Direct invocation of the legacy script
    sys.path.insert(0, str(APP_ROOT))
from siftgeo.execution import metadata_reads, ncbi_pace  # noqa: E402
from siftgeo.clients import GEOClient, entrez_client  # noqa: E402
from siftgeo.policy import CountEvidence, SearchSpec, classify_candidate, library_match, library_value  # noqa: E402
GEO_URL = 'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
USER_AGENT = 'CRC-GEO-supplement-fetch/1.0'
TRUSTED_HOSTS = {'ftp.ncbi.nlm.nih.gov', 'www.ncbi.nlm.nih.gov'}
COUNT_PATTERN = re.compile(r'(?i)(?:^|[^a-z])(?:counts?|featurecounts?|htseq|readcounts?)(?:[^a-z]|$)')
# A raw-data table may contain counts, but its filename alone is not proof.
RAW_DATA_TABLE = re.compile(r'(?i)(?<![a-z])raw[ _.-]*data(?![a-z]).*\.(?:csv|tsv|txt|xlsx?)(?:\.(?:gz|bz2|xz))?$')
POSSIBLE_DATA_FILE = re.compile(r'(?i)\.(?:csv|tsv|txt|tab|tabular|results|xlsx?|mtx|h5(?:ad)?|hdf5|rds|rdata|loom|parquet|gct|zip|tar|tgz)(?:\.(?:gz|bz2|xz))?$')
GENERIC_COUNT_DESCRIPTION = re.compile(r'(?i)\b(?:counts?[ _-]+(?:matrix|table|data|files?)|(?:gene(?:[ _-]level)?|read|umi|expression)[ _-]+counts?|counts?[ _-]+(?:for|per)[ _-]+(?:each|all))\b')
SCREEN_TERMS = re.compile(
    r'(?i)(?<![a-z])(?:TPM|CPM|FPKM|FBKM|RPKM|TMM|bayes(?:ian)?|raw|STAR|Salmon|kallisto|DESeq2)(?![a-z])'
)
STAR_COUNTS = re.compile(r'(?i)(?<![a-z])ReadsPerGene\.out\.tab(?![a-z])')
ESTIMATED_COUNTS = re.compile(r'(?i)(?<![a-z])(?:quant\.sf|abundance\.tsv|(NumReads|est[ _.-]+counts))(?![a-z])')
SINGLE_CELL_COUNTS = re.compile(r'(?i)(?<![a-z])(?:raw|filtered)[ _.-]+feature[ _.-]+bc[ _.-]+matrix(?![a-z])')
TRANSFORMED_TERMS = (
    r'log(?:2)?[ _.-]?(?:CPM|TPM)|size[ _.-]+factor[ _.-]+normali[sz]ed'
    r'|log(?:2|10)?[ _.-]*transformed'
    r'|variance[ _.-]+stabili[sz](?:ed|ing|ation)'
)
TRANSFORMED = re.compile(rf'(?i)(?<![a-z])(?:{TRANSFORMED_TERMS})(?![a-z])')
RAW_COUNTS = re.compile(
    r'(?<![a-z])(?:raw|un[- _]?normali[sz]ed|non[- _]?normali[sz]ed)'
    r'(?:[ \t]*\([ \t]*(?:un[- _]?normali[sz]ed|non[- _]?normali[sz]ed)[ \t]*\))?'
    r'(?:[ _.-]+(?:gene(?:[ _.-]+level)?|read|fragment|umi|integer|expression)){0,4}[ _.-]+counts?(?![a-z])',
    re.I,
)
NORMALIZED = re.compile(
    r'(?i)(?<![a-z])(?<!un[- _])(?<!non[- _])(?<!not[- _])'
    rf'(?:TPM|CPM|FPKM|FBKM|RPKM|TMM|normali[sz]ed|rlog|vst|{TRANSFORMED_TERMS})(?![a-z])'
)
RAW_UNAVAILABLE = re.compile(
    r'\b(?:no\s+raw|raw[^.;:]{0,55}\b(?:not|unavailable|excluded)\b)', re.I
)
COUNT_FIELDS = ('count_status', 'count_terms', 'count_evidence')

DEFAULT_COUNT_FILES = APP_ROOT / "input_data" / "GEO_count_files"
DEFAULT_SAMPLE_OUTPUT = APP_ROOT / "geo_sample_metadata_by_gse.csv"
ENTREZ_URL = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'
GSE = re.compile(r"GSE\d+")
FAMILY_GZIP_LIMIT = 2 * 1024 * 1024
FAMILY_TEXT_LIMIT = 12 * 1024 * 1024
SERIES_SAMPLE = re.compile(r"^!Series_sample_id\s*=\s*(GSM\d+)\s*$", re.I | re.M)
SERIES_CACHE_FIELDS = frozenset({
    'geo_accession', 'title', 'summary', 'overall_design', 'type', 'sample_id',
    'sample_organism', 'sample_taxid', 'relation', 'supplementary_file', 'status',
})
SERIES_FIELD = re.compile(r'^!Series_([\w/]+)\s*=', re.I)
REANALYSIS = re.compile(r"^!Series_relation[ \t]*=[ \t]*Reanalysis of:", re.I | re.M)
SAMPLE = re.compile(r"\^SAMPLE\s*=\s*(GSM\d+)", re.I)
SAMPLE_FIELD = re.compile(r"!Sample_(\w+)\s*=\s*(.*)", re.I)
SAMN = re.compile(r"\bSAMN\d+\b", re.I)
BIOSAMPLE_FIELDS = ("biosample", "biological_material")
BIOSAMPLE_BATCH_SIZE = 150
EXTRACT_PROTOCOLS = ("extract_protocol_ch1", "extract_protocol_ch2")
CELL_CULTURE_PROTOCOLS = ("growth_protocol_ch1", "growth_protocol_ch2",
                          "treatment_protocol_ch1", "treatment_protocol_ch2")
RNA_SEQ_STRATEGIES = {"rnaseq", "scrnaseq", "bulkrnaseq", "singlecellrnaseq"}
SINGLE_CELL_SEQ = "single_cell_rna_seq"
BULK_SEQ = "bulk_rna_seq"
RIBO_SEQ = "ribo_seq"
UNKNOWN_SEQ = "unknown"
SEQ_TYPES = (SINGLE_CELL_SEQ, BULK_SEQ, RIBO_SEQ, UNKNOWN_SEQ)
RNA_SEQ = re.compile(r"\brna\s*seq(?:uencing)?\b")
RIBO_SEQ_STRATEGIES = {"riboseq", "ribosequencing", "ribosomeprofiling", "ribosomefootprinting"}
RIBO_SEQ_TERMS = (
    r"ribo[ .]*(?:seq(?:uencing)?|prof(?:iling)?)"
    r"|ribosom(?:e|al) (?:profiling|footprinting|protected (?:m?rna )?fragments?)"
)
RIBO_SEQ_METHOD = re.compile(rf"\b(?:{RIBO_SEQ_TERMS})\b")
RIBO_SEQ_DESCRIPTION = re.compile(rf"(?:{RIBO_SEQ_TERMS})(?: \(rpfs?\)| librar(?:y|ies))?")
RIBO_SEQ_LIBRARY = re.compile(
    rf"\b(?:library strategy|library type|molecule subtype|material)\s*:\s*(?:{RIBO_SEQ_TERMS}|rpfs?)\b"
)
RIBO_SEQ_INPUT_TITLE = re.compile(r"ribo[-_ ]?seq_(?:rna|input)(?:_|$)", re.I)
RIBO_SEQ_INPUT_LIBRARY = re.compile(r"\b(?:library type|material)\s*:\s*(?:input|total m?rna)\b")
OTHER_FOOTPRINTING_ASSAY = re.compile(
    r"\b(?:(?:disome|trisome)\s*(?:seq(?:uencing)?|profiling)|polysome\s*seq(?:uencing)?)\b"
)
POLYSOME_PROFILING = re.compile(r"\bpolysome\s*profiling\b")
SINGLE_CELL_RNA = re.compile(
    r"\b(?:drop\s*seq|sc\s*rna\s*seq(?:uencing)?|single cell(?: [35](?:['′]| prime)?)? "
    r"(?:rna\s*seq(?:uencing)?|transcriptom\w*|gene expression))\b"
)
BULK_RNA = re.compile(
    r"\bbulk (?:(?:strand specific|rrna depleted),? )*(?:rna\s*seq(?:uencing)?|transcriptom\w*)\b"
)
SPATIAL_RNA_TERMS = (
    r"spatial (?:transcriptom\w*|rna\s*seq(?:uencing)?|gene expression)"
    r"|space\s*ranger|visium|geomx|cosmx|xenium|merfish|stereo\s*seq|slide\s*seq"
)
SPATIAL_RNA_METHOD = re.compile(rf"\b(?:{SPATIAL_RNA_TERMS})\b")
OTHER_RNA_METHOD = re.compile(
    r"\b(?:sn\s*rna\s*seq(?:uencing)?|single nucle(?:us|i|ar) (?:rna|transcriptom\w*|gene expression)"
    r"|nuclei (?:were |was )?(?:loaded|encapsulated) (?:onto|into) (?:the )?(?:10x |chromium)"
    rf"|{SPATIAL_RNA_TERMS})\b"
)
MIXED_RNA_METHODS = re.compile(r"\b(?:bulk\s*(?:and|or|[,/+])\s*single cell|single cell\s*(?:and|or|[,/+])\s*bulk)\b")
SINGLE_CELL_LIBRARY = re.compile(
    r"\b(?:chromium(?:tm)?(?: [\w'′]+){0,6} single cell|single cell (?:rna|cdna) librar(?:y|ies)"
    r"|drop\s*seq|indrops|seq\s*well)\b"
)
CELL_BARCODES = re.compile(r"\bcell(?:ular)? (?:specific )?barcod(?:e|es|ing)\b")
CELL_COUNTS = re.compile(
    r"\b(?:cell\s*ranger|(?:gene (?:by |x )?cell|cell (?:by |x )?gene) (?:\w+ ){0,3}matri(?:x|ces)"
    r"|(?:counts?|genes|transcripts|umis?) (?:for each|per) cell)\b"
)
BULK_RNA_KIT = re.compile(
    r"\b(?:true?seq\s*(?:stranded )?(?:total )?(?:mrna|rna)"
    r"|neb(?:next)?(?: ultra(?:tm)?(?: ii)?)?(?: directional)? (?:mrna|rna)"
    r"|rna library prep[^.;]{0,30}nebnext ultra|kapa (?:stranded )?(?:mrna|rna)(?: hyperprep| hyperplus)?"
    r"|smarter stranded total rna|illumina stranded (?:mrna|total rna)|mgieasy rna"
    r"|lexogen (?:quant\s*seq|corall))\b"
)
RNA_EXTRACTION = re.compile(
    r"\b(?:rna\b[^.;]{0,70}\b(?:extract|isolat|purif|harvest)\w*"
    r"|(?:extract|isolat|purif|harvest)\w*[^.;]{0,70}\brna\b|from (?:the )?(?:total|extracted) rna\b)"
)
POOLED_RNA_SOURCE = re.compile(
    r"\b(?:pooled rna|rna (?:was )?pooled|(?:whole|homogeni[sz]ed) (?:tissue|cells?)"
    r"|tissue homogenates?|cell pellets?|pooled cells|tissue lysates?|from (?:each|the) pellet"
    r"|(?:extract|isolat|harvest)\w* from [^.;]{0,65}\b(?:tissues?(?! cells?)|biops(?:y|ies)|ffpe blocks?))\b"
)
RNA_INPUT_AMOUNT = re.compile(
    r"\b(\d+(?:\.\d+)?)\s*(ng|[uμµ]g)\s*(?:of )?(?:(?:total|input|purified|isolated|extracted) )*rna\b"
)
RNA_INPUT_AMOUNT_PAREN = re.compile(
    r"\b(?:total|input|purified|isolated|extracted) rna\s*\(\s*(\d+(?:\.\d+)?)\s*(ng|[uμµ]g)\s*\)"
)
LIBRARY_PREP = re.compile(r"\blibrar(?:y|ies)\b")
RNA_INPUT_CONTEXT = re.compile(r"\b(?:librar(?:y|ies)|reverse transcription|(?:mrna|poly\s*\(a\) rna) (?:was )?purif\w*)\b")
CONVENTIONAL_CDNA_LIBRARY = re.compile(
    r"\b(?:cdna|rna(?:\s*seq(?:uencing)?)?) librar(?:y|ies)\b[^.;]{0,160}"
    r"\bfirst (?:strand synthesis[^.;]{0,60}second|and second) strand synthesis\b"
)
PER_SAMPLE_EXPRESSION = re.compile(
    r"\b(?:rpkm|fpkm|tpm|(?:gene|read|normalized) counts?)\b[^.;]{0,140}\b(?:per|each) sample\b"
)
POOLED_CELL_CDNA = re.compile(
    r"\bm?rna (?:was |were )?(?:isolated|extracted|purified|harvested) from "
    r"(?:all (?:the )?|pooled |a pool of )cells\b(?! (?:individually|separately)\b)"
    r"[^.;]{0,150}\b(?:converted (?:to|into) (?:double stranded )?cdna|reverse transcribed)\b"
)
SINGLE_CELL_PREPARATION_TERMS = r"(?:suspensions?|clones?)"
CELL_RESOLVED_CONTEXT = re.compile(
    rf"\b(?:pseudo\s*bulk|individual cells?|each single cell(?! {SINGLE_CELL_PREPARATION_TERMS}\b)"
    r"|per cell(?!\s+(?:lines?|cultures?)\b))\b"
)
BULK_DEFAULT_BLOCKER = re.compile(
    rf"\b(?:single (?:cells?(?! {SINGLE_CELL_PREPARATION_TERMS}\b)|nucle(?:us|i|ar))"
    r"|(?:isolated|sorted) nuclei|cells (?:individually|separately)"
    r"|scrna|chromium|10x genomics"
    r"|multiome|cite\s*seq|immune repertoire|ribosome profiling"
    r"|cut\s*(?:and\s*|&\s*)?(?:tag|run)|hi\s*c"
    r"|(?:(?:sc|sn)?atac|chip|bisulfite|tcr|bcr|v\s*d\s*j|small rna|mirna|ncrna|rip|ribo"
    r"|exome|whole genome)\s*seq(?:uencing)?)\b"
)
DESIGN_REFERENCE = re.compile(
    r"\b(?:publicly available|previously published|reference (?:atlas|dataset)|reanaly[sz]\w*"
    r"|(?:subset|half|part|some|\d+) of (?:the |these )?(?:samples?|specimens?|libraries))\b"
)
MISSING_MATERIAL = {
    "", "-", "missing", "n/a", "na", "none", "not applicable", "not available", "not collected",
    "not provided", "restricted access", "unknown", "unspecified",
}
EXPORT_FIELDS = {
    "title": ("title",),
    "characteristics": ("characteristics_ch1", "characteristics_ch2"),
    "organism": ("organism_ch1", "organism_ch2"),
    "source_name": ("source_name_ch1", "source_name_ch2"),
    "library_strategy": ("library_strategy",),
    "platform_id": ("platform_id",),
    "instrument_model": ("instrument_model",),
    "description": ("description",),
    "data_processing": ("data_processing",),
    "submission_date": ("submission_date",),
    "library_source": ("library_source",),
    "library_selection": ("library_selection",),
    "molecule": ("molecule_ch1", "molecule_ch2"),
}
GEO_FIELDS = {"series_id", "relation", *EXTRACT_PROTOCOLS, *CELL_CULTURE_PROTOCOLS} | {
    key for keys in EXPORT_FIELDS.values() for key in keys
}
SAMPLE_SEARCH_FIELDS = ("title", *EXPORT_FIELDS["source_name"], *EXPORT_FIELDS["characteristics"], "description")
PRIMARY_CANCER_FIELDS = {"cancer type", "primary cancer", "primary tumor", "primary tumour"}
HISTOLOGY_FIELDS = {"histology", "histologic type", "histological type"}
SPECIMEN_STATUS_FIELDS = {
    "diagnosis", "disease", "disease state", "group", "sample type", "sample status", "sample group", "tissue",
    "tissue type", "tumor status", "tumour status",
}
SAMPLE_DIAGNOSIS_FIELDS = PRIMARY_CANCER_FIELDS | HISTOLOGY_FIELDS | {
    "diagnosis", "primary diagnosis", "disease", "disease state", "cell type", "tissue", "tumor", "tumour",
    "tumor type", "tumour type", "group",
}
NON_CRC_CANCER_SITE = (
    r"adrenal|adrenocortical|anal|appendiceal|appendix|bile duct|bladder|brain|breast|cervical|endometrial|esophageal|oesophageal"
    r"|gallbladder|gastric|gastroesophageal|head and neck|hepatobiliary|hepatocellular|kidney|liver|lung|mammary|oral"
    r"|ovarian|ovary|pancreas|pancreatic|prostat(?:e|ic)|renal|salivary|skin|stomach|testicular|thyroid"
    r"|urothelial|uterine|vaginal|vulvar"
)
MALIGNANCY = r"adenocarcinoma|carcinoma|cancer|sarcoma"
NON_CRC_CANCER = re.compile(
    rf"\b(?:(?:{NON_CRC_CANCER_SITE}) "
    rf"(?:(?:clear cell|ductal|lobular|squamous cell|non small cell|small cell|serous|papillary|cell) )?"
    rf"(?:{MALIGNANCY})|(?:{MALIGNANCY}) of (?:the )?(?:{NON_CRC_CANCER_SITE})"
    r"|cholangiocarcinoma|glioblastoma|leuk(?:a?e)mia|lymphoma|melanoma|mesothelioma|myeloma"
    r"|neuroblastoma|osteosarcoma|retinoblastoma)\b"
)
NON_CRC_CANCER_TYPE = re.compile(rf"(?:{NON_CRC_CANCER_SITE}|gbm|hcc|nsclc|pdac|sclc)")
APPENDICEAL_TUMOR_HISTOLOGY = re.compile(r"(?:mucinous|goblet cell) appendiceal")
CANCER_HISTORY_OR_NEGATION = re.compile(
    r"\b(?:history of|no(?: evidence of)?|without|negative for) (?:\w+ ){0,2}$"
)
CLINICAL_COHORT_FIELDS = {
    'clinical condition', 'clinical diagnosis', 'diagnosis', 'disease', 'disease state', 'disease status',
    'condition', 'phenotype',
}
DISEASE_COHORT_FIELDS = CLINICAL_COHORT_FIELDS | {'cohort', 'group', 'sample group', 'sample type', 'tissue', 'tissue type'}
NON_CRC_DISEASE_TERMS = (
    r"crohn(?:['\u2019]s|s)?(?: disease| colitis)?|ulcerative colitis|inflammatory bowel disease|ibd"
    r"|(?:celiac|coeliac) disease|(?:microscopic|collagenous|lymphocytic|ischemic|infectious) colitis"
    r"|colitis|diverticul(?:itis|ar disease)|irritable bowel syndrome|primary sclerosing cholangitis"
)
NON_CRC_DISEASE = re.compile(rf'\b(?:{NON_CRC_DISEASE_TERMS})\b')
DISEASE_COHORT_ABBREVIATIONS = {'uc': 'ulcerative colitis', 'cd': "Crohn's disease"}
DISEASE_CONTROL_CONTEXT = re.compile(r'^(?:(?:normal|healthy|unaffected|non ibd) (?:\w+ ){0,2})?controls?\b')
DESIGN_CONTROL_SPECIMEN = re.compile(
    r'\b(?:normal|healthy|unaffected|non (?:ibd|inflamed|tumou?rous)) '
    r'(?:(?:controls?|colon|colonic|colorectal|bowel|intestinal|mucosal|tissue) ){0,2}$'
)
NON_DISEASE_CONTEXT = re.compile(r'\b(?:non|free of) $')
DISEASE_ASSOCIATED_CRC = re.compile(
    r' (?:associated|related) (?:\w+ ){0,2}(?:(?:colorectal|colon|rectal) (?:cancer|carcinoma|adenocarcinoma)|crc)\b'
)
DESIGN_DISEASE_COHORT = re.compile(
    rf'\b(?:samples?|specimens?|biopsies) (?:(?:were )?(?:collected|obtained|isolated|taken) )?'
    rf'(?:from|of) (?:\d+ )?(?:patients?|donors?|subjects?) (?:with|diagnosed with) (?P<disease>{NON_CRC_DISEASE_TERMS})\b'
)
CRC_ORIGIN = re.compile(r"(?: metastas(?:is|es))? (?:from (?:a |the )?|of )(?:colorectal|colonic|colon|rectal|crc)\b")
NON_TUMOR_STATUS = (
    r"(?:adjacent normal|normal adjacent|normal(?: control)?|healthy(?: control| donor)?|benign"
    r"|non ?(?:tumou?r(?:ous)?|cancer(?:ous)?|malignant|neoplastic))"
)
NON_TUMOR_SPECIMEN = re.compile(NON_TUMOR_STATUS)
NON_TUMOR_TISSUE = re.compile(
    rf"\b{NON_TUMOR_STATUS} (?:\w+ ){{0,2}}(?:tissue|mucosa|epithelium)\b"
)


def series_matrices(accession, *, refresh=False, timeout=45):
    """List actual GEO series matrix files, including platform-specific matrices."""
    if not re.fullmatch(r'GSE\d+', accession):
        raise ValueError('Invalid GEO series accession')
    prefix = accession[:-3] + 'nnn' if len(accession) > 6 else 'GSEnnn'
    base = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{accession}/matrix/'

    class Links(HTMLParser):
        def __init__(self):
            super().__init__()
            self.names = set()
        def handle_starttag(self, tag, attrs):
            if tag.lower() != 'a':
                return
            href = dict(attrs).get('href', '')
            if re.fullmatch(re.escape(accession) + r'(?:-GPL\d+)?_series_matrix\.txt\.gz', href, re.I):
                self.names.add(href)

    headers = {'User-Agent': USER_AGENT}
    if refresh:
        headers['Cache-Control'] = 'no-cache'
    try:
        with open_geo_metadata(Request(base, headers=headers), timeout=timeout) as response:
            secure_url(response.geturl())
            listing = response.read(1024 * 1024 + 1)
    except HTTPError as exc:
        if exc.code == 404:
            return []
        raise
    if len(listing) > 1024 * 1024:
        raise ValueError('GEO matrix directory listing is too large')
    parser = Links()
    parser.feed(listing.decode('utf-8', errors='replace'))
    return [{'level': 'series matrix', 'accession': accession, 'filename': name,
             'url': base + name, 'count_candidate': False, 'issue': ''}
            for name in sorted(parser.names)]


def request_geo_text(accession, target, timeout, before_request=None, *, attempts=3):
    query = urlencode({'acc': accession, 'targ': target, 'view': 'brief', 'form': 'text'})
    request = Request(GEO_URL + '?' + query, headers={'User-Agent': USER_AGENT, 'Accept-Encoding': 'gzip'})
    for attempt in range(attempts):
        try:
            if before_request:
                before_request()
            with open_geo_metadata(request, timeout=timeout) as response:
                body = response.read()
                if getattr(response, 'headers', {}).get('Content-Encoding', '').casefold() == 'gzip':
                    body = gzip.decompress(body)
                return body.decode('utf-8', errors='replace')
        except (HTTPError, URLError, TimeoutError) as exc:
            if isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504):
                raise
            if attempt == attempts - 1:
                raise
            time.sleep(2 ** attempt)


def geo_metadata(accession, series_only=False, *, timeout=90, before_request=None, attempts=3):
    text = request_geo_text(accession, 'self' if series_only else 'all', timeout, before_request, attempts=attempts)
    if not re.search(r'^\^SERIES\s*=\s*' + re.escape(accession) + r'\s*$', text, re.I | re.M):
        plain = ' '.join(re.sub(r'<[^>]*>', ' ', html.unescape(text)).split())
        msg = re.search(r'Accession\s+"?' + re.escape(accession) + r'"?\s+(?:is currently private|was deleted)[^.]*\.', plain, re.I)
        raise ValueError(msg.group(0) if msg else 'GEO did not return the requested series in SOFT format')
    return text


def secure_url(value):
    parsed = urlparse(value.strip())
    if parsed.scheme.lower() not in ('ftp', 'https') or (parsed.hostname or '').lower() not in TRUSTED_HOSTS or parsed.username or parsed.password or parsed.port:
        raise ValueError(f'Unsupported supplementary link: {value}')
    return urlunparse(('https', parsed.netloc, parsed.path, '', parsed.query, ''))


_geo_client = GEOClient(secure_url)


def open_geo_metadata(request, *, timeout):
    return _geo_client.open(request, timeout=timeout)


def extract_files(text, accession):
    entries, seen, relations = [], set(), []
    current_type, current_accession = None, None
    for line in text.splitlines():
        entity = re.match(r'^\^(SERIES|SAMPLE|PLATFORM)\s*=\s*(\S+)', line, re.I)
        if entity:
            current_type, current_accession = entity.group(1).lower(), entity.group(2).upper()
            continue
        if current_type == 'series' and re.match(r'^!Series_relation\s*=', line, re.I):
            relations.append(line.split('=', 1)[1].strip())
        field = re.match(r'^!(Series|Sample)_supplementary_file(?:_\d+)?\s*=\s*(.*?)\s*$', line, re.I)
        if not field or field.group(2).upper() in ('', 'NONE', 'N/A'):
            continue
        if field.group(1).lower() != current_type:
            continue
        raw = field.group(2)
        try:
            url = secure_url(raw)
            issue = ''
        except ValueError as exc:
            url = raw
            issue = str(exc)
        key = (current_accession, url)
        if key in seen:
            continue
        seen.add(key)
        filename = unquote(Path(urlparse(url).path).name)
        entries.append({'level': current_type, 'accession': current_accession or accession, 'filename': filename,
                        'url': url, 'count_candidate': bool(COUNT_PATTERN.search(filename)), 'issue': issue})
    return entries, relations


def summarize_filenames(names, limit=8):
    names = list(dict.fromkeys(name for name in names if name))
    return ' | '.join(names[:limit]) + (f' | (+{len(names) - limit} additional files)' if len(names) > limit else '')


def classify_counts(accession, metadata=None, *, before_request=None, sample_cache=None, series_first=False):
    """Screen GEO descriptions and supplementary filenames without opening the files."""
    if metadata is None:
        # Separate targets omit the often large platform record included by targ=all.
        metadata = geo_metadata(accession, series_only=True, timeout=12 if series_first else 25,
                                before_request=before_request, attempts=1 if series_first else 3)
        series_entries, relations = extract_files(metadata, accession)
        super_relations = [relation for relation in relations if re.match(r'^SuperSeries of:', relation, re.I)]
        if super_relations:
            return dict(zip(COUNT_FIELDS, ('super_series', '', summarize_filenames(super_relations))))
        expected = set(re.findall(r'^!Series_sample_id\s*=\s*(GSM\d+)', metadata, re.M))
        if expected:
            cached = sample_cache.get(accession, {}) if sample_cache is not None else {}
            usable = {gsm: cached[gsm] for gsm in expected & cached.keys() if cached[gsm].strip()}
            if series_first and series_entries and usable:
                # GSE-level filenames are current GEO listings. Saved notes
                # from matching samples supply evidence without claiming an
                # exhaustive assessment of sample-level supplementary files.
                samples = '\n'.join(f'^SAMPLE = {gsm}\n' + '\n'.join(
                    f'!Sample_data_processing = {line}' for line in usable[gsm].splitlines()) for gsm in sorted(usable))
                return classify_counts(accession, metadata=metadata.rstrip()+'\n'+samples)
            # A complete saved sample set can supply processing notes when the
            # series itself lists files. Otherwise retrieve actual GSM file links.
            if series_entries and expected == cached.keys() and all(cached.values()):
                samples = '\n'.join(f'^SAMPLE = {gsm}\n' + '\n'.join(
                    f'!Sample_data_processing = {line}' for line in cached[gsm].splitlines()) for gsm in sorted(expected))
                provisional = classify_counts(accession, metadata=metadata.rstrip()+'\n'+samples)
                # Uninformative archive names can hide count-specific GSM files.
                # Inspect their listings when cache-based evidence is inconclusive.
                archive_only = all(re.fullmatch(r'GSE\d+_RAW\.tar(?:\.gz)?', entry['filename'], re.I) for entry in series_entries)
                if not archive_only or provisional['count_status'] not in ('needs_review', 'no_count_file_found'):
                    return provisional
            samples = request_geo_text(accession, 'gsm', 12 if series_first else 45, before_request,
                                       attempts=1 if series_first else 3)
            returned = set(re.findall(r'^\^SAMPLE\s*=\s*(GSM\d+)', samples, re.M))
            if returned != expected:
                raise ValueError(f'GEO returned metadata for {len(returned & expected)} of {len(expected)} expected samples')
            metadata = metadata.rstrip() + '\n' + samples
        # Check the real matrix directory only when there are no supplementary
        # links; a standard GEO matrix is not automatically a count matrix.
        if not extract_files(metadata, accession)[0]:
            try:
                if before_request:
                    before_request()
                matrices = series_matrices(accession, timeout=12 if series_first else 45)
            except (OSError, ValueError, HTTPException) as exc:
                return dict(zip(COUNT_FIELDS, ('needs_review', '', f'No supplementary files listed; series matrix lookup failed: {exc}')))
            if matrices:
                return dict(zip(COUNT_FIELDS, ('needs_review', '', summarize_filenames(entry['filename'] for entry in matrices) + ' (series matrix; count content not verified)')))
    entries, relations = extract_files(metadata, accession)
    super_relations = [relation for relation in relations if re.match(r'^SuperSeries of:', relation, re.I)]
    if super_relations:
        return dict(zip(COUNT_FIELDS, ('super_series', '', summarize_filenames(super_relations))))
    sample, processing, descriptions = '', [], []
    for line in metadata.splitlines():
        if line.startswith('^'):
            sample = line.split('=', 1)[-1].strip() if line.startswith('^SAMPLE') else ''
        if not sample or not line.startswith('!Sample_data_processing'):
            continue
        value = line.split('=', 1)[-1].strip()
        processing.append((sample, value))
        match = re.match(r'supplementary[ _]+files?(?:[ _]+format[ _]+and[ _]+content)?\s*:\s*(.*)', value, re.I)
        if match and entries:
            descriptions.append((sample, match.group(1)))

    terms = set()
    patterns = (SCREEN_TERMS, STAR_COUNTS, ESTIMATED_COUNTS, SINGLE_CELL_COUNTS, TRANSFORMED)
    for value in [text for _, text in processing] + [entry['filename'] for entry in entries]:
        for pattern in patterns:
            for match in pattern.finditer(value):
                term = match.group().upper()
                terms.add({'FBKM': 'FPKM', 'BAYESIAN': 'BAYES'}.get(term, term))

    raw_notes, normalized_notes, ambiguous_notes = [], [], []
    raw_candidate_notes, estimated_notes, single_cell_notes, generic_count_notes = [], [], [], []
    for sample, description in descriptions:
        raw = bool(RAW_COUNTS.search(description)) and not RAW_UNAVAILABLE.search(description)
        # Normalized enrichment scores in a pathway report are not normalized
        # gene expression, even when submitted alongside gene-count workbooks.
        expression_description = re.sub(r'(?i)\bnormali[sz]ed enrichment scores?\b', '', description)
        normalized = bool(NORMALIZED.search(expression_description))
        evidence = f'{sample}: {description}'
        estimated_matches = list(ESTIMATED_COUNTS.finditer(description))
        if SINGLE_CELL_COUNTS.search(description) and not normalized:
            single_cell_notes.append(evidence)
        elif estimated_matches and (any(match.group(1) for match in estimated_matches) or not (raw or normalized)):
            estimated_notes.append(evidence)
        elif raw and normalized:
            # A single description may explain that the raw counts were transformed.
            ambiguous_notes.append(evidence)
        elif raw:
            raw_notes.append(evidence)
        elif normalized:
            normalized_notes.append(evidence)
        elif STAR_COUNTS.search(description):
            raw_candidate_notes.append(evidence)
        elif GENERIC_COUNT_DESCRIPTION.search(description):
            generic_count_notes.append(evidence)

    normalized_names, count_names, archive_names = [], [], []
    raw_names, estimated_names, single_cell_names, other_names = [], [], [], []
    # Prefer a series-wide matrix to individual sample files of the same type.
    for entry in sorted(entries, key=lambda entry: entry['level'] != 'series'):
        name = entry['filename']
        if NORMALIZED.search(name):
            normalized_names.append(name)
        elif SINGLE_CELL_COUNTS.search(name):
            single_cell_names.append(name)
        elif ESTIMATED_COUNTS.search(name):
            estimated_names.append(name)
        elif RAW_COUNTS.search(name) or STAR_COUNTS.search(name):
            raw_names.append(name)
        elif re.fullmatch(r'GSE\d+_RAW\.tar(?:\.gz)?', name, re.I):
            archive_names.append(name)
        elif COUNT_PATTERN.search(name) or RAW_DATA_TABLE.search(name):
            count_names.append(name)
        elif name:
            other_names.append(name)

    def prefer_file(notes, *groups):
        """Use a listed filename; retain metadata only when no match is identifiable."""
        names = list(dict.fromkeys(name for group in groups for name in group))
        # An explicitly named supplementary file is more precise than a heuristic
        # match, even if its filename does not advertise its expression units.
        def mentioned_in_note(name, note):
            # GEO can prepend an accession and append a compression suffix to
            # the submitter's original filename in the supplementary listing.
            original = re.sub(r'^(?:GSE|GSM)\d+[_-]', '', name, flags=re.I)
            aliases = {name, original}
            aliases.update(re.sub(r'\.(?:gz|bz2|xz)$', '', alias, flags=re.I)
                           for alias in tuple(aliases))
            return any(re.search(r'(?<![\w])' + re.escape(alias) + r'(?![\w])', note, re.I)
                       for alias in aliases if alias)

        mentioned = [name for name in names + other_names
                     if any(mentioned_in_note(name, note) for note in notes)]
        return (mentioned or names or [note[:280] for note in notes])[:1]

    raw_candidates = raw_candidate_notes + raw_names
    estimated = estimated_notes + estimated_names
    single_cell = single_cell_notes + single_cell_names
    candidate_names = count_names + archive_names
    normalized_evidence = prefer_file(normalized_notes, normalized_names)
    raw_evidence = prefer_file(raw_notes, raw_names, count_names, archive_names)
    if raw_notes and normalized_evidence:
        status, evidence = 'raw_and_normalized_indicated', raw_evidence + normalized_evidence
    elif raw_notes:
        status, evidence = 'raw_counts_reported', raw_evidence
    elif ambiguous_notes or (raw_candidates and normalized_evidence):
        status = 'needs_review'
        evidence = (prefer_file(ambiguous_notes, raw_names, count_names, archive_names)
                    if ambiguous_notes else prefer_file(raw_candidate_notes, raw_names))
        evidence += normalized_evidence or (normalized_names[:1] if ambiguous_notes else [])
    elif raw_candidates:
        status, evidence = 'raw_count_candidate', prefer_file(raw_candidate_notes, raw_names, count_names, archive_names)
    elif estimated and single_cell:
        status, evidence = 'needs_review', prefer_file(estimated_notes, estimated_names) + prefer_file(single_cell_notes, single_cell_names)
    elif estimated:
        status, evidence = 'estimated_count_candidate', prefer_file(estimated_notes, estimated_names) + normalized_evidence
    elif single_cell:
        status, evidence = 'single_cell_count_candidate', prefer_file(single_cell_notes, single_cell_names, archive_names) + normalized_evidence
    elif generic_count_notes and not normalized_evidence:
        status, evidence = 'needs_review', prefer_file(generic_count_notes, count_names, archive_names)
    elif normalized_notes or (normalized_names and not candidate_names):
        status, evidence = 'normalized_file_indicated', normalized_evidence[:1]
    elif candidate_names:
        status, evidence = 'needs_review', candidate_names[:1] + normalized_evidence[:1]
    else:
        possible = [name for name in other_names if POSSIBLE_DATA_FILE.search(name)]
        if possible:
            status, evidence = 'needs_review', [summarize_filenames(possible)]
        elif other_names:
            status, evidence = 'no_count_file_found', [summarize_filenames(other_names) + ' (no count-specific file identified)']
        else:
            status, evidence = 'no_count_file_found', ['No supplementary files listed in GEO metadata']
    note_evidence = [item for item in evidence if re.match(r'^GSM\d+:', item)]
    if note_evidence and entries:
        # Retain the explanatory note without falsely attributing it to an
        # unrelated file; also expose the actual files for manual inspection.
        filename_list = summarize_filenames(entry['filename'] for entry in entries)
        if filename_list:
            evidence = [item for item in evidence if item not in note_evidence]
            evidence.extend([filename_list+' (listed supplements; count-file association unverified)', *note_evidence])
    return dict(zip(COUNT_FIELDS, (status, '; '.join(sorted(terms)), ' | '.join(dict.fromkeys(evidence)))))


def load_count_sample_cache(path):
    """Use only saved GEO processing notes; do not infer missing file listings."""
    by_study = defaultdict(dict)
    with path.open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        if not {'gsm', 'gse_ids', 'data_processing'}.issubset(reader.fieldnames or []):
            raise ValueError('Sample cache requires gsm, gse_ids, and data_processing columns')
        for row in reader:
            for accession in json.loads(row['gse_ids']):
                by_study[accession][row['gsm']] = row['data_processing']
    return by_study


def classify_csv(path, output=None, *, refresh_evidence=False, refresh_all=False, sample_cache=None, screen_limit=None, series_first=False, skip_failed=False):
    """Screen new or failed rows, optionally refreshing all classifications."""
    started = time.perf_counter()
    target = output or path
    target_mtime = target.stat().st_mtime_ns if target.exists() else None
    with path.open(encoding='utf-8-sig', newline='') as source:
        reader = csv.DictReader(source)
        if 'gse' not in (reader.fieldnames or []):
            raise ValueError('The input CSV must have a gse column')
        fields = list(dict.fromkeys(reader.fieldnames + list(COUNT_FIELDS)))
        rows = list(reader)
    accessions = [row['gse'].strip().upper() for row in rows]
    if not accessions or any(not re.fullmatch(r'GSE\d+', accession) for accession in accessions):
        raise ValueError('The input CSV must contain valid GSE accessions')

    start_lock = Lock()
    next_start = 0.0

    def pace_requests():
        nonlocal next_start
        with start_lock:
            time.sleep(max(0, next_start - time.monotonic()))
            next_start = time.monotonic() + 0.35

    def screen(accession):
        try:
            return classify_counts(accession, before_request=pace_requests, **({'sample_cache': sample_cache, 'series_first': series_first} if sample_cache is not None else {}))
        except (OSError, ValueError, HTTPException) as exc:
            return dict(zip(COUNT_FIELDS, ('lookup_failed', '', str(exc))))

    def checkpoint():
        nonlocal target_mtime
        with NamedTemporaryFile(
            mode='w', encoding='utf-8-sig', newline='', dir=target.parent,
            prefix=target.stem + '_screened_', suffix='.csv', delete=False,
        ) as temp:
            staged = Path(temp.name)
            writer = csv.DictWriter(temp, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        for attempt in range(3):
            current_mtime = target.stat().st_mtime_ns if target.exists() else None
            if current_mtime != target_mtime:
                raise ValueError(f'{target} changed during screening. Results saved to {staged.resolve()}')
            try:
                staged.replace(target)
            except PermissionError as exc:
                if attempt == 2:
                    raise PermissionError(f'Could not replace {target}. Results saved to {staged.resolve()}') from exc
                time.sleep(0.25)
            else:
                target_mtime = target.stat().st_mtime_ns
                return

    pending = [(row, accession) for row, accession in zip(rows, accessions)
               if refresh_all or row.get('count_status') in (None, '', 'lookup_failed')
               or (refresh_evidence and (row.get('count_status') == 'no_count_file_found'
                   or re.search(r'\bGSM\d+:', row.get('count_evidence') or '')))]
    if skip_failed:
        pending = [(row, accession) for row, accession in pending if row.get('count_status') != 'lookup_failed']
    already_saved = len(rows) - len(pending)
    if screen_limit is not None:
        pending = pending[:screen_limit]
    print(f'{len(rows)} records, {already_saved} already screened, {len(pending)} to look up', flush=True)
    pool = ThreadPoolExecutor(max_workers=6)
    refresh_failures = 0
    try:
        tasks = {pool.submit(screen, accession): row for row, accession in pending}
        for i, task in enumerate(as_completed(tasks), 1):
            row, result = tasks[task], task.result()
            if result['count_status'] == 'lookup_failed' and row.get('count_status') not in (None, '', 'lookup_failed') and row.get('count_evidence'):
                # Do not destroy saved evidence if a refresh fails.
                refresh_failures += 1
            else:
                row.update(result)
            if i % 10 == 0 or i == len(tasks):
                checkpoint()
                print(f'{already_saved + i}/{len(rows)} saved in {time.perf_counter() - started:.1f} s', flush=True)
        if not pending and output is not None and output != path:
            checkpoint()
    finally:
        pool.shutdown(cancel_futures=True)

    print(f'Saved {len(rows)} records to {target.resolve()}')
    totals = Counter(row['count_status'] for row in rows)
    for status, count in sorted(totals.items()):
        print(f'{status}: {count}')
    print(f'Elapsed: {time.perf_counter() - started:.1f} s')
    if refresh_failures:
        print(f'{refresh_failures} refresh lookups failed; previous evidence retained.')
    return int(totals['lookup_failed'] > 0 or refresh_failures > 0)


def download_file(entry, root):
    if entry['issue']:
        raise ValueError(entry['issue'])
    url = secure_url(entry['url'])
    name = entry['filename']
    if not name or name in ('.', '..') or '/' in name or '\\' in name or ':' in name or any(ord(c) < 32 for c in name):
        raise ValueError(f'Unsafe file name: {name!r}')
    directory = root / entry['level'] / entry['accession']
    directory.mkdir(parents=True, exist_ok=True)
    target = directory / name
    if target.exists():
        raise FileExistsError(f'Already exists, not overwritten: {target}')
    request = Request(url, headers={'User-Agent': USER_AGENT})
    with urlopen(request, timeout=90) as response:
        secure_url(response.geturl())
        expected = response.headers.get('Content-Length')
        expected = int(expected) if expected and expected.isdigit() else None
        # Exclusive creation avoids clobbering an existing file. On failure the
        # partial file is removed so a future run can retry it.
        with target.open('xb') as out:
            try:
                written = 0
                while True:
                    block = response.read(1024 * 1024)
                    if not block:
                        break
                    out.write(block)
                    written += len(block)
                if expected is not None and written != expected:
                    raise IOError(f'Incomplete download: received {written} of {expected} bytes')
            except BaseException:
                out.close()
                target.unlink(missing_ok=True)
                raise
    return target


def read_catalog(catalog_path):
    with catalog_path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if "gse" not in (reader.fieldnames or []):
            raise ValueError(f"{catalog_path} must have a gse column.")
        return [row["gse"] or "" for row in reader]


def parse_samples(text, expected):
    by_sample = {}
    record = None
    for line in text.splitlines():
        if line.startswith("^"):
            gsm = SAMPLE.fullmatch(line)
            record = by_sample.setdefault(gsm[1].upper(), {"relation": [], EXTRACT_PROTOCOLS[0]: []}) if gsm and gsm[1].upper() in expected else None
        elif record is not None and (field := SAMPLE_FIELD.fullmatch(line)):
            key, value = field[1].lower(), field[2].strip()
            if re.fullmatch(r"supplementary_file(?:_\d+)?", key):
                key = "supplementary_file"
            if value and (key in GEO_FIELDS or key == "supplementary_file"):
                record.setdefault(key, []).append(value)
    return {gsm: record for gsm, record in by_sample.items() if record.get("title")}


def fetch_study(gse, pace, *, series=None):
    if series is None:
        series = geo_metadata(gse, series_only=True, timeout=45, before_request=pace)
    title = "\n".join(series_values(series, "title"))
    design = "\n".join(series_values(series, "overall_design"))
    expected = {gsm.upper() for gsm in SERIES_SAMPLE.findall(series)}
    if not expected:
        if REANALYSIS.search(series) and not request_geo_text(gse, "gsm", 60, pace).strip():
            return {}, (title, design)
        raise ValueError("GEO lists no sample accessions for this series.")
    usable = parse_samples(request_geo_text(gse, "gsm", 60, pace), expected)
    if usable.keys() != expected:
        raise ValueError(f"GEO returned metadata for {len(usable)} of {len(expected)} listed samples.")
    return usable, (title, design)


def read_family_metadata(gse, pace):
    """Read a bounded SOFT family and verify its samples against the Series list."""
    prefix = gse[:-3] + 'nnn' if len(gse) > 6 else 'GSEnnn'
    url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/soft/{gse}_family.soft.gz'
    pace()
    with open_geo_metadata(Request(url, headers={'User-Agent': USER_AGENT}), timeout=15) as response:
        if int(response.headers.get('Content-Length') or 0) > FAMILY_GZIP_LIMIT:
            raise ValueError('Large family archive')
        compressed = response.read(FAMILY_GZIP_LIMIT + 1)
    if len(compressed) > FAMILY_GZIP_LIMIT:
        raise ValueError('Large family archive')
    with gzip.GzipFile(fileobj=BytesIO(compressed)) as stream:
        body = stream.read(FAMILY_TEXT_LIMIT + 1)
    if len(body) > FAMILY_TEXT_LIMIT:
        raise ValueError('Large family record')

    text = body.decode('utf-8')
    section = re.search(rf'^\^SERIES[ \t]*=[ \t]*{gse}[ \t]*\r?\n.*?(?=^\^|\Z)',
                        text, re.M | re.S | re.I)
    if not section:
        raise ValueError('Missing requested Series')
    series = section[0]
    expected = {gsm.upper() for gsm in SERIES_SAMPLE.findall(series)}
    records = parse_samples(text, expected)
    if not expected or records.keys() != expected:
        raise ValueError('Incomplete family sample metadata')
    return series, records


def fetch_series_and_samples(gse, pace):
    """Coalesce simultaneous public GEO reads, keeping SRA enrichment private to each caller."""
    return metadata_reads.read(gse, lambda: _read_series_and_samples(gse, pace))


def _read_series_and_samples(gse, pace):
    """Prefer a small GEO family archive, falling back to the brief records."""
    if not GSE.fullmatch(gse):
        raise ValueError(f'Invalid GSE accession: {gse!r}')
    try:
        return read_family_metadata(gse, pace)
    except (OSError, EOFError, HTTPException, ValueError, zlib.error):
        pass  # The accession viewer also serves studies with no usable family archive.
    series = fetch_geo_series(gse, before_request=pace)
    records, _ = fetch_study(gse, pace, series=series)
    return series, records


def retain_series_metadata(series):
    """Keep agreed Series attributes and the SOFT header expected by downstream readers."""
    lines = []
    for line in series.splitlines():
        if re.match(r'^\^SERIES\s*=', line, re.I):
            lines.append(line)
        elif match := SERIES_FIELD.match(line):
            field = match.group(1).lower()
            if re.fullmatch(r'supplementary_file(?:_\d+)?', field):
                field = 'supplementary_file'
            if field in SERIES_CACHE_FIELDS:
                lines.append(line)
    return '\n'.join(lines)


def field_values(record, keys):
    values = []
    for key in keys:
        value = record.get(key)
        values.extend(value if isinstance(value, list) else [value])
    return "\n".join(dict.fromkeys(v.strip() for v in values if isinstance(v, str) and v.strip()))


def rna_seq_strategy(row):
    return re.sub(r"[\W_]+", "", row.get("library_strategy", "").casefold())


def normalize_seq_text(text):
    text = text.casefold().replace("×", "x").replace("®", "").replace("™", "")
    return re.sub(r"[\s_\-\u2010-\u2015]+", " ", text).strip()


def is_ribo_seq(row, strategy):
    if strategy in RIBO_SEQ_STRATEGIES:
        return True
    if strategy not in {"rnaseq", "other"}:
        return False
    raw_title = row.get("title", "")
    title = normalize_seq_text(raw_title)
    characteristics = normalize_seq_text(row.get("characteristics", ""))
    if (RNA_SEQ.search(title) or OTHER_FOOTPRINTING_ASSAY.search(title) or POLYSOME_PROFILING.search(title)
            or RIBO_SEQ_INPUT_TITLE.match(raw_title) or RIBO_SEQ_INPUT_LIBRARY.search(characteristics)):
        return False
    # Whole assay labels distinguish this library from shared filenames and methods.
    return bool(
        (RIBO_SEQ_METHOD.search(title) and not DESIGN_REFERENCE.search(title))
        or RIBO_SEQ_LIBRARY.search(characteristics)
        or any(RIBO_SEQ_DESCRIPTION.fullmatch(normalize_seq_text(line).rstrip("."))
               for line in row.get("description", "").splitlines())
        or any(RIBO_SEQ_LIBRARY.fullmatch(normalize_seq_text(line).rstrip("."))
               for line in row.get("data_processing", "").splitlines() if ":" in line)
    )


def study_seq_type(designs):
    if any(OTHER_RNA_METHOD.search(text) or RIBO_SEQ_METHOD.search(text) or MIXED_RNA_METHODS.search(text)
           for text in designs):
        return UNKNOWN_SEQ
    evidence = set()
    for design in designs:
        single = bool(SINGLE_CELL_RNA.search(design))
        bulk = bool(BULK_RNA.search(design))
        if not (single or bulk):
            continue
        # Generic RNA-seq wording can refer back to an explicitly bulk assay.
        single_with_untyped_rna = single and RNA_SEQ.search(SINGLE_CELL_RNA.sub("", design))
        if single == bulk or single_with_untyped_rna or DESIGN_REFERENCE.search(design):
            return UNKNOWN_SEQ
        evidence.add(SINGLE_CELL_SEQ if single else BULK_SEQ)
    return evidence.pop() if len(evidence) == 1 else UNKNOWN_SEQ


def classify_seq_type(row, protocol="", designs=(), *, allow_fallback=True):
    """Classify from GSM evidence, Series metadata, then the transcriptomic bulk default."""
    strategy = rna_seq_strategy(row)
    if is_ribo_seq(row, strategy):
        return RIBO_SEQ
    if strategy not in RNA_SEQ_STRATEGIES:
        return UNKNOWN_SEQ

    names = normalize_seq_text(" ".join(row.get(key, "") for key in ("title", "description", "characteristics")))
    processing = normalize_seq_text(row.get("data_processing", ""))
    methods = f"{normalize_seq_text(protocol)} {processing}".strip()
    sample_text = f"{names}. {methods}"
    source = normalize_seq_text(row.get("library_source", ""))
    if source == "transcriptomic single cell":
        title = normalize_seq_text(row.get("title", ""))
        if strategy == "bulkrnaseq" or BULK_RNA.search(title) or SPATIAL_RNA_METHOD.search(sample_text):
            return UNKNOWN_SEQ
        return SINGLE_CELL_SEQ
    if (OTHER_RNA_METHOD.search(sample_text) or MIXED_RNA_METHODS.search(sample_text)
            or source.startswith("genomic") or normalize_seq_text(row.get("molecule", "")) == "nuclear rna"):
        return UNKNOWN_SEQ
    sentences = [sentence for sentence in re.split(r"(?<=[.;!?])\s+", methods)
                 if not DESIGN_REFERENCE.search(sentence)]
    assay_methods = " ".join(sentences)
    assay_text = f"{names}. {assay_methods}"
    single = (strategy in {"scrnaseq", "singlecellrnaseq"} or SINGLE_CELL_RNA.search(assay_text)
              or SINGLE_CELL_LIBRARY.search(assay_methods)
              or (CELL_BARCODES.search(assay_methods) and CELL_COUNTS.search(assay_methods)))
    bulk = strategy == "bulkrnaseq" or BULK_RNA.search(assay_text)
    if bulk and single:
        return UNKNOWN_SEQ
    if single:
        return SINGLE_CELL_SEQ
    if bulk:
        return BULK_SEQ

    designs = [normalize_seq_text(design) for design in designs if design]
    other_design = any(OTHER_RNA_METHOD.search(design) for design in designs)
    library = LIBRARY_PREP.search(methods)
    extracted = RNA_EXTRACTION.search(methods)
    pooled_input = library and any(
        float(amount) >= (1 if unit == "ng" else 0.001)
        for sentence in sentences if RNA_INPUT_CONTEXT.search(sentence)
        for amount, unit in RNA_INPUT_AMOUNT.findall(sentence) + RNA_INPUT_AMOUNT_PAREN.findall(sentence)
    )
    cell_resolved = CELL_COUNTS.search(methods) or CELL_RESOLVED_CONTEXT.search(methods)
    sample_library = (CONVENTIONAL_CDNA_LIBRARY.search(assay_methods) and PER_SAMPLE_EXPRESSION.search(processing)
                      and not cell_resolved)
    pooled_cdna = POOLED_CELL_CDNA.search(assay_methods) and not cell_resolved
    bulk_prep = pooled_input or pooled_cdna or (extracted and (BULK_RNA_KIT.search(methods)
                                                              or sample_library
                                                              or (library and POOLED_RNA_SOURCE.search(methods))))
    if bulk_prep:
        competing_design = other_design or any(SINGLE_CELL_RNA.search(design) for design in designs)
        return UNKNOWN_SEQ if competing_design else BULK_SEQ
    if other_design or not allow_fallback:
        return UNKNOWN_SEQ
    design_type = study_seq_type(designs)
    if design_type != UNKNOWN_SEQ:
        return design_type
    if any(SINGLE_CELL_RNA.search(design) or BULK_RNA.search(design) for design in designs):
        return UNKNOWN_SEQ
    if strategy == "rnaseq" and source == "transcriptomic":
        details = normalize_seq_text(f"{row.get('source_name', '')} {row.get('instrument_model', '')}")
        metadata = " ".join((sample_text, details, *designs))
        if not any(pattern.search(metadata) for pattern in (
            BULK_DEFAULT_BLOCKER, OTHER_RNA_METHOD, CELL_COUNTS, CELL_RESOLVED_CONTEXT
        )):
            return BULK_SEQ
    return UNKNOWN_SEQ


def prepare_seq_type_cache(database):
    database.execute("""CREATE TABLE IF NOT EXISTS sample_extract_protocol (
        gsm TEXT PRIMARY KEY, protocol TEXT NOT NULL
    )""")
    database.execute("""CREATE TABLE IF NOT EXISTS study_design (
        gse TEXT PRIMARY KEY, overall_design TEXT NOT NULL
    )""")
    database.execute("""CREATE TABLE IF NOT EXISTS study_title (
        gse TEXT PRIMARY KEY, title TEXT NOT NULL
    )""")


def fetch_sample_protocols(accession, expected, pace):
    target = "gsm" if GSE.fullmatch(accession) else "self"
    text = request_geo_text(accession, target, 35, pace)
    protocols = {gsm: field_values(record, EXTRACT_PROTOCOLS)
                 for gsm, record in parse_samples(text, expected).items()}
    if not protocols and target == "self":
        if accession in text and re.search(r"was deleted|is currently private", text, re.I):
            return {accession: ""}
        raise ValueError("GEO did not return the requested sample record.")
    return protocols


def cache_sample_protocols(database, rows, pace):
    prepare_seq_type_cache(database)
    protocols = dict(database.execute("SELECT gsm, protocol FROM sample_extract_protocol"))
    pending = {gsm for gsm, row in rows.items()
               if rna_seq_strategy(row) in RNA_SEQ_STRATEGIES and gsm not in protocols}
    if not pending:
        return protocols, False
    by_study = defaultdict(set)
    for gsm in pending:
        for gse in GSE.findall(rows[gsm]["gse_ids"]):
            by_study[gse].add(gsm)
    requests = {}
    unassigned = set(pending)
    for gse, members in sorted(by_study.items(), key=lambda item: (-len(item[1]), item[0])):
        if expected := members & unassigned:
            requests[gse] = expected
            unassigned -= expected
    print(f"Checking extraction protocols for {len(pending):,} GSMs across {len(requests):,} series.", flush=True)
    failed = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = {pool.submit(fetch_sample_protocols, gse, members, pace): gse for gse, members in requests.items()}
        for index, job in enumerate(as_completed(jobs), 1):
            gse = jobs[job]
            try:
                found = job.result()
            except (OSError, HTTPException, ValueError) as exc:
                failed += 1
                print(f"{gse} protocol lookup failed. {exc}", file=sys.stderr)
                if index == failed == 4:
                    for remaining in jobs:
                        remaining.cancel()
                    return protocols, True
            else:
                unassigned.update(requests[gse] - found.keys())
                with database:
                    database.executemany("INSERT OR REPLACE INTO sample_extract_protocol VALUES (?, ?)", found.items())
                protocols.update(found)
            if index % 100 == 0 or index == len(jobs):
                print(f"Checked extraction protocols for {index:,}/{len(jobs):,} series.", flush=True)

        jobs = {pool.submit(fetch_sample_protocols, gsm, {gsm}, pace): gsm for gsm in sorted(unassigned)}
        for job in as_completed(jobs):
            try:
                found = job.result()
            except (OSError, HTTPException, ValueError) as exc:
                failed += 1
                print(f"{jobs[job]} protocol lookup failed. {exc}", file=sys.stderr)
                continue
            with database:
                database.executemany("INSERT OR REPLACE INTO sample_extract_protocol VALUES (?, ?)", found.items())
            protocols.update(found)
    return protocols, bool(failed)


def biosample_accessions(text):
    return {accession.upper() for accession in SAMN.findall(text)}


def geo_biosample_links(record):
    accessions = set()
    for relation in record.get("relation", ()):
        label, _, value = relation.partition(":")
        if label.strip().casefold() == "biosample":
            accessions.update(biosample_accessions(value))
    return accessions


def biological_material(attributes):
    fields = {}
    for name, value in attributes:
        key = re.sub(r"[\s_-]+", "_", name.strip().lower())
        value = " ".join(value.split())
        if value.casefold() not in MISSING_MATERIAL:
            fields.setdefault(key, value)
    for key in ("bio_material", "biological_material", "biomaterial"):
        if key in fields:
            return fields[key]
    if cell_line := fields.get("cell_line"):
        culture = fields.get("culture_conditions")
        return f"{cell_line} ({culture})" if culture else cell_line
    material_fields = ("tissue", "host_tissue_sampled", "source_name", "isolation_source", "cell_type", "sample_type")
    return next((fields[key] for key in material_fields if key in fields), "")


def geo_biological_material(row):
    # Some older exports separate submitted characteristic labels with commas.
    characteristics = re.split(r"\n|,(?=\s*[\w /-]+:)", row.get("characteristics", ""))
    fields = [tuple(value.split(":", 1)) for value in characteristics if ":" in value]
    fields.extend(("source_name", source) for source in row.get("source_name", "").splitlines())
    return biological_material(fields)


def fetch_biosample_batch(links, pace):
    """Resolve explicit GEO links and match other records using their submitted GSM IDs."""
    accessions = set().union(*links.values())
    ids = set(accessions)
    unlinked = {gsm for gsm, known in links.items() if not known}
    if unlinked:
        term = " OR ".join(f"{gsm}[Accession]" for gsm in sorted(unlinked))
        search = entrez_json("esearch", before_request=pace, post=True, db="biosample",
                             term=term, retmax=10000, tool="crc_platform")["esearchresult"]
        if int(search["count"]) != len(search["idlist"]):
            raise ValueError("NCBI returned an incomplete BioSample search response.")
        ids.update(search["idlist"])

    matched = {gsm: set(known) for gsm, known in links.items()}
    materials = {}
    ids = sorted(ids)
    for start in range(0, len(ids), BIOSAMPLE_BATCH_SIZE):
        params = {"db": "biosample", "id": ",".join(ids[start:start + BIOSAMPLE_BATCH_SIZE]),
                  "retmode": "xml", "tool": "crc_platform"}
        root = request_entrez("efetch", params, ET.parse, before_request=pace).getroot()
        if root.tag != "BioSampleSet" or root.find(".//ERROR") is not None:
            raise ValueError("Unexpected NCBI BioSample XML response.")
        for record in root.findall("BioSample"):
            accession = record.get("accession", "").upper()
            if not SAMN.fullmatch(accession):
                continue
            gsm_ids = set()
            for identifier in record.findall("./Ids/Id"):
                gsm = (identifier.text or "").strip().upper()
                if identifier.get("db", "").casefold() == "geo" and gsm in unlinked:
                    gsm_ids.add(gsm)
            for gsm in gsm_ids:
                matched[gsm].add(accession)
            if accession in accessions or gsm_ids:
                materials[accession] = biological_material(
                    (attribute.get("harmonized_name") or attribute.get("attribute_name", ""), attribute.text or "")
                    for attribute in record.findall("./Attributes/Attribute")
                )
    results = {}
    for gsm, accessions in matched.items():
        known = sorted(accessions)
        labels = dict.fromkeys(materials[accession] for accession in known if materials.get(accession))
        results[gsm] = ("\n".join(known), "\n".join(labels))
    return results


def cached_biosamples(database, links, pace):
    database.execute("""CREATE TABLE IF NOT EXISTS sample_biosample (
        gsm TEXT PRIMARY KEY, biosample TEXT NOT NULL, biological_material TEXT NOT NULL
    )""")
    cached = {gsm: (biosample, material) for gsm, biosample, material in database.execute(
        "SELECT gsm, biosample, biological_material FROM sample_biosample"
    )}
    pending_links = {}
    for gsm, known in links.items():
        previous = biosample_accessions(cached.get(gsm, ("", ""))[0])
        if gsm not in cached or known - previous:
            pending_links[gsm] = known | previous
    pending = list(pending_links)
    if not pending:
        return cached, False
    print(f"Looking up BioSample metadata for {len(pending):,} GSMs.", flush=True)
    completed = 0
    batches = (pending[start:start + BIOSAMPLE_BATCH_SIZE] for start in range(0, len(pending), BIOSAMPLE_BATCH_SIZE))
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [pool.submit(fetch_biosample_batch, {gsm: pending_links[gsm] for gsm in batch}, pace) for batch in batches]
        for i, job in enumerate(as_completed(jobs), 1):
            try:
                results = job.result()
            except (OSError, HTTPException, ValueError, ET.ParseError, KeyError) as exc:
                for remaining in jobs:
                    remaining.cancel()
                print(f"BioSample lookup stopped after {completed:,}/{len(pending):,} GSMs: {exc}", file=sys.stderr)
                return cached, True
            with database:
                database.executemany("""INSERT INTO sample_biosample VALUES (?, ?, ?)
                    ON CONFLICT(gsm) DO UPDATE SET biosample=excluded.biosample,
                        biological_material=excluded.biological_material
                """, ((gsm, *fields) for gsm, fields in results.items()))
            cached.update(results)
            completed += len(results)
            if i % 10 == 0 or i == len(jobs):
                print(f"Checked BioSample metadata for {completed:,}/{len(pending):,} GSMs.", flush=True)
    return cached, False


def fill_biosample_fields(row, annotations, direct_links=()):
    accessions = biosample_accessions(row.get("biosample", ""))
    accessions.update(direct_links)
    if annotations is not None:
        reported, material = annotations
        accessions.update(biosample_accessions(reported))
        if material or not row.get("biological_material", "").strip():
            row["biological_material"] = material or geo_biological_material(row)
    if accessions:
        row["biosample"] = "\n".join(sorted(accessions))


def read_sample_export(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        columns = reader.fieldnames or []
        if not {"gsm", "gse_ids"}.issubset(columns) or len(columns) != len(set(columns)):
            raise ValueError(f"{path} must have unique columns including gsm and gse_ids.")
        rows = {}
        for row in reader:
            gsm = row["gsm"]
            if None in row or None in row.values() or not re.fullmatch(r"GSM\d+", gsm or ""):
                raise ValueError(f"{path} has an invalid sample record ending at line {reader.line_num}.")
            if gsm in rows:
                raise ValueError(f"{path} contains duplicate GSM accession {gsm}.")
            rows[gsm] = row
        return columns, rows


def write_sample_export(output, columns, rows):
    with TemporaryDirectory(dir=output.parent) as directory:
        staged = Path(directory) / "sample_export.tmp"
        with staged.open("w", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=columns)
            writer.writeheader()
            writer.writerows(rows.values())
        staged.replace(output)


def read_study_samples(database, studies):
    for gse in studies:
        row = database.execute("SELECT payload FROM study_metadata WHERE gse=?", (gse,)).fetchone()
        if row is not None and row[0] is not None:
            yield gse, json.loads(row[0])


def seq_type_study_texts(catalog=None, *, database=None):
    studies = {}
    if catalog is not None:
        _, rows = read_catalog_rows(catalog)
        studies.update((row["gse"].strip().upper(), (row.get("title", ""), row.get("geo_overall_design", "")))
                       for row in rows if row.get("gse"))
    if database is not None:
        for gse, title, design in database.execute("""
            SELECT study_design.gse, study_title.title, study_design.overall_design
            FROM study_design LEFT JOIN study_title USING (gse)
        """):
            saved_title, saved_design = studies.get(gse, ("", ""))
            studies[gse] = (title or saved_title, design or saved_design)
    return studies


def label_seq_types(rows, protocols, study_texts, *, selected=None):
    update = {gsm for gsm, row in rows.items()
              if selected is None or gsm in selected or row.get("seq_type") not in SEQ_TYPES}
    affected_studies = {gse for gsm in update for gse in GSE.findall(rows[gsm]["gse_ids"])}
    observed = defaultdict(set)
    unresolved = []
    for gsm, row in rows.items():
        gses = GSE.findall(row["gse_ids"])
        if gsm not in update and affected_studies.isdisjoint(gses):
            continue
        notes = [text for gse in gses for text in study_texts.get(gse, ()) if text]
        protocol = protocols.get(gsm, "")
        measured = classify_seq_type(row, protocol, notes, allow_fallback=False)
        if gsm in update:
            row["seq_type"] = measured
            if measured == UNKNOWN_SEQ and rna_seq_strategy(row) in RNA_SEQ_STRATEGIES:
                unresolved.append((row, protocol, gses, notes))
        if measured in (BULK_SEQ, SINGLE_CELL_SEQ):
            for gse in gses:
                observed[gse].add(measured)
    # Only sample evidence can rule out a fallback for other GSMs in its study.
    for row, protocol, gses, notes in unresolved:
        proposed = classify_seq_type(row, protocol, notes)
        if proposed != UNKNOWN_SEQ and all(observed[gse] <= {proposed} for gse in gses):
            row["seq_type"] = proposed


def resolve_geo_biosamples(database, links, memberships, annotations, pace):
    unlinked = {gsm for gsm in memberships if not annotations[gsm][0]}
    if not unlinked:
        return annotations, False
    studies = sorted({gse for gsm in unlinked for gse in memberships[gsm]})
    print(f"Checking GEO relations for {len(unlinked):,} GSMs.", flush=True)
    _, failed = cache_study_samples(database, studies, pace, require_relations=True)
    direct = defaultdict(set)
    for _, records in read_study_samples(database, studies):
        for gsm in unlinked.intersection(records):
            if accessions := geo_biosample_links(records[gsm]):
                direct[gsm].update(accessions)
    links.update(direct)
    if direct:
        annotations, lookup_failed = cached_biosamples(database, direct, pace)
        failed += lookup_failed
    return annotations, bool(failed)


def export_samples(database, studies, output, pace, *, merge=False, catalog=None):
    prepare_seq_type_cache(database)
    samples, queried = defaultdict(dict), defaultdict(set)
    for gse, records in read_study_samples(database, studies):
        for gsm, record in records.items():
            queried[gsm].add(gse)
            for key, values in record.items():
                samples[gsm].setdefault(key, {}).update(dict.fromkeys(values))
    if merge and not samples:
        return 0, False

    links = {gsm: geo_biosample_links(record) for gsm, record in samples.items()}
    annotations, failed = cached_biosamples(database, links, pace)
    if not failed:
        legacy_memberships = {gsm: queried[gsm] for gsm, record in samples.items() if "relation" not in record}
        annotations, failed = resolve_geo_biosamples(database, links, legacy_memberships, annotations, pace)

    membership_fields = ("gse_ids", "queried_gse_ids")
    columns = ["gsm", *membership_fields, *EXPORT_FIELDS, *BIOSAMPLE_FIELDS]
    with database:
        # Serialize writes to CSVs that share a checkpoint.
        database.execute("BEGIN IMMEDIATE")
        existing_columns, rows = read_sample_export(output) if merge else ([], {})
        columns = list(dict.fromkeys(existing_columns + columns))
        for gsm in sorted(samples, key=lambda accession: int(accession[3:])):
            record = {key: list(values) for key, values in samples[gsm].items()}
            reported = {gse for value in record.get("series_id", []) for gse in GSE.findall(value)}
            saved = rows.setdefault(gsm, {"gsm": gsm})
            if saved.get("condition"):
                old_ids = json.loads(saved.get("gse_ids") or "[]")
                saved["condition"] = update_sample_condition(saved, old_ids, set(old_ids) | reported | queried[gsm], {})
            for field, accessions in zip(membership_fields, (reported | queried[gsm], queried[gsm])):
                previous = json.loads(saved.get(field) or "[]")
                if not isinstance(previous, list) or any(
                    not isinstance(gse, str) or not GSE.fullmatch(gse) for gse in previous
                ):
                    raise ValueError(f"{output} has invalid {field} for {gsm}.")
                saved[field] = json.dumps(sorted(set(previous) | accessions))
            for field, keys in EXPORT_FIELDS.items():
                if not saved.get(field, "").strip():
                    saved[field] = field_values(record, keys)
            fill_biosample_fields(saved, annotations.get(gsm), links[gsm])
        if "seq_type" in existing_columns:
            protocols = dict(database.execute("SELECT gsm, protocol FROM sample_extract_protocol"))
            label_seq_types(rows, protocols, seq_type_study_texts(catalog, database=database), selected=samples)
        write_sample_export(output, columns, rows)
    return len(samples), failed


def backfill_biosamples(args, pace):
    output = args.output.resolve()
    _, rows = read_sample_export(output)
    if args.dry_run:
        print(f"Selected {len(rows):,} saved GEO samples.")
        return 0
    links = {gsm: biosample_accessions(row.get("biosample", "")) for gsm, row in rows.items()}
    checkpoint = output.with_suffix(".gse.checkpoint.sqlite")
    with closing(sqlite3.connect(checkpoint)) as db:
        annotations, failed = cached_biosamples(db, links, pace)
        if not failed:
            memberships = {gsm: GSE.findall(row["gse_ids"]) for gsm, row in rows.items() if not annotations[gsm][0]}
            annotations, failed = resolve_geo_biosamples(db, links, memberships, annotations, pace)
        with db:
            db.execute("BEGIN IMMEDIATE")
            columns, rows = read_sample_export(output)
            for gsm, row in rows.items():
                fill_biosample_fields(row, annotations.get(gsm), links.get(gsm, ()))
            write_sample_export(output, list(dict.fromkeys([*columns, *BIOSAMPLE_FIELDS])), rows)
    print(f"Saved {len(rows):,} GSMs to {output}. "
          f"{sum(bool(row.get('biosample')) for row in rows.values()):,} with SAMN accessions, "
          f"{sum(bool(row.get('biological_material')) for row in rows.values()):,} with biological material.")
    return int(failed)


def backfill_seq_types(args, pace):
    output = args.output.resolve()
    _, rows = read_sample_export(output)
    if args.dry_run:
        print(f"Selected {len(rows):,} saved GEO samples.")
        return 0
    checkpoint = output.with_suffix(".gse.checkpoint.sqlite")
    if args.catalog is not None and args.catalog.resolve() in {output, checkpoint}:
        raise ValueError("Choose an output path separate from the input catalog.")
    with closing(sqlite3.connect(checkpoint)) as database:
        if args.catalog is not None:
            read_catalog_rows(args.catalog)
        _, failed = cache_sample_protocols(database, rows, pace)
        if failed:
            print("Repeat the command to resume the extraction protocol lookups.", file=sys.stderr)
            return 1
        with database:
            database.execute("BEGIN IMMEDIATE")
            columns, rows = read_sample_export(output)
            protocols = dict(database.execute("SELECT gsm, protocol FROM sample_extract_protocol"))
            study_texts = seq_type_study_texts(args.catalog, database=database)
            label_seq_types(rows, protocols, study_texts)
            write_sample_export(output, list(dict.fromkeys([*columns, "seq_type"])), rows)
    counts = Counter(row["seq_type"] for row in rows.values())
    print(f"Saved {len(rows):,} GSMs to {output}.")
    for seq_type in SEQ_TYPES:
        print(f"  {seq_type} {counts[seq_type]:,}")
    return 0


def sample_request_pacer():
    """Share one NCBI start-rate budget across all searches in this process."""
    return ncbi_pace


def cache_study_samples(db, studies, pace, *, limit=None, require_relations=False):
    db.execute("""CREATE TABLE IF NOT EXISTS study_metadata (
        gse TEXT PRIMARY KEY, payload TEXT, error TEXT
    )""")
    prepare_seq_type_cache(db)
    if require_relations:
        complete = {gse for gse, records in read_study_samples(db, studies)
                    if all("relation" in record for record in records.values())}
    else:
        complete = {gse for gse, in db.execute("SELECT gse FROM study_metadata WHERE payload IS NOT NULL")}
    pending = [gse for gse in studies if gse not in complete][:limit]
    print(f"Fetching {len(pending):,} series.", flush=True)
    failed = 0
    with ThreadPoolExecutor(max_workers=4) as pool:
        futures = {pool.submit(fetch_study, gse, pace): gse for gse in pending}
        for i, future in enumerate(as_completed(futures), 1):
            gse = futures[future]
            try:
                records, (title, design) = future.result()
                payload, error = json.dumps(records, ensure_ascii=False), None
                complete.add(gse)
            except (OSError, HTTPException, ValueError) as exc:
                payload, error = None, str(exc)
                failed += 1
                print(f"{gse}: {error}", flush=True)
            with db:
                db.execute("""INSERT INTO study_metadata (gse,payload,error) VALUES (?,?,?)
                    ON CONFLICT(gse) DO UPDATE SET payload=excluded.payload, error=excluded.error
                    WHERE excluded.payload IS NOT NULL OR study_metadata.payload IS NULL
                """, (gse, payload, error))
                if payload is not None:
                    db.execute("INSERT OR REPLACE INTO study_design VALUES (?, ?)", (gse, design))
                    db.execute("INSERT OR REPLACE INTO study_title VALUES (?, ?)", (gse, title))
                    db.executemany("""INSERT INTO sample_extract_protocol VALUES (?, ?)
                        ON CONFLICT(gsm) DO UPDATE SET protocol=excluded.protocol
                        WHERE excluded.protocol <> '' OR sample_extract_protocol.protocol = ''
                    """, ((gsm, field_values(record, EXTRACT_PROTOCOLS)) for gsm, record in records.items()
                          if rna_seq_strategy({"library_strategy": field_values(record, ("library_strategy",))})
                          in RNA_SEQ_STRATEGIES))
            if i % 25 == 0 or i == len(pending):
                print(f"Processed {i:,}/{len(pending):,} requested series.", flush=True)
    completed = len(complete.intersection(studies))
    print(f"Completed {completed:,}/{len(studies):,} series.")
    return completed, failed


def export_study_samples(args, pace):
    accessions = read_catalog(args.catalog) if args.catalog is not None else args.gse
    studies = list(dict.fromkeys(accession.strip().upper() for accession in accessions))
    if not studies or any(not GSE.fullmatch(gse) for gse in studies):
        raise ValueError("Provide one or more valid GSE accessions, such as GSE350441.")
    print(f"Selected {len(studies):,} GEO studies.", flush=True)
    if args.dry_run:
        return 0
    output = (args.output or DEFAULT_SAMPLE_OUTPUT).resolve()
    if args.merge and not output.is_file():
        raise ValueError(f"--merge requires an existing sample CSV at {output}.")
    checkpoint = output.with_suffix(".gse.checkpoint.sqlite")
    if args.catalog is not None and args.catalog.resolve() in {output, checkpoint}:
        raise ValueError("Choose an output path separate from the input catalog.")
    output.parent.mkdir(parents=True, exist_ok=True)

    print(f"Checkpoint: {checkpoint}", flush=True)
    with closing(sqlite3.connect(checkpoint)) as db:
        completed, failed = cache_study_samples(db, studies, pace, limit=args.limit)
        if completed:
            exported, lookup_failed = export_samples(db, studies, output, pace, merge=args.merge, catalog=args.catalog)
            failed += lookup_failed
            if args.merge:
                print(f"Merged {exported:,} unique GSMs into {output}")
            else:
                print(f"Saved {exported:,} unique GSMs to {output}")
    return int(failed > 0)


def run_files(args, parser):
    if args.classify_csv:
        if args.accession or args.series_only:
            parser.error('--classify-csv reads all accessions and includes sample metadata')
        try:
            cache = load_count_sample_cache(args.sample_cache) if args.sample_cache else None
            if args.screen_limit is not None and args.screen_limit < 1:
                parser.error('--screen-limit must be positive')
            if args.series_first and cache is None:
                parser.error('--series-first requires --sample-cache')
            return classify_csv(args.classify_csv, args.output, refresh_evidence=args.refresh_evidence,
                                refresh_all=args.refresh_all, sample_cache=cache, screen_limit=args.screen_limit,
                                series_first=args.series_first, skip_failed=args.skip_failed)
        except (OSError, ValueError) as exc:
            print(f'CSV screening failed: {exc}', file=sys.stderr)
            return 1
    if args.refresh_evidence or args.refresh_all or args.sample_cache or args.screen_limit is not None or args.series_first or args.skip_failed:
        parser.error('Count screening options require --classify-csv')
    if not args.accession:
        parser.error('Provide a GEO accession or --classify-csv')
    accession = args.accession.strip().upper()
    if not re.fullmatch(r'GSE\d+', accession):
        parser.error('Accession must be a GSE followed by digits')
    if args.classify_counts:
        if args.series_only or args.output:
            parser.error('--classify-counts uses sample metadata and prints the result')
        try:
            print(json.dumps({'gse': accession, **classify_counts(accession)}, indent=2))
        except (OSError, ValueError) as exc:
            print(f'GEO lookup failed: {exc}', file=sys.stderr)
            return 1
        return 0
    try:
        metadata = geo_metadata(accession, args.series_only)
        entries, relations = extract_files(metadata, accession)
    except (ValueError, HTTPError, URLError, TimeoutError) as exc:
        print(f'GEO lookup failed: {exc}', file=sys.stderr)
        return 1
    matrix_error = None
    try:
        matrices = series_matrices(accession)
    except (ValueError, HTTPError, URLError, TimeoutError, OSError) as exc:
        matrices = []
        matrix_error = exc
    print(f'{accession}: {len(entries)} supplementary file links (series' + (' only' if args.series_only else ' and samples') + ')')
    for i, e in enumerate(entries, 1):
        print(f"{i}. [{e['level']} {e['accession']}] {e['filename']}" + (' [possible count file]' if e['count_candidate'] else '') + (' [unsupported link]' if e['issue'] else ''))
        print(f"   {e['url']}")
    print(f'\n{accession}: {len(matrices)} series matrix file(s)')
    for e in matrices:
        print(f"  [series matrix {e['accession']}] {e['filename']}")
        print(f"   {e['url']}")
    if matrix_error:
        print(f'  Could not check series matrix directory: {matrix_error}', file=sys.stderr)
    elif not matrices:
        print('  No series matrix files found.')
    if relations:
        print('\nRelated records (raw reads may be in SRA):')
        for relation in relations:
            print('  ' + relation)
    if not args.download_counts and not args.download_all:
        print('\nListing only. Use --download-counts or --download-all to download.')
        return 1 if matrix_error else 0
    selected = [e for e in entries if args.download_all or e['count_candidate']]
    if args.download_all:
        selected += matrices
    if not selected:
        print('\nNo matching files found. Check the complete listing and GEO record.')
        return 1 if matrix_error else 0
    root = args.output if args.output else DEFAULT_COUNT_FILES / accession
    failures = 0
    for entry in selected:
        try:
            print(f"Downloading {entry['filename']} ...", flush=True)
            saved = download_file(entry, root)
            print(f'  Saved: {saved}')
        except (ValueError, OSError, HTTPError, URLError, TimeoutError) as exc:
            failures += 1
            print(f'  Failed: {exc}', file=sys.stderr)
    print(f'\nSelected {len(selected)} files; failures: {failures}')
    print('Inspect the data format before analysis; count-like names can refer to normalized data.')
    return 1 if failures or matrix_error else 0


def run_samples(args, parser):
    if args.biosample_only or args.seq_type_only:
        if args.output is None:
            parser.error('Specify the existing sample CSV with --output for a backfill.')
        if args.biosample_only and (args.gse or args.catalog is not None or args.merge or args.limit is not None):
            parser.error("--biosample-only reads the saved CSV and takes only --output or --dry-run.")
        if args.seq_type_only and (args.gse or args.merge or args.limit is not None):
            parser.error("--seq-type-only reads the saved CSV and takes --catalog, --output, and --dry-run.")
    elif bool(args.gse) == (args.catalog is not None):
        parser.error("Provide GSE accessions, --catalog, --biosample-only, or --seq-type-only.")
    if args.limit is not None and args.limit < 1:
        parser.error("--limit must be positive")
    try:
        pace = sample_request_pacer()
        if args.seq_type_only:
            return backfill_seq_types(args, pace)
        if args.biosample_only:
            return backfill_biosamples(args, pace)
        return export_study_samples(args, pace)
    except (OSError, ValueError, csv.Error, sqlite3.Error) as exc:
        parser.exit(1, f"{exc}\n")


# Study catalog search and enrichment

DEFAULT_SEARCH_CONFIG = Path(__file__).resolve().with_name('geo_search.yaml')
DEFAULT_CATALOG = Path('crc_geo_search_results.csv')
DEFAULT_ENRICHMENT_INPUT = Path('pephub_colorectal_extended.csv')
DEFAULT_ENRICHMENT_OUTPUT = Path('pephub_colorectal_geo_types.csv')
FIELDS = ['gse', 'title', 'geo_release_status', 'sample_count', 'geo_experiment_type', 'geo_overall_design', 'geo_species',
          'seq_type', 'contain_treatment', 'treatment_type', 'contain_cell_lines', 'sample_types', 'same_condition',
          'conditions', 'n_of_conditions', 'condition_status', 'condition_review_reason',
          'technical_replicates', 'biological_replicates', 'study_category']
RETIRED_STUDY_FIELDS = frozenset({'sample_condition', 'biological_condition', 'subcategories'})
LLM_ANNOTATION_FIELDS = ('same_condition', 'conditions', 'n_of_conditions', 'condition_status', 'condition_review_reason', 'sample_types', 'seq_type',
                         'contain_treatment', 'treatment_type',
                         'technical_replicates', 'biological_replicates', 'study_category')


GEO_LIBRARY_SOURCES = (
    'GENOMIC', 'GENOMIC SINGLE CELL', 'TRANSCRIPTOMIC', 'TRANSCRIPTOMIC SINGLE CELL',
    'METAGENOMIC', 'METATRANSCRIPTOMIC', 'SYNTHETIC', 'VIRAL RNA', 'OTHER',
)
# The GEO submission vocabulary, grouped by biological application. These are
# selectors for reported GSM library strategies, not inferred assay labels.
GEO_LIBRARY_STRATEGY_GROUPS = {
    'Transcriptomics': {
        'Conventional RNA-seq': ('RNA-Seq', 'ssRNA-Seq'),
        'Single-cell and single-nucleus': ('scRNA-seq', 'snRNA-Seq'),
        'Spatial transcriptomics': ('Spatial Transcriptomics',),
        'Non-coding RNA': ('miRNA-Seq', 'ncRNA-Seq', 'smallRNA-Seq'),
        'Nascent transcription': ('BRU-Seq', 'GRO-Seq', 'PRO-Seq'),
        'Transcript-end profiling': ('RNA-Seq (CAGE)', 'RNA-Seq (RACE)'),
    },
    'Epigenomics & chromatin': {
        'Chromatin accessibility and nucleosome organization': ('ATAC-seq', 'scATAC-seq', 'DNase-Hypersensitivity', 'FAIRE-seq', 'MNase-Seq'),
        'Chromatin and protein–DNA profiling': ('ChIP-Seq', 'ChEC-seq', 'CUT&Run', 'CUT&Tag', 'DamID-Seq'),
        'DNA methylation': ('Bisulfite-Seq', 'Bisulfite-Seq (reduced representation)', 'EM-seq', 'MBD-Seq', 'MeDIP-Seq', 'MRE-Seq'),
        '3D genome organization': ('Hi-C', 'HiChIP', '4C-Seq', 'Capture-C', 'ChIA-PET'),
    },
    'RNA regulation & translation': {
        'Epitranscriptomics': ('MeRIP-Seq', 'RNAmethylation'),
        'RNA-associated molecular interactions': ('RIP-Seq', 'iCLIP', 'ChIRP-seq'),
        'Translatomics': ('Ribo-Seq',),
    },
    'Multiomics': {
        'Transcriptomics + proteomics': ('CITE-seq',),
    },
    'Immune repertoire profiling': {
        'B-cell and T-cell receptors': ('BCR-Seq', 'TCR-Seq'),
    },
    'Functional genomics': {
        'Genetic screens': ('CRISPR Screen', 'Tn-Seq'),
    },
    'Microbiome': {
        'Microbial community profiling': ('16S rRNA-seq',),
    },
    'Molecular selection': {
        'Molecular binding and selection': ('SELEX',),
    },
    'Other': {
        'Unclassified strategies': ('OTHER',),
    },
}
GEO_REPORTED_STRATEGIES = tuple(
    strategy
    for groups in GEO_LIBRARY_STRATEGY_GROUPS.values()
    for strategies in groups.values()
    for strategy in strategies
)
LIBRARY_FILTER_FIELDS = ('library_source', 'library_strategy')


def library_strategy_selectors():
    """Resolve major categories, subcategories and exact GEO strategy names."""
    selectors = {}
    for category, groups in GEO_LIBRARY_STRATEGY_GROUPS.items():
        selectors[normalize_seq_text(category)] = tuple(strategy for values in groups.values() for strategy in values)
        for group, strategies in groups.items():
            selectors[normalize_seq_text(group)] = strategies
            for strategy in strategies:
                selectors[normalize_seq_text(strategy)] = (strategy,)
    return selectors


def resolve_library_filter(path, field, value):
    """Validate one optional YAML selector and expand it to native GSM values."""
    if value is None:
        return []
    values = [value] if isinstance(value, str) else value
    if not isinstance(values, list) or any(
            not isinstance(item, str) or not item.strip() or re.search(r'["\x00-\x1f\x7f]', item)
            for item in values):
        raise ValueError(f'{path}: {field} must be a nonempty string, a list of nonempty strings, or null.')
    selectors = ({normalize_seq_text(source): (source,) for source in GEO_LIBRARY_SOURCES}
                 if field == 'library_source' else library_strategy_selectors())
    resolved = []
    for item in values:
        matches = selectors.get(normalize_seq_text(item))
        if matches is None:
            raise ValueError(f'{path}: unknown {field} selector {item!r}. '
                             'Use a documented GEO library value or, for library_strategy, a category or subcategory.')
        resolved.extend(matches)
    return list(dict.fromkeys(resolved))


def load_search_config(path):
    try:
        import yaml
    except ImportError as exc:
        raise ValueError(
            'YAML discovery settings require PyYAML. From SiftGeo, run '
            'python -m pip install -r requirements.txt'
        ) from exc

    with path.open(encoding='utf-8-sig') as stream:
        try:
            config = yaml.safe_load(stream)
        except yaml.YAMLError as exc:
            raise ValueError(f'Invalid YAML in {path}: {exc}') from exc
    return validate_search_config(config, path)


def validate_search_config(config, path='Search configuration'):
    """Validate and resolve a discovery configuration without reading a file."""
    required = {'species', 'assay', 'search_terms'}
    optional = set(SearchSpec.model_fields) - required
    if not isinstance(config, dict) or not required <= config.keys() or config.keys() - required - optional:
        raise ValueError(f'{path} must define species, assay, and search_terms; optional fields are '
                         'library_source, library_strategy, limit, mode, library_policy and policy_version.')

    terms = config['search_terms']
    if not isinstance(terms, list) or not terms:
        raise ValueError(f'{path}: search_terms must be a nonempty list.')
    for name, values in (('species', [config['species']]), ('assay', [config['assay']]),
                         ('search_terms', terms)):
        if any(not isinstance(value, str) or not value.strip() or re.search(r'["\x00-\x1f\x7f]', value)
               for value in values):
            raise ValueError(f'{path}: {name} must contain nonempty text without double quotes or control characters.')
    validated = {
        'species': config['species'].strip(),
        'assay': config['assay'].strip(),
        'search_terms': [term.strip() for term in terms],
    }
    for field in LIBRARY_FILTER_FIELDS:
        if resolved := resolve_library_filter(path, field, config.get(field)):
            validated[field] = resolved
    for name in ('mode', 'limit', 'library_policy', 'policy_version'):
        if name in config:
            validated[name] = config[name]
    return SearchSpec.model_validate(validated).model_dump(exclude_defaults=False, exclude_unset=False)


def build_search_query(config):
    # GEO DataSets does not expose the GSM library fields as Entrez filters.
    # Apply them to the retrieved GSM metadata in screen_study instead.
    terms = ' OR '.join(f'"{term}"' for term in config['search_terms'])
    return (
        f'GSE[Entry Type] AND "{config["species"]}"[Organism] '
        f'AND "{config["assay"]}"[DataSet Type] AND ({terms})'
    )


def read_catalog_rows(path):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames or 'gse' not in reader.fieldnames:
            raise ValueError(f'{path} must have a gse column')
        return reader.fieldnames, list(reader)


def fetch_geo_series(gse, *, before_request=None):
    """Fetch a validated GEO series in brief SOFT format."""
    if not GSE.fullmatch(gse.upper()):
        raise ValueError(f'Invalid GSE accession: {gse!r}')
    return geo_metadata(gse, series_only=True, timeout=60, before_request=before_request)


def series_values(record, field):
    return [value.strip() for value in re.findall(
        rf'^!Series_{field}[ \t]*=[ \t]*(.*)$', record, re.I | re.M
    ) if value.strip()]


def request_entrez(endpoint, params, read, *, before_request=None, post=False):
    return entrez_client().request(endpoint, params, read, before_request=before_request, post=post)


def entrez_json(endpoint, *, before_request=None, post=False, **params):
    result = request_entrez(endpoint, {'db': 'gds', 'retmode': 'json', **params}, json.load,
                            before_request=before_request, post=post)
    if result.get('error') or result.get('ERROR'):
        raise ValueError(f'NCBI {endpoint} returned {result.get("error") or result["ERROR"]}')
    return result


SEARCH_TOTAL = ContextVar("geo_total", default=None)


def search_accessions(query):
    """Page through a single GEO search, resolving each hit to a GSE accession."""
    search = entrez_json('esearch', term=query, retmax=0, usehistory='y')['esearchresult']
    if search.get('errorlist'):
        raise ValueError(f'GEO query contains unrecognized terms: {search["errorlist"]}')
    total = int(search['count'])
    SEARCH_TOTAL.set(total)
    print(f'GEO search matched {total} series before excluding saved accessions.', flush=True)
    for start in range(0, total, 200):
        result = entrez_json(
            'esummary', query_key=search['querykey'], WebEnv=search['webenv'],
            retstart=start, retmax=200,
        )['result']
        uids = result['uids']
        if len(uids) != min(200, total - start):
            raise ValueError(f'GEO returned an incomplete search page at offset {start}')
        for uid in uids:
            accession = result[uid].get('accession', '').upper()
            if not re.fullmatch(r'GSE\d+', accession):
                raise ValueError(f'GEO search did not return a series accession for UID {uid}')
            yield accession


def fetch_series_summaries(accessions):
    summaries = {}
    pace = sample_request_pacer()
    accessions = sorted(accessions)
    for start in range(0, len(accessions), 100):
        batch = set(accessions[start:start + 100])
        # Entrez GEO Series UIDs use the Series number in the 200-million range.
        ids = ','.join(str(200_000_000 + int(gse[3:])) for gse in sorted(batch))
        result = entrez_json('esummary', id=ids, before_request=pace)['result']
        for uid in result['uids']:
            record = result[uid]
            accession = record.get('accession', '').upper()
            summary = record.get('summary')
            if accession in batch and isinstance(summary, str):
                summaries[accession] = summary

    for accession in sorted(set(accessions) - summaries.keys()):
        try:
            record = fetch_geo_series(accession, before_request=pace)
        except ValueError as exc:
            print(f'{accession}: GEO Summary unavailable. {exc}', file=sys.stderr)
        else:
            summaries[accession] = '\n'.join(series_values(record, 'summary'))
    print(f'Checked GEO Summary for {len(summaries):,}/{len(accessions):,} studies.', flush=True)
    return summaries


CAGE_SEQ = 'CAGE'
CATALOG_RNA_ASSAY = re.compile(
    r"\b(?:"
    r"(?P<hits_clip_seq>hits\s*clip(?:\s*seq(?:uencing)?)?)"
    r"|(?P<iclip_seq>iclip(?:\s*seq(?:uencing)?)?)"
    r"|(?P<clip_seq>clip\s*seq(?:uencing)?)"
    r"|(?P<chro_seq>chro\s*seq(?:uencing)?)"
    r"|(?P<gro_seq>gro\s*seq(?:uencing)?|global (?:nuclear )?run on seq(?:uencing)?)"
    rf"|(?P<{CAGE_SEQ}>cap analysis of gene expression|cage\s*seq(?:uencing)?|cage librar(?:y|ies))"
    rf"|(?P<ribo_seq>{RIBO_SEQ_TERMS})"
    r"|(?P<merip_seq>me\s*rip\s*seq(?:uencing)?)"
    r"|(?P<rip_seq>rip\s*seq(?:uencing)?|rna immunoprecipitation sequencing)"
    r"|(?P<single_nucleus_rna_seq>sn\s*rna\s*seq(?:uencing)?|single nucle(?:us|i|ar) "
    r"(?:rna\s*seq(?:uencing)?|transcriptom\w*))"
    rf"|(?P<spatial_transcriptomics>{SPATIAL_RNA_TERMS})"
    r"|(?P<mirna_seq>(?:mirna|micro\s*rna)\s*seq(?:uencing)?\b(?:\s*\(rna\s*seq(?:uencing)?\))?)"
    r"|(?P<pseudouridine_seq>(?:pseudouridine|pseudouridylation|\u03c8)\s*(?:modification\s+)?seq(?:uencing)?)"
    r"|(?P<small_rna_seq>small rna\s*seq(?:uencing)?)"
    r"|(?P<quant_seq>quant\s*seq(?:uencing)?\b(?:\s*\(rna\s*seq(?:uencing)?\))?)"
    r"|(?P<slam_seq>slam\s*seq(?:uencing)?)"
    r")(?!\w)"
)
CATALOG_RNA_SEQ = re.compile(r"\bm?rna(?: \([^()]*\))?\s*seq(?:uenc?ing)?\b")
CATALOG_BULK_TITLE = re.compile(r"[\[(]\s*(?:m?rna\s*seq(?:uencing)?|mrna|[^\[\]()]*(?:\bbulk rna))\s*[\])]")
MIXED_SPATIAL_RNA = re.compile(r"\b(?:single cell and spatial|spatial and single cell)\b")
NCOUNTER_SEQ = 'bulk_rna_seq(nCounter)'
CATALOG_BULK_SEQ = 'rna_seq_bulk'
MULTIOMICS_SEQ = 'multiomics'
MULTIOMICS_ASSAY = re.compile(
    r"\b(?:(?:ex|ec|in)?cite\s*seq(?:uencing)?|cellular indexing of transcriptomes and epitopes)\b"
)
PROTEIN_FEATURES = re.compile(r"\b(?:adts?|antibody derived tags?|(?:surface )?protein (?:expression|profiling|counts?))\b")
NCOUNTER_METHOD = re.compile(r"\b(?:ncounter|reporter code counts?|rcc files?)\b")
CATALOG_LIBRARY_TYPES = {
    'amplicon': 'amplicon_seq',
    'ampliconsequencing': 'amplicon_seq',
    'mirnaseq': 'mirna_seq',
    'ncrnaseq': 'ncrna_seq',
    'ssrnaseq': 'ssrna_seq',
    'ripseq': 'rip_seq',
    'groseq': 'gro_seq',
    'hic': 'hi_c',
}
LONG_READ_RNA_SEQ = 'long_read_rna_seq'
ADDITIONAL_STUDY_ASSAYS = re.compile(
    r"\b(?:(?P<disome_seq>disome\s*seq(?:uencing)?)"
    r"|(?P<polysome_seq>polysome\s*seq(?:uencing)?)"
    rf"|(?P<{LONG_READ_RNA_SEQ}>(?:ont|(?:oxford )?nanopore) long read seq(?:uencing)?"
    r"|long read rna\s*seq(?:uencing)?)"
    r"|(?P<whole_exome_seq>whole exome\s*seq(?:uencing)?)"
    r"|(?P<merip_seq>m6a\s*seq(?:uencing)?))\b"
)


def has_ncounter_evidence(text):
    return bool(
        NCOUNTER_METHOD.search(text)
        or (re.search(r'\bnano\s*string\b', text) and re.search(r'\bnsolver\b', text))
    )


def catalog_text_seq_type(text):
    if not text or DESIGN_REFERENCE.search(text) or MIXED_SPATIAL_RNA.search(text):
        return UNKNOWN_SEQ
    if MULTIOMICS_ASSAY.search(text):
        return MULTIOMICS_SEQ
    if has_ncounter_evidence(text) and not re.search(r'\bcompanion (?:study|studies|samples?|datasets?)\b', text):
        if not any(pattern.search(text) for pattern in (
            CATALOG_RNA_SEQ, CATALOG_RNA_ASSAY, SINGLE_CELL_RNA, BULK_RNA, OTHER_RNA_METHOD,
        )):
            return NCOUNTER_SEQ
    named_assays = {match.lastgroup for match in CATALOG_RNA_ASSAY.finditer(text)}
    if named_assays:
        # Ignore generic RNA-seq words within the name of the matched assay.
        remaining_text = CATALOG_RNA_ASSAY.sub(' ', text)
        generic_rna_text = remaining_text
        if named_assays == {'mirna_seq'}:
            # A structured conclusion can refer to the methods' miRNA assay as RNA-seq.
            before_conclusion = re.split(r'\bconclusions?\s*:', text, maxsplit=1)[0]
            if CATALOG_RNA_ASSAY.search(before_conclusion):
                generic_rna_text = CATALOG_RNA_ASSAY.sub(' ', before_conclusion)
        if len(named_assays) == 1 and not CATALOG_RNA_SEQ.search(generic_rna_text) and not any(
            pattern.search(remaining_text) for pattern in (
                SINGLE_CELL_RNA, BULK_RNA, MIXED_RNA_METHODS, OTHER_FOOTPRINTING_ASSAY, POLYSOME_PROFILING,
            )
        ):
            return named_assays.pop()
        return UNKNOWN_SEQ
    assay = study_seq_type((text,))
    return CATALOG_BULK_SEQ if assay == BULK_SEQ else assay


CATALOG_BULK_BLOCKERS = (
    SINGLE_CELL_RNA, BULK_RNA, OTHER_RNA_METHOD, RIBO_SEQ_METHOD, OTHER_FOOTPRINTING_ASSAY,
    MIXED_RNA_METHODS, BULK_DEFAULT_BLOCKER, SINGLE_CELL_LIBRARY, CELL_COUNTS,
    CELL_RESOLVED_CONTEXT, CATALOG_RNA_ASSAY, MULTIOMICS_ASSAY,
)


def catalog_bulk_default(texts, *, sample_seq_type=UNKNOWN_SEQ):
    return (
        any(CATALOG_RNA_SEQ.search(text) and not DESIGN_REFERENCE.search(text) for text in texts)
        and (sample_seq_type == CATALOG_BULK_SEQ or not any(POLYSOME_PROFILING.search(text) for text in texts))
        and not any(pattern.search(text) for text in texts for pattern in CATALOG_BULK_BLOCKERS)
    )


def catalog_title_seq_type(raw_title):
    title = normalize_seq_text(raw_title)
    assay = catalog_text_seq_type(title)
    if assay != UNKNOWN_SEQ:
        return assay
    if CATALOG_BULK_TITLE.search(title):
        # A bracketed method label can identify the specific GEO subseries.
        if catalog_bulk_default((CATALOG_BULK_TITLE.sub('rna seq', title),)):
            return CATALOG_BULK_SEQ
    return catalog_suffix_seq_type(raw_title, title)


SEQ_ASSAY_NAME = re.compile(
    r"(?<![a-z0-9])(?P<name>[a-z0-9]+(?:-[a-z0-9]+)*?)[-\u2010-\u2015]\s*seq\b",
    re.I,
)
GENERIC_SEQ_NAMES = {
    'rna', 'mrna', 'dna', 'cdna', 'transcriptome', 'genome',
    'next', 'nova', 'hi', 'mi', 'i', 'mini',
}


def catalog_suffix_seq_type(raw_text, text):
    if DESIGN_REFERENCE.search(text) or MIXED_SPATIAL_RNA.search(text):
        return UNKNOWN_SEQ
    if any(pattern.search(text) for pattern in (
        CATALOG_RNA_SEQ, CATALOG_RNA_ASSAY, SINGLE_CELL_RNA, BULK_RNA, MULTIOMICS_ASSAY,
    )):
        return UNKNOWN_SEQ
    names = {
        name.replace('-', '_') for match in SEQ_ASSAY_NAME.finditer(raw_text)
        if (name := match['name'].casefold()).rsplit('-', 1)[-1] not in GENERIC_SEQ_NAMES
        and any(char.isalpha() for char in name)
    }
    return f'{names.pop()}_seq' if len(names) == 1 else UNKNOWN_SEQ


SUMMARY_EXTERNAL_DATA = re.compile(
    r"\b(?:external(?:ly (?:generated|sourced))?|previously published|companion)\s+"
    r"(?:[\w-]+\s+){0,6}(?:data(?:sets?)?|stud(?:y|ies)|cohorts?|atlas(?:es)?|(?:sub)?series)\b"
    r"|\bother (?:patient )?cohorts?\b",
    re.I,
)
SUMMARY_GEO_ACCESSION = re.compile(r"\bGSE\d+\b", re.I)
SUMMARY_REFERENCE_CLAUSE = re.compile(
    r"\b(?:using|alongside|against|compared (?:with|to|against)|"
    r"(?:and|while) (?:we )?(?:used|downloaded|retrieved|compared|integrated|analy[sz]ed))\b",
    re.I,
)
SUMMARY_BROAD_COHORT_ANALYSIS = re.compile(r"\bacross (?:multiple|several|different) (?:cancer types|(?:patient )?cohorts)\b")
SUMMARY_NEW_RNA_SEQ = re.compile(
    rf"\b(?:new(?:,?\s+unpublished)?|unpublished|newly (?:generated|sequenced))\s+{CATALOG_RNA_SEQ.pattern}"
)


def without_external_summary_references(summary, accession, *, sample_seq_type=UNKNOWN_SEQ):
    summary = summary or ''
    has_new_bulk_libraries = (
        sample_seq_type == CATALOG_BULK_SEQ and SUMMARY_NEW_RNA_SEQ.search(normalize_seq_text(summary))
    )
    kept = []
    for sentence in re.split(r'(?<=[.!?;])\s+', summary):
        if has_new_bulk_libraries:
            normalized = normalize_seq_text(sentence)
            if (SUMMARY_BROAD_COHORT_ANALYSIS.search(normalized) and not SUMMARY_NEW_RNA_SEQ.search(normalized)
                    and (MIXED_RNA_METHODS.search(normalized)
                         or (SINGLE_CELL_RNA.search(normalized) and BULK_RNA.search(normalized)))):
                # The separately described RNA-seq cohort agrees with the linked libraries.
                continue
        reference_starts = [match.start() for match in SUMMARY_EXTERNAL_DATA.finditer(sentence)]
        reference_starts.extend(
            match.start() for match in SUMMARY_GEO_ACCESSION.finditer(sentence)
            if accession and match[0].upper() != accession
        )
        if reference_starts:
            # Keep the study's own assay if the reference is in a following clause.
            reference_start = min(reference_starts)
            clause_start = max(
                (match.start() for match in SUMMARY_REFERENCE_CLAUSE.finditer(sentence, 0, reference_start)),
                default=0,
            )
            sentence = sentence[:clause_start].rstrip(' ,;')
        if sentence:
            kept.append(sentence)
    return ' '.join(kept)


CELL_LINE_FIELDS = {'cell line', 'cellline', 'cell line name'}
CELL_LINE_SAMPLE_LABELS = CELL_LINE_FIELDS | {'cell type', 'sample type', 'source', 'disease state'}
CELL_LINE_MENTION = re.compile(r'\b(?:cell lines?|immortali[sz]ed (?:\w+ ){0,3}(?:cells?|cultures?))\b')
CELL_LINE_NAME = re.compile(
    r'\b(?:hct\s*(?:116|15|8)|ht\s*(?:29|55|115)|sw\s*(?:48|480|620|837|948|1116|1463)|'
    r'dld\s*1|colo\s*(?:205|320(?:dm|hsr)?|678)|caco\s*2|ls\s*(?:174t|180|513|1034)|'
    r'rko|lovo|widr|t84|difi|gp5d|lim\s*\d+|ncm\s*460|fhc|ccd\s*841(?:\s*con)?|'
    r'hca\s*7|hcp\s*1|mcf\s*7|hek\s*293t?|hek293ft|hela|a549|thp\s*1|cal\s*51|mc\s*38|ct\s*26)\b'
)
CELL_LINE_IDENTIFIER = re.compile(r'\b[a-z][a-z0-9]*\d+[a-z0-9]*\b')
OTHER_SAMPLE_MODEL = re.compile(
    r'\b(?:organoids?|pdxos?\d*|pdos?\d*|[cp]dx\d*|xenografts?|primary (?:cells?|cultures?)|'
    r'biops(?:y|ies)|surgical specimens?|resected (?:tumou?rs?|tissues?))\b'
)
CELL_LINE_NEGATION = re.compile(r'\b(?:no|without|did not (?:use|include)) (?:established )?cell lines?\b')
MIXED_CELL_LINE_MATERIAL = re.compile(
    r'\bcell lines?(?:,| and\b| alongside\b)|\b(?:and|alongside) (?:\w+ ){0,4}cell lines?\b'
)
PROFILED_SAMPLE_CONTEXT = re.compile(
    r'\b(?:rna\s*seq(?:uencing)?|transcriptom\w*|gene expression|microarray|sequenc\w*|'
    r'(?:samples?|libraries|data(?:set)?) (?:from|of|included?|consisted of))\b'
)


def cell_line_in_text(text, *, require_profiling=False):
    for statement in re.split(r'(?<=[.!?])\s+|[\n;]+', text or ''):
        statement = normalize_seq_text(statement)
        if CELL_LINE_NEGATION.search(statement):
            continue
        if OTHER_SAMPLE_MODEL.search(statement) and not MIXED_CELL_LINE_MATERIAL.search(statement):
            continue
        if require_profiling and not PROFILED_SAMPLE_CONTEXT.search(statement):
            continue
        if CELL_LINE_NAME.search(statement) or CELL_LINE_MENTION.search(statement):
            return True
    return False


def sample_has_cell_line(sample):
    labels = [sample.get(field) or '' for field in ('title', 'source_name', 'biological_material')]
    characteristics = sample.get('characteristics') or ''
    # GEO sometimes puts tissue and organoid names in the cell-line field.
    if any(OTHER_SAMPLE_MODEL.search(normalize_seq_text(text)) for text in (*labels, characteristics)):
        return False
    for entry in re.split(r'\n|[,;](?=\s*[\w /_-]+:)', characteristics):
        key, sep, value = entry.partition(':')
        name = normalize_seq_text(key)
        if sep and name in CELL_LINE_FIELDS and CELL_LINE_IDENTIFIER.search(normalize_seq_text(value)):
            return True
        if sep and name in CELL_LINE_SAMPLE_LABELS:
            labels.append(value)
    return any(cell_line_in_text(label) for label in labels)


def study_has_cell_lines(row, *, summary=''):
    return (cell_line_in_text(row.get('title'))
            or cell_line_in_text(row.get('geo_overall_design'), require_profiling=True)
            or cell_line_in_text(without_external_summary_references(summary, row.get('gse')),
                                 require_profiling=True))


STUDY_FLAGS = {'contain_cell_lines': (study_has_cell_lines, lambda samples: any(map(sample_has_cell_line, samples)))}


SPECIMEN_FIELDS = {
    'tissue', 'tissue type', 'tissue status', 'sample type', 'sample status', 'sample group', 'cell type', 'material',
    'site', 'sample site', 'sampling site', 'organ', 'lesion type', 'metastasis', 'group', 'cancer',
}
ADJACENT_SPECIMEN = re.compile(
    rf'\b(?:(?:adjacent|matched|paired|corresponding) (?:\w+ ){{0,2}}{NON_TUMOR_STATUS}'
    r'|normal (?:adjacent|counterpart)|matched adjacent (?:colonic|colorectal) segments?|paracancerous)\b'
)
PRIMARY_TUMOR_SPECIMEN = re.compile(
    r'\bprimary (?:crc|(?:\w+ ){0,3}(?:tumou?rs?|cancers?|carcinomas?|adenocarcinomas?))\b'
)
METASTATIC_SPECIMEN = re.compile(r'\b(?<!non )(?<!no )(?<!without )(?:metasta(?:s\w*|tic)|crlm)\b')
METASTASIS_SITES = {
    'liver_metastasis': re.compile(r'\b(?:liver|hepatic(?! flexure)|crlm)\b'),
    'lung_metastasis': re.compile(r'\b(?:lung|pulmonary)\b'),
    'peritoneal_metastasis': re.compile(r'\bperitone(?:al|um)\b'),
    'lymph_node_metastasis': re.compile(r'\b(?:lymph nodes?|nodal|lymphatic)\b'),
}
ORGANOID_SPECIMEN = re.compile(r'\b(?:organoids?|colonoids?|pdos?\d*)\b')
XENOGRAFT_SPECIMEN = re.compile(r'\b(?:xenografts?|[cp]dxos?\d*|[cp]dx\d*)\b')
PRIMARY_CULTURE_SPECIMEN = re.compile(r'\bprimary (?:cultures?|cultured|clutured)\b')
BLOOD_SPECIMEN = re.compile(r'\b(?:blood|serum|plasma(?! cells?)|pbmcs?)\b')
HEALTHY_SPECIMEN = re.compile(r'\bhealthy(?: controls?| donors?| tissues?| biops(?:y|ies)| colonic?| colorect\w*| normal)\b')
TUMOR_SPECIMEN = re.compile(r'\b(?:tumou?rs?|(?:colorectal|colon|rectal) (?:cancer|carcinoma)|adenocarcinoma)\b')
NORMAL_ANATOMIC_SPECIMEN = re.compile(r'\b(?:normal|non tumou?r(?:ous)?|non neoplastic) (?:colon|liver|lung)\b')
SPECIMEN_DISEASE_LABELS = {'normal', 'healthy', 'non tumor', 'non tumorous', 'tumor', 'tumour', 'adenoma', 'crc'}
SPECIMEN_CLASS_TYPES = {
    'colorectal_adjacent_normal': 'adjacent_normal', 'healthy_colorectal': 'healthy_normal',
    'colorectal_normal_unspecified': 'normal_tissue', 'normal_colorectal_organoid': 'organoid',
    'crc_tumor': 'tumor',
}
ENDOTHELIAL_MATERIAL = re.compile(
    r'(?:huvecs?|hilecs?|lsecs?|'
    r'(?:(?!(?:and|or|with|without|non|not|of|on) )\w+ ){0,6}endothelial cells?(?: \([a-z][a-z0-9]*\))?)'
)
def sample_biological_type(sample):
    labels = [sample.get(key) or '' for key in ('title', 'source_name', 'biological_material')]
    cancer_status = ''
    for entry in re.split(r'\n|[,;](?=\s*[\w /_-]+:)', sample.get('characteristics') or ''):
        key, sep, value = entry.partition(':')
        name = normalize_seq_text(key)
        if sep and name == 'cancer':
            cancer_status = normalize_seq_text(value)
        elif sep and name in SPECIMEN_FIELDS:
            labels.append(value)
        elif sep and name in CELL_LINE_FIELDS and ENDOTHELIAL_MATERIAL.fullmatch(normalize_seq_text(value)):
            labels.append(value)
        elif (sep and name in ('disease state', 'disease stage')
              and normalize_seq_text(value) in SPECIMEN_DISEASE_LABELS):
            labels.append(value)
    labels = [normalize_seq_text(label) for label in labels if label]
    text = ' '.join(labels)
    saved_type = SPECIMEN_CLASS_TYPES.get(sample.get('sample_class'), '')

    for pattern, label in ((XENOGRAFT_SPECIMEN, 'xenograft'), (ORGANOID_SPECIMEN, 'organoid')):
        if pattern.search(text):
            return label
    if any(ENDOTHELIAL_MATERIAL.fullmatch(label) for label in labels):
        return 'endothelial_cells'
    if PRIMARY_CULTURE_SPECIMEN.search(text):
        return 'primary_culture'
    if saved_type == 'organoid' or sample_has_cell_line(sample):
        return saved_type if saved_type == 'organoid' else 'cell_line'
    if BLOOD_SPECIMEN.search(text):
        return 'blood'
    if saved_type == 'adjacent_normal' or ADJACENT_SPECIMEN.search(text):
        return 'adjacent_normal'
    if saved_type == 'healthy_normal' or 'healthy' in labels or HEALTHY_SPECIMEN.search(text):
        return 'healthy_normal'
    if (saved_type == 'normal_tissue' or cancer_status == 'no' or NORMAL_ANATOMIC_SPECIMEN.search(text)
            or any(is_non_tumor_specimen(label) for label in labels)):
        return 'normal_tissue'
    if PRIMARY_TUMOR_SPECIMEN.search(text):
        return 'primary_tumor'
    if METASTATIC_SPECIMEN.search(text):
        return next((label for label, pattern in METASTASIS_SITES.items() if pattern.search(text)), 'metastasis_unspecified')
    if re.search(r'\badenomas?\b', text):
        return 'adenoma'
    if TUMOR_SPECIMEN.search(text) or cancer_status == 'yes' or 'crc' in labels:
        return 'tumor'
    return saved_type


def study_row(accession, record, *, use_summary=True):
    sample_ids = set(series_values(record, 'sample_id'))
    row = {
        'gse': accession,
        'title': next(iter(series_values(record, 'title')), ''),
        'geo_release_status': next(iter(series_values(record, 'status')), ''),
        'sample_count': len(sample_ids) if sample_ids else '',
        'geo_experiment_type': '; '.join(series_values(record, 'type')),
        'geo_overall_design': '\n'.join(series_values(record, 'overall_design')),
        'geo_species': '; '.join(dict.fromkeys(series_values(record, 'sample_organism'))),
    }
    summary = '\n'.join(series_values(record, 'summary')) if use_summary else None
    row['contain_cell_lines'] = study_has_cell_lines(row, summary=summary)
    return row


def is_non_tumor_specimen(value):
    text = normalize_seq_text(value)
    return bool(NON_TUMOR_SPECIMEN.fullmatch(text) or NON_TUMOR_TISSUE.search(text))


def other_cancer_label(sample):
    """Find explicit evidence of a non-CRC cancer in a sample's own metadata."""
    labels = field_values(sample, ("title", *EXPORT_FIELDS["source_name"])).splitlines()
    if any(is_non_tumor_specimen(label) for label in labels):
        return ""
    primary_label = ""
    for value in field_values(sample, EXPORT_FIELDS["characteristics"]).splitlines():
        for characteristic in re.split(r"[,;](?=\s*[\w /_-]+:)", value):
            key, _, label = characteristic.partition(":")
            name = normalize_seq_text(key)
            if name in SPECIMEN_STATUS_FIELDS and is_non_tumor_specimen(label):
                return ""
            normalized_label = normalize_seq_text(label)
            if ((name in PRIMARY_CANCER_FIELDS and NON_CRC_CANCER_TYPE.fullmatch(normalized_label))
                    or (name in HISTOLOGY_FIELDS and APPENDICEAL_TUMOR_HISTOLOGY.fullmatch(normalized_label))):
                primary_label = primary_label or label.strip()
            if name in SAMPLE_DIAGNOSIS_FIELDS:
                labels.append(label)

    if primary_label:
        return primary_label
    for label in labels:
        text = normalize_seq_text(label)
        for match in NON_CRC_CANCER.finditer(text):
            if not (CANCER_HISTORY_OR_NEGATION.search(text[:match.start()])
                    or CRC_ORIGIN.match(text, match.end())):
                return match[0]
    return ""


def other_disease_label(sample):
    """Read a non-CRC disease from the specimen's cohort labels."""
    labels = [('', label) for label in field_values(sample, ('title', *EXPORT_FIELDS['source_name'])).splitlines()]
    for value in field_values(sample, EXPORT_FIELDS['characteristics']).splitlines():
        for characteristic in re.split(r'[,;](?=\s*[\w /_-]+:)', value):
            key, _, label = characteristic.partition(':')
            name = normalize_seq_text(key)
            if name in DISEASE_COHORT_FIELDS:
                labels.append((name, label))

    for field, label in labels:
        text = normalize_seq_text(label)
        if DISEASE_CONTROL_CONTEXT.match(text):
            continue
        abbreviation = DISEASE_COHORT_ABBREVIATIONS.get(text)
        if abbreviation and field in CLINICAL_COHORT_FIELDS:
            return abbreviation
        for match in NON_CRC_DISEASE.finditer(text):
            prefix = text[:match.start()]
            if not (CANCER_HISTORY_OR_NEGATION.search(prefix) or NON_DISEASE_CONTEXT.search(prefix)
                    or DISEASE_ASSOCIATED_CRC.match(text, match.end())):
                return match[0]
    return ''


CRC_SITE = r'(?:colorectal|colonic|colon|rectal)'
CRC_TOPIC_TERMS = rf'(?:{CRC_SITE} (?:cancers?|carcinomas?|adenocarcinomas?)|crc)'
CRC_TOPIC = re.compile(rf'\b{CRC_TOPIC_TERMS}\b')
CRC_DISEASE_TERM = re.compile(rf'{CRC_SITE} (?:cancer|carcinoma|adenocarcinoma)s?')
CRC_CELL_LINE_REFERENCE = Path(__file__).resolve().with_name('crc_cell_lines.json')


def crc_cell_line_alias_pattern(alias):
    """Match case-normalized names with or without spaces/hyphens."""
    parts = re.findall(r'[a-z]+|\d+|[^\s]', normalize_seq_text(alias))
    return r'\s*'.join(map(re.escape, parts))


def load_crc_cell_line_patterns(path=CRC_CELL_LINE_REFERENCE):
    """Compile the versioned local reference; no external lookups at runtime."""
    with path.open(encoding='utf-8') as stream:
        reference = json.load(stream)
    if not isinstance(reference, dict):
        raise ValueError(f'{path} must contain a CRC cell-line reference object.')

    patterns = {}
    for key in ('names_and_aliases', 'context_only_aliases'):
        aliases = reference.get(key)
        if not isinstance(aliases, list) or any(not isinstance(alias, str) or not alias.strip() for alias in aliases):
            raise ValueError(f'{path}: {key} must be a list of nonempty strings.')
        patterns[key] = {crc_cell_line_alias_pattern(alias) for alias in aliases}

    contextual = patterns['context_only_aliases']
    automatic = patterns['names_and_aliases'] - contextual
    if not automatic:
        raise ValueError(f'{path} has no CRC cell-line references.')

    def compile_aliases(patterns):
        # Word boundaries prevent SW48 from matching SW4800, for example.
        return re.compile(r'\b(?:' + '|'.join(sorted(patterns, key=lambda p: (-len(p), p))) + r')\b'
                          if patterns else r'(?!)')

    return compile_aliases(automatic), compile_aliases(contextual)


# Kept separate from CELL_LINE_NAME, which also includes non-cancer and
# non-CRC lines. Ambiguous labels such as GEO and C10 require cell-line context.
CRC_KNOWN_CELL_LINE, CRC_CONTEXT_CELL_LINE = load_crc_cell_line_patterns()
CRC_CONTEXT_LINE_MENTION = re.compile(
    rf'{CRC_CONTEXT_CELL_LINE.pattern}(?=\s+(?:cells?|cell lines?)\b)'
    rf'|\bcell lines?\s*[:=]?\s*{CRC_CONTEXT_CELL_LINE.pattern}'
)
CRC_SAMPLE_SITE = re.compile(r'\b(?:colorectal|colonic|colon|rectal|rectum)\b')
CRC_SAMPLE_ANATOMY = re.compile(r'\b(?:colorectal|colonic|colon|rectal|rectum|intestine|intestinal|large bowel)\b')
CRC_SAMPLE_SMALL_BOWEL = re.compile(r'\b(?:small (?:intestine|intestinal|bowel)|duoden\w*|jejun\w*|ileum|ileal)\b')
CRC_SAMPLE_TUMOR = re.compile(r'\b(?:tumou?rs?|tumou?rous|cancers?|(?:adeno)?carcinomas?|malignant|neoplastic)\b')
CRC_SAMPLE_TUMOR_DESCRIPTION = re.compile(
    r'(?:(?:sample(?: type)?|tissue|source|diagnosis|disease(?: state)?)\s*:\s*)?'
    r'(?:(?:human|primary|metastatic|fresh|resected) )*'
    r'(?:colorectal|colonic|colon|rectal|rectum) (?:tumou?rs?|tumou?rous tissue|(?:adeno)?carcinomas?|cancers?)'
    r'(?: (?:samples?|tissues?|biops(?:y|ies)|specimens?|cells?))?(?: \d+)?'
)
CRC_SAMPLE_NON_TUMOR = re.compile(
    r'\b(?:normal|healthy|benign|non ?(?:tumou?r(?:ous)?|cancer(?:ous)?|malignant|neoplastic)|'
    r'cancer free|tumou?r free|adjacent tissue|adjacent mucosa|adjacent to (?:the )?tumou?r)\b'
)
# Early screening requires a specimen label, not a mention in free text.
PRIMARY_NON_CRC_TUMOR = re.compile(
    rf'primary (?:{NON_CRC_CANCER_SITE}) (?:tumou?r|{MALIGNANCY})'
    r'(?:, (?:early|advanced|late) stage(?: \(stage [ivx0-9 ]+\))?(?:, [a-z0-9 ]+)?)?'
)
LEUKEMIA_LABEL = re.compile(r'(?:acute|chronic) (?:myeloid|myelogenous|lymphoid|lymphocytic|lymphoblastic) leuka?emia')
AMBIGUOUS_SPECIMEN = re.compile(
    r'\b(?:m?crc|larc|fap|adenomas?|polyps?|polyposis|metasta\w*|history|comorbid\w*|'
    r'controls?|suspected|possible|negative|no(?! treatment\b)|without|non|unaffected|unconfirmed)\b'
)


def disqualifying_specimen(record):
    """Return a source-grounded exclusion only for unambiguous profiled material."""
    fields = {key: field_values(record, EXPORT_FIELDS[key]) for key in ('characteristics', 'source_name', 'title')}
    for field, text in fields.items():
        for quote in text.splitlines():
            name, label = '', quote
            if field == 'characteristics':
                key, _, label = quote.partition(':')
                name = normalize_seq_text(key)
                if name not in SAMPLE_DIAGNOSIS_FIELDS and name not in DISEASE_COHORT_FIELDS:
                    continue
            value = normalize_seq_text(label)
            # A bare title may just name an experimental arm. A primary tumor
            # explicitly identifies the specimen even when the tissue is just an organ.
            if PRIMARY_NON_CRC_TUMOR.fullmatch(value):
                role = 'other_cancer'
            elif field == 'title':
                continue
            elif (NON_CRC_CANCER.fullmatch(value) or LEUKEMIA_LABEL.fullmatch(value)
                  or (value == 'aml' and name in ('cell type', 'diagnosis', 'disease', 'cancer type'))
                  or (name in PRIMARY_CANCER_FIELDS and NON_CRC_CANCER_TYPE.fullmatch(value))):
                role = 'other_cancer'
            elif NON_CRC_DISEASE.fullmatch(value):
                role = 'other_disease'
            else:
                continue
            # Conflicting labels in this same GSM need the full assessment.
            description = field_values(record, EXPORT_FIELDS['description'])
            context = normalize_seq_text('\n'.join((*fields.values(), description)))
            if ((CRC_SAMPLE_SITE.search(context) and CRC_SAMPLE_TUMOR.search(context))
                    or any(pattern.search(context) for pattern in
                           (CRC_TOPIC, CRC_KNOWN_CELL_LINE, CRC_SAMPLE_NON_TUMOR, AMBIGUOUS_SPECIMEN))):
                return None
            return {'field': field, 'quote': quote, 'role': role}
    return None


CRC_SAMPLE_SITE_FIELDS = {
    'tissue', 'tissue type', 'organ', 'site', 'sample site', 'sampling site',
    'primary site', 'anatomical site', 'tissue of origin', 'origin', 'material', 'source', 'source name',
}
CRC_SAMPLE_STATUS_FIELDS = SPECIMEN_STATUS_FIELDS | SAMPLE_DIAGNOSIS_FIELDS | {
    'tissue group', 'tissue status', 'tumor tissue', 'tumour tissue', 'disease status',
    'clinical diagnosis', 'clinical condition', 'condition', 'phenotype',
}
# Interpret these abbreviations only in an explicit clinical cohort context,
# not in arbitrary text (LARC can also denote a chemokine).
CRC_COHORT_ABBREVIATIONS = {
    'larc': ('rectal cancer', 'rectal carcinoma', 'rectal adenocarcinoma', 'crc'),
    'mcrc': ('colorectal cancer', 'colorectal carcinoma', 'colorectal adenocarcinoma', 'crc'),
}
CRC_COHORT_ABBREVIATION = re.compile(r'\b(?:larc|mcrc)\b')
CRC_COHORT_PEOPLE = r'(?:patients?|participants?|donors?|subjects?|cases?|cohorts?)'
CRC_COHORT_SUFFIX = re.compile(rf'\s+{CRC_COHORT_PEOPLE}\b')
CRC_COHORT_PREFIX = re.compile(
    rf'\b(?:{CRC_COHORT_PEOPLE} (?:diagnosed )?with|'
    r'(?:clinical diagnosis|primary diagnosis|diagnosis|disease(?: state| status)?|'
    r'clinical condition|cancer type|cohort|group)\s*:)\s*$'
)
CRC_MODEL_CELL_LINES = rf'\b(?<!non ){CRC_TOPIC_TERMS}(?: \(crc\))?(?: derived)? cell lines?\b'
CRC_ORIGIN_LINE_NAME = rf'(?:{CELL_LINE_NAME.pattern}|{CRC_KNOWN_CELL_LINE.pattern})'
CRC_CELL_LINE_ORIGIN = re.compile(
    rf'\b{CRC_TOPIC_TERMS}(?: derived)? cell lines?\b'
    rf'|\b(?:using|used) (?:human )?{CRC_TOPIC_TERMS}(?: derived)? cells\b'
    rf'|{CRC_ORIGIN_LINE_NAME}(?: cells?)?(?:\s*\(\s*|,\s*)(?:an? )?(?:human )?{CRC_TOPIC_TERMS}\b'
    rf'|\b(?:cell lines?|{CRC_ORIGIN_LINE_NAME}) (?:cells? )?(?:derived )?from (?:human )?{CRC_TOPIC_TERMS}\b'
    rf'|\bcell line\s*:\s*(?:human )?{CRC_TOPIC_TERMS}\b'
)
CRC_CELL_ORIGIN = re.compile(
    rf'\b{CRC_TOPIC_TERMS}(?: derived)? cells\b'
    r'(?! (?:isolated |obtained |collected )?from (?:the )?(?:patients?|donors?|tumou?rs?|biopsies))'
)
CRC_CHEMOTHERAPY_TERMS = r'(?:chemotherap\w*|5\s*fu|5\s*fluorouracil|oxaliplatin|irinotecan)'
CRC_DISEASE_OUTCOME = re.compile(
    r'\b(?:tumou?r (?:growth|progression|invasion)|tumou?rigenesis|metastatic spread|antitumou?r efficacy|'
    rf'(?:chemo|radio)resistan\w*|(?:drug|{CRC_CHEMOTHERAPY_TERMS}) (?:resistan\w*|sensitiv\w*)|'
    r'(?:(?:resistan\w*|sensitiv\w*|respond\w*|response) to|treat(?:ed|ment) with) (?:[\w.]+ ){0,5}'
    rf'{CRC_CHEMOTHERAPY_TERMS})\b'
)
CRC_SUMMARY_STUDY_CONTEXT = re.compile(
    r'\b(?:we|our (?:study|work|data|analysis|results?|findings)|(?:this|the present) (?:study|work)|'
    r'purpose|aim(?:s|ed)?|objectives?|goals?|to (?:determine|investigate|assess|examine|test)|'
    r'profiled|sequenced|collected|enrolled|recruited)\b'
)
CRC_TUMOR_FOCUS = re.compile(
    rf'\b(?<!non )(?<!no )(?<!without )(?:{CRC_SITE}|{CRC_TOPIC_TERMS}) '
    r'(?:carcinogenesis|tumou?rigenesis|progression|metastasis|'
    r'tumou?r (?:growth|progression|initiation|development|invasion|formation))\b'
)
CRC_TITLE_DISEASE_ABBREVIATION = re.compile(
    r'\b(?:in|of) crc\b(?! (?:derived|cells?|cell lines?|models?|project|samples?|cohort|datasets?)\b)'
)
PRIMARY_TUMOR_COMPARATOR = rf'primary (?:{CRC_SITE} |crc )?tumou?rs?(?: (?:specimens|samples|tissues|biopsies))?\b'
TUMOR_COMPARISON_LINK = r'(?:and|with|to|against|alongside|versus|vs\.?) (?:matched |paired )?'
CRC_MODEL_TUMOR_COMPARISON = re.compile(
    r'\b(?:compar(?:ing|e[ds]?|isons? of)|(?:characteri[sz]ation|profiling|analysis) of) '
    rf'(?:[\w,]+ ){{0,6}}(?:{CRC_MODEL_CELL_LINES}(?: \([^()]*\))? {TUMOR_COMPARISON_LINK}{PRIMARY_TUMOR_COMPARATOR}'
    rf'|{PRIMARY_TUMOR_COMPARATOR} {TUMOR_COMPARISON_LINK}{CRC_MODEL_CELL_LINES})'
)
CRC_PRIOR_RESEARCH = re.compile(
    r'\b(?:(?:previous|prior|earlier) (?:work|stud(?:y|ies)|research|reports?)|'
    r'previously (?:compared|characteri[sz]ed|profiled|reported|published))\b'
)


def crc_study_topic(text, phrase, *, from_summary=False):
    """Find disease evidence beyond the origin of a cultured cell line."""
    prior_research = CRC_PRIOR_RESEARCH.search(text)
    if not prior_research and CRC_MODEL_TUMOR_COMPARISON.search(text):
        return True
    if from_summary and not CRC_SUMMARY_STUDY_CONTEXT.search(text):
        return False
    topic = CRC_CELL_LINE_ORIGIN.sub(' ', text)
    if from_summary:
        topic = CRC_CELL_ORIGIN.sub(' ', topic)
    return bool(phrase.search(topic)
                or (not prior_research and CRC_TUMOR_FOCUS.search(topic))
                or (phrase.search(text) and CRC_DISEASE_OUTCOME.search(text)))


def study_search_phrases(config):
    if config is None:
        return None, None
    terms = [normalize_seq_text(term) or term.casefold() for term in config['search_terms']]

    def compile_phrases(values):
        # Expand only disease nouns in recognized CRC phrases, not arbitrary
        # user search terms. The configured Entrez query itself is unchanged.
        phrases = '|'.join(re.escape(value.rstrip('s')) + 's?' if CRC_DISEASE_TERM.fullmatch(value)
                           else re.escape(value) for value in values)
        return re.compile(rf'(?<!\w)(?<!non )(?:{phrases})(?!\w)')

    title_phrase = compile_phrases(terms)
    crc_terms = {'colorectal cancer', 'colorectal carcinoma', 'colorectal adenocarcinoma'}
    fallback_phrase = compile_phrases([*terms, 'crc']) if crc_terms.intersection(term.rstrip('s') for term in terms) else title_phrase
    return title_phrase, fallback_phrase


def crc_positive_match(pattern, text):
    """Do not use a negated diagnosis or past cancer history as positive evidence."""
    return any(not (CANCER_HISTORY_OR_NEGATION.search(text[:match.start()])
                    or NON_DISEASE_CONTEXT.search(text[:match.start()]))
               for match in pattern.finditer(text))


def crc_clinical_cohort_match(text, phrase):
    """Recognize LARC/mCRC when they describe the sampled clinical cohort."""
    for match in CRC_COHORT_ABBREVIATION.finditer(text):
        if not any(phrase.search(term) for term in CRC_COHORT_ABBREVIATIONS[match[0]]):
            continue
        prefix, suffix = text[:match.start()], text[match.end():]
        if CANCER_HISTORY_OR_NEGATION.search(prefix) or NON_DISEASE_CONTEXT.search(prefix):
            continue
        if CRC_COHORT_SUFFIX.match(suffix) or CRC_COHORT_PREFIX.search(prefix):
            return True
    return False


def crc_gsm_evidence(sample, phrase):
    """Return direct disease, model, anatomical, or no standalone evidence.

    Site and tumor status can be in different fields, but must refer to the
    same GSM. Intestinal/colorectal anatomy supports specimen provenance even
    without a tumor label, but anatomy alone does not establish CRC disease.
    Known CRC lines likewise require a separate study-focus check.
    """
    specimen = {name: field_values(sample, EXPORT_FIELDS[name])
                for name in ('title', 'source_name', 'characteristics')}
    values = [normalize_seq_text(value) for value in field_values(sample, SAMPLE_SEARCH_FIELDS).splitlines()]
    named_labels = [normalize_seq_text(value) for name in ('title', 'source_name')
                    for value in specimen[name].splitlines()]
    specimen_labels, model_labels = named_labels[:], named_labels[:]
    explicit_model_labels = []
    for characteristic in re.split(r'\n|[,;](?=\s*[\w /_-]+:)', specimen['characteristics']):
        key, sep, value = characteristic.partition(':')
        if not sep:
            continue
        name, label = normalize_seq_text(key), normalize_seq_text(value)
        if name in CRC_SAMPLE_SITE_FIELDS | CRC_SAMPLE_STATUS_FIELDS:
            specimen_labels.append(label)
        if name in CELL_LINE_FIELDS | {'cell type', 'source'}:
            model_labels.append(label)
        if name in CELL_LINE_FIELDS:
            explicit_model_labels.append(label)
    # Description is often a filename or free-form method note. Only treat an
    # explicit, standalone tumor specimen label there as site/status evidence.
    for line in field_values(sample, EXPORT_FIELDS['description']).splitlines():
        label = normalize_seq_text(line)
        if CRC_SAMPLE_TUMOR_DESCRIPTION.fullmatch(label):
            specimen_labels.append(label)

    known_model = (any(crc_positive_match(CRC_KNOWN_CELL_LINE, label) or
                       crc_positive_match(CRC_CONTEXT_LINE_MENTION, label) for label in model_labels)
                   or any(crc_positive_match(CRC_CONTEXT_CELL_LINE, label) for label in explicit_model_labels))
    model = sample_has_cell_line(specimen) or (known_model and not any(
        OTHER_SAMPLE_MODEL.search(normalize_seq_text(value)) for value in specimen.values()))
    def disease_evidence(value):
        return crc_positive_match(phrase, value) or crc_clinical_cohort_match(value, phrase)

    direct_phrase = any(disease_evidence(CRC_CELL_LINE_ORIGIN.sub(' ', value)) for value in values)
    if not model and direct_phrase:
        return 'direct'

    # Specific colorectal anatomy plus a tumor label is direct disease
    # evidence. Broader intestinal anatomy can include non-colorectal tissue.
    tumor = (not any(is_non_tumor_specimen(label) or CRC_SAMPLE_NON_TUMOR.search(label)
                     for label in specimen_labels)
             and any(crc_positive_match(CRC_SAMPLE_TUMOR, label) for label in specimen_labels))
    site = any(crc_positive_match(CRC_SAMPLE_SITE, label) for label in specimen_labels)
    if not model and site and tumor:
        return 'direct'

    # A known line, or an explicit CRC phrase limited to cell-line origin, is
    # useful even if the Series title/design don't name the disease.
    if (known_model or any(disease_evidence(value) for value in values)
            or (model and site and tumor)):
        return 'model'
    if not model and (site or any(
        crc_positive_match(CRC_SAMPLE_ANATOMY, label) and not CRC_SAMPLE_SMALL_BOWEL.search(label)
        for label in specimen_labels
    )):
        return 'anatomical'
    return ''


def screen_library_filters(samples, config):
    """Use the same all-sample policy as interactive discovery."""
    filters = {field: {library_value(v) for v in config[field]}
               for field in LIBRARY_FILTER_FIELDS if config and config.get(field)}
    if not filters:
        return None
    match = library_match(samples, filters, field_values, EXPORT_FIELDS, MISSING_MATERIAL)
    if match == "mismatch":
        return "excluded", "library_filter_mismatch", "", "At least one GSM is outside the selected library filters."
    if match == "unverified":
        return "unverified", "library_metadata_unavailable", "", "Incomplete GSM library metadata."
    return None


def screen_study(row, config, phrases, load_samples, *, load_summary=None, relevance_classifier=None):
    """Return status, reason, evidence GSM, and detail for a catalog candidate."""
    if config is not None:
        species = {value.strip().casefold() for value in row['geo_species'].split(';')}
        types = {value.strip().casefold() for value in row['geo_experiment_type'].split(';')}
        if species != {config['species'].casefold()}:
            detail = f"Expected {config['species']} only. Saved species: {row['geo_species'] or 'unreported'}."
            return 'excluded', 'species_mismatch', '', detail
        if config['assay'].casefold() not in types:
            detail = f"Expected {config['assay']}. Saved experiment type: {row['geo_experiment_type'] or 'unreported'}."
            return 'excluded', 'assay_mismatch', '', detail
    title_phrase, fallback_phrase = phrases
    title = normalize_seq_text(row['title'])
    design = normalize_seq_text(row['geo_overall_design'])
    title_match = title_phrase is not None and bool(title_phrase.search(title))
    screen_crc_models = config is not None and all(
        CRC_TOPIC.fullmatch(normalize_seq_text(term)) for term in config['search_terms']
    )
    cell_line_match = anatomical_match = False
    if screen_crc_models:
        if crc_clinical_cohort_match(title, fallback_phrase):
            title_match = True
        elif title_match and not crc_study_topic(title, title_phrase):
            title_match = False
            cell_line_match = True
    # Evaluate both Series fields for cohort context, prioritizing the title.
    # Only fall back to positive GSM evidence if neither field is conclusive.
    # A clear CRC cohort in the Series establishes relevance even when its
    # GSMs are simply labelled plasma, biopsy, tumor, or matched normal tissue.
    design_match = fallback_phrase is not None and bool(fallback_phrase.search(design))
    if screen_crc_models:
        if crc_clinical_cohort_match(design, fallback_phrase):
            design_match = True
        elif design_match and not crc_study_topic(design, fallback_phrase):
            design_match = False
            cell_line_match = True
    relevant = title_match or design_match or fallback_phrase is None
    try:
        samples = load_samples()
    except (OSError, HTTPException, ValueError) as exc:
        return 'unverified', 'sample_metadata_unavailable', '', f'Could not verify sample metadata: {exc}'
    if library_result := screen_library_filters(samples, config):
        return library_result
    if relevance_classifier is not None:
        # The opt-in semantic gate replaces CRC-specific keyword and cohort
        # rules only; species, assay, GSM retrieval and library checks above
        # remain deterministic. API/validation errors propagate (no fallback).
        from llm_crc_relevance import METHOD_SAMPLE_FIELDS
        summary = load_summary() if load_summary is not None else row.get('geo_summary', '')
        fields = (*METHOD_SAMPLE_FIELDS, 'library_strategy')
        records = [{'gsm': gsm, **{field: field_values(record, EXTRACT_PROTOCOLS if field == 'extract_protocol'
                                                       else EXPORT_FIELDS[field]) for field in fields}}
                   for gsm, record in samples.items()]
        result = classify_candidate(relevance_classifier, {**row, 'geo_summary': summary}, records,
                                    tuple(sorted((config or {}).get('library_strategy', ()))))
        status = {'include': 'eligible', 'exclude': 'excluded', 'uncertain': 'unverified'}[result['decision']]
        return status, 'llm_crc_' + result['decision'], '', result['reason']
    # Cohort exclusion is independent of positive relevance. Never skip this
    # just because the title, design, or one GSM establishes CRC relevance.
    for gsm, sample in samples.items():
        if label := other_cancer_label(sample):
            return 'excluded', 'non_colorectal_cancer', gsm, f'Excluded because {gsm} is annotated as {label}.'
        if label := other_disease_label(sample):
            return 'excluded', 'non_crc_disease_cohort', gsm, f'Excluded because {gsm} is annotated as {label}.'
    for sentence in re.split(r'(?<=[.!?])\s+|\n+', row['geo_overall_design']):
        text = normalize_seq_text(sentence)
        if match := DESIGN_DISEASE_COHORT.search(text):
            if not (DESIGN_REFERENCE.search(text) or DESIGN_CONTROL_SPECIMEN.search(text[:match.start()])
                    or DISEASE_ASSOCIATED_CRC.match(text, match.end())):
                return 'excluded', 'non_crc_disease_cohort', '', f'Overall design identifies a {match["disease"]} cohort.'
    if not relevant and fallback_phrase is not None:
        for sample in samples.values():
            if screen_crc_models:
                evidence = crc_gsm_evidence(sample, fallback_phrase)
                if evidence == 'model':
                    cell_line_match = True
                elif evidence == 'direct':
                    relevant = True
                    break
                elif evidence == 'anatomical':
                    anatomical_match = True
            else:
                values = [normalize_seq_text(value) for value in field_values(sample, SAMPLE_SEARCH_FIELDS).splitlines()]
                if any(fallback_phrase.search(value) for value in values):
                    relevant = True
                    break
    if not relevant and (cell_line_match or anatomical_match):
        # Supporting sample evidence may identify the disease behind an
        # abbreviation in the title, or justify checking the Series summary.
        if crc_study_topic(title, CRC_TITLE_DISEASE_ABBREVIATION):
            return 'eligible', 'series_title_match', '', ''
        if CRC_TUMOR_FOCUS.search(design) and not CRC_PRIOR_RESEARCH.search(design):
            return 'eligible', 'sample_screen_passed', '', ''
        try:
            summary = load_summary() if load_summary is not None else row.get('geo_summary', '')
        except (OSError, HTTPException, ValueError) as exc:
            return 'unverified', 'study_summary_unavailable', '', f'Could not verify the study focus: {exc}'
        summary = without_external_summary_references(summary, row.get('gse'))
        # Anatomy by itself is not a diagnosis. Apply the existing, more
        # conservative summary-focus check for an anatomy-only fallback.
        if anatomical_match and accession_crc_evidence(summary, fallback_phrase, from_summary=True):
            return 'eligible', 'series_summary_match', '', ''
        for sentence in re.split(r'(?<=[.!?])\s+|[\n;]+', summary):
            text = normalize_seq_text(sentence)
            if ((cell_line_match and crc_study_topic(text, fallback_phrase, from_summary=True))
                    or (CRC_SUMMARY_STUDY_CONTEXT.search(text) and not CRC_PRIOR_RESEARCH.search(text)
                        and crc_clinical_cohort_match(text, fallback_phrase))):
                return 'eligible', 'series_summary_match', '', ''
        if anatomical_match:
            return ('excluded', 'no_search_phrase', '',
                    'Intestinal or colorectal specimen anatomy was found, but the Series metadata '
                    'does not establish a CRC research focus.')
        return ('excluded', 'crc_cell_line_only', '',
                'CRC matches identify cell lines. The Series metadata gives no evidence of a CRC research focus.')
    if not relevant:
        return 'excluded', 'no_search_phrase', '', 'No qualifying disease evidence found in the Series title, design, or samples.'
    return 'eligible', 'series_title_match' if title_match else 'sample_screen_passed', '', ''


def enrich_overall_design(input_path, output_path):
    fields, rows = read_catalog_rows(input_path)
    extra = ['geo_overall_design', 'geo_design_status']
    if any(name in fields for name in extra):
        raise ValueError('Input already contains GEO overall design columns')

    success = missing = failures = 0
    with output_path.open('x', encoding='utf-8-sig', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields + extra)
        writer.writeheader()
        handle.flush()
        for index, row in enumerate(rows, 1):
            print(f"{index}/{len(rows)}: {row['gse']}", file=sys.stderr, flush=True)
            row['geo_overall_design'] = ''
            try:
                record = fetch_geo_series(row['gse'].strip())
                row['geo_overall_design'] = '\n'.join(series_values(record, 'overall_design'))
                if row['geo_overall_design']:
                    row['geo_design_status'] = 'ok'
                    success += 1
                else:
                    row['geo_design_status'] = 'not reported'
                    missing += 1
            except (ValueError, HTTPError, URLError, TimeoutError) as exc:
                row['geo_design_status'] = f'error: {exc}'
                failures += 1
                print(f"  {row['geo_design_status']}", file=sys.stderr, flush=True)
            writer.writerow(row)
            handle.flush()
            time.sleep(0.4)
    print(f'Saved {len(rows)} records to {output_path}: {success} found, {missing} not reported, {failures} errors')
    return int(failures > 0)


def enrich_experiment_types(input_path, output_path):
    fields, rows = read_catalog_rows(input_path)
    if not {'genome_build', 'status'}.issubset(fields):
        raise ValueError('Input must include gse, genome_build and status columns')
    extra = ['geo_experiment_type', 'geo_lookup_status']
    if any(name in fields for name in extra):
        raise ValueError('Input already contains GEO lookup columns')

    with output_path.open('x', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields + extra)
        writer.writeheader()
        for index, row in enumerate(rows, 1):
            row['geo_experiment_type'] = ''
            if row['status'] == 'error':
                row['geo_lookup_status'] = 'PEPHub fetch failed; not checked'
            else:
                try:
                    build = json.loads(row['genome_build'])
                    missing = not build.get('values') or build.get('missing_samples', 0) > 0
                    if not missing:
                        row['geo_lookup_status'] = 'not needed: genome build reported'
                    else:
                        print(f"{index}/{len(rows)}: {row['gse']}", file=sys.stderr, flush=True)
                        record = fetch_geo_series(row['gse'])
                        types = series_values(record, 'type')
                        row['geo_experiment_type'] = '; '.join(types)
                        row['geo_lookup_status'] = 'ok' if types else 'no GEO series type found'
                        time.sleep(0.4)
                except (ValueError, TypeError, AttributeError, HTTPError, URLError, TimeoutError) as exc:
                    row['geo_lookup_status'] = f'error: {exc}'
                    time.sleep(0.4)
            writer.writerow(row)
            handle.flush()
    print(f'Saved {len(rows)} records to {output_path}')
    return 0


def retrieve_studies(accessions, excluded, limit, *, config=None, accepted_samples=None, condition_classifier=None,
                     relevance_classifier=None):
    """Fill the requested quota after exclusions, lookup failures, and eligibility checks."""
    if accepted_samples is not None and condition_classifier is None:
        raise ValueError('Publishing accepted studies requires the LLM annotation classifier.')
    count_checker = None
    if config is not None:
        from supp_file_checker import check_rna_seq, LOOKUP_ERRORS
        count_checker = check_rna_seq

    def new_accessions():
        seen = set(excluded)
        for accession in accessions:
            if accession not in seen:
                seen.add(accession)
                yield accession

    pace_requests = sample_request_pacer()
    phrases = study_search_phrases(config)

    def fetch(accession):
        try:
            series = fetch_geo_series(accession, before_request=pace_requests)
            row = study_row(accession, series, use_summary=False)
        except (OSError, HTTPException, ValueError) as exc:
            print(f'{accession}: could not retrieve the Series record: {exc}', file=sys.stderr, flush=True)
            return None
        samples = None

        def load_samples():
            nonlocal samples
            if samples is None:
                samples, _ = fetch_study(accession, pace_requests, series=series)
            return samples

        if count_checker is not None:
            from supp_file_checker import reported_raw_count_files
            try:
                records = load_samples()
                if screen_library_filters(records, config):
                    return None
                counts = count_checker(accession, pace_requests, verify_rsem=True,
                                       review_preview=getattr(relevance_classifier, 'review_count_preview', None),
                                       infer_sample_counts=True, series_metadata=series, sample_records=records)
            except LOOKUP_ERRORS as exc:
                print(f'{accession}: verification failed, needs review: {exc}', file=sys.stderr)
                return None
            evidence = CountEvidence.from_checks(accession, counts)
            if evidence.status != 'present':
                print(f'{accession}: counts {evidence.status}: {evidence.detail}', file=sys.stderr)
                return None
            if accepted_samples is not None:
                fields = evidence.as_row()
                row.update({f: fields[f] for f in COUNT_FIELDS})
                row['count_evidence'] = evidence.model_dump_json()
            if relevance_classifier is not None:
                row['raw_count_reports'] = reported_raw_count_files(accession, series, records)

        summary = '\n'.join(series_values(series, 'summary'))
        relevance_options = {'relevance_classifier': relevance_classifier} if relevance_classifier is not None else {}
        status, reason, _, detail = screen_study(row, config, phrases, load_samples, load_summary=lambda: summary,
                                                **relevance_options)
        row.pop('raw_count_reports', None)
        if detail and reason not in {'species_mismatch', 'assay_mismatch', 'library_filter_mismatch'}:
            print(f'{accession}: {detail}', file=sys.stderr, flush=True)
        if status != 'eligible':
            return None
        if accepted_samples is not None:
            # fetch_study validates the roster against the Series SOFT record.
            # Do not publish a study if its complete sample metadata is missing.
            expected = {gsm.upper() for gsm in SERIES_SAMPLE.findall(series)}
            if not expected or samples is None or set(samples) != expected:
                print(f'{accession}: complete GSM metadata is required before saving the study.',
                      file=sys.stderr, flush=True)
                return None
        condition_rows = [{'gsm': gsm, **{field: field_values(record, keys) for field, keys in EXPORT_FIELDS.items()}}
                          for gsm, record in (samples or {}).items()]
        row['contain_cell_lines'] = (row['contain_cell_lines'] or study_has_cell_lines(row, summary=summary)
                                     or any(sample_has_cell_line(sample) for sample in condition_rows))
        if condition_classifier is not None:
            study_input = {**row, 'geo_summary': summary}
            if accepted_samples is None:
                row.update(condition_classifier.classify_study(study_input, condition_rows))
            else:
                annotation, by_gsm = condition_classifier.classify_with_samples(study_input, condition_rows)
                row.update(annotation, conditions_by_gsm=by_gsm)
            if accepted_samples is not None and (row.get('condition_status') == 'review' or not row['conditions']):
                reason = row.get('condition_review_reason') or 'The profiled sample conditions could not be resolved.'
                print(f'{accession}: review required; not added to the catalog. {reason}',
                      file=sys.stderr, flush=True)
                return None
        return row, samples

    rows, attempted = [], 0
    candidates = new_accessions()
    with ThreadPoolExecutor(max_workers=3) as pool:
        while limit is None or len(rows) < limit:
            size = 25 if limit is None else min(25, limit - len(rows))
            batch = list(islice(candidates, size))
            if not batch:
                break
            for result in pool.map(fetch, batch):
                if result is None:
                    continue
                row, records = result
                rows.append(row)
                if accepted_samples is not None:
                    accepted_samples[row['gse']] = records
            attempted += len(batch)
            print(f'{len(rows)} eligible studies retrieved from {attempted} new lookups.', flush=True)
    return rows


def save_results(path, rows, merge):
    fields = FIELDS
    if merge:
        existing_fields, existing = read_catalog_rows(path)
        fields = list(dict.fromkeys(existing_fields + FIELDS))
        by_accession = {row['gse'].strip().upper(): row for row in existing}
        if len(by_accession) != len(existing):
            raise ValueError(f'{path} contains duplicate accessions')
        for row in rows:
            saved = by_accession.setdefault(row['gse'], row)
            if not (saved.get('geo_species') or '').strip():
                saved['geo_species'] = row['geo_species']
            if saved.get('contain_cell_lines') in ('', None):
                saved['contain_cell_lines'] = row.get('contain_cell_lines')
        rows = list(by_accession.values())
        for row in rows:
            if row.get('contain_cell_lines') in ('', None):
                row['contain_cell_lines'] = study_has_cell_lines(row)
    return write_catalog(path, fields, rows)


def merge_accepted_samples(path, accepted_rows, accepted_samples, *, merge):
    """Build sample rows from the validated GSM records, without another GEO fetch."""
    existing_columns, rows = read_sample_export(path) if merge and path.is_file() else ([], {})
    return merge_accepted_sample_rows(existing_columns, rows, accepted_rows, accepted_samples, source=path)


def update_sample_condition(row, previous_studies, studies, new_assignments):
    """Keep a single label for a single study, or keyed labels for a shared GSM."""
    saved = row.get('condition') or ''
    if not saved:
        assignments = {}
    elif len(previous_studies) == 1:
        assignments = {previous_studies[0]: saved}
    else:
        assignments = json.loads(saved)
        if (not isinstance(assignments, dict) or not assignments.keys() <= set(previous_studies)
                or not all(isinstance(v, str) and v for v in assignments.values())):
            raise ValueError(f"Invalid study-specific conditions for {row['gsm']}.")
    assignments.update(new_assignments)
    if len(studies) == 1:
        return assignments.get(next(iter(studies)), '')
    return json.dumps(assignments, sort_keys=True, ensure_ascii=False) if assignments else ''


def merge_accepted_sample_rows(existing_columns, rows, accepted_rows, accepted_samples, *, source):
    columns = list(dict.fromkeys(list(existing_columns) + ['gsm', 'gse_ids', 'queried_gse_ids',
                                                     *EXPORT_FIELDS, *BIOSAMPLE_FIELDS, 'condition']))
    roster = {row['gse']: set(accepted_samples[row['gse']]) for row in accepted_rows}
    if set(roster) != set(accepted_samples):
        raise ValueError('The accepted study and sample collections do not match.')
    for study in accepted_rows:
        gse = study['gse']
        records = accepted_samples[gse]
        if not records or int(study['sample_count']) != len(records):
            raise ValueError(f'{gse} does not have its complete accepted GSM roster.')
        mapping = study['conditions_by_gsm']
        if set(mapping) != set(records) or set(mapping.values()) != set(json.loads(study['conditions'])):
            raise ValueError(f'{gse}: sample assignments must cover every GSM and match the study conditions.')
        for gsm, record in sorted(records.items(), key=lambda item: int(item[0][3:])):
            if not re.fullmatch(r'GSM\d+', gsm):
                raise ValueError(f'Invalid accepted GSM: {gsm}')
            new = gsm not in rows
            saved = rows.setdefault(gsm, {'gsm': gsm})
            previous_studies = json.loads(saved.get('gse_ids') or '[]')
            saved['condition'] = update_sample_condition(saved, previous_studies, set(previous_studies) | {gse},
                                                         {gse: mapping[gsm]})
            # Only link to a GSE that actually passed the search. A sample's
            # Series_id fields can also mention unrelated or rejected series.
            for field in ('gse_ids', 'queried_gse_ids'):
                previous = json.loads(saved.get(field) or '[]')
                if not isinstance(previous, list) or any(not isinstance(value, str) or not GSE.fullmatch(value)
                                                         for value in previous):
                    raise ValueError(f'{source} has invalid {field} for {gsm}.')
                saved[field] = json.dumps(sorted(set(previous) | {gse}))
            for field, keys in EXPORT_FIELDS.items():
                if not saved.get(field, '').strip():
                    saved[field] = field_values(record, keys)
            # Capture any BioSample accession already present in the GSM record,
            # and use the existing GEO biological-material fallback. No refetch.
            fill_biosample_fields(saved, ('', ''), geo_biosample_links(record))
            if new:
                for field in ('sample_class', 'cohort_group'):
                    if field in columns:
                        saved[field] = 'unresolved'
    # Check that no accepted GSE is written without exactly its validated GSMs.
    actual = defaultdict(set)
    for gsm, saved in rows.items():
        memberships = json.loads(saved.get('gse_ids') or '[]')
        if not isinstance(memberships, list):
            raise ValueError(f'{source} has invalid gse_ids for {gsm}.')
        for gse in set(memberships).intersection(roster):
            actual[gse].add(gsm)
    if any(actual[gse] != expected for gse, expected in roster.items()):
        raise ValueError('The existing sample CSV conflicts with an accepted study roster; no CSVs were changed.')
    return columns, list(rows.values())


def write_catalog_pair(study_path, study_fields, studies, sample_path, sample_fields, samples):
    """Stage both CSVs, then publish; roll back if either replacement fails."""
    if study_path.resolve() == sample_path.resolve():
        raise ValueError('Study and sample CSV paths must be different.')
    # Publish samples first so a study is not exposed before its GSM rows.
    tables = [(sample_path, sample_fields, samples), (study_path, study_fields, studies)]
    staged, backups, published = {}, {}, []
    preserve = False
    try:
        for path, fields, rows in tables:
            path.parent.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile('w', encoding='utf-8-sig', newline='', dir=path.parent,
                                    prefix=f'{path.stem}_staged_', suffix='.csv', delete=False) as handle:
                staged[path] = Path(handle.name)
                writer = csv.DictWriter(handle, fieldnames=fields)
                writer.writeheader()
                writer.writerows(rows)
            if path.exists():
                with NamedTemporaryFile(dir=path.parent, prefix=f'{path.stem}_backup_', suffix='.csv',
                                        delete=False) as handle:
                    backups[path] = Path(handle.name)
                shutil.copy2(path, backups[path])
        for path, _, _ in tables:
            staged[path].replace(path)
            published.append(path)
    except BaseException:
        for path in reversed(published):
            try:
                if path in backups:
                    backups[path].replace(path)
                else:
                    path.unlink()
            except OSError:
                preserve = True
                print(f'Could not restore {path}; recovery files: {backups}', file=sys.stderr)
        raise
    finally:
        if not preserve:
            for temporary in (*staged.values(), *backups.values()):
                temporary.unlink(missing_ok=True)
    print(f'Saved {len(studies)} study rows to {study_path.resolve()}')
    print(f'Saved {len(samples)} unique GSM rows to {sample_path.resolve()}')
    return True


def save_accepted_results(study_path, sample_path, new_rows, accepted_samples, *, merge):
    """Merge a batch of fully accepted studies and samples as a paired catalog."""
    fields = [*FIELDS[:7], *COUNT_FIELDS, *FIELDS[7:]]
    previous_fields, existing = read_catalog_rows(study_path) if merge and study_path.is_file() else ([], [])
    retired = RETIRED_STUDY_FIELDS.intersection(previous_fields)
    for row in existing:
        for field in retired:
            row.pop(field, None)
    fields = list(dict.fromkeys(field for field in previous_fields + fields if field not in retired))
    existing_gse = [row['gse'].strip().upper() for row in existing]
    new_gse = [row['gse'] for row in new_rows]
    if len(set(existing_gse + new_gse)) != len(existing_gse) + len(new_gse):
        raise ValueError('Duplicate GSE accessions in the paired catalog; no CSVs were changed.')
    sample_fields, samples = merge_accepted_samples(sample_path, new_rows, accepted_samples, merge=merge)
    study_rows = [{key: value for key, value in row.items() if key != 'conditions_by_gsm'} for row in new_rows]
    return write_catalog_pair(study_path, fields, existing + study_rows, sample_path, sample_fields, samples)


def write_catalog(path, fields, rows):
    with NamedTemporaryFile('w', encoding='utf-8-sig', newline='', dir=path.parent,
                            prefix=f'{path.stem}_staged_', suffix='.csv', delete=False) as handle:
        staged = Path(handle.name)
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    try:
        staged.replace(path)
    except PermissionError:
        print(f'Could not replace {path}. Complete results saved to {staged.resolve()}', file=sys.stderr)
        return False
    print(f'Saved {len(rows)} rows to {path.resolve()}')
    return True


SAMPLE_ASSAY_TEXT_FIELDS = ('title', 'description', 'characteristics', 'data_processing', 'instrument_model')
PROCESSING_LIBRARY_STRATEGY = re.compile(
    r"^[ \t]*(?:[*-][ \t]*)?library[ _-]+strategy[ \t]*[:=][ \t]*(?P<strategy>[^\r\n]+)",
    re.I | re.M,
)
GENE_COUNT_QUANTIFICATION = re.compile(r"\b(?:htseq(?: count)?|featurecounts|gene counts?)\b")
SAMPLE_COUNT_OUTPUT = re.compile(
    r"\bcounts?\b[^.;]{0,100}\b(?:per sample|(?:of|for) (?:each|every) sample|in all samples|samples in columns)\b"
)
CELL_LEVEL_OUTPUT = re.compile(r"\b(?:feature barcode|atac fragments?)\b")


def bulk_sample_library(sample):
    return (
        rna_seq_strategy(sample) == 'rnaseq'
        and normalize_seq_text(sample.get('library_source', '')) == 'transcriptomic'
    )


def has_bulk_sample_counts(sample):
    source = normalize_seq_text(sample.get('library_source', ''))
    if rna_seq_strategy(sample) != 'rnaseq' or source not in ('transcriptomic', 'other'):
        return False
    processing = normalize_seq_text(sample.get('data_processing', ''))
    evidence = normalize_seq_text(' '.join(sample.get(field, '') for field in SAMPLE_ASSAY_TEXT_FIELDS))
    return bool(
        GENE_COUNT_QUANTIFICATION.search(processing)
        and SAMPLE_COUNT_OUTPUT.search(processing)
        and not any(pattern.search(evidence) for pattern in (
            BULK_DEFAULT_BLOCKER, SINGLE_CELL_LIBRARY, CELL_COUNTS, CELL_RESOLVED_CONTEXT, CELL_LEVEL_OUTPUT,
            RIBO_SEQ_METHOD, CATALOG_RNA_ASSAY, MULTIOMICS_ASSAY,
        ))
    )


def processing_library_seq_type(sample, evidence):
    strategies = PROCESSING_LIBRARY_STRATEGY.findall(sample.get('data_processing', ''))
    if not strategies:
        return UNKNOWN_SEQ
    raw_title = sample.get('title', '')
    title = normalize_seq_text(raw_title)
    title_type = catalog_title_seq_type(raw_title)
    labels = set()
    for raw_strategy in strategies:
        raw_strategy = raw_strategy.strip().rstrip('.')
        strategy = normalize_seq_text(raw_strategy).removesuffix(' (rna seq)')
        declared = {'library_strategy': raw_strategy, 'library_source': sample.get('library_source', '')}
        label = CATALOG_LIBRARY_TYPES.get(rna_seq_strategy(declared), UNKNOWN_SEQ)
        if label == UNKNOWN_SEQ:
            if bulk_sample_library(declared):
                label = CATALOG_BULK_SEQ
            else:
                label = catalog_text_seq_type(strategy)
                if label == UNKNOWN_SEQ:
                    label = catalog_suffix_seq_type(raw_strategy, strategy)
        if label == MULTIOMICS_SEQ and not PROTEIN_FEATURES.search(evidence):
            continue
        if label == RIBO_SEQ and (
            RNA_SEQ.search(title) or OTHER_FOOTPRINTING_ASSAY.search(title) or POLYSOME_PROFILING.search(title)
            or RIBO_SEQ_INPUT_TITLE.match(raw_title)
            or RIBO_SEQ_INPUT_LIBRARY.search(normalize_seq_text(sample.get('characteristics', '')))
        ):
            continue
        if label != UNKNOWN_SEQ and title_type in (UNKNOWN_SEQ, label):
            labels.add(label)
    return next(iter(labels)) if len(labels) == 1 else UNKNOWN_SEQ


def sample_catalog_seq_type(sample):
    if normalize_seq_text(sample.get('library_selection', '')) == 'cage':
        return CAGE_SEQ
    evidence = normalize_seq_text(' '.join(sample.get(field, '') for field in SAMPLE_ASSAY_TEXT_FIELDS))
    if MULTIOMICS_ASSAY.search(evidence) and PROTEIN_FEATURES.search(evidence):
        return MULTIOMICS_SEQ
    if normalize_seq_text(sample.get('library_source', '')) == 'transcriptomic single cell':
        return SINGLE_CELL_SEQ
    if bulk_sample_library(sample):
        return CATALOG_BULK_SEQ
    strategy = rna_seq_strategy(sample)
    if strategy in ('', 'other') and has_ncounter_evidence(evidence):
        return NCOUNTER_SEQ
    if strategy in CATALOG_LIBRARY_TYPES:
        return CATALOG_LIBRARY_TYPES[strategy]
    processing_type = processing_library_seq_type(sample, evidence)
    if processing_type == UNKNOWN_SEQ and has_bulk_sample_counts(sample):
        return CATALOG_BULK_SEQ
    if (processing_type == UNKNOWN_SEQ and strategy in ('', 'other')
            and normalize_seq_text(sample.get('library_source', '')) == 'transcriptomic'):
        # A standalone assay name in the sample description identifies that library.
        for line in sample.get('description', '').splitlines():
            assay = ADDITIONAL_STUDY_ASSAYS.fullmatch(normalize_seq_text(line))
            if assay and assay.lastgroup == LONG_READ_RNA_SEQ:
                return LONG_READ_RNA_SEQ
    return processing_type


def saved_samples_by_study(sample_csv, accessions):
    _, samples = read_sample_export(sample_csv)
    by_study = defaultdict(list)
    for sample in samples.values():
        for accession in accessions.intersection(GSE.findall(sample['gse_ids'])):
            by_study[accession].append(sample)
    return by_study


def make_condition_classifier(mode):
    if mode == 'sample-first':
        from siftgeo.grouping import SampleFirst
        return SampleFirst(lambda: make_condition_classifier('llm'), geo=sys.modules[__name__])
    if mode not in ('llm', 'review'):
        raise ValueError('Select review, llm or sample-first annotation.')
    # Lazy import keeps unrelated metadata audits and app helpers independent
    # of API credentials/dependencies.
    try:
        from llm_condition_classifier import OpenAIConditionClassifier, OpenAIReviewClassifier
    except ImportError as exc:
        raise ValueError('Install the GEO script requirements before using the OpenAI classifier.') from exc
    return (OpenAIReviewClassifier if mode == 'review' else OpenAIConditionClassifier).from_env()


def backfill_conditions(source, output, *, sample_csv, classifier, limit=5, only_unresolved=False):
    """Write a separate review CSV with the primary LLM's study annotations."""
    if sample_csv is None or output is None:
        raise ValueError('--classify-conditions requires sample metadata and an explicit review --output CSV.')
    if classifier is None:
        raise ValueError('Study annotation review requires an LLM classifier.')
    if output.resolve() in {source.resolve(), sample_csv.resolve()}:
        raise ValueError('Choose a separate review output; the curated study/sample CSVs will not be overwritten.')
    if output.exists():
        raise ValueError('Choose a new review output CSV rather than replacing an existing file.')
    if not 1 <= limit <= 10000:
        raise ValueError('--limit must be between 1 and 10000.')
    fields, rows = read_catalog_rows(source)
    if 'sample_count' not in fields:
        raise ValueError(f'{source} must contain sample_count.')
    accessions = {row['gse'].strip().upper() for row in rows}
    if len(accessions) != len(rows) or any(not GSE.fullmatch(gse) for gse in accessions):
        raise ValueError(f'{source} must contain unique GSE accessions.')
    def unresolved(row):
        if row.get('condition_status') == 'review':
            return True
        if 'conditions' in row:
            return not row['conditions'].strip()
        comparisons = (row.get('comparisons') or '').casefold()
        return 'unresolved comparison groups' in comparisons or 'gsm groups unresolved' in comparisons

    selection = [row for row in rows if not only_unresolved or unresolved(row)][:limit]
    by_study = saved_samples_by_study(sample_csv, {row['gse'].strip().upper() for row in selection})
    for index, row in enumerate(selection, 1):
        gse = row['gse'].strip().upper()
        records = by_study[gse]
        row.update(classifier.classify_study(row, records))
        row.pop('comparisons', None)
        for field in RETIRED_STUDY_FIELDS:
            row.pop(field, None)
        print(f'Classified {index}/{len(selection)}: {gse}', flush=True)
    # The review file contains only selected records, so it cannot be
    # mistaken for a complete, fully LLM-classified catalog.
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = ['conditions' if field == 'comparisons' else field for field in fields if field not in RETIRED_STUDY_FIELDS]
    return int(not write_catalog(output, list(dict.fromkeys([*fields, *LLM_ANNOTATION_FIELDS])), selection))


def backfill_study_flag(source, output, field, *, sample_csv=None):
    classify_study, classify_samples = STUDY_FLAGS[field]
    fields, rows = read_catalog_rows(source)
    if not {'title', 'geo_overall_design'}.intersection(fields):
        raise ValueError(f'{source} must have a title or geo_overall_design column')
    accessions = {(row['gse'] or '').strip().upper() for row in rows}
    if len(accessions) != len(rows) or any(not GSE.fullmatch(gse) for gse in accessions):
        raise ValueError(f'{source} must contain unique GSE accessions')

    by_study = {}
    if sample_csv is not None:
        if sample_csv.resolve() == output.resolve():
            raise ValueError('Choose a study output path separate from the sample metadata CSV')
        by_study = saved_samples_by_study(sample_csv, accessions)

    unresolved = {}
    for row in rows:
        accession = row['gse'].strip().upper()
        row[field] = (classify_samples(by_study.get(accession, ()))
                      or classify_study(row, summary=row.get('geo_summary')))
        if not row[field] and not row.get('geo_summary'):
            unresolved[accession] = row
    if unresolved:
        print(f'Checking GEO summaries for {len(unresolved):,} studies without evidence for {field}.', flush=True)
        summaries = fetch_series_summaries(unresolved)
        if missing := unresolved.keys() - summaries.keys():
            raise ValueError(f'GEO did not return {len(missing):,} requested summaries')
        for accession, row in unresolved.items():
            row[field] = classify_study(row, summary=summaries[accession])
    fields = list(dict.fromkeys([*fields, field]))
    return int(not write_catalog(output, fields, rows))


AUDIT_FIELDS = ('gse', 'title', 'status', 'reason', 'gsm', 'detail')
ACCESSION_AUDIT_FIELDS = (
    'gse', 'title', 'crc_status', 'evidence_field', 'evidence_gsm', 'evidence', 'reason',
    'cohort_status', 'cohort_flags', 'cohort_gsm', 'cohort_evidence', 'species', 'species_flag',
    'experiment_type', 'assay_flag', 'sample_count', 'samples_reviewed', 'metadata_source', 'lookup_error',
)
AUDIT_COLON_TUMOR = rf'\b{CRC_SITE} tumou?rs?\b'
AUDIT_SUMMARY_TRANSITION = re.compile(r'\b(?:here we|in this study|in this work|in the present study)\b')
AUDIT_PRIOR_RESEARCH = re.compile(rf'{CRC_PRIOR_RESEARCH.pattern}|\b(?:we|others) previously\b')
AUDIT_OTHER_RESEARCH = re.compile(
    r'\b(?:another|other|one) (?:research (?:groups?|teams?)|researchers?|investigators?|studies)\b'
    r'|\b(?:it has been|it was) (?:reported|shown)\b'
)
AUDIT_NON_DISEASE_CRC = re.compile(
    r'\b(?:core (?:transcriptional )?regulatory circuit\w*|crc modules?)\b'
)
AUDIT_SUMMARY_HEADING = re.compile(r'^background(?: and aims)?\s*[:.]?\s+')
AUDIT_CURRENT_ANALYSIS = re.compile(r'\b(?:we|this study) (?:re)?(?:analy[sz]ed|examined|profiled|studied)\b')
AUDIT_LOOKUP_ERRORS = (OSError, HTTPException, ValueError)
ACCESSION_AUDIT_VERSION = 3


def read_study_accessions(path):
    words = path.read_text(encoding='utf-8-sig').upper().split()
    accessions = list(dict.fromkeys(word for word in words if word != 'GSE'))
    if any(not GSE.fullmatch(accession) for accession in accessions):
        raise ValueError('The accession file must contain only GSE accessions and an optional gse header')
    return accessions


def accession_audit_phrase(config):
    _, disease = study_search_phrases(config)
    return re.compile(rf'(?:{disease.pattern}|{AUDIT_COLON_TUMOR})')


def accession_summary_focus(text, phrase):
    text = AUDIT_SUMMARY_HEADING.sub('', text)
    if reference := AUDIT_OTHER_RESEARCH.search(text):
        transition = AUDIT_SUMMARY_TRANSITION.search(text)
        if transition and transition.start() > reference.start():
            text = text[transition.start():]
        elif not AUDIT_CURRENT_ANALYSIS.search(text[:reference.start()]):
            return False
    if AUDIT_NON_DISEASE_CRC.search(text):
        text = re.sub(r'\bcrc\b', ' ', text)
    match = phrase.search(text)
    return (not (match and CANCER_HISTORY_OR_NEGATION.search(text[:match.start()]))
            and crc_study_topic(text, phrase, from_summary=True))


def accession_crc_evidence(text, phrase, *, from_summary=False):
    for sentence in re.split(r'(?<=[.!?;])\s+|\n+', text):
        normalized = normalize_seq_text(sentence)
        if prior := AUDIT_PRIOR_RESEARCH.search(normalized):
            transition = AUDIT_SUMMARY_TRANSITION.search(normalized)
            if transition and transition.start() > prior.start():
                normalized = normalized[transition.start():]
            elif not AUDIT_CURRENT_ANALYSIS.search(normalized[:prior.start()]):
                continue
        # A negated diagnosis and the ancestry of a cell line alone do not
        # show that a study investigated CRC.
        match = phrase.search(normalized)
        if match and CANCER_HISTORY_OR_NEGATION.search(normalized[:match.start()]):
            continue
        if (crc_study_topic(normalized, phrase, from_summary=from_summary)
                and (not from_summary or accession_summary_focus(normalized, phrase))):
            return sentence.strip()[:500]
    return ''


def accession_sample_evidence(sample, phrase):
    specimen = {
        name: field_values(sample, EXPORT_FIELDS[name])
        for name in ('title', 'source_name', 'characteristics')
    }
    if sample_has_cell_line(specimen):
        return ''
    for value in specimen.values():
        for line in value.splitlines():
            normalized = normalize_seq_text(line)
            for match in phrase.finditer(normalized):
                if not CANCER_HISTORY_OR_NEGATION.search(normalized[:match.start()]):
                    return line[:500]
    return ''


def accession_cohort_cancer(sample):
    label = other_cancer_label(sample)
    if label:
        return label
    # Matched normal tissue can still identify a different cancer cohort
    # through the donor's explicit primary diagnosis.
    for value in field_values(sample, EXPORT_FIELDS['characteristics']).splitlines():
        for item in re.split(r'[,;](?=\s*[\w /_-]+:)', value):
            field, _, diagnosis = item.partition(':')
            name = normalize_seq_text(field)
            if name not in PRIMARY_CANCER_FIELDS | CLINICAL_COHORT_FIELDS:
                continue
            text = normalize_seq_text(diagnosis)
            for match in NON_CRC_CANCER.finditer(text):
                if not (CANCER_HISTORY_OR_NEGATION.search(text[:match.start()])
                        or CRC_ORIGIN.match(text, match.end())):
                    return match[0]
            if name in PRIMARY_CANCER_FIELDS and NON_CRC_CANCER_TYPE.fullmatch(text):
                return diagnosis.strip()
    return ''


def accession_audit_result(gse, series, config, phrase, load_samples, source='GEO'):
    result = dict.fromkeys(ACCESSION_AUDIT_FIELDS, '')
    title, design, summary = (series[key] for key in ('title', 'overall_design', 'summary'))
    expected = set(series['sample_id'])
    species = set(series.get('sample_organism', ()))
    types = series['type']
    result.update(gse=gse, title=title, sample_count=len(expected), metadata_source=source,
                  experiment_type='; '.join(types), samples_reviewed=0)

    for field, value in (('title', title), ('overall_design', design)):
        if evidence := accession_crc_evidence(value, phrase):
            result.update(evidence_field=field, evidence=evidence)
            break
    try:
        samples = load_samples()
        if samples.keys() != expected:
            result['lookup_error'] = f'GEO returned metadata for {len(samples)} of {len(expected)} listed samples.'
    except AUDIT_LOOKUP_ERRORS as exc:
        samples = {}
        result['lookup_error'] = f'GSM lookup: {exc}'[:500]
    result['samples_reviewed'] = len(samples)
    cohorts = {}
    collect_species = not species
    for gsm, sample in samples.items():
        if collect_species:
            species.update(field_values(sample, EXPORT_FIELDS['organism']).splitlines())
        if cancer := accession_cohort_cancer(sample):
            cohorts.setdefault('non_colorectal_cancer', (gsm, cancer))
        if disease := other_disease_label(sample):
            cohorts.setdefault('non_crc_disease_cohort', (gsm, disease))
        if not result['evidence_field'] and (evidence := accession_sample_evidence(sample, phrase)):
            result.update(evidence_field='sample', evidence_gsm=gsm, evidence=evidence)
    if not result['evidence_field'] and (evidence := accession_crc_evidence(summary, phrase, from_summary=True)):
        result.update(evidence_field='summary', evidence=evidence)

    if result['evidence_field']:
        result.update(crc_status='CRC-related', reason=f'CRC evidence in {result["evidence_field"]}.')
    elif result['lookup_error'] or not title:
        result.update(crc_status='unverified', reason='GEO metadata is incomplete for the CRC review.')
    else:
        result.update(crc_status='no CRC evidence found',
                      reason='No qualifying CRC focus in the GEO title, design, samples, or summary.')
    result.update(
        cohort_status='flagged' if cohorts else 'unverified' if result['lookup_error'] else 'no other cohort found',
        cohort_flags='; '.join(cohorts),
        cohort_gsm='; '.join(dict.fromkeys(gsm for gsm, _ in cohorts.values())),
        cohort_evidence='; '.join(f'{gsm}: {label}' for gsm, label in cohorts.values()),
        species='; '.join(sorted(species)),
        species_flag=('unverified' if not species else 'match'
                      if {item.casefold() for item in species} == {config['species'].casefold()} else 'mismatch'),
        assay_flag=('unverified' if not types else 'match'
                    if config['assay'].casefold() in {item.casefold() for item in types} else 'mismatch'),
    )
    return result


def audit_accession(gse, config, phrase, pace, saved_samples=None, snapshot_samples=None):
    try:
        series = fetch_geo_series(gse, before_request=pace)
    except AUDIT_LOOKUP_ERRORS as exc:
        result = dict.fromkeys(ACCESSION_AUDIT_FIELDS, '')
        result.update(gse=gse, crc_status='unverified', reason='GEO Series record could not be retrieved.',
                      species_flag='unverified', assay_flag='unverified', cohort_status='unverified',
                      lookup_error=f'Series lookup: {exc}'[:500], metadata_source='GEO')
        return result

    fields = {field: '\n'.join(series_values(series, field)) for field in ('title', 'overall_design', 'summary')}
    fields.update({field: series_values(series, field) for field in ('sample_id', 'sample_organism', 'type')})
    source = 'GEO'

    def load_samples():
        nonlocal source
        expected = {gsm.upper() for gsm in SERIES_SAMPLE.findall(series)}
        if not expected:
            return fetch_study(gse, pace, series=series)[0]
        for cache, label in ((snapshot_samples, 'GEOmetadb GSM snapshot'), (saved_samples, 'saved GSM metadata')):
            if cache is not None and expected <= cache.keys():
                records = {gsm: cache[gsm] for gsm in fields['sample_id']}
                if all(sample.get('title') for sample in records.values()):
                    source = f'GEO Series and {label}'
                    return records
        return parse_samples(request_geo_text(gse, 'gsm', 60, pace), expected)

    result = accession_audit_result(gse, fields, config, phrase, load_samples)
    result['metadata_source'] = source
    return result


def geo_accession_summaries(accessions, pace):
    # Use one ESummary request for the batch and verify each returned accession.
    ids = ','.join(str(200_000_000 + int(gse[3:])) for gse in accessions)
    try:
        result = entrez_json('esummary', id=ids, before_request=pace)['result']
    except (*AUDIT_LOOKUP_ERRORS, KeyError) as exc:
        print(f'Could not compare the snapshot with GEO ESummary for this batch: {exc}', file=sys.stderr)
        return {}
    wanted = set(accessions)
    return {record['accession']: record for uid in result.get('uids', ())
            if isinstance(record := result.get(uid), dict) and record.get('accession') in wanted}


def snapshot_text_matches(old, current):
    def words(value):
        return re.findall(r'\w+', html.unescape(value or '').casefold())

    return words(old) == words(current)


def snapshot_audit_batch(conn, accessions, pace):
    placeholders = ','.join('?' for _ in accessions)
    series = {gse: (title, design, summary, assay) for gse, title, design, summary, assay in conn.execute(
        f'SELECT gse, title, overall_design, summary, type FROM gse WHERE gse IN ({placeholders})', accessions
    )}
    if not series:
        return {}, {}
    summaries = geo_accession_summaries(list(series), pace)
    fields = ('title', 'source_name_ch1', 'source_name_ch2', 'characteristics_ch1', 'characteristics_ch2',
              'organism_ch1', 'organism_ch2')
    columns = ', '.join(f'gsm.{name}' for name in fields)
    samples = defaultdict(dict)
    for gse, gsm, *values in conn.execute(
        f'SELECT gse_gsm.gse, gse_gsm.gsm, {columns} '
        'FROM gse_gsm LEFT JOIN gsm ON gsm.gsm = gse_gsm.gsm '
        f'WHERE gse_gsm.gse IN ({placeholders})', accessions
    ):
        samples[gse][gsm] = {field: value.splitlines() for field, value in zip(fields, values) if value}

    verified = {}
    for gse, (title, design, summary, assay) in series.items():
        latest = summaries.get(gse)
        records = samples[gse]
        if not latest or not records or not all(sample.get('title') for sample in records.values()):
            continue
        types = [part.strip() for part in re.split(r'[;\n]+', assay or '') if part.strip()]
        latest_types = {part.strip().casefold() for part in (latest.get('gdstype') or '').split(';') if part.strip()}
        if (not snapshot_text_matches(title, latest.get('title'))
                or not snapshot_text_matches(summary, latest.get('summary'))
                or {item.casefold() for item in types} != latest_types
                or latest.get('n_samples') != len(records)):
            continue
        listed = {sample.get('accession') for sample in latest.get('samples', ()) if isinstance(sample, dict)}
        if len(listed) == len(records) and listed != records.keys():
            continue
        verified[gse] = (
            {'title': latest['title'], 'overall_design': design or '', 'summary': latest.get('summary') or '',
             'sample_id': list(records), 'type': types},
            records,
        )
    return verified, samples


def accession_audit_fingerprint(accessions, config, sample_csv, snapshot, *, version=ACCESSION_AUDIT_VERSION):
    def source_stamp(path):
        if not path:
            return None
        info = path.stat()
        return str(path.resolve()), info.st_size, info.st_mtime_ns

    return hashlib.sha256(json.dumps({'version': version, 'accessions': accessions, 'config': config,
                                     'snapshot': source_stamp(snapshot), 'sample_csv': source_stamp(sample_csv),
                                     'crc_cell_line_reference': hashlib.sha256(CRC_CELL_LINE_REFERENCE.read_bytes()).hexdigest(),
                                     'fields': ACCESSION_AUDIT_FIELDS}, sort_keys=True).encode()).hexdigest()


def audit_accessions(accession_file, output, config, sample_csv=None, snapshot=None):
    accessions = read_study_accessions(accession_file)
    if not accessions:
        raise ValueError('Provide at least one GSE accession to audit.')
    if output.exists():
        raise FileExistsError(f'Audit output already exists: {output}. Choose a new report path.')
    checkpoint = output.with_suffix(output.suffix + '.checkpoint.sqlite')
    stamp = accession_audit_fingerprint(accessions, config, sample_csv, snapshot)
    phrase = accession_audit_phrase(config)
    pace = sample_request_pacer()
    saved_samples = None
    if sample_csv:
        columns, exports = read_sample_export(sample_csv)
        sample_columns = {name: keys[0] for name, keys in EXPORT_FIELDS.items()
                          if keys[0] in SAMPLE_SEARCH_FIELDS or name == 'organism'}
        if missing := sample_columns.keys() - set(columns):
            raise ValueError(f'{sample_csv} is missing audit columns: {", ".join(sorted(missing))}.')
        saved_samples = {gsm: {key: sample[name].splitlines() for name, key in sample_columns.items()}
                         for gsm, sample in exports.items()}
    snapshot_connection = (closing(sqlite3.connect(snapshot.resolve().as_uri() + '?mode=ro', uri=True))
                           if snapshot else nullcontext())
    with closing(sqlite3.connect(checkpoint)) as conn, snapshot_connection as snapshot_db:
        conn.execute('CREATE TABLE IF NOT EXISTS audit_run (fingerprint TEXT PRIMARY KEY)')
        conn.execute('CREATE TABLE IF NOT EXISTS audit_results (gse TEXT PRIMARY KEY, record TEXT NOT NULL)')
        existing = {row[0] for row in conn.execute('SELECT fingerprint FROM audit_run')}
        if existing and existing != {stamp}:
            raise ValueError(f'{checkpoint} is for a different accession list or audit configuration.')
        conn.execute('INSERT OR IGNORE INTO audit_run VALUES (?)', (stamp,))
        conn.commit()
        results = {gse: json.loads(row) for gse, row in conn.execute('SELECT gse, record FROM audit_results')}
        if results.keys() - set(accessions):
            raise ValueError(f'{checkpoint} contains accessions outside this audit.')
        counts = Counter(row['crc_status'] for row in results.values())
        print(f'Auditing {len(accessions):,} GSEs. {len(results):,} already saved in {checkpoint.name}.', flush=True)
        pending = iter(gse for gse in accessions if gse not in results)
        with ThreadPoolExecutor(max_workers=6) as pool:
            while batch := list(islice(pending, 200)):
                cached, snapshot_samples = snapshot_audit_batch(snapshot_db, batch, pace) if snapshot else ({}, {})
                jobs = []
                for gse in batch:
                    if gse in cached:
                        fields, samples = cached[gse]
                        jobs.append(pool.submit(accession_audit_result, gse, fields, config, phrase,
                                                lambda records=samples: records,
                                                'GEOmetadb snapshot with current GEO Series listing checked'))
                    else:
                        jobs.append(pool.submit(audit_accession, gse, config, phrase, pace, saved_samples,
                                                snapshot_samples.get(gse)))
                for job in as_completed(jobs):
                    result = job.result()
                    gse = result['gse']
                    conn.execute('INSERT OR IGNORE INTO audit_results VALUES (?, ?)', (gse, json.dumps(result)))
                    results[gse] = result
                    counts[result['crc_status']] += 1
                    if len(results) % 25 == 0:
                        conn.commit()
                    if len(results) % 250 == 0 or len(results) == len(accessions):
                        print(f'Audited {len(results):,}/{len(accessions):,} GSEs. {dict(counts)}', flush=True)
                conn.commit()
        records = [results[gse] for gse in accessions]
        if not write_catalog(output, ACCESSION_AUDIT_FIELDS, records):
            return 1
        fields, saved = read_catalog_rows(output)
        if fields != list(ACCESSION_AUDIT_FIELDS) or [row['gse'] for row in saved] != accessions:
            raise ValueError(f'Could not verify every audited accession in {output}.')
    print(f'Verified {len(accessions):,} unique GSEs in {output.resolve()}. {dict(counts)}', flush=True)
    return 0


def audit_catalog(catalog, sample_csv, config, output=None):
    """Replay post-discovery screening on saved Series and report exclusions and lookup gaps."""
    if output is not None and output.exists():
        raise FileExistsError(f'Audit output already exists: {output}. Choose a new report path.')
    fields, rows = read_catalog_rows(catalog)
    required = {'gse', 'title', 'sample_count', 'geo_species', 'geo_experiment_type', 'geo_overall_design'}
    if missing := required - set(fields):
        raise ValueError(f'{catalog} is missing audit columns: {", ".join(sorted(missing))}.')
    accessions = {row['gse'] for row in rows}
    if len(accessions) != len(rows) or any(not GSE.fullmatch(gse or '') for gse in accessions):
        raise ValueError(f'{catalog} must contain unique GSE accessions.')

    columns, saved_samples = read_sample_export(sample_csv)
    sample_columns = {
        name: keys[0] for name, keys in EXPORT_FIELDS.items() if keys[0] in SAMPLE_SEARCH_FIELDS
    }
    if missing := sample_columns.keys() - set(columns):
        raise ValueError(f'{sample_csv} is missing audit columns: {", ".join(sorted(missing))}.')
    library_columns = {name: EXPORT_FIELDS[name][0] for name in LIBRARY_FILTER_FIELDS if config.get(name)}
    cached_library_fields = library_columns.keys() <= set(columns)
    if cached_library_fields:
        sample_columns.update(library_columns)
    by_study = defaultdict(dict)
    for gsm, sample in saved_samples.items():
        memberships = json.loads(sample['gse_ids'])
        if not isinstance(memberships, list) or any(not isinstance(gse, str) or not GSE.fullmatch(gse)
                                                    for gse in memberships):
            raise ValueError(f'{sample_csv} has invalid study memberships for {gsm}.')
        record = {key: sample[name].splitlines() for name, key in sample_columns.items()}
        for gse in accessions.intersection(memberships):
            by_study[gse][gsm] = record

    pace = sample_request_pacer()
    phrases = study_search_phrases(config)

    def audit_row(row):
        def samples_for_study():
            saved = by_study.get(row['gse'], {})
            expected = row['sample_count'].strip()
            if (cached_library_fields and expected.isdecimal() and int(expected) == len(saved)
                    and all(s.get('title') for s in saved.values())):
                return saved
            return fetch_study(row['gse'], pace)[0]

        def summary_for_study():
            if summary := row.get('geo_summary'):
                return summary
            series = fetch_geo_series(row['gse'], before_request=pace)
            return '\n'.join(series_values(series, 'summary'))

        status, reason, gsm, detail = screen_study(row, config, phrases, samples_for_study,
                                                   load_summary=summary_for_study)
        return dict(zip(AUDIT_FIELDS, (row['gse'], row['title'], status, reason, gsm, detail)))

    findings = []
    counts = Counter()
    with ThreadPoolExecutor(max_workers=4) as pool:
        for index, result in enumerate(pool.map(audit_row, rows), 1):
            counts[result['status']] += 1
            if result['status'] != 'eligible':
                findings.append(result)
            if index % 250 == 0:
                print(f'Audited {index:,} of {len(rows):,} studies.', file=sys.stderr, flush=True)

    def write_findings(stream):
        writer = csv.DictWriter(stream, fieldnames=AUDIT_FIELDS)
        writer.writeheader()
        writer.writerows(findings)

    if output is None:
        write_findings(sys.stdout)
    else:
        with output.open('x', encoding='utf-8-sig', newline='') as stream:
            write_findings(stream)
        print(f'Audit report saved to {output.resolve()}', file=sys.stderr)
    print(f'Audited {len(rows):,} studies. {counts["eligible"]:,} eligible, {counts["excluded"]:,} excluded, '
          f'{counts["unverified"]:,} unverified.', file=sys.stderr)
    return 0


def run_search(args, parser):
    if getattr(args, 'crc_relevance', 'rules') == 'llm' and any((args.audit, args.accession_file, args.overall_design,
                                                               args.cell_lines_only, args.classify_conditions,
                                                               args.experiment_types)):
        parser.error('--crc-relevance llm is available only for configured discovery searches.')
    if args.audit_snapshot and not (args.audit and args.accession_file):
        parser.error('--audit-snapshot requires --audit --accession-file')
    if args.only_unresolved and not args.classify_conditions:
        parser.error('--only-unresolved requires --classify-conditions')
    if args.classify_conditions:
        if args.audit or args.merge or args.exclude_csv or args.output is None:
            parser.error('--classify-conditions requires a separate --output review CSV, not --audit or --merge')
        if args.input is None or args.sample_metadata is None:
            parser.error('--classify-conditions requires explicit --input and --sample-metadata CSV paths')
        try:
            source = args.input
            sample_csv = args.sample_metadata
            if args.output.resolve() in {source.resolve(), sample_csv.resolve()} or args.output.exists():
                parser.error('Choose a new review output CSV, separate from the existing study and sample metadata.')
            limit = 5 if args.limit is None else args.limit
            if not 1 <= limit <= 10000:
                parser.error('--limit must be between 1 and 10000')
            classifier = make_condition_classifier(args.condition_classifier)
            return backfill_conditions(source, args.output, sample_csv=sample_csv, classifier=classifier,
                                       limit=limit, only_unresolved=args.only_unresolved)
        except (OSError, ValueError, csv.Error) as exc:
            print(f'GEO condition classification failed: {exc}', file=sys.stderr)
            return 1
    if args.cell_lines_only:
        if args.input is None or args.audit or args.merge or args.exclude_csv or args.limit is not None:
            parser.error('--cell-lines-only requires --input for a saved catalog and accepts --output and --sample-metadata')
        try:
            return backfill_study_flag(args.input, args.output or args.input, 'contain_cell_lines',
                                       sample_csv=args.sample_metadata)
        except (OSError, ValueError, csv.Error) as exc:
            print(f'GEO cell-line backfill failed: {exc}', file=sys.stderr)
            return 1
    if args.audit:
        if args.overall_design or args.experiment_types or (args.accession_file and args.input):
            parser.error('--audit accepts either --input for a study catalog or --accession-file for GSE accessions')
        if args.merge or args.exclude_csv or args.limit is not None:
            parser.error('--audit screens the full input catalog and cannot be combined with --merge, --exclude-csv, or --limit')
        if args.accession_file is None and (args.input is None or args.sample_metadata is None):
            parser.error('--audit requires --accession-file or both --input and --sample-metadata CSV paths')
        try:
            config = load_search_config(args.config or DEFAULT_SEARCH_CONFIG)
            if args.accession_file:
                output = args.output or args.accession_file.with_suffix('.crc_audit.csv')
                return audit_accessions(args.accession_file, output, config, sample_csv=args.sample_metadata,
                                        snapshot=args.audit_snapshot)
            return audit_catalog(args.input, args.sample_metadata, config, args.output)
        except (OSError, ValueError, csv.Error, sqlite3.Error) as exc:
            print(f'GEO audit failed: {exc}', file=sys.stderr)
            return 1
    if args.sample_metadata:
        parser.error('--sample-metadata requires --audit or a study label backfill option')

    if args.overall_design or args.experiment_types:
        if args.merge or args.exclude_csv or args.limit is not None:
            parser.error('--merge, --exclude-csv, and --limit apply to catalog retrieval only')
        enrich = enrich_overall_design if args.overall_design else enrich_experiment_types
        try:
            return enrich(args.input or DEFAULT_ENRICHMENT_INPUT, args.output or DEFAULT_ENRICHMENT_OUTPUT)
        except (OSError, ValueError, csv.Error) as exc:
            print(f'GEO enrichment failed: {exc}', file=sys.stderr)
            return 1

    if args.input:
        parser.error('--input requires --audit, --overall-design, --experiment-types, or a study label backfill option')
    configured = args.accession_file is None
    if configured:
        try:
            import yaml
            from siftgeo.cli import discover
            path = args.config or DEFAULT_SEARCH_CONFIG
            raw = yaml.safe_load(path.read_text(encoding="utf-8-sig"))
            config = validate_search_config(raw, path)
            # Historical YAML without a mode selects the paired catalog pipeline.
            mode = args.mode or raw.get("mode", "screening")
            if args.limit is not None:
                config = validate_search_config({**raw, "limit": args.limit}, path)
            config["mode"] = mode
            if mode == "screening" and config["assay"].casefold() != "expression profiling by high throughput sequencing":
                parser.error("This assay supports --mode discovery only. RNA-Seq count verification is unavailable.")
            if mode == "discovery":
                if args.merge:
                    parser.error("Discovery records are immutable. Use --exclude-csv to skip previous hits.")
                if args.crc_relevance == "llm":
                    parser.error("Use python -m siftgeo screen on a discovery checkpoint to run the LLM.")
                excluded = None
                if args.exclude_csv:
                    _, existing = read_catalog_rows(args.exclude_csv)
                    excluded = {row["gse"].strip().upper() for row in existing}
                print(discover(config, original=raw, output=args.output, exclude=excluded))
                return 0
        except (OSError, HTTPException, KeyError, ValueError, csv.Error, yaml.YAMLError) as error:
            parser.error(str(error))
    limit = config["limit"] if configured else (10 if args.limit is None else args.limit)
    output = args.output or DEFAULT_CATALOG
    sample_output = output.with_name(f'{output.stem}_samples.csv') if configured else None
    merge = args.merge
    if configured:
        existing_studies, existing_samples = output.is_file(), sample_output.is_file()
        if existing_studies != existing_samples:
            parser.error('To merge a configured search, both study and companion sample CSVs must exist. '
                         f'Expected {output} and {sample_output}.')
        if existing_studies and not merge:
            parser.error('Paired output files already exist. Specify --merge or choose a new --output.')
    if not 1 <= limit <= 10000:
        parser.error('--limit must be between 1 and 10000')
    if args.exclude_csv and args.exclude_csv.resolve() == output.resolve() and not merge:
        parser.error('Use a separate --output CSV or add --merge to update the existing collection')

    if args.accession_file:
        try:
            accessions = read_study_accessions(args.accession_file)
        except (OSError, ValueError) as exc:
            parser.error(str(exc))
    try:
        excluded = set()
        if args.exclude_csv:
            _, existing = read_catalog_rows(args.exclude_csv)
            excluded.update(row['gse'].strip().upper() for row in existing)
        if merge and (not configured or output.is_file()):
            _, existing = read_catalog_rows(output)
            excluded.update(row['gse'].strip().upper() for row in existing
                            if not args.accession_file or (row.get('geo_species') or '').strip())
        if args.accession_file:
            accessions = [accession for accession in accessions if accession not in excluded]
            if not accessions:
                print('No new GSE accessions to retrieve.')
                return 0
            target = len(accessions)
            classifier = make_condition_classifier(args.condition_classifier)
            rows = retrieve_studies(accessions, excluded, limit=None, condition_classifier=classifier)
        else:
            classifier = make_condition_classifier(args.condition_classifier)
            query = build_search_query(config)
            print(f'Query: {query}\nExcluding {len(excluded)} saved accessions.', flush=True)
            print(f'Paired outputs: {output.resolve()} and {sample_output.resolve()}', flush=True)
            print(f'Study annotation classifier: OpenAI {classifier.model}', flush=True)
            relevance_options = {}
            if getattr(args, 'crc_relevance', 'rules') == 'llm':
                from llm_crc_relevance import OpenAICRCRelevanceClassifier
                relevance_classifier = OpenAICRCRelevanceClassifier.from_env()
                relevance_options['relevance_classifier'] = relevance_classifier
                print(f'CRC eligibility classifier: OpenAI {relevance_classifier.model}', flush=True)
            for field in LIBRARY_FILTER_FIELDS:
                if config.get(field):
                    print(f'GSM {field} filter: {", ".join(config[field])}', flush=True)
            target = limit
            accepted_samples = {}
            rows = retrieve_studies(search_accessions(query), excluded, limit=target, config=config,
                                    accepted_samples=accepted_samples, condition_classifier=classifier, **relevance_options)

        print(f'Retrieved {len(rows)} of {target} requested GEO series records.')
        if rows:
            saved = (save_accepted_results(output, sample_output, rows, accepted_samples, merge=merge)
                     if configured else save_results(output, rows, merge))
            if not saved:
                return 1
        return int(len(rows) != target)
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        print(f'GEO retrieval failed: {exc}', file=sys.stderr)
        return 1


# Batch file downloads

GIB = 1024 ** 3
GB = 10 ** 9
READ_BLOCK_BYTES = 1024 ** 2
RANGE_BYTES = 64 * READ_BLOCK_BYTES
RAW_STATUSES = {'raw_counts_reported', 'raw_and_normalized_indicated'}
MANIFEST_FIELDS = ('gse', 'kind', 'filename', 'status', 'bytes', 'path', 'url', 'detail')


class StorageLimit(Exception):
    """A transfer would exceed the available disk space."""


class FileSizeLimit(Exception):
    """A file exceeds the requested size limit."""


def selected_studies(args):
    if args.csv:
        with args.csv.open(encoding='utf-8-sig', newline='') as source:
            reader = csv.DictReader(source)
            needed = {'gse', 'count_status'} if args.reported_raw_counts else {'gse'}
            if not needed.issubset(reader.fieldnames or []):
                raise ValueError(f'{args.csv} is missing required columns: {", ".join(sorted(needed))}')
            accessions = [row['gse'] for row in reader
                          if not args.reported_raw_counts or row['count_status'] in RAW_STATUSES]
    else:
        accessions = args.accessions
    accessions = list(dict.fromkeys(value.strip().upper() for value in accessions))
    skipped = {value.strip().upper() for value in args.skip}
    if any(not GSE.fullmatch(study) for study in set(accessions) | skipped):
        raise ValueError('Provide one or more valid GSE accessions.')
    studies = [study for study in accessions if study not in skipped]
    if not studies:
        raise ValueError('No studies selected after applying exclusions.')
    return studies


def sample_files(gse, metadata, pace):
    expected = set(re.findall(r'^!Series_sample_id[ \t]*=[ \t]*(GSM\d+)', metadata, re.M))
    if not expected:
        return []
    text = request_geo_text(gse, 'gsm', 35, pace)
    returned = set(re.findall(r'^\^SAMPLE[ \t]*=[ \t]*(GSM\d+)', text, re.M))
    if not expected.issubset(returned):
        raise ValueError(f'GEO returned {len(expected & returned)} of {len(expected)} expected samples')
    entries, _ = extract_files(text, gse)
    return [entry for entry in entries if entry['level'] == 'sample' and entry['accession'] in expected]


def archive(entry, gse):
    return entry['level'] == 'series' and entry['filename'].casefold() == f'{gse}_RAW.tar'.casefold()


def discover(gse, pace):
    metadata, supplements, matrices, issues = '', [], [], []
    try:
        metadata = geo_metadata(gse, series_only=True, timeout=35, before_request=pace)
        supplements, _ = extract_files(metadata, gse)
        if not any(archive(entry, gse) and not entry['issue'] for entry in supplements):
            supplements += sample_files(gse, metadata, pace)
    except (OSError, ValueError, HTTPException) as exc:
        issues.append(('supplementary', str(exc)))
    try:
        pace()
        matrices = series_matrices(gse, refresh=True)
    except (OSError, ValueError, HTTPException) as exc:
        issues.append(('series matrix', str(exc)))
    if not matrices:
        # GEO can serve a matrix URL even when the directory listing is empty.
        platforms = dict.fromkeys(re.findall(r'^!Series_platform_id[ \t]*=[ \t]*(GPL\d+)', metadata, re.M))
        names = [f'{gse}_series_matrix.txt.gz']
        if len(platforms) > 1:
            names.extend(f'{gse}-{platform}_series_matrix.txt.gz' for platform in platforms)
        prefix = gse[:-3] + 'nnn' if len(gse) > 6 else 'GSEnnn'
        base = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/'
        matrices = [{'level': 'series matrix', 'accession': gse, 'filename': name,
                     'url': base + name, 'issue': '', 'probe': True} for name in names]
    return metadata, supplements, matrices, issues


def destination(folder, entry):
    name = entry['filename']
    is_reserved = getattr(os.path, 'isreserved', lambda value: Path(value).is_reserved())
    if (not name or name in ('.', '..') or name.endswith(('.', ' '))
            or any(char in '<>:"/\\|?*' or ord(char) < 32 for char in name)
            or is_reserved(name)):
        raise ValueError(f'Unsafe GEO filename: {name!r}')
    if entry['level'] == 'series matrix':
        return folder / 'series_matrix' / name
    if entry['level'] == 'sample':
        return folder / 'supplementary' / entry['accession'] / name
    return folder / 'supplementary' / name


def ranged_blocks(url, expected, headers, validator, pace, filename):
    for start in range(0, expected, RANGE_BYTES):
        end = min(start + RANGE_BYTES, expected) - 1
        range_headers = {**headers, 'Range': f'bytes={start}-{end}'}
        if validator:
            range_headers['If-Range'] = validator
        pace()
        with urlopen(Request(url, headers=range_headers), timeout=45) as response:
            secure_url(response.geturl())
            if response.status != 206 or response.headers.get('Content-Range') != f'bytes {start}-{end}/{expected}':
                raise HTTPException(f'GEO returned an invalid byte range for {filename}')
            remaining = end - start + 1
            while remaining:
                block = response.read(min(READ_BLOCK_BYTES, remaining))
                if not block:
                    raise HTTPException(f'GEO ended a byte range early for {filename}')
                remaining -= len(block)
                yield block
            if response.read(1):
                raise HTTPException(f'GEO returned too many bytes for {filename}')
        print(f'{filename} {end + 1:,}/{expected:,} bytes downloaded', flush=True)


def download_bulk_file(entry, target, pace, reserve, max_bytes=None):
    if entry['issue']:
        raise ValueError(entry['issue'])
    url = secure_url(entry['url'])
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.is_file():
        return 'already_present', target.stat().st_size

    headers = {'User-Agent': USER_AGENT, 'Cache-Control': 'no-cache', 'Accept-Encoding': 'identity'}
    request = Request(url, headers=headers)
    for attempt in range(3):
        try:
            pace()
            with urlopen(request, timeout=45) as response:
                secure_url(response.geturl())
                size_header = response.headers.get('Content-Length', '')
                expected = int(size_header) if size_header.isdigit() else None
                if max_bytes is not None and expected is not None and expected > max_bytes:
                    raise FileSizeLimit(f'File size {expected} bytes exceeds the {max_bytes}-byte limit')
                free = shutil.disk_usage(target.parent).free
                if free - (expected or 0) < reserve:
                    raise StorageLimit(f'File size {expected or "unknown"} bytes would exceed the disk budget')
                if response.headers.get_content_type() == 'text/html' and target.suffix.lower() not in ('.htm', '.html'):
                    raise ValueError('GEO returned an HTML page instead of the file')
                accepts_ranges = response.headers.get('Accept-Ranges', '').strip().lower() == 'bytes'
                if expected is not None and expected > RANGE_BYTES and accepts_ranges:
                    etag = response.headers.get('ETag', '')
                    validator = etag if etag and not etag.startswith('W/') else response.headers.get('Last-Modified')
                    range_url = response.geturl()
                    response.close()
                    blocks = ranged_blocks(range_url, expected, headers, validator, pace, target.name)
                else:
                    blocks = iter(lambda: response.read(READ_BLOCK_BYTES), b'')
                with NamedTemporaryFile(dir=target.parent, suffix='.part', delete=False) as output:
                    partial = Path(output.name)
                    try:
                        written = 0
                        for block in blocks:
                            if max_bytes is not None and written + len(block) > max_bytes:
                                raise FileSizeLimit(f'Transfer stopped at the {max_bytes}-byte limit')
                            if shutil.disk_usage(target.parent).free - len(block) < reserve:
                                raise StorageLimit('Transfer stopped to preserve free disk space')
                            output.write(block)
                            written += len(block)
                        if not written or (expected is not None and written != expected):
                            raise IOError(f'Incomplete file: expected {expected} bytes, received {written}')
                        output.close()
                        try:
                            if os.name == 'nt':
                                partial.rename(target)
                            else:
                                os.link(partial, target)
                        except FileExistsError:
                            return 'already_present', target.stat().st_size
                    finally:
                        output.close()
                        partial.unlink(missing_ok=True)
                return 'downloaded', written
        except (URLError, TimeoutError, HTTPException) as exc:
            if attempt == 2 or (isinstance(exc, HTTPError) and exc.code not in (429, 500, 502, 503, 504)):
                raise
            time.sleep(2 ** attempt)


def download_studies(studies, output, reserve, max_bytes=None):
    output.mkdir(parents=True, exist_ok=True)
    lock = Lock()
    next_request = 0.0

    def pace():
        nonlocal next_request
        with lock:
            time.sleep(max(0, next_request - time.monotonic()))
            next_request = time.monotonic() + 0.35

    totals = Counter()
    downloads = []
    with (output / 'download_manifest.csv').open('w', encoding='utf-8-sig', newline='') as log:
        writer = csv.DictWriter(log, fieldnames=MANIFEST_FIELDS)
        writer.writeheader()

        def report(gse, kind, status, *, name='', size='', target='', url='', detail=''):
            totals[status] += 1
            writer.writerow(dict(zip(MANIFEST_FIELDS, (gse, kind, name, status, size, target, url, detail))))
            log.flush()

        def transfer(gse, entry):
            name, url, kind = entry['filename'], entry['url'], entry['level']
            target = ''
            try:
                path = destination(output / gse, entry)
                target = str(path.relative_to(output))
                status, size = download_bulk_file(entry, path, pace, reserve, max_bytes)
                report(gse, kind, status, name=name, size=size, target=target, url=url)
            except (OSError, ValueError, HTTPException, StorageLimit, FileSizeLimit) as exc:
                status = 'deferred_disk_space' if isinstance(exc, StorageLimit) else 'failed'
                if isinstance(exc, FileSizeLimit):
                    status = 'skipped_size_limit'
                elif entry.get('probe') and isinstance(exc, HTTPError) and exc.code == 404:
                    status = 'matrix_not_found'
                report(gse, kind, status, name=name, target=target, url=url, detail=str(exc))
            return status

        print(f'Downloading GEO files for {len(studies)} studies into {output.resolve()}', flush=True)
        # Collect series matrices first so a large supplement cannot consume their space.
        with ThreadPoolExecutor(max_workers=3) as pool:
            tasks = {pool.submit(discover, gse, pace): gse for gse in studies}
            for i, task in enumerate(as_completed(tasks), 1):
                gse = tasks[task]
                (output / gse).mkdir(exist_ok=True)
                metadata, supplements, matrices, issues = task.result()
                for kind, issue in issues:
                    report(gse, kind, 'listing_issue', detail=issue)
                for matrix in matrices:
                    transfer(gse, matrix)
                downloads.append((gse, metadata, supplements))
                print(f'{i}/{len(studies)} study listings checked ({gse})', flush=True)

        for i, (gse, metadata, supplements) in enumerate(downloads, 1):
            try_sample_files = False
            seen = set()
            for entry in supplements:
                if entry['url'] not in seen:
                    seen.add(entry['url'])
                    status = transfer(gse, entry)
                    try_sample_files |= archive(entry, gse) and status in ('failed', 'deferred_disk_space')
            if try_sample_files and metadata:
                # Recover an unavailable archive without bypassing an explicit size cap.
                try:
                    for entry in sample_files(gse, metadata, pace):
                        if entry['url'] not in seen:
                            seen.add(entry['url'])
                            transfer(gse, entry)
                except (OSError, ValueError, HTTPException) as exc:
                    report(gse, 'sample', 'listing_issue', detail=str(exc))
            print(f'{i}/{len(studies)} supplementary sets checked ({gse})', flush=True)

    for status, count in sorted(totals.items()):
        print(f'{status}: {count}')
    return int(any(totals[status] for status in ('failed', 'listing_issue', 'deferred_disk_space')))


def run_download(args, parser):
    if bool(args.accessions) == bool(args.csv) or (args.reported_raw_counts and not args.csv):
        parser.error('Provide GSE accessions or --csv; --reported-raw-counts requires --csv.')
    if args.reserve_gib < 1:
        parser.error('--reserve-gib must be at least 1.')
    if args.max_file_gb is not None and args.max_file_gb < 1:
        parser.error('--max-file-gb must be at least 1.')
    try:
        max_bytes = None if args.max_file_gb is None else args.max_file_gb * GB
        return download_studies(selected_studies(args), args.output, args.reserve_gib * GIB, max_bytes)
    except (OSError, ValueError) as exc:
        parser.exit(1, f'{exc}\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    files_parser = commands.add_parser(
        "files", help="List, screen, or download GEO supplementary and series matrix files."
    )
    files_parser.add_argument('accession', nargs='?', help='GEO series accession, for example GSE349165')
    group = files_parser.add_mutually_exclusive_group()
    group.add_argument('--download-counts', action='store_true', help='Download only filename-matched count candidates')
    group.add_argument('--download-all', action='store_true', help='Download all supported supplementary and series matrix files (can be large)')
    group.add_argument('--classify-counts', action='store_true', help='Screen one GSE using processing notes and filenames')
    group.add_argument('--classify-csv', type=Path, metavar='CSV', help='Screen GSE accessions in a CSV and add count columns')
    files_parser.add_argument('--refresh-evidence', action='store_true', help='With --classify-csv, also re-screen rows with GSM-based or missing count evidence')
    files_parser.add_argument('--refresh-all', action='store_true', help='With --classify-csv, re-screen every study regardless of saved status')
    files_parser.add_argument('--sample-cache', type=Path, help='With --classify-csv, optionally reuse complete matching sample processing notes from a CSV')
    files_parser.add_argument('--screen-limit', type=int, help='With --classify-csv, process at most this many pending studies in one run')
    files_parser.add_argument('--series-first', action='store_true', help='With --sample-cache, use current series filenames and matching cached sample notes; fetch live GSM links if no series supplements are listed')
    files_parser.add_argument('--skip-failed', action='store_true', help='With --classify-csv, leave failed lookups for a separate retry pass')
    files_parser.add_argument('--series-only', action='store_true', help='Skip sample-level supplementary files')
    files_parser.add_argument('--output', type=Path, help='Download directory or output CSV for --classify-csv')

    samples_parser = commands.add_parser("samples", help="Export GSM sample metadata to CSV.")
    samples_parser.add_argument("gse", nargs="*", metavar="GSE", help="One or more study accessions.")
    samples_parser.add_argument("--catalog", type=Path,
                                help="CSV with a gse column. With --seq-type-only, supplies Series titles and designs.")
    samples_parser.add_argument("--output", type=Path,
                        help="Sample CSV path. Required for backfills and defaults to geo_sample_metadata_by_gse.csv for exports.")
    samples_parser.add_argument("--merge", action="store_true",
                                help="Merge by GSM into the existing output CSV, preserving its fields.")
    backfills = samples_parser.add_mutually_exclusive_group()
    backfills.add_argument("--biosample-only", action="store_true",
                           help="Backfill SAMN accessions and material in an existing sample CSV.")
    backfills.add_argument("--seq-type-only", action="store_true",
                           help="Explicitly backfill per-GSM types in a sample CSV.")
    samples_parser.add_argument("--limit", type=int, help="Maximum number of uncached studies to fetch this run.")
    samples_parser.add_argument("--dry-run", action="store_true", help="Validate and count studies without fetching or writing.")
    samples_parser.set_defaults(handler=run_samples, command_parser=samples_parser)
    files_parser.set_defaults(handler=run_files, command_parser=files_parser)

    search_parser = commands.add_parser("search", help="Find GEO studies or audit or enrich a catalog.")
    modes = search_parser.add_mutually_exclusive_group()
    modes.add_argument('--config', type=Path, help=f'YAML discovery settings (default: {DEFAULT_SEARCH_CONFIG.name} beside the script)')
    modes.add_argument('--accession-file', type=Path, help='Fetch these whitespace-separated GSE accessions instead of searching')
    modes.add_argument('--overall-design', action='store_true', help='Add GEO overall design to an existing CSV')
    modes.add_argument('--cell-lines-only', action='store_true',
                       help='Backfill contain_cell_lines from Series and sample metadata, in place by default')
    modes.add_argument('--classify-conditions', action='store_true',
                       help='Classify study annotations for existing studies into a new review CSV (OpenAI LLM, default: 5 studies)')
    modes.add_argument('--experiment-types', action='store_true',
                       help='Add GEO experiment types for PEPHub rows with missing genome builds')
    search_parser.add_argument('--audit', action='store_true',
                               help='Audit a saved catalog or check CRC relevance for each GSE in an accession file.')
    search_parser.add_argument('--input', type=Path, help='Study CSV to audit or enrich.')
    search_parser.add_argument('--sample-metadata', type=Path,
                               help='Saved GSM CSV for audit, study typing, or study flags.')
    search_parser.add_argument('--audit-snapshot', type=Path,
                               help='Optional GEOmetadb SQLite for accession audits, checked against current GEO listings.')
    search_parser.add_argument('--limit', type=int, help='Target eligible new studies (default: 10) or condition review studies (default: 5)')
    search_parser.add_argument('--mode', choices=('discovery', 'screening'),
                               help='Record candidates only or run the paired catalog pipeline')
    search_parser.add_argument('--condition-classifier', choices=('sample-first', 'llm'), default='llm',
                               help='Group and annotate locally with LLM fallback, or request full LLM annotation')
    search_parser.add_argument('--crc-relevance', choices=('rules', 'llm'), default='rules',
                               help='CRC eligibility gate; opt in to the new LLM gate after reviewing the pilot')
    search_parser.add_argument('--only-unresolved', action='store_true',
                               help='With --classify-conditions, select previously unresolved studies only')
    search_parser.add_argument('--output', type=Path,
                        help=f'Study export CSV (default: {DEFAULT_CATALOG}). Configured searches also write a companion _samples.csv.')
    search_parser.add_argument('--exclude-csv', type=Path, help='Skip every GSE already listed in this CSV')
    search_parser.add_argument('--merge', action='store_true', help='Add new accessions to existing output; required when the paired CSVs already exist')
    search_parser.set_defaults(handler=run_search, command_parser=search_parser)

    download_parser = commands.add_parser(
        "download", help="Download files for multiple GEO studies and write a manifest."
    )
    download_parser.add_argument('accessions', nargs='*', metavar='GSE', help='GEO series to download')
    download_parser.add_argument('--csv', type=Path, help='CSV with a gse column')
    download_parser.add_argument('--reported-raw-counts', action='store_true',
                        help='Select only CSV rows where GEO reports raw counts')
    download_parser.add_argument('--skip', action='append', default=[], metavar='GSE',
                        help='Skip a GEO series (repeat to skip multiple studies)')
    download_parser.add_argument('--output', type=Path, default=DEFAULT_COUNT_FILES,
                                 help='Download directory (default: input_data/GEO_count_files)')
    download_parser.add_argument('--reserve-gib', type=int, default=5, help='Keep this much disk space free (default: 5 GiB)')
    download_parser.add_argument('--max-file-gb', type=int, help='Skip files larger than this many GB (1 GB = 1 billion bytes)')
    download_parser.set_defaults(handler=run_download, command_parser=download_parser)

    args = parser.parse_args()
    return args.handler(args, args.command_parser)


if __name__ == "__main__":
    sys.exit(main())
