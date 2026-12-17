"""Report downloadable integer raw counts and RSEM expected counts for GEO Series.

Check catalog studies classified exclusively as bulk RNA-seq. Check GEO Series
supplements first, followed by submitter Series Matrices and NCBI raw counts.
Stream text and Excel previews and track RSEM expected counts separately.
Integer raw and RSEM count availability are each True for verified counts,
False for confirmed absence, and None for incomplete or conflicting evidence.
Optional normalized expression has its own availability field.
Use --include-normalized to also check for downloadable normalized expression.
"""

import argparse
from codecs import BOM_UTF16_BE, BOM_UTF16_LE, getincrementaldecoder
from collections import defaultdict
from contextlib import nullcontext
import csv
from dataclasses import dataclass, replace
from decimal import Decimal, InvalidOperation
import gzip
from html import unescape
from html.parser import HTMLParser
from http.client import HTTPException
from io import BufferedReader, BytesIO
from datetime import datetime, timezone
from itertools import chain, islice, tee
from pathlib import Path
import re
from struct import error as StructError
import sys
from threading import Event
from urllib.error import HTTPError
from urllib.parse import parse_qs, urlencode, urljoin, urlparse
from urllib.request import Request
from zipfile import BadZipFile, ZipFile
import zlib

import fetch_geo_data as geo
from siftgeo.matrix import inspect_matrix
from siftgeo.workflow import completed_studies


BULK_REVIEW_EXCLUSION = "Excluded from bulk RNA-seq count review"
BULK_RNA_SEQ_ASSAYS = {"Bulk RNA-seq", "Strand-specific bulk RNA-seq"}
DOWNLOAD_PAGE = "https://www.ncbi.nlm.nih.gov/geo/download/"
REQUEST_TIMEOUT = 25
COUNT_CACHE_DIR = Path(__file__).resolve().parents[2] / "local_rebuild_inputs" / "count_verification_cache"
PREVIEW_BYTES = 4 * 1024 * 1024
# The binary Excel reader needs the complete workbook before inspecting rows.
LEGACY_WORKBOOK_BYTES = 16 * 1024 * 1024
PREVIEW_ROWS = 20
LLM_PREVIEW_ROWS = 6
LLM_PREVIEW_COLUMNS = 32
ZIP_BLOCK_BYTES = 64 * 1024
ZIP_SIGNATURES = (b"PK\x03\x04", b"PK\x05\x06", b"PK\x07\x08")
RAW_FIELDS = ("has_rna_seq_counts", "source", "download_url", "status", "detail")
RSEM_FIELDS = ("has_rsem_expected_counts", "rsem_source", "rsem_download_url", "rsem_status", "rsem_detail")
NORMALIZED_FIELDS = ("has_normalized_expression", "normalized_source", "normalized_download_url",
                     "normalized_status", "normalized_detail")
OUTPUT_FIELDS = ("gse", *RAW_FIELDS, *RSEM_FIELDS)
LOOKUP_ERRORS = (OSError, HTTPException, ValueError, EOFError, csv.Error, zlib.error, BadZipFile)
MATRIX_START = "!series_matrix_table_begin"
MATRIX_END = "!series_matrix_table_end"
VALUE_FIELDS = ("!sample_value_type", "!series_matrix_value_type")
NOTE_FIELDS = ("!sample_data_processing", "!series_summary", "!series_overall_design")
ASSAY_FIELDS = ("!sample_library_strategy", "!series_type")
MATRIX_METADATA = {*VALUE_FIELDS, *NOTE_FIELDS, *ASSAY_FIELDS, "!series_geo_accession"}
RNA_SEQUENCING = re.compile(
    r"\b(?:(?:sc|sn|ss|mi|nc|m)?rna ?seq(?:uencing)?|"
    r"(?:expression|non coding rna) profiling by high throughput sequencing)\b"
)
OTHER_ASSAY = re.compile(r"\b(?:by array|by rt pcr|nanostring|n counter|dna sequencing|atac seq)\b")
UNSPECIFIED_ASSAYS = {"", "other"}
VALUE_CONTEXT = re.compile(r"\b(?:series matrix|value column|matrix values|expression values)\b", re.I)
SUPPLEMENTARY_CONTEXT = re.compile(r"\bsupplementary[ _-]+(?:data|files?|tables?)(?![a-z0-9])", re.I)
DEPOSIT_CONTEXT = re.compile(
    r"\b(?:deposited|uploaded|submitted|attached)\b"
    r"|\b(?:counts?|values|files?|tables?|matri(?:x|ces))\s+(?:(?:are|were|is|was)\s+)?(?:provided|supplied)\b"
    r"|\b(?:provided|supplied)\s+(?:as|in)\s+(?:[\w.-]+\s+){0,5}(?:files?|tables?|matri(?:x|ces))\b",
    re.I,
)
NOTE_BREAK = re.compile(r"(?<=[.!?])\s+|[;\r\n]+")
FILE_REFERENCE = re.compile(r"\b[\w.-]+\.[a-z][a-z0-9]*(?:\.[a-z0-9]+)*\b", re.I)
DATA_FORMATS = r"csv|tsv|txt|mtx|xlsx?|h5(?:ad)?|rds"
FILE_FORMAT = re.compile(rf"\b({DATA_FORMATS})\s+files?\b", re.I)
FORMAT_BREAK = re.compile(rf",\s+(?=(?:and\s+)?\.?(?:{DATA_FORMATS})\s+files?\b)", re.I)
RAW_NOT_PROVIDED = re.compile(
    rf"\bno\s+{geo.RAW_COUNTS.pattern}|{geo.RAW_COUNTS.pattern}\s+"
    r"(?:(?:are|were|is|was)\s+)?(?:unavailable|not\s+(?:available|provided|included|deposited))\b",
    re.I,
)
SUPPLEMENTARY_TABLE = re.compile(r"\.(?:csv|tsv|txt|tab|tabular|counts|matrix)(?:\.gz)?$", re.I)
RC_TABLE = re.compile(r"(?<![a-z0-9])rc(?:[_. -]+(?:gene|transcript))?(?:\.gz)?$", re.I)
SPARSE_MATRIX = re.compile(r"\.mtx(?:\.gz)?$", re.I)
WORKBOOK_TABLE = re.compile(r"\.xlsx?(?:\.gz)?$", re.I)
ENRICHMENT_REPORT = re.compile(
    r"(?<![a-z0-9])(?:gseapy|gsea|fgsea)[_. -]+(?:gene[_. -]+set[_. -]+)?"
    r"(?:prerank[_. -]+)?(?:report|results?)",
    re.I,
)
DIFFERENTIAL_REPORT = re.compile(
    r"(?<![a-z0-9])(?:diff[_. -]+(?:summary|results?)|"
    r"(?:degs?|differential[_. -]+(?:expression|genes?))[_. -]+(?:summary|results?))(?![a-z0-9])",
    re.I,
)
DIFFERENTIAL_DESCRIPTION = re.compile(r"\bdifferential(?:ly expressed)? genes?\b|\bdifferential expression\b", re.I)
NORMALIZED_STATISTIC = re.compile(r"\bnormali[sz]ed\s+(?:enrichment|pathway|module)\s+scores?\b", re.I)
COUNT_QUANTIFIER = re.compile(r"\b(?:featureCounts|HTSeq(?:[- ]count)?)\b", re.I)
STAR_COUNT_METHOD = re.compile(r"\b(?:counts?|counted)\s+(?:by|with|using)\s+STAR|--quantMode\s+GeneCounts", re.I)
COUNT_TOOL_OUTPUT = re.compile(
    r"\b(?:output (?:from|of)|(?:generated|produced) (?:from|by|with|using))\s+"
    r"(?:the\s+)?(?:featureCounts|HTSeq(?:[- ]count)?)\b",
    re.I,
)
READ_COUNTS = re.compile(r"\b(?:reads?|fragments?)[ _-]+counts?\b", re.I)
COUNT_GENERATION = re.compile(r"\b(?:count(?:s|ed|ing)?|quantif(?:ied|ication))\b", re.I)
UMI_COUNTS = re.compile(r"\bUMI counts?\b", re.I)
NORMALIZATION_STEP = re.compile(r"\bnormali[sz](?:ation|ing)\b", re.I)
COUNT_ESTIMATION = re.compile(
    r"\b(?:estimated|quantified|(?:estimation|quantification) (?:was |were )?performed)"
    r"\s+(?:by|with|using)\s+(?:RSEM|Salmon|kallisto)\b",
    re.I,
)
COUNT_ESTIMATION_PREFIX = re.compile(
    r"\busing\s+(?:RSEM|Salmon|kallisto)\s*,?\s+(?:[a-z]+\s+){0,8}counts?\b", re.I
)
ESTIMATED_COUNT_UNITS = re.compile(r"\b(?:estimated|expected|imputed)(?:[ _-]+[a-z]+){0,3}[ _-]+counts?\b", re.I)
RSEM = re.compile(r"(?<![a-z0-9])rsem(?![a-z0-9])", re.I)
RSEM_RESULT = re.compile(r"\.(?:genes|isoforms|alleles)\.results(?:\.gz)?$", re.I)
RSEM_COUNT_COLUMNS = {"expected count", "posterior mean count"}
ESTIMATED_READ_COLUMNS = {"numreads", "num reads"}
COMPACT_RAW_COUNTS = re.compile(r"(?<![a-z])rawcounts?(?![a-z])", re.I)
RAW_FILENAME = re.compile(r"(?<![a-z0-9])(?:raw|rc)(?![a-z0-9])", re.I)
DEDUP_COUNT_FILENAME = re.compile(r"(?<![a-z])rmdupcounts?(?![a-z])", re.I)
EXPRESSION_MATRIX_FILENAME = re.compile(r"(?<![a-z])expression[_. -]*matri(?:x|ces)(?![a-z])", re.I)
EXPRESSION_TABLE = re.compile(r"(?<![a-z])expressions?(?![a-z])", re.I)
SUPPLEMENT_CONTENT = re.compile(r"^supplementary files? format and content\s*:", re.I)
NORMALIZED_FILENAME = re.compile(r"(?<![a-z])(?:norm|scaled)(?![a-z])", re.I)
COMMENTED_FEATURE_HEADER = re.compile(r"^#(?:ID|Gene(?:[ _]?ID)?)\t", re.I)
FPKM_AND_COUNTS = re.compile(r"\bfpkm\s*(?:,|/|and)\s*(?:raw\s+)?counts?\b(?!\s+per\b)", re.I)
WORKSHEET_RAW_READS = re.compile(r"\braw reads?\b", re.I)
COUNT_COLUMN = re.compile(r"\b(?:raw|counts?|(?:raw(?:read)?|read|fragment|umi)counts?|rc)\b", re.I)
EXPLICIT_RAW_COLUMN = re.compile(r"\b(?:raw|raw(?:read)?counts?|rc|un ?normali[sz]ed)\b", re.I)
DERIVED_COUNT_COLUMN = re.compile(
    r"\b(?:norm|log\d*|mean|average|median|scaled|estimated|expected|posterior|abundance|"
    r"frac(?:tion(?:al)?)?|ratio|proportion|percent(?:age)?|relative|adjusted|corrected)\b", re.I
)
STATISTIC_COLUMN = re.compile(
    r"(?:p ?(?:adj|val(?:ue)?)|q ?val(?:ue)?|fdr|log2? ?fc|(?:log2? ?)?fold ?change|base ?mean|stat(?:istic)?)"
)
SAMPLE_COLUMN = re.compile(r"(?:s|sample|rep(?:licate)?|ctrl|control|treat(?:ed)?|tumou?r|normal)\s*\d+")
OTHER_ESTIMATOR = re.compile(r"\b(?:salmon|kallisto)\b", re.I)
MISSING_VALUES = {"", "NA", "N/A", "NULL"}
FEATURE_IDS = {
    "", "id", "ids", "id ref", "accid", "acc id", "feature", "feature id", "gene", "genes", "gene id", "geneid", "gene name",
    "gene symbol", "genesymbol", "genename", "symbol", "ensembl", "ensembl id", "ensemblid", "ensembl gene id",
    "ensid", "entrez id", "entrezid", "entrezgene id",
    "transcript", "transcript id", "ensembl transcript id", "target id", "mirna", "mirna id",
    "lncrna id", "st gene id", "row names",
}
FEATURE_ANNOTATIONS = FEATURE_IDS | {
    "annotation", "gene annotation", "gene anno", "geneanno", "description", "gene description", "external gene name",
    "gene type", "genetype", "gene biotype", "biotype",
    "chr", "chrs", "chromosome", "gene chr", "gene chromosome", "start", "gene start", "end", "gene end", "stop",
    "gene source", "gene version", "transcript.biotype", "display name", "transcript length",
    "strand", "gene strand", "length", "gene length", "exon length", "exonlength", "effective length",
    "family", "gene family", "tf family", "nr", "go", "ko id",
    "rnatype", "rna type", "protein id", "hgnc", "mim", "imgt/gene db", "transcript locus",
    "ko name", "paths", "pathway", "cog", "cog description", "pfam", "swissprot", "entrez", "k id",
    "kegg a class", "kegg b class", "go component", "go function", "go process",
}
FEATURE_LOCATION = re.compile(r"location(?:\s*\([^)]*\))?")
ENSEMBL_FEATURE = re.compile(r"ENS[A-Z]*(?:G|T)\d+(?:\.\d+)?", re.I)
REFSEQ_FEATURE = re.compile(r"[NX][MR]_\d+(?:\.\d+)?", re.I)
STAR_COUNT_ROWS = ("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous")
STAR_COUNT_COLUMNS = ("unstranded count", "forward count", "reverse count")


@dataclass(frozen=True)
class Check:
    available: bool | None
    detail: str
    url: str = ""
    kind: str = "raw"
    columns: tuple[str, ...] = ()
    sample_files: tuple[tuple[str, str], ...] = ()
    feature_level: str = "unknown"


@dataclass(frozen=True)
class CountChecks:
    raw: Check
    rsem: Check
    normalized: Check = Check(False, "")
    normalized_only: bool = False

    @classmethod
    def shared(cls, available, detail):
        result = Check(available, detail)
        return cls(result, result, result)


def open_download(url, pace, *, probe=False, byte_range=None):
    headers = {"User-Agent": geo.USER_AGENT, "Accept-Encoding": "identity"}
    if byte_range is not None:
        headers["Range"] = f"bytes={byte_range[0]}-{byte_range[1]}"
    elif probe:
        headers["Range"] = "bytes=0-1"
    pace()
    return geo.open_geo_metadata(Request(url, headers=headers), timeout=REQUEST_TIMEOUT)


class GEOZipReader:
    """Give ZipFile seekable access to a bounded set of HTTP ranges."""

    def __init__(self, url, pace, length):
        self.url = url
        self.pace = pace
        self.length = length
        self.position = 0
        self.remaining = PREVIEW_BYTES
        self.blocks = {}

    def seekable(self):
        return True

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        position = {0: 0, 1: self.position, 2: self.length}[whence] + offset
        if position < 0:
            raise OSError("Cannot seek before the start of a ZIP archive")
        self.position = position
        return position

    def read(self, size=-1):
        stop = self.length if size < 0 else min(self.position + size, self.length)
        data = bytearray()
        while self.position < stop:
            start = self.position // ZIP_BLOCK_BYTES * ZIP_BLOCK_BYTES
            block = self.blocks.get(start)
            if block is None:
                end = min(start + ZIP_BLOCK_BYTES, self.length) - 1
                length = end - start + 1
                if length > self.remaining:
                    raise ValueError("ZIP preview exceeded the byte-range inspection limit")
                with open_download(self.url, self.pace, byte_range=(start, end)) as response:
                    expected = f"bytes {start}-{end}/{self.length}"
                    if response.getcode() != 206 or response.headers.get("Content-Range") != expected:
                        raise ValueError("GEO did not provide the requested ZIP byte range")
                    block = response.read(length)
                if len(block) != length:
                    raise EOFError("GEO returned an incomplete ZIP byte range")
                self.blocks[start] = block
                self.remaining -= length
            offset = self.position - start
            fragment = block[offset:offset + stop - self.position]
            data.extend(fragment)
            self.position += len(fragment)
        return bytes(data)


def matrix_lines(stream):
    remaining = PREVIEW_BYTES
    chunk = stream.read(8192)
    encoding = "utf-16" if chunk.startswith((BOM_UTF16_LE, BOM_UTF16_BE)) else "utf-8-sig"
    decoder = getincrementaldecoder(encoding)(errors="replace")
    partial = ""
    while chunk:
        remaining -= len(chunk)
        if remaining < 0:
            raise ValueError("Table preview exceeded the inspection limit")
        lines = (partial + decoder.decode(chunk)).split("\n")
        partial = lines.pop()
        yield from (line.rstrip("\r") for line in lines)
        chunk = stream.read(min(8192, remaining + 1))
    partial += decoder.decode(b"", final=True)
    if partial:
        yield partial.rstrip("\r")


def valid_count(cell, *, integer=True, nonnegative=True):
    try:
        value = Decimal(cell)
    except InvalidOperation:
        return False
    return (value.is_finite() and (not nonnegative or value >= 0)
            and (not integer or value == value.to_integral_value()))


def rsem_count_evidence(text):
    return bool(RSEM.search(text) and geo.COUNT_PATTERN.search(text))


def split_notes(values):
    return list(dict.fromkeys(part for value in values for text in NOTE_BREAK.split(value) if (part := text.strip())))


def matrix_value_notes(metadata):
    notes = [value for field in VALUE_FIELDS for value in metadata[field]]
    for field in NOTE_FIELDS:
        notes.extend(sentence for sentence in split_notes(metadata[field]) if VALUE_CONTEXT.search(sentence)
                     and not SUPPLEMENTARY_CONTEXT.search(sentence)
                     and (not DEPOSIT_CONTEXT.search(sentence) or "series matrix" in sentence.lower()))
    return notes


def inspect_series_matrix(stream, accession, *, include_normalized=False):
    """Verify the assay, documented units, and populated values in a bounded preview."""
    metadata = defaultdict(list)
    lines = matrix_lines(stream)
    has_table = False
    for line in lines:
        if line.casefold() == MATRIX_START:
            has_table = True
            break
        if line.partition("\t")[0].casefold() in MATRIX_METADATA:
            key, *values = next(csv.reader([line], delimiter="\t"))
            metadata[key.casefold()].extend(values)
    if accession not in {value.strip().upper() for value in metadata["!series_geo_accession"]}:
        return Check(None, "Could not confirm the GEO Series Matrix accession")
    if not has_table:
        return Check(False, "The Series Matrix contains sample metadata only")

    header = next(lines, "")
    if header.casefold() == MATRIX_END:
        return Check(False, "The Series Matrix value table is empty")
    columns = next(csv.reader([header], delimiter="\t"))
    if (len(columns) < 2 or columns[0].upper() != "ID_REF"
            or any(not re.fullmatch(r"GSM\d+", column.upper()) for column in columns[1:])):
        return Check(None, "Could not verify the Series Matrix table header")
    first_row = next(lines, "")
    if first_row.casefold() == MATRIX_END:
        return Check(False, "The Series Matrix value table is empty")

    assays = [geo.normalize_seq_text(value) for field in ASSAY_FIELDS for value in metadata[field]]
    has_rnaseq = any(RNA_SEQUENCING.search(value) for value in assays)
    if not has_rnaseq and any(OTHER_ASSAY.search(value) for value in assays):
        return Check(False, "The Series Matrix describes a different assay")
    notes = matrix_value_notes(metadata)
    rsem = any(rsem_count_evidence(note) for note in notes)
    raw = any(geo.RAW_COUNTS.search(note) and not RAW_NOT_PROVIDED.search(note) for note in notes)
    normalized = any(geo.NORMALIZED.search(note) for note in notes)
    if normalized and not (raw or rsem) and not include_normalized:
        return Check(False, "The Series Matrix metadata identifies normalized expression values")
    if (not has_rnaseq or not (raw or rsem or normalized) or (normalized and (raw or rsem))
            or (not normalized and any(OTHER_ESTIMATOR.search(note) for note in notes))):
        return Check(None, "A Series Matrix table exists with unverified raw RNA-seq count units")

    rows = 0
    has_values = False
    levels = set()
    line = first_row
    while rows < PREVIEW_ROWS and line.casefold() != MATRIX_END:
        values = next(csv.reader([line], delimiter="\t"))
        if len(values) != len(columns) or not values[0].strip():
            return Check(None, "The Series Matrix preview has a missing or malformed data row")
        levels.add(feature_level("id ref", values[0]))
        for cell in values[1:]:
            if cell.strip().upper() in MISSING_VALUES:
                continue
            if not valid_count(cell, integer=not (rsem or normalized), nonnegative=not normalized):
                return Check(None, "The Series Matrix preview is inconsistent with its documented count units")
            has_values = True
        rows += 1
        if rows < PREVIEW_ROWS:
            line = next(lines, "")
    if not has_values:
        return Check(None, "The inspected Series Matrix rows contain no numerical counts")
    if normalized:
        return Check(True, f"Normalized expression is documented and {rows} table rows were inspected", kind="normalized")
    unit = "RSEM expected counts" if rsem else "Raw RNA-seq counts"
    return Check(True, f"{unit} are documented and {rows} table rows were inspected", kind="rsem" if rsem else "raw",
                 columns=tuple(columns[1:]), feature_level=combined_feature_level(levels))


def submitter_counts(accession, pace, *, include_normalized=False):
    try:
        pace()
        entries = geo.series_matrices(accession, timeout=REQUEST_TIMEOUT)
    except LOOKUP_ERRORS as error:
        return CountChecks.shared(None, f"Could not list GEO Series Matrix files ({error})")
    if not entries:
        return CountChecks.shared(False, "GEO lists no Series Matrix files")

    checked = {"raw": [], "rsem": []}
    if include_normalized:
        checked["normalized"] = []
    found = {}
    for entry in entries:
        try:
            with open_download(entry["url"], pace) as response, gzip.GzipFile(fileobj=response) as stream:
                result = inspect_series_matrix(stream, accession, include_normalized=include_normalized)
        except HTTPError as error:
            result = Check(None, f"Listed Series Matrix download returned HTTP {error.code}")
        except LOOKUP_ERRORS as error:
            result = Check(None, f"Could not check matrix ({error})")
        if result.available is True:
            found.setdefault(result.kind, replace(result, url=entry["url"]))
            for kind, checks in checked.items():
                if kind != result.kind:
                    checks.append(Check(False, result.detail))
            if found.keys() == checked.keys():
                break
        else:
            for checks in checked.values():
                checks.append(result)
    for kind, checks in checked.items():
        if kind in found:
            continue
        unresolved = [result.detail for result in checks if result.available is None]
        found[kind] = (Check(None, " | ".join(dict.fromkeys(unresolved))) if unresolved
                       else Check(False, " | ".join(dict.fromkeys(result.detail for result in checks))))
    return CountChecks(**found)


class DownloadLinks(HTMLParser):
    def __init__(self, page_url, accession):
        super().__init__()
        self.page_url = page_url
        self.accession = accession
        self.urls = {"raw": set(), "normalized": set()}

    def handle_starttag(self, tag, attrs):
        href = dict(attrs).get("href")
        if tag != "a" or not href:
            return
        url = urljoin(self.page_url, href)
        parsed = urlparse(url)
        if parsed.scheme != "https" or parsed.netloc != "www.ncbi.nlm.nih.gov":
            return
        if parsed.path.rstrip("/") != "/geo/download":
            return
        params = parse_qs(parsed.query)
        filenames = params.get("file", [])
        if (params.get("type") != ["rnaseq_counts"] or params.get("format") != ["file"]
                or params.get("acc") != [self.accession] or len(filenames) != 1):
            return
        if re.fullmatch(rf"{self.accession}_raw_counts_[\w.-]+\.tsv\.gz", filenames[0], re.I):
            self.urls["raw"].add(url)
        elif re.fullmatch(rf"{self.accession}_norm_counts_(?:TPM|FPKM|RPKM)_[\w.-]+\.tsv\.gz", filenames[0], re.I):
            self.urls["normalized"].add(url)


def ncbi_matrix_checks(accession, pace, *, need_raw=True, need_normalized=False):
    # NCBI documents a direct URL for the human GRCh38.p13 raw matrix.
    direct_raw_url = DOWNLOAD_PAGE + "?" + urlencode({
        "type": "rnaseq_counts", "acc": accession, "format": "file",
        "file": f"{accession}_raw_counts_GRCh38.p13_NCBI.tsv.gz",
    })
    results = {}
    kinds = []
    if need_raw:
        results["raw"] = ncbi_matrix_link({direct_raw_url}, "raw", pace)
        if results["raw"].available is not True:
            kinds.append("raw")
    if need_normalized:
        kinds.append("normalized")
    if not kinds:
        return results

    page_url = DOWNLOAD_PAGE + "?" + urlencode({"acc": accession})
    try:
        with open_download(page_url, pace) as response:
            content = response.read(PREVIEW_BYTES + 1)
        if len(content) > PREVIEW_BYTES:
            raise ValueError("GEO Download Data page exceeds the inspection limit")
        html = content.decode("utf-8", errors="replace")
        if not re.search(rf"<title[^>]*>\s*Download data\s+for\s+{accession}\b", unescape(html), re.I):
            raise ValueError("GEO did not return the expected Download Data page")
        links = DownloadLinks(page_url, accession)
        links.feed(html)
        links.close()
    except LOOKUP_ERRORS as error:
        results.update((kind, Check(None, f"Could not check the NCBI download listing ({error})"))
                       for kind in kinds)
        return results

    # A failed guess is different from an inaccessible file that GEO actually lists.
    if "raw" in kinds and direct_raw_url in links.urls["raw"]:
        links.urls["raw"].remove(direct_raw_url)
        results["raw"] = Check(None, "GEO lists the NCBI count matrix but its download failed", direct_raw_url)
    for kind in kinds:
        listed = ncbi_matrix_link(links.urls[kind], kind, pace, listed=True)
        if kind == "raw" and listed.available is False and results["raw"].available is None:
            continue
        results[kind] = listed
    return results


def ncbi_matrix_link(urls, kind, pace, *, listed=False):
    label = "raw counts" if kind == "raw" else "normalized expression"
    if not urls:
        return Check(False, f"GEO lists no NCBI-generated Series RNA-seq {label} matrix")
    errors = []
    for url in sorted(urls, key=lambda value: ("_TPM_" not in value, value)):
        try:
            with open_download(url, pace, probe=True) as response:
                if response.read(2) == b"\x1f\x8b":
                    return Check(True, f"The NCBI {label} file responded with gzip data", url)
            errors.append(f"The NCBI {label} link returned unexpected data")
        except HTTPError as error:
            if listed or error.code not in {404, 410}:
                errors.append(f"NCBI {label} download returned HTTP {error.code}")
        except LOOKUP_ERRORS as error:
            errors.append(f"Could not verify the NCBI {label} file ({error})")
    if errors:
        return Check(None, " | ".join(dict.fromkeys(errors)))
    return Check(False, f"The NCBI {label} files are unavailable")


def ncbi_counts(accession, pace):
    return ncbi_matrix_checks(accession, pace)["raw"]


def is_normalized_filename(name):
    return bool(geo.NORMALIZED.search(name) or NORMALIZED_FILENAME.search(name))


def inspect_supplementary_table(stream, **options):
    lines = (line for line in matrix_lines(stream) if line.strip() and (
        not line.startswith("#") or bool(COMMENTED_FEATURE_HEADER.match(line))))
    header = next(lines, "")
    if COMMENTED_FEATURE_HEADER.match(header):
        header = header[1:]
    first = next(lines, "")
    data_lines = chain((first,), lines) if first else ()
    if "\t" in first and not any(separator in header for separator in "\t,;"):
        columns = next(csv.reader([header], delimiter=" ", skipinitialspace=True, strict=True))
        first_fields = next(csv.reader([first], delimiter="\t", strict=True))
        if len(columns) > 1 and len(columns) == len(first_fields):
            rows = csv.reader(data_lines, delimiter="\t", strict=True)
            return inspect_count_rows(chain((columns,), rows), **options)
    if not any(separator in header for separator in "\t,;"):
        delimiter = " "
    else:
        try:
            delimiter = csv.Sniffer().sniff(header, delimiters="\t,;").delimiter
        except csv.Error:
            delimiter = "\t" if "\t" in header else ","
    rows = csv.reader(chain((header,), data_lines), delimiter=delimiter, skipinitialspace=delimiter == " ", strict=True)
    if delimiter == "\t":
        columns = next(rows, [])
        if (len(columns) == 2 and (ENSEMBL_FEATURE.fullmatch(columns[0]) or REFSEQ_FEATURE.fullmatch(columns[0]))
                and valid_count(columns[1])):
            return inspect_count_rows(chain((["gene_id", "sample"], columns), rows), **options)
        if (len(columns) >= 7 and ENSEMBL_FEATURE.fullmatch(columns[0]) and columns[1]
                and all(token.isdigit() for value in columns[2:4] for token in value.split(";"))
                and set(columns[4].split(";")) <= {"+", "-", "."} and columns[5].isdigit()):
            # featureCounts data can start directly with its six standard annotation columns.
            labels = ["gene_id", "chr", "start", "end", "strand", "length"]
            labels.extend(f"sample {index} count" for index in range(1, len(columns) - 5))
            return inspect_count_rows(chain((labels, columns), rows), **options)
        if len(columns) == 4 and columns[0] == STAR_COUNT_ROWS[0]:
            assignments = [columns, *(next(rows, []) for _ in STAR_COUNT_ROWS[1:])]
            gene = next(rows, [])
            if (all(len(row) == 4 and row[0] == label and all(valid_count(v) for v in row[1:])
                    for row, label in zip(assignments, STAR_COUNT_ROWS))
                    and len(gene) == 4 and re.fullmatch(r"[A-Za-z0-9][\w.-]*", gene[0])):
                # STAR can use gene symbols or accession IDs. The four summary
                # rows identify the format. The three measurements share a GSM.
                labels = ["gene_id", *STAR_COUNT_COLUMNS]
                return inspect_count_rows(chain((labels, gene), rows), **options)
            return Check(None, "Could not verify the STAR ReadsPerGene table layout")
        rows = chain((columns,), rows)
    return inspect_count_rows(rows, **options)


def inspect_count_rows(rows, *, collect_preview=None, **options):
    if collect_preview is None or options.get("documented_nonraw"):
        return verify_count_rows(rows, **options)
    rows, preview_rows = tee(rows)
    result = verify_count_rows(rows, **options)
    if result.available is None:
        collect_preview(list(islice(preview_rows, PREVIEW_ROWS + LLM_PREVIEW_ROWS)))
    return result


def matches_sample_column(label, sample_labels):
    return label in sample_labels or bool(SAMPLE_COLUMN.fullmatch(label))


def combined_feature_level(levels):
    if "mixed" in levels or {"gene", "transcript"} <= levels:
        return "mixed"
    return next(iter(levels)) if len(levels) == 1 else "unknown"


def feature_level(label, identifier):
    """Classify the row key, not a secondary annotation."""
    identifier = identifier.strip()
    if REFSEQ_FEATURE.fullmatch(identifier) or re.fullmatch(r"ENS[A-Z]*T\d+(?:\.\d+)?", identifier, re.I):
        return "transcript"
    if re.fullmatch(r"ENS[A-Z]*G\d+(?:\.\d+)?", identifier, re.I):
        return "gene"
    if label in {"transcript", "transcript id", "ensembl transcript id"}:
        return "transcript"
    if label in {"gene", "genes", "gene id", "geneid", "gene name", "gene symbol", "genesymbol", "symbol",
                 "genename", "ensembl gene id", "entrez id", "entrezid", "entrezgene id"}:
        return "gene"
    return "unknown"


def verify_count_rows(rows, *, rsem=False, require_expected_column=False,
                      require_count_columns=False, require_raw_column=False, documented_nonraw=False,
                      documented_raw=False, allow_paired_count_columns=False, sample_labels=(),
                      allow_read_count_pairs=True):
    columns = next(rows, [])
    first = next(rows, [])
    if (columns and first and len(columns) == len(first) and columns[0].strip().casefold() == "sample"
            and first[0].strip().casefold() == "name"):
        # Some quantification exports put sample labels and value types on two rows.
        columns = ["gene", *(f"{sample} {unit}".strip() for sample, unit in zip(columns[1:], first[1:]))]
        first = next(rows, [])
    elif (columns and first and len(first) == len(columns) + 1 and first[0].strip()
          and geo.normalize_seq_text(columns[0]) not in FEATURE_IDS):
        columns = ["", *columns]
    elif (columns and first and len(first) == len(columns) + 1
          and first[0].strip().isdigit() and ENSEMBL_FEATURE.fullmatch(first[1].strip())
          and geo.normalize_seq_text(columns[0]) in FEATURE_IDS):
        # An R export can have an unheaded row number before its labeled feature ID.
        first = first[1:]
        rows = (values[1:] for values in rows)
    labels = [geo.normalize_seq_text(column.strip()) for column in columns]
    # Some workbooks place chromosome coordinates before the gene identifier.
    feature = next((i for i, label in enumerate(labels) if label in FEATURE_IDS and (label or i == 0)), None)
    if len(labels) < 2 or feature is None or any(label not in FEATURE_ANNOTATIONS for label in labels[:feature]):
        return Check(None, "Could not verify a feature-by-sample table header")
    # Some RSEM exports also carry separately labeled raw integer columns.
    # Never promote expected counts merely because the preview happens to be integral.
    if rsem and any(documented_raw_counts(label) for label in labels[1:]):
        raw_rows, rows = tee(rows)
        integer = verify_count_rows(chain((columns, first), raw_rows), require_raw_column=True,
                                    require_count_columns=True, documented_raw=True)
        if integer.available is True:
            return integer
    expected_columns = [index for index, label in enumerate(labels[1:], 1) if label in RSEM_COUNT_COLUMNS]
    if require_expected_column and not expected_columns:
        return Check(None, "The table lacks a labeled RSEM expected count column")
    data_columns = [index for index, label in enumerate(labels[1:], 1)
                    if label not in FEATURE_ANNOTATIONS and not FEATURE_LOCATION.fullmatch(label)]
    if not data_columns:
        return Check(None, "The table has no identifiable data columns")
    normalized_columns = {i for i in data_columns if geo.NORMALIZED.search(columns[i])}
    estimated_columns = {index for index in data_columns if labels[index] in ESTIMATED_READ_COLUMNS
                         or labels[index].endswith((" numreads", " num reads"))}
    derived_columns = {index for index in data_columns
                       if index in estimated_columns or index in normalized_columns
                       or DERIVED_COUNT_COLUMN.search(labels[index]) or STATISTIC_COLUMN.fullmatch(labels[index])}
    count_label = EXPLICIT_RAW_COLUMN if require_raw_column else COUNT_COLUMN
    paired_counts = set()
    if allow_paired_count_columns:
        # GEO documents both units. Match Count and FPKM labels for the same sample.
        fpkm_samples = {labels[index].removesuffix(" fpkm") for index in data_columns
                        if labels[index].endswith(" fpkm")}
        paired_counts = {f"{sample} {unit}" for sample in fpkm_samples for unit in ("count", "counts")}
    read_pairs = set()
    if allow_read_count_pairs and not rsem:
        # A deposit description may mention only FPKM. Require a matching sample
        # prefix before accepting a separate Read_Count measurement in that case.
        for index in normalized_columns:
            sample, _, unit = labels[index].rpartition(" ")
            if sample and unit in {"fpkm", "tpm"}:
                read_pairs.update((f"{sample} read count", f"{sample} read counts"))
    paired_counts.update(read_pairs)
    count_columns = [index for index in data_columns if index not in derived_columns
                     and (count_label.search(labels[index]) or labels[index] in paired_counts)]
    if require_raw_column and not rsem:
        unmatched = [i for i in data_columns if i not in derived_columns and i not in count_columns
                     and re.search(r"\bread counts?$", labels[i])]
        if unmatched:
            return Check(None, f"Could not confirm separate read-count units for {columns[unmatched[0]]!r}")
    if len({labels[i] for i in count_columns}) != len(count_columns):
        return Check(None, "Duplicate count column labels in the table preview")
    needs_labels = False
    if rsem and expected_columns:
        indices = expected_columns
    elif count_columns:
        indices = count_columns
    elif normalized_columns and all(i in normalized_columns or STATISTIC_COLUMN.fullmatch(labels[i])
                                    for i in data_columns):
        if rsem or documented_raw or any(EXPLICIT_RAW_COLUMN.search(labels[i]) for i in normalized_columns):
            return Check(None, "Normalized column labels conflict with the reported counts")
        indices = sorted(normalized_columns)
        needs_labels = True
        documented_nonraw = True
    else:
        indices = [index for index in data_columns if index not in derived_columns]
        needs_labels = require_count_columns or require_raw_column or bool(derived_columns)
        if (sample_labels and not (rsem or require_raw_column or documented_nonraw or derived_columns)
                and all(matches_sample_column(labels[index], sample_labels) for index in indices)):
            needs_labels = False
    if not count_columns and not rsem and documented_nonraw and (documented_raw or expected_columns):
        return Check(None, "The reported counts conflict with normalized expression evidence")
    if not indices:
        detail = "The table lacks labeled count columns"
        if estimated_columns:
            detail += " and lists NumReads in its estimate columns"
        only_estimates = bool(data_columns) and len(data_columns) == len(derived_columns) and bool(estimated_columns)
        return Check(False if documented_nonraw or only_estimates else None, detail)
    populated = set()
    rows_seen = 0
    normalized_preview = needs_labels and documented_nonraw
    levels = set()
    for values in chain((first,), rows) if first else ():
        if len(values) != len(labels) or not values[feature].strip():
            return Check(None, "The table preview contains a malformed feature row")
        levels.add(feature_level(labels[feature], values[feature]))
        for index in indices:
            cell = values[index].strip()
            if cell.upper() in MISSING_VALUES:
                continue
            if normalized_preview:
                if not valid_count(cell, integer=False, nonnegative=False):
                    return Check(None, "The documented expression table contains a nonnumeric value")
            elif not valid_count(cell, integer=not rsem):
                unit = "nonnegative number" if rsem else "nonnegative integer"
                detail = (f"The table preview is inconsistent with its documented count units. "
                          f"{cell[:40]!r} in {columns[index][:60]!r} for {values[feature][:60]} is not a {unit}")
                if needs_labels and require_raw_column:
                    detail = "The table lacks labeled count columns. " + detail
                return Check(None, detail)
            populated.add(index)
        rows_seen += 1
        if rows_seen == PREVIEW_ROWS:
            break
    if not populated:
        return Check(None, "The table preview contains no numerical counts")
    if any(labels[i] in read_pairs and i not in populated for i in count_columns):
        return Check(None, "A paired read-count column contains no numerical values")
    if needs_labels:
        value_type = "numerical" if rsem or normalized_preview else "integer"
        detail = f"The table lacks labeled count columns. Streamed {rows_seen} feature rows with {value_type} values"
        if documented_nonraw:
            if normalized_columns:
                detail += ". The table contains normalized expression columns"
            return Check(False, detail + ". No separately labeled raw-count column was found",
                         kind="normalized" if normalized_columns else "raw")
        return Check(None, detail + ". Count units remain unverified")
    unit = "RSEM expected counts" if rsem else "raw integer RNA-seq counts"
    column_names = " | ".join(columns[index] for index in sorted(populated)[:6])
    if len(populated) > 6:
        column_names += f" | (+{len(populated) - 6} additional columns)"
    columns_label = "column" if len(populated) == 1 else "columns"
    return Check(True, f"Streamed {rows_seen} feature rows and verified {unit} in {len(populated)} {columns_label} ({column_names})",
                 kind="rsem" if rsem else "raw", columns=tuple(columns[i] for i in sorted(populated)),
                 feature_level=combined_feature_level(levels))


def verify_reviewed_count_rows(rows, selection, *, rsem=False, require_expected_column=False, sample_labels=()):
    count_columns = selection.get("count_columns", [])
    header_row = selection.get("header_row")
    feature_column = selection.get("feature_column")
    if (not count_columns or not isinstance(header_row, int) or not isinstance(feature_column, int)
            or not 0 <= header_row < min(len(rows) - 1, LLM_PREVIEW_ROWS)):
        return Check(None, "No supported count columns identified in the reviewed preview")

    header = rows[header_row]
    indices = [feature_column, *count_columns]
    if (any(not isinstance(index, int) or not 0 <= index < min(len(header), LLM_PREVIEW_COLUMNS)
            for index in indices) or len(set(indices)) != len(indices)):
        return Check(None, "Count preview review selected invalid column indices")

    data = rows[header_row + 1:]
    if any(len(row) != len(header) for row in data):
        return Check(None, "The reviewed preview contains a malformed feature row")
    if (geo.normalize_seq_text(header[feature_column]) not in FEATURE_IDS
            and not all(ENSEMBL_FEATURE.fullmatch(row[feature_column]) or REFSEQ_FEATURE.fullmatch(row[feature_column])
                        for row in data)):
        return Check(None, "Could not verify feature identifiers in the reviewed preview")

    columns = [header[index] for index in count_columns]
    if sample_labels:
        matching_columns = {index for index, column in enumerate(header) if index != feature_column
                            and matches_sample_column(geo.normalize_seq_text(column), sample_labels)}
        if (any(is_normalized_filename(column) or RSEM.search(column) or ESTIMATED_COUNT_UNITS.search(column)
                for column in header)
                or not matching_columns.issubset(count_columns)
                or any(index not in matching_columns and not EXPLICIT_RAW_COLUMN.search(geo.normalize_seq_text(header[index]))
                       for index in count_columns)):
            return Check(None, "Could not verify raw sample columns in the reviewed preview")
    for column in columns:
        label = geo.normalize_seq_text(column)
        if (label in FEATURE_ANNOTATIONS or FEATURE_LOCATION.fullmatch(label)
                or geo.NORMALIZED.search(column) or label in ESTIMATED_READ_COLUMNS
                or label.endswith((" numreads", " num reads"))
                or STATISTIC_COLUMN.fullmatch(label)
                or (DERIVED_COUNT_COLUMN.search(label) and not (rsem and label in RSEM_COUNT_COLUMNS))):
            return Check(None, "The reviewed preview selected an annotation or derived value")
    if require_expected_column and not any(geo.normalize_seq_text(column) in RSEM_COUNT_COLUMNS for column in columns):
        return Check(None, "The reviewed preview lacks a labeled RSEM expected count column")

    # Give each selected sample the same count label so all selected values are checked.
    feature_label = header[feature_column]
    if geo.normalize_seq_text(feature_label) not in FEATURE_IDS:
        feature_label = "feature"
    count_header = [feature_label, *(f"sample {index} count" for index in count_columns)]
    projected_rows = ([row[index] for index in indices] for row in data)
    checked = verify_count_rows(chain((count_header,), projected_rows), rsem=rsem)
    if checked.available is True:
        return replace(checked, columns=tuple(columns))
    return checked


def inspect_sparse_counts(stream, *, documented_nonraw=False):
    lines = matrix_lines(stream)
    header = next(lines, "").split()
    types = {"integer", "real"} if documented_nonraw else {"integer"}
    if len(header) < 4 or header[:3] != ["%%MatrixMarket", "matrix", "coordinate"] or header[3] not in types:
        return Check(None, "Could not verify the Matrix Market header and units")
    entries = (line.split() for line in lines if line.strip() and not line.startswith("%"))
    dimensions = next(entries, [])
    if len(dimensions) != 3 or any(not value.isdigit() or int(value) < 1 for value in dimensions):
        return Check(None, "The sparse matrix has missing or invalid dimensions")
    features, samples, nonzero = map(int, dimensions)
    for _ in range(min(PREVIEW_ROWS, nonzero)):
        entry = next(entries, [])
        if (len(entry) != 3 or any(not value.isdigit() for value in entry[:2])
                or not 1 <= int(entry[0]) <= features or not 1 <= int(entry[1]) <= samples
                or not valid_count(entry[2], integer=header[3] == "integer", nonnegative=not documented_nonraw)):
            return Check(None, "The sparse matrix preview has an invalid count entry")
    if documented_nonraw:
        return Check(False, "The sparse matrix is documented as non-raw expression")
    return Check(True, "Documented raw RNA-seq counts and integer sparse entries inspected")


def previewable_table(name):
    return bool(SUPPLEMENTARY_TABLE.search(name) or RC_TABLE.search(name)
                or SPARSE_MATRIX.search(name) or RSEM_RESULT.search(name) or WORKBOOK_TABLE.search(name))


def secondary_report(name):
    return bool(ENRICHMENT_REPORT.search(name)
                or (DIFFERENTIAL_REPORT.search(name) and not geo.COUNT_PATTERN.search(name)))


def count_filename_hint(name):
    return bool(RAW_FILENAME.search(name) or geo.COUNT_PATTERN.search(name) or COMPACT_RAW_COUNTS.search(name)
                or DEDUP_COUNT_FILENAME.search(name))


def inspect_workbook_sheets(names, read_rows, *, rsem=False, **options):
    issues = []
    ruled_out = []
    has_normalized_sheet = any(is_normalized_filename(name) for name in names)
    fallback = None
    for name in sorted(names, key=lambda name: not documented_raw_counts(name)):
        rows = (["" if value is None else str(value) for value in row]
                for row in read_rows(name) if any(value is not None and value != "" for value in row))
        sheet_options = options.copy()
        title = geo.normalize_seq_text(name)
        raw_sheet = documented_raw_counts(title) and not (is_normalized_filename(title) or RSEM.search(title))
        rsem_sheet = not raw_sheet and (rsem or rsem_count_evidence(title))
        if raw_sheet:
            sheet_options["require_expected_column"] = False
        if not rsem_sheet:
            if (is_normalized_filename(title) or ESTIMATED_COUNT_UNITS.search(title)
                    or RSEM.search(title) or OTHER_ESTIMATOR.search(title) or RAW_NOT_PROVIDED.search(title)):
                sheet_options["require_raw_column"] = True
                if (ESTIMATED_COUNT_UNITS.search(title) or RSEM.search(title)
                        or OTHER_ESTIMATOR.search(title) or RAW_NOT_PROVIDED.search(title)):
                    sheet_options["allow_read_count_pairs"] = False
                if not documented_raw_counts(title):
                    sheet_options["documented_nonraw"] = True
            elif (documented_raw_counts(title) or WORKSHEET_RAW_READS.search(title)
                  or (title in {"count", "counts"} and has_normalized_sheet)):
                # A workbook can separate raw and normalized values by sheet.
                sheet_options["require_count_columns"] = False
                sheet_options["require_raw_column"] = False
                sheet_options["documented_nonraw"] = False
                sheet_options["documented_raw"] = True
        result = inspect_count_rows(rows, rsem=rsem_sheet, **sheet_options)
        if result.available:
            proof = replace(result, detail=f"Excel worksheet {name!r}. {result.detail}")
            if result.kind == "raw":
                return proof
            fallback = fallback or proof
            continue
        findings = ruled_out if result.available is False else issues
        findings.append(f"{name!r} ({result.detail})")
    if fallback:
        return fallback
    detail = geo.summarize_filenames([*issues, *ruled_out]) or "no worksheets"
    return Check(False if ruled_out and not issues else None, f"Excel preview found {detail}")


def inspect_workbook_counts(source, **options):
    try:
        from siftgeo.workbooks import preview_workbook
        from openpyxl.utils.exceptions import InvalidFileException
    except ImportError:
        return Check(None, "Excel previews require openpyxl")

    try:
        with preview_workbook(source) as workbook:
            def read_rows(name):
                worksheet = workbook[name]
                if worksheet.max_row == worksheet.max_column == 1:
                    worksheet.reset_dimensions()
                return worksheet.iter_rows(max_row=PREVIEW_ROWS + 5, values_only=True)

            return inspect_workbook_sheets(workbook.sheetnames, read_rows, **options)
    except (InvalidFileException, SyntaxError, LookupError, ValueError) as error:
        return Check(None, f"Could not read the Excel workbook ({error.__cause__ or error})")


def inspect_legacy_workbook_counts(data, **options):
    try:
        from xlrd import XLRDError, open_workbook
        from xlrd.compdoc import CompDocError
    except ImportError:
        return Check(None, "Legacy Excel previews require xlrd")

    try:
        with open_workbook(file_contents=data, on_demand=True) as workbook:
            def read_rows(name):
                worksheet = workbook.sheet_by_name(name)
                try:
                    return [worksheet.row_values(row) for row in range(min(worksheet.nrows, PREVIEW_ROWS + 5))]
                finally:
                    workbook.unload_sheet(name)

            return inspect_workbook_sheets(workbook.sheet_names(), read_rows, **options)
    except (XLRDError, CompDocError, StructError, LookupError, ValueError) as error:
        return Check(None, f"Could not read the legacy Excel workbook ({error})")


def inspect_attachment_stream(stream, name, **options):
    opened = gzip.GzipFile(fileobj=stream) if stream.peek(2).startswith(b"\x1f\x8b") else nullcontext(stream)
    with opened as table:
        if WORKBOOK_TABLE.search(name):
            legacy = name.casefold().removesuffix(".gz").endswith(".xls")
            limit = LEGACY_WORKBOOK_BYTES if legacy else PREVIEW_BYTES
            data = table.read(limit + 1)
            if len(data) > limit:
                return Check(None, "The Excel workbook exceeds the preview limit")
            if legacy and not data.startswith(ZIP_SIGNATURES):
                return inspect_legacy_workbook_counts(data, **options)
            return inspect_workbook_counts(BytesIO(data), **options)
        if SPARSE_MATRIX.search(name):
            if options.get("rsem"):
                return Check(None, "Could not verify RSEM expected counts in a sparse matrix preview")
            if options.get("documented_raw") and options.get("documented_nonraw"):
                return Check(None, "Conflicting units were reported for the sparse matrix")
            return inspect_sparse_counts(table, documented_nonraw=options.get("documented_nonraw", False))
        return inspect_supplementary_table(table, **options)


def inspect_supplementary_attachment(entry, pace, **options):
    name, url = entry["filename"], entry["url"]
    with open_download(url, pace) as response, BufferedReader(response) as stream:
        if not stream.peek(4).startswith(ZIP_SIGNATURES):
            return inspect_attachment_stream(stream, name, **options)
        length = int(getattr(response, "headers", {}).get("Content-Length") or 0)
    if not length:
        return Check(None, "Could not determine the ZIP archive size for a streamed preview")

    issues = []
    reader = GEOZipReader(url, pace, length)
    if WORKBOOK_TABLE.search(name):
        return inspect_workbook_counts(reader, **options)
    with ZipFile(reader) as archive:
        ruled_out = []
        for member in archive.infolist():
            filename = member.filename.rsplit("/", 1)[-1]
            if not previewable_table(filename) or secondary_report(filename):
                continue
            if member.flag_bits & 1:
                issues.append(f"{filename} (encrypted ZIP member)")
                continue
            try:
                with archive.open(member) as response, BufferedReader(response) as stream:
                    member_options = options.copy()
                    if not options.get("rsem") and (
                        is_normalized_filename(filename) or RSEM.search(filename) or OTHER_ESTIMATOR.search(filename)
                        or ESTIMATED_COUNT_UNITS.search(filename)
                    ):
                        member_options["require_raw_column"] = True
                        if not documented_raw_counts(filename):
                            member_options["documented_nonraw"] = True
                    result = inspect_attachment_stream(stream, filename, **member_options)
            except NotImplementedError as error:
                issues.append(f"{filename} ({error})")
                continue
            if result.available is True:
                return replace(result, detail=f"ZIP member {filename}. {result.detail}")
            findings = ruled_out if result.available is False else issues
            findings.append(f"{filename} ({result.detail})")
    detail = geo.summarize_filenames([*issues, *ruled_out]) or "no supported count tables"
    return Check(False if ruled_out and not issues else None, f"ZIP preview found {detail}")


def supplementary_file_notes(filename, notes):
    original = re.sub(r"^(?:GSE|GSM)\d+[_-]", "", filename, flags=re.I)
    aliases = {filename, original, re.sub(r"\.gz$", "", original, flags=re.I)}
    pattern = r"(?<!\w)(?:" + "|".join(re.escape(alias) for alias in aliases if alias) + r")(?!\w)"
    return [note for note in notes if re.search(pattern, note, re.I)]


def shared_expression_note(description, candidates):
    """Link a shared format statement only to a uniform set of expression tables."""
    if (not SUPPLEMENT_CONTENT.match(description) or not geo.NORMALIZED.search(description)
            or geo.COUNT_PATTERN.search(description) or RSEM.search(description)):
        return False
    if not all(SUPPLEMENTARY_TABLE.search(name) and EXPRESSION_TABLE.search(name)
               and not count_filename_hint(name) and not RSEM.search(name) for name in candidates):
        return False
    return len({Path(name.casefold().removesuffix(".gz")).suffix for name in candidates}) == 1


def generic_file_notes(filename, notes, filenames):
    """Match a file description without a filename only when its target is clear."""
    matching = []
    for note in notes:
        if not (SUPPLEMENTARY_CONTEXT.search(note) or DEPOSIT_CONTEXT.search(note)):
            continue
        for description in FORMAT_BREAK.split(note):
            if any(geo.POSSIBLE_DATA_FILE.search(reference) for reference in FILE_REFERENCE.findall(description)):
                continue
            if DIFFERENTIAL_DESCRIPTION.search(description) and not geo.COUNT_PATTERN.search(description):
                continue
            candidates = filenames
            if file_format := FILE_FORMAT.search(description):
                suffix = "." + file_format[1].casefold()
                candidates = [name for name in candidates if name.casefold().removesuffix(".gz").endswith(suffix)]
            if not geo.NORMALIZED.search(description):
                candidates = [name for name in candidates if not geo.NORMALIZED.search(name)]
            if filename in candidates and (len(candidates) == 1 or shared_expression_note(description, candidates)):
                matching.append(description.strip())
    return matching


def documented_raw_counts(text):
    return bool((geo.RAW_COUNTS.search(COUNT_QUANTIFIER.sub("", text)) or COMPACT_RAW_COUNTS.search(text)
                 or geo.SINGLE_CELL_COUNTS.search(text)) and not RAW_NOT_PROVIDED.search(text))


def supplementary_units(filename, evidence, *, count_methods=()):
    raw = any(documented_raw_counts(text) for text in [filename, *evidence])
    integer_counter = any(COUNT_QUANTIFIER.search(method) or STAR_COUNT_METHOD.search(method) for method in count_methods)
    raw |= any(
        COUNT_TOOL_OUTPUT.search(note)
        or READ_COUNTS.search(note)
        or (SPARSE_MATRIX.search(filename) and UMI_COUNTS.search(note))
        or (integer_counter and geo.COUNT_PATTERN.search(note))
        for note in evidence
        if not (geo.NORMALIZED.search(note) or RAW_NOT_PROVIDED.search(note) or NORMALIZATION_STEP.search(note))
    )
    normalized = any(geo.NORMALIZED.search(text) for text in [filename, *evidence])
    no_raw = any(RAW_NOT_PROVIDED.search(note) for note in evidence)
    estimated = any(RSEM.search(note) or OTHER_ESTIMATOR.search(note) or ESTIMATED_COUNT_UNITS.search(note)
                    for note in [*evidence, *count_methods])
    if raw and not (normalized or no_raw or estimated):
        return True
    return False if (normalized or no_raw) and not raw else None


def listed_supplementary_files(accession, series, records):
    sample_files = "\n".join(
        f"^SAMPLE = {gsm}\n!Sample_supplementary_file = {url}"
        for gsm, record in records.items() for url in record.get("supplementary_file", ())
    )
    entries, _ = geo.extract_files(f"{series}\n{sample_files}", accession)
    return entries


def reported_raw_count_files(accession, series, records):
    """Find listed RNA-seq files explicitly described as raw counts in GEO metadata."""
    series_types = geo.series_values(series, "type")
    series_notes = split_notes([*geo.series_values(series, "summary"),
                                *geo.series_values(series, "overall_design")])
    sample_notes = {
        gsm: split_notes([geo.field_values(record, ("data_processing",))])
        for gsm, record in records.items()
    }
    all_notes = list(dict.fromkeys(chain(series_notes, *sample_notes.values())))
    entries = listed_supplementary_files(accession, series, records)
    candidates = [entry for entry in entries if not entry["issue"]
                  and previewable_table(entry["filename"]) and not secondary_report(entry["filename"])]
    files_by_owner = defaultdict(list)
    for entry in candidates:
        files_by_owner[entry["accession"]].append(entry["filename"])

    reports = {}
    for entry in candidates:
        filename, owner = entry["filename"], entry["accession"]
        if owner == accession:
            assays, notes = series_types, all_notes
        else:
            assays = geo.field_values(records.get(owner, {}), ("library_strategy",)).splitlines()
            notes = [*series_notes, *sample_notes.get(owner, ())]
        if not assays or not all(RNA_SEQUENCING.search(geo.normalize_seq_text(assay)) for assay in assays):
            continue
        linked_notes = supplementary_file_notes(filename, notes)
        evidence = linked_notes or generic_file_notes(filename, notes, files_by_owner[owner])
        if supplementary_units(filename, evidence) is True:
            report = next((note for note in evidence if documented_raw_counts(note)), None)
            if report:
                reports.setdefault(filename, report)
    return reports


def normalized_attachment(entry, pace, detail):
    if entry["issue"]:
        return Check(None, f"Could not verify the normalized file link ({entry['issue']})")
    try:
        with open_download(entry["url"], pace, probe=True) as response:
            prefix = response.read(2)
            content_type = getattr(response, "headers", {}).get("Content-Type", "").casefold()
        name = entry["filename"].casefold()
        if (len(prefix) == 2 and "text/html" not in content_type and not prefix.startswith(b"<")
                and (not name.endswith((".gz", ".tgz")) or prefix == b"\x1f\x8b")
                and (not name.endswith((".xlsx", ".zip")) or prefix == b"PK")):
            return Check(True, detail, entry["url"])
        return Check(None, "The normalized file link returned unexpected data")
    except HTTPError as error:
        return Check(False if error.code in {404, 410} else None, f"Normalized file download returned HTTP {error.code}")
    except LOOKUP_ERRORS as error:
        return Check(None, f"Could not verify the normalized file link ({error})")


def supplementary_counts(accession, pace, *, need_raw=True, need_rsem=True, need_normalized=False,
                         verify_rsem=True, review_preview=None, series_metadata=None, sample_records=None,
                         infer_sample_counts=False, inventory=True):
    series = series_metadata
    if series is None:
        try:
            series = geo.geo_metadata(accession, series_only=True, timeout=REQUEST_TIMEOUT, before_request=pace)
        except LOOKUP_ERRORS as error:
            return CountChecks.shared(None, f"Could not read GEO supplementary listings ({error})")
    assay = [geo.normalize_seq_text(value) for value in geo.series_values(series, "type")]
    rna_assay = any(RNA_SEQUENCING.search(value) for value in assay)
    if not rna_assay and any(OTHER_ASSAY.search(value) for value in assay):
        return CountChecks.shared(False, "GEO describes a different assay")

    expected = set(geo.series_values(series, "sample_id"))
    uncertain = []
    if sample_records is None:
        sample_text = ""
        if expected:
            try:
                sample_text = geo.request_geo_text(accession, "gsm", REQUEST_TIMEOUT, pace)
            except LOOKUP_ERRORS as error:
                uncertain.append(f"Could not read sample supplementary listings ({error})")
        samples = geo.parse_samples(sample_text, expected)
        all_entries, _ = geo.extract_files(series.rstrip() + "\n" + sample_text, accession)
    else:
        samples = {gsm: record for gsm, record in sample_records.items() if gsm in expected}
        all_entries = listed_supplementary_files(accession, series, samples)
    if samples.keys() != expected and not uncertain:
        uncertain.append(f"GEO returned metadata for {len(samples)} of {len(expected)} listed samples")
    # GEO's canonical Series tar bundles the sample supplements listed individually in SOFT.
    covered_bundle = samples.keys() == expected and any(entry["accession"] in expected for entry in all_entries)
    if covered_bundle:
        bundle = f"{accession}_RAW.tar".casefold()
        all_entries = [entry for entry in all_entries
                       if not (entry["accession"] == accession and entry["filename"].casefold() == bundle)]
    entries = [entry for entry in all_entries if entry["accession"] in expected | {accession}
               and not secondary_report(entry["filename"])
               and (geo.POSSIBLE_DATA_FILE.search(entry["filename"]) or previewable_table(entry["filename"]))]
    if not entries:
        return (CountChecks.shared(None, " | ".join(uncertain)) if uncertain
                else CountChecks.shared(False, "GEO lists no supplementary files that could contain a count matrix"))
    def source_order(entry):
        name = entry["filename"]
        if RSEM.search(name) or RSEM_RESULT.search(name):
            return 2
        return 0 if SPARSE_MATRIX.search(name) or geo.STAR_COUNTS.search(name) or count_filename_hint(name) else 1

    entries.sort(key=source_order)

    notes_by_sample = {gsm: split_notes([geo.field_values(sample, ("data_processing",))])
                       for gsm, sample in samples.items()}
    series_notes = split_notes([*geo.series_values(series, "summary"), *geo.series_values(series, "overall_design")])
    strategies = {gsm: geo.normalize_seq_text(geo.field_values(sample, ("library_strategy",)))
                  for gsm, sample in samples.items()}
    rna_assay |= any(RNA_SEQUENCING.search(strategy) for strategy in strategies.values())
    other_samples = {gsm for gsm, strategy in strategies.items()
                     if strategy not in UNSPECIFIED_ASSAYS and not RNA_SEQUENCING.search(strategy)}
    mixed_assays = bool(other_samples) or any(
        value not in UNSPECIFIED_ASSAYS and not RNA_SEQUENCING.search(value) for value in assay)
    if not rna_assay and mixed_assays:
        return CountChecks.shared(None, "GEO lists supplementary data for an unverified RNA-seq assay")
    sample_owners = {entry["accession"] for entry in entries if entry["accession"] != accession}
    all_notes = list(dict.fromkeys(
        [*series_notes, *(note for gsm, notes in notes_by_sample.items() if gsm not in other_samples for note in notes)]))
    series_processing_notes = list(dict.fromkeys(
        note for gsm, notes in notes_by_sample.items() if gsm not in sample_owners | other_samples for note in notes))
    series_generic_notes = [*series_notes, *series_processing_notes]
    sample_labels = frozenset(
        geo.normalize_seq_text(label)
        for gsm in expected - other_samples
        for label in (gsm, *geo.field_values(samples.get(gsm, {}), ("title", "description")).splitlines())
        if label.strip()
    ) if infer_sample_counts else frozenset()

    files_by_owner = defaultdict(list)
    for entry in entries:
        files_by_owner[entry["accession"]].append(entry["filename"])
    needed = {kind for kind, missing in (("raw", need_raw), ("rsem", need_rsem)) if missing}
    if need_normalized:
        needed.add("normalized")
    issues = {kind: uncertain.copy() for kind in needed}
    excluded = []
    normalized_files = 0
    found = {}
    per_sample = {"raw": {}, "rsem": {}}
    review_candidate = None
    for entry in entries:
        if needed <= found.keys():
            break
        name, owner = entry["filename"], entry["accession"]
        if owner in other_samples:
            continue
        notes = all_notes if owner == accession else notes_by_sample.get(owner, [])
        named_notes = supplementary_file_notes(name, notes)
        scope = series_generic_notes if owner == accession else notes
        evidence = named_notes or generic_file_notes(name, scope, files_by_owner[owner])
        rna_file = owner != accession or not mixed_assays or any(
            RNA_SEQUENCING.search(geo.normalize_seq_text(value)) for value in [name, *named_notes])
        normalized_name = is_normalized_filename(name)
        normalized_notes = [note for note in evidence if geo.NORMALIZED.search(NORMALIZED_STATISTIC.sub("", note))]
        if need_normalized and "normalized" not in found and (normalized_name or normalized_notes):
            normalized_detail = (f"{name}. GEO describes normalized expression ({normalized_notes[0][:240]})"
                                 if normalized_notes else f"{name}. The filename identifies normalized expression")
            result = (normalized_attachment(entry, pace, normalized_detail) if rna_file
                      else Check(None, "Could not confirm the normalized file belongs to the RNA-seq assay"))
            if result.available is True:
                found["normalized"] = result
            elif result.available is None:
                issues["normalized"].append(f"{name} ({result.detail})")
        count_methods = []
        if any(geo.COUNT_PATTERN.search(note) and not geo.NORMALIZED.search(note)
               and not RAW_NOT_PROVIDED.search(note) for note in evidence):
            processing = series_processing_notes if owner == accession else scope
            count_methods = [note for note in processing if (
                ((STAR_COUNT_METHOD.search(note) or (COUNT_GENERATION.search(note) and COUNT_QUANTIFIER.search(note)))
                 and not (geo.NORMALIZED.search(note) or NORMALIZATION_STEP.search(note)))
                or COUNT_ESTIMATION.search(note) or COUNT_ESTIMATION_PREFIX.search(note))]
        file_description = geo.summarize_filenames([note[:240] for note in [*evidence, *count_methods]], limit=2)
        description = f". GEO processing evidence ({file_description})" if file_description else ""
        standard_rsem = bool(RSEM_RESULT.search(name))
        named_rsem = bool(RSEM.search(name)) and not normalized_name
        method_conflict = any(COUNT_QUANTIFIER.search(note) or STAR_COUNT_METHOD.search(note) or OTHER_ESTIMATOR.search(note)
                              for note in count_methods)
        documented_rsem = (
            standard_rsem or any(rsem_count_evidence(note) for note in evidence)
            or (not method_conflict and any(RSEM.search(note) for note in count_methods))
        )
        listed_rsem = named_rsem and not verify_rsem
        rsem = not listed_rsem and (named_rsem or documented_rsem)
        raw_description = next(
            (note for note in evidence if documented_raw_counts(FILE_REFERENCE.sub(" ", note))), ""
        )
        count_hint = count_filename_hint(name)
        candidate = count_hint or bool(EXPRESSION_MATRIX_FILENAME.search(name))
        supported_preview = previewable_table(name) or name.casefold().endswith((".zip", ".zip.gz"))
        if listed_rsem:
            if "rsem" in needed and "rsem" not in found:
                if entry["issue"] or not rna_file:
                    issues["rsem"].append(f"{name} (RSEM attachment link or assay needs review){description}")
                else:
                    detail = f"{name}. RSEM attachment listed by GEO{description}"
                    found["rsem"] = Check(True, detail, entry["url"], kind="rsem")
            if not (candidate or raw_description or supported_preview):
                continue
        kind = "rsem" if rsem else "raw"
        mixed_units = (
            not rsem and bool(normalized_notes) and bool(raw_description)
            and not any(OTHER_ESTIMATOR.search(note) or RSEM.search(note) or RAW_NOT_PROVIDED.search(note)
                        for note in [*evidence, *count_methods])
        )
        mixed_rsem = (rsem and not standard_rsem and bool(normalized_notes)
                      and any(rsem_count_evidence(FILE_REFERENCE.sub(" ", note)) for note in evidence))
        units = supplementary_units(name, evidence, count_methods=count_methods) if not rsem else None
        if not (rsem or mixed_units or units is True or candidate or supported_preview):
            if units is None:
                if "raw" in needed:
                    issues["raw"].append(f"{name} (raw count units not verified){description}")
                if "rsem" in needed and any(RSEM.search(note) for note in notes):
                    issues["rsem"].append(f"{name} (RSEM expected count units not verified){description}")
                if need_normalized and not normalized_notes:
                    issues["normalized"].append(f"{name} (expression units not verified){description}")
            else:
                excluded.append(f"{name} (described as normalized or without raw counts){description}")
            continue
        if kind not in needed or kind in found or owner in per_sample[kind]:
            continue
        if not rna_file:
            issues[kind].append(f"{name} (could not confirm the file belongs to the RNA-seq assay)")
            continue
        if entry["issue"] or not supported_preview:
            issues[kind].append(f"{name} (file format or link needs review){description}")
            continue
        expected_column = rsem and (
            standard_rsem or (named_rsem and not documented_rsem) or (not mixed_rsem and bool(normalized_notes))
        )
        uncertain_units = any(OTHER_ESTIMATOR.search(note) or ESTIMATED_COUNT_UNITS.search(note)
                              or RAW_NOT_PROVIDED.search(note)
                              for note in [geo.normalize_seq_text(name), *evidence, *count_methods])
        require_count_columns = mixed_rsem or (not rsem and units is not True and (
            not count_hint or normalized_name or bool(normalized_notes) or uncertain_units))
        declared_nonraw = not rsem and (
            (bool(normalized_notes) and not raw_description) or units is False
            or (normalized_name and not documented_raw_counts(name))
        )
        require_raw_column = not rsem and (named_rsem or declared_nonraw or normalized_name or uncertain_units)
        allow_paired_count_columns = (
            not rsem and not named_rsem and not uncertain_units and any(FPKM_AND_COUNTS.search(note) for note in evidence)
        )
        preview_options = {}
        if uncertain_units or named_rsem:
            preview_options["allow_read_count_pairs"] = False
        if sample_labels and rna_assay and not (rsem or require_raw_column or normalized_notes) and not any(
            geo.NORMALIZED.search(NORMALIZED_STATISTIC.sub("", note)) or NORMALIZATION_STEP.search(note)
            or COUNT_ESTIMATION.search(note) or rsem_count_evidence(note) or RAW_NOT_PROVIDED.search(note)
            for note in scope
        ):
            preview_options["sample_labels"] = sample_labels

        documented_units = rsem or (not uncertain_units and not declared_nonraw
                                    and (units is True or documented_raw_counts(name)))
        review_samples = () if documented_units else preview_options.get("sample_labels", ())
        previews = []
        if (review_preview is not None and "raw" not in found
                and (review_candidate is None or (kind == "raw" and review_candidate[1] == "rsem"))
                and (documented_units or review_samples)):
            def keep_first_preview(rows):
                if len(rows) < 2 or previews:
                    return
                # A model can resolve an ambiguous layout, but cannot repair
                # invalid values under already identified sample columns.
                header = [geo.normalize_seq_text(cell) for cell in rows[0]]
                if (documented_units and not rsem and len(header) > 1 and header[0] in FEATURE_IDS
                        and all(label in sample_labels for label in header[1:])):
                    return
                if documented_units or any(
                    matches_sample_column(geo.normalize_seq_text(cell), review_samples)
                    for row in rows[:LLM_PREVIEW_ROWS] for cell in row[:LLM_PREVIEW_COLUMNS]
                ):
                    previews.append(rows)
            preview_options["collect_preview"] = keep_first_preview
        try:
            result = inspect_supplementary_attachment(entry, pace, rsem=rsem, require_expected_column=expected_column,
                                                       require_count_columns=require_count_columns,
                                                       require_raw_column=require_raw_column,
                                                       documented_nonraw=declared_nonraw,
                                                       documented_raw=bool(raw_description or documented_raw_counts(name)),
                                                       allow_paired_count_columns=allow_paired_count_columns,
                                                       **preview_options)
        except HTTPError as error:
            issues[kind].append(f"{name} (listed file download returned HTTP {error.code}){description}")
            continue
        except LOOKUP_ERRORS as error:
            issues[kind].append(f"{name} (could not preview file: {error}){description}")
            continue
        if result.available is True:
            # Column and worksheet validation can establish a more specific unit
            # than the outer filename, including integer counts in an RSEM file.
            kind = result.kind
            if kind not in needed or kind in found or owner in per_sample[kind]:
                continue
            if not valid_study_columns(result, {owner} if owner != accession else sample_records):
                issues[kind].append(f"{name} (duplicate or unrelated GSM columns)")
                continue
            if owner != accession and (len(result.columns) == 1 or result.columns == STAR_COUNT_COLUMNS):
                per_sample[kind][owner] = replace(result, url=entry["url"])
                if not inventory and kind == "raw" and per_sample[kind].keys() == expected - other_samples:
                    break
                continue
            found[kind] = replace(result, detail=f"{name}. {result.detail}{description}", url=entry["url"])
            if needed <= found.keys() or (not inventory and kind == "raw"):
                break
        elif result.available is False:
            if normalized_name or normalized_notes or result.kind == "normalized":
                normalized_files += 1
            reason = "documented as normalized or without raw counts. " if declared_nonraw else ""
            excluded.append(f"{name} ({reason}{result.detail}){description}")
        else:
            issues[kind].append(f"{name} ({result.detail}){description}")
            if previews:
                review_candidate = (entry, kind, evidence[:4] + count_methods[:2], previews[0],
                                    expected_column, review_samples)
    for unit, files in per_sample.items():
        if not files or unit in found:
            continue
        example = next(iter(files.values()))
        levels = {check.feature_level for check in files.values()}
        detail = f"Verified previews of {len(files)} sample-specific files by GEO accession. {example.detail}"
        if len(levels) > 1:
            detail += ". Feature levels by file. " + ", ".join(
                f"{level} ({sum(check.feature_level == level for check in files.values())})"
                for level in sorted(levels))
        if issues.get(unit):
            detail += ". Other checks. " + geo.summarize_filenames(issues[unit])
        found[unit] = Check(True, detail, example.url, kind=unit, columns=tuple(files),
                            feature_level=combined_feature_level(levels),
                            sample_files=tuple((gsm, check.url) for gsm, check in files.items()))
    if review_candidate is not None and "raw" not in found and review_candidate[1] not in found:
        entry, kind, evidence, rows, expected_column, review_samples = review_candidate
        preview = {
            "accession": accession, "filename": entry["filename"][:160], "count_units": kind,
            "processing_notes": [note[:400] for note in evidence],
            "rows": [[cell[:100] for cell in row[:LLM_PREVIEW_COLUMNS]] for row in rows[:LLM_PREVIEW_ROWS]],
        }
        if review_samples:
            matching_labels = {cell for row in preview["rows"] for cell in row
                               if matches_sample_column(geo.normalize_seq_text(cell), review_samples)}
            preview["sample_labels"] = sorted(matching_labels)
        selection = review_preview(preview)
        verified = verify_reviewed_count_rows(rows, selection, rsem=kind == "rsem",
                                              require_expected_column=expected_column, sample_labels=review_samples)
        if verified.available is True:
            found[kind] = replace(verified, detail=f"{entry['filename']}. {verified.detail}", url=entry["url"])
    labels = {"raw": "integer raw RNA-seq", "rsem": "RSEM expected counts", "normalized": "normalized RNA-seq expression"}
    for kind, label in labels.items():
        if kind not in found:
            unresolved = issues.get(kind, [])
            detail = (geo.summarize_filenames(unresolved) if unresolved
                      else f"GEO lists no qualifying {label} supplementary files")
            if excluded and kind != "normalized":
                detail += ". " + geo.summarize_filenames(excluded)
            found[kind] = Check(None if unresolved else False, detail)
    normalized_only = (0 < normalized_files == len(excluded)
                       and found["raw"].available is False and found["rsem"].available is False)
    return CountChecks(**found, normalized_only=normalized_only)


def availability_fields(checks, *, binary_label=None):
    detail = ". ".join(f"{label}. {result.detail}" for label, _, result in checks)
    for _, source, result in checks:
        if result.available is True:
            return True, source, result.url, "available", detail
    absent = all(result.available is False for _, _, result in checks)
    if binary_label:
        if not absent:
            detail = (f"No downloadable {binary_label} verified. "
                      "Some files or their count units could not be validated. " + detail)
    return False if absent else None, "", "", "not_available" if absent else "unverified", detail


def valid_study_columns(check, records):
    if records is None or not check.columns:
        return True
    ids = [c.strip().upper() for c in check.columns]
    if not all(re.fullmatch(r"GSM[0-9]+", c) for c in ids):
        return True  # Keep non-GSM labels explicitly unresolved, as in inventory mode.
    return len(set(ids)) == len(ids) and (not records or not set(ids).isdisjoint(records))


def check_rna_seq(accession, pace, *, include_normalized=False, skip_series_matrix=False,
                  verify_rsem=True, review_preview=None, series_metadata=None, sample_records=None,
                  infer_sample_counts=False, inventory=None):
    """Screen for usable counts or inventory all requested count types.

    Sample inference is used by the eligibility workflow. Standalone file checks
    retain exhaustive reporting, as do requests for normalized files.
    """
    if inventory is None:
        inventory = not infer_sample_counts
    inventory = inventory or include_normalized
    # Look for submitter counts before probing any NCBI-generated matrix. RSEM
    # is a fallback even when we encounter it first.
    supplement = supplementary_counts(
        accession, pace, need_normalized=include_normalized, verify_rsem=verify_rsem,
        review_preview=review_preview, series_metadata=series_metadata, sample_records=sample_records,
        infer_sample_counts=infer_sample_counts, inventory=inventory,
    )
    raw = []
    rsem = []
    normalized = []

    def add_source(label, source, checks):
        for group, check in ((raw, checks.raw), (rsem, checks.rsem)):
            if check.available is True and not valid_study_columns(check, sample_records):
                check = Check(None, "Duplicate or unrelated GSM columns", check.url)
            group.append((label, source, check))
        if include_normalized:
            normalized.append((label, source, checks.normalized))

    def missing(group):
        return not any(check.available is True for _, _, check in group)

    add_source("Supplementary", "submitter_supplementary", supplement)
    if skip_series_matrix:
        add_source("Series Matrix", "submitter_series_matrix", CountChecks.shared(False, "Check skipped"))
    elif missing(raw) or inventory:
        series_options = {"include_normalized": True} if include_normalized else {}
        add_source("Series Matrix", "submitter_series_matrix", submitter_counts(accession, pace, **series_options))

    need_raw = missing(raw)
    need_normalized = include_normalized and missing(normalized)
    coverage = {}
    if need_raw or need_normalized:
        if include_normalized:
            ncbi = ncbi_matrix_checks(accession, pace, need_raw=need_raw, need_normalized=need_normalized)
        else:
            ncbi = {"raw": ncbi_counts(accession, pace)}
        if "normalized" in ncbi:
            normalized.append(("NCBI", "ncbi_generated", ncbi["normalized"]))
        if need_raw:
            link = ncbi["raw"]
            proof = link
            if link.available is True:
                # A successful link probe alone cannot displace a validated RSEM fallback.
                try:
                    with open_download(link.url, pace) as stream:
                        coverage = inspect_matrix(stream, sample_records, preview_rows=PREVIEW_ROWS)
                    proof = Check(True, "NCBI header and integer count preview validated", link.url, feature_level="gene")
                except LOOKUP_ERRORS as error:
                    proof = Check(None, f"NCBI count preview unavailable ({error})", link.url)
            raw.append(("NCBI", "ncbi_generated", proof))
    if sample_records is not None:
        for group in (raw, rsem):
            for _, _, check in group:
                if check.available is not True:
                    continue
                coverage["feature_level"] = check.feature_level
                if check.columns:
                    ids = [c.strip().upper() for c in check.columns]
                    unmapped = [c for c in check.columns if not re.fullmatch(r"GSM[0-9]+", c.strip(), re.I)]
                    coverage.update(expected_samples=len(sample_records), observed_samples=len(ids),
                                    unresolved_columns=unmapped)
                    if check.sample_files:
                        coverage["sample_files"] = dict(check.sample_files)
                    if not unmapped:
                        coverage.update(missing_samples=sorted(set(sample_records)-set(ids)),
                                        extra_samples=sorted(set(ids)-set(sample_records)))
                break
            else:
                continue
            break
    result = dict(zip(OUTPUT_FIELDS, (
        accession,
        *availability_fields(raw, binary_label="raw counts"),
        *availability_fields(rsem, binary_label="RSEM expected counts"),
    )))
    if not inventory and result["has_rna_seq_counts"] is True and result["has_rsem_expected_counts"] is not True:
        result.update(has_rsem_expected_counts=None, rsem_status="skipped",
                      rsem_detail="Additional RSEM sources were not inventoried after raw count verification.")
    if sample_records is not None:
        result["checked_at"] = datetime.now(timezone.utc).isoformat()
        if not has_verified_counts(result):
            problems = dict.fromkeys(f"{label}. {check.detail}" for label, _, check in raw + rsem
                                     if check.available is None and check.detail)
            if problems:
                result["verification_issue"] = " | ".join(problems)
        if (supplement.normalized_only and result["has_rna_seq_counts"] is False
                and result["has_rsem_expected_counts"] is False):
            result["normalized_supplements_only"] = True
    if coverage and sample_records is not None:
        result["coverage"] = coverage
    if include_normalized:
        result.update(zip(NORMALIZED_FIELDS, availability_fields(normalized)))
    return result


def has_verified_counts(result):
    """The shared RNA-Seq discovery acceptance rule (not normalized expression)."""
    return (result.get("has_rna_seq_counts") is True
            or result.get("has_rsem_expected_counts") is True)


def read_accessions(values, input_path):
    if input_path is not None:
        if input_path.suffix.casefold() == ".csv":
            values = [*values, *geo.read_catalog(input_path)]
        else:
            tokens = re.split(r"[\s,;]+", input_path.read_text(encoding="utf-8-sig").strip())
            if tokens and tokens[0].casefold() == "gse":
                tokens = tokens[1:]
            values = [*values, *tokens]
    accessions = list(dict.fromkeys(value.strip().upper() for value in values if value.strip()))
    if not accessions or any(not geo.GSE.fullmatch(gse) for gse in accessions):
        raise ValueError("Provide one or more valid GSE accessions")
    return accessions


def check_accessions(accessions, pace, workers, *, exclusions, include_normalized, skip_series_matrix=False):
    fields = OUTPUT_FIELDS + (NORMALIZED_FIELDS if include_normalized else ())
    for gse, detail in exclusions.items():
        status_fields = (False, "", "", "skipped", detail)
        values = (gse, *status_fields, *status_fields)
        if include_normalized:
            values += status_fields
        yield dict(zip(fields, values))

    accessions = (gse for gse in accessions if gse not in exclusions)
    options = {"include_normalized": True} if include_normalized else {}
    if skip_series_matrix:
        options["skip_series_matrix"] = True
    if workers == 1:
        for gse in accessions:
            yield check_rna_seq(gse, pace, **options)
        return
    def verify(gse):
        return check_rna_seq(gse, pace, **options)

    for _, result in completed_studies(accessions, verify, Event(), workers):
        yield result


def bulk_review_exclusions(accessions, catalog_path):
    atlas_app = catalog_path.resolve().parent / "app"
    if not (atlas_app / "assay_classification.py").is_file():
        atlas_app = geo.APP_ROOT.parent / "CRC_platform" / "app"
    if not (atlas_app / "assay_classification.py").is_file():
        raise OSError("Bulk review requires the CRC_platform assay classification module.")
    sys.path.insert(0, str(atlas_app))
    from assay_classification import study_assays

    _, studies = geo.read_catalog_rows(catalog_path)
    by_gse = {study["gse"]: study for study in studies}
    exclusions = {}
    for gse in accessions:
        study = by_gse.get(gse)
        if study is None:
            exclusions[gse] = f"{BULK_REVIEW_EXCLUSION} (study is absent from the Atlas catalog)."
            continue
        assays = study_assays(study.get("seq_type", ""), gse)
        types = {assay["assay_type"] for assay in assays}
        types.update(component["assay_type"] for assay in assays for component in assay["components"])
        if not types <= BULK_RNA_SEQ_ASSAYS:
            exclusions[gse] = f"{BULK_REVIEW_EXCLUSION} ({', '.join(sorted(types))})."
    return exclusions


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gse", nargs="*", help="GEO Series accessions")
    parser.add_argument("--input", type=Path, help="Text list of accessions or a CSV with a gse column")
    parser.add_argument("--catalog", type=Path, required=True, help="Study snapshot CSV for bulk RNA-seq classification")
    parser.add_argument("--output", type=Path, default=Path("geo_rnaseq_counts_availability.csv"),
                        help="New CSV report path (default: %(default)s)")
    parser.add_argument("--include-normalized", action="store_true",
                        help="Check for downloadable normalized RNA-seq expression as well")
    parser.add_argument("--skip-series-matrix", action="store_true",
                        help="Check NCBI-generated counts and supplementary files only")
    parser.add_argument("--bulk-review", action="store_true",
                        help="Restrict checks to bulk RNA-seq, which is also the default")
    parser.add_argument("--workers", type=int, default=1,
                        help="Number of studies to check concurrently with a shared NCBI request pace")
    args = parser.parse_args(argv)
    if args.workers < 1:
        parser.error("--workers must be positive")
    try:
        accessions = read_accessions(args.gse, args.input)
        exclusions = bulk_review_exclusions(accessions, args.catalog)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        pace = geo.sample_request_pacer()
        counts = defaultdict(int)
        rsem_counts = defaultdict(int)
        normalized_counts = defaultdict(int)
        fields = OUTPUT_FIELDS + (NORMALIZED_FIELDS if args.include_normalized else ())
        with args.output.open("x", encoding="utf-8-sig", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields)
            writer.writeheader()
            stream.flush()
            scan_options = {"exclusions": exclusions, "include_normalized": args.include_normalized}
            if args.skip_series_matrix:
                scan_options["skip_series_matrix"] = True
            for result in check_accessions(accessions, pace, args.workers, **scan_options):
                writer.writerow(result)
                stream.flush()
                counts[result["status"]] += 1
                rsem_counts[result["rsem_status"]] += 1
                normalized_status = ""
                if args.include_normalized:
                    normalized_counts[result["normalized_status"]] += 1
                    normalized_status = f" normalized={result['normalized_status']}"
                print(f"{result['gse']} integer_raw={result['status']} rsem={result['rsem_status']}{normalized_status}",
                      flush=True)
    except (OSError, ValueError, csv.Error) as error:
        print(f"Unable to write a GEO counts report ({error})", file=sys.stderr)
        return 1
    print(f"Saved {len(accessions):,} studies to {args.output.resolve()}")
    if counts["skipped"]:
        print(f"Excluded from bulk RNA-seq count review: {counts['skipped']:,}")
    print(f"Integer raw counts: {counts['available']:,} verified, {counts['not_available']:,} none verified")
    print(f"RSEM expected counts: {rsem_counts['available']:,} verified, {rsem_counts['not_available']:,} none verified")
    if args.include_normalized:
        print(f"Normalized expression: {normalized_counts['available']:,} available, "
              f"{normalized_counts['not_available']:,} unavailable, {normalized_counts['unverified']:,} unverified")
    return int(bool(normalized_counts["unverified"]))


if __name__ == "__main__":
    raise SystemExit(main())
