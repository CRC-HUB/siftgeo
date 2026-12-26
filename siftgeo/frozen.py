"""Small versioned provider fixtures for offline screening and performance checks."""

from collections import Counter
from contextvars import ContextVar
import gzip
from io import BytesIO
import json
from pathlib import Path
import re
from threading import Lock

import yaml

from . import matrix, runs

FIXTURE = Path(__file__).with_name("fixtures") / "eligibility-v1.yaml"
ASSAY = "Expression profiling by high throughput sequencing"
STRATEGIES = ("RNA-Seq",)


def corpus():
    raw = FIXTURE.read_bytes().replace(b"\r\n", b"\n")
    data = yaml.safe_load(raw)
    if data["version"] != 1 or data["kind"] != "synthetic":
        raise ValueError("Unsupported benchmark corpus")
    observations, expected = {}, {}
    for gse, case in data["studies"].items():
        expected[gse] = case.pop("expected")
        observations[gse] = case
    return observations, expected, data["expected_overlap"], runs.digest(raw)


class Providers:
    """No credentials, network transports, real caches or expected decisions are used."""

    SEARCH_TOTAL = ContextVar("fixture_total", default=None)
    LOOKUP_ERRORS = (OSError, ValueError)
    GSE = re.compile(r"GSE[0-9]+")

    def __init__(self, observations, root):
        # Initialize the same legacy parsers as the CLI without opening any connections.
        from .cli import adapters

        self.geo, _, _ = adapters()
        import llm_crc_relevance
        import sra_overlap
        import supp_file_checker

        self.relevance = llm_crc_relevance
        self.sra = sra_overlap
        self.reader = supp_file_checker
        self.EXPORT_FIELDS = self.geo.EXPORT_FIELDS
        self.MISSING_MATERIAL = self.geo.MISSING_MATERIAL
        self.field_values = self.geo.field_values
        self.COUNT_CACHE_DIR = root / "counts"
        self.observations = observations
        self.calls = Counter()
        self.attempts = Counter()
        self.lock = Lock()

        class FrozenClassifier(llm_crc_relevance.OpenAICRCRelevanceClassifier):
            # Capture the intentionally unsupported citation without writing diagnostic files.
            def record_validation_failure(
                self, payload, fingerprint, version, attempt, error, response, raw_result
            ):
                self.provenance.append(
                    {"gse": payload["gse"], "attempt": attempt, "validation_error": str(error)}
                )

        self.classifier = FrozenClassifier(
            None, model="frozen-v1", cache_dir=root / "model", transport=self.respond
        )

    def note(self, name, count=1):
        with self.lock:
            self.calls[name] += count

    def sample_request_pacer(self):
        return lambda: None

    def saved(self):
        return {g for g, row in self.observations.items() if row.get("saved")}

    def search_accessions(self, query):
        self.SEARCH_TOTAL.set(len(self.observations))
        yield from self.observations

    def records(self, gse, pace):
        self.note("metadata_reads")
        case = self.observations[gse]
        series = [
            f"^SERIES = {gse}",
            f"!Series_type = {ASSAY}",
            "!Series_sample_organism = Homo sapiens",
            "!Series_overall_design = " + case.get("protocol", "Bulk RNA sequencing"),
        ]
        records = {}
        for i, (gsm, title) in enumerate(case["samples"].items()):
            series.append(f"!Series_sample_id = {gsm}")
            records[gsm] = {
                "title": [title],
                "library_strategy": [case["reported"][i] if "reported" in case else "RNA-Seq"],
                "library_source": ["TRANSCRIPTOMIC"],
                "relation": ["SRA: SRX" + gsm[3:]],
            }
        return "\n".join(series) + "\n", records

    def populate(self, search, pace, report, fetch, complete, **options):
        # Discovery already retained the filtered sample records.
        search.update(overlap_scope="eligible", overlap_status="awaiting_screening")

    def refresh_overlap(self, search, pace, **options):
        """Frozen RunInfo, including a shared GSM and a partially verified study."""
        lookup = search["sra_lookup"]
        metadata = {g: search["metadata"][g] for g in search["overlap_candidates"]}
        for gse, data in metadata.items():
            for gsm, record in data["records"].items():
                links = self.sra.linked_accessions(record)
                for link in links - lookup.keys():
                    self.note("unique_sra_links")
                    value = "" if self.observations[gse].get("missing_hash") == gsm else gsm
                    lookup[link] = {"runs": [{"Run": "SRR" + gsm[3:], "ReadHash": value}], "reason": ""}
                record["sra"] = self.sra.sample_run_metadata(links, lookup)
        atlas = {
            "GSE900000015": {
                "records": {
                    "GSM900000022": {
                        "sra": {
                            "status": "verified",
                            "runs": [{"Run": "SRR900000022", "ReadHash": "GSM900000018"}],
                        }
                    }
                }
            }
        }
        index = self.sra.AtlasIndex(self.sra.study_profiles(atlas), "synthetic-v1")
        search["read_overlap"] = self.sra.compare_candidates(metadata, index)
        search["overlap_status"] = "ready"

    def check_rna_seq(self, gse, pace, *, sample_records, **options):
        """Substitute the provider, exercising the actual matrix and table parsers."""
        case = self.observations[gse]
        kind = case["counts"]
        with self.lock:
            self.attempts[gse] += 1
            first = self.attempts[gse] == 1
        self.note("count_reads")
        if kind == "timeout_then_ncbi" and first:
            raise TimeoutError("Simulated temporary lookup failure")
        if kind == "absent":
            return {"has_rna_seq_counts": False, "has_rsem_expected_counts": False}
        if kind in ("tpm", "rsem"):
            rsem = kind == "rsem"
            rows = [["gene_id", "expected_count" if rsem else "TPM"], ["ENSG00000000001", "3.25"]]
            result = self.reader.inspect_count_rows(
                iter(rows), rsem=rsem, require_expected_column=rsem, documented_nonraw=not rsem
            )
            if rsem:
                return {
                    "has_rsem_expected_counts": result.available,
                    "rsem_source": "submitter_supplementary",
                    "rsem_detail": result.detail,
                }
            return {
                "has_rna_seq_counts": result.available,
                "source": "submitter_supplementary",
                "status": "unverified" if not result.available else "available",
                "detail": result.detail,
            }
        if kind not in ("ncbi", "timeout_then_ncbi", "fractional"):
            raise ValueError("Unknown fixture count format")
        ids = [g for g in sample_records if g != case.get("omit_column")]
        value = "0.125" if kind == "fractional" else "12"
        content = (
            "GeneID\t"
            + "\t".join(ids)
            + "\n"
            + "".join(f"{i}" + ("\t" + value) * len(ids) + "\n" for i in range(1, 65))
        )
        blob = gzip.compress(content.encode(), mtime=0)
        self.note("matrix_bytes", len(blob))
        try:
            coverage = matrix.inspect_matrix(
                BytesIO(blob), sample_records, preview_rows=self.reader.PREVIEW_ROWS
            )
        except ValueError as error:
            return {"has_rna_seq_counts": None, "status": "unverified", "detail": str(error)}
        return {"has_rna_seq_counts": True, "source": "ncbi_generated", "coverage": coverage}

    def respond(self, body):
        """Expand a scripted provider observation into the model's wire format."""
        self.note("model_requests")
        gse = json.loads(body["input"])["gse"]
        case = self.observations[gse]
        role, gsm, quote = case["response"]
        methods = case.get("methods", {"RNA-Seq": "Bulk RNA sequencing"})
        status = "uncertain" if not methods else "mismatch" if set(methods) - set(STRATEGIES) else "matched"
        positive = self.relevance.ELIGIBLE_ROLES
        result = {
            "decision": "include"
            if role in positive
            else "uncertain"
            if role == "uncertainty"
            else "exclude",
            "reason": quote,
            "raw_count_file": "",
            "evidence": [{"field": "title", "quote": quote, "role": role, "gsm": gsm}],
            "strategy_check": {"status": "matched", "gsm": gsm},
            "actual_strategy_check": {
                "status": status,
                "coverage": "complete" if methods else "uncertain",
                "reason": case.get("protocol", "Bulk RNA sequencing"),
                "strategies": list(methods),
                "evidence": [
                    {"strategy": k, "quote": v, "gsm": "", "field": "overall_design"}
                    for k, v in methods.items()
                ],
            },
        }
        for category, key in zip(
            (*positive, "other_disease", "other_cancer"),
            (
                "crc_samples_present",
                "healthy_colorectal_samples_present",
                self.relevance.POLYP_FIELD,
                self.relevance.LYNCH_FIELD,
                "other_disease_cohorts_present",
                "other_cancer_cohorts_present",
            ),
            strict=True,
        ):
            result[key] = "present" if role == category else "unclear" if role == "uncertainty" else "absent"
        if body["text"]["format"]["name"] == "geo_screening_repair":
            result = {k: result[k] for k in ("reason", "evidence")}
        return {
            "status": "completed",
            "output": [{"type": "message", "content": [{"type": "output_text", "text": json.dumps(result)}]}],
        }
