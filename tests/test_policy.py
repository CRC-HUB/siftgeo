"""Scientific regression cases from the SiftGeo engineering review."""

import gzip
import io
import unittest
from unittest.mock import MagicMock, Mock, patch
from urllib.error import HTTPError

import yaml
from openpyxl import Workbook

from app import main as app
from siftgeo import screening

geo = app.geo
llm = app.relevance
checker = app.supp_file_checker


class CountEligibility(unittest.TestCase):
    def test_family_annotation_does_not_hide_normalized_only_expression(self):
        data = b"gene_id\tCtrl\tTreated\tgene_biotype\tFamily\nENSG001\t1.9\t2.4\tcoding\tHomeobox\n"
        notes = ["Supplementary files format and content: FPKM values for each sample"]
        result = self.screen({"gene_fpkm.txt.gz": gzip.compress(data)}, notes)
        self.assertEqual(result["count_verification"]["absence_reason"], "normalized_only")
        self.assertEqual(result["count_status"], "not_available")
        unresolved = self.screen({"gene_fpkm.txt.gz": gzip.compress(data)}, notes, ncbi=None)
        self.assertEqual(unresolved["count_status"], "unverified")
        self.assertIn("NCBI check", unresolved["count_verification"]["verification_issue"])
        broken = self.screen({"gene_fpkm.txt": data.replace(b"1.9", b"bad")}, notes)
        self.assertIn("nonnumeric", broken["count_verification"]["verification_issue"])

    def test_mixed_transcript_workbook_accepts_only_verified_read_columns(self):
        book = Workbook()
        sheet = book.active
        sheet.append(
            [
                "Transcript_ID",
                "Gene_ID",
                "Gene_Symbol",
                "Protein_ID",
                "A1_Read_Count",
                "A2_Read_Count",
                "A1_FPKM",
                "A2_FPKM",
                "A1_TPM",
                "A2_TPM",
            ]
        )
        sheet.append(["NM_130786", 1, "A1BG", "NP_570602", 0, 7, 2.5, 4.5, 0.5, 1.2])
        notes = ["Supplementary files format and content: Excel file includes FPKM values for each sample"]

        def inspect():
            data = io.BytesIO()
            book.save(data)
            return self.screen({"expression.xlsx.gz": gzip.compress(data.getvalue())}, notes)

        proof = inspect()["count_verification"]
        self.assertEqual((proof["unit"], proof["feature_level"]), ("integer", "transcript"))
        self.assertEqual(proof["unresolved_columns"], ["A1_Read_Count", "A2_Read_Count"])
        for value in (2.1, -1, None, "invalid"):
            with self.subTest(value=value):
                sheet["F2"] = value
                self.assertEqual(inspect()["count_status"], "unverified")
        sheet["F2"] = 3
        sheet["F1"] = "A3_Read_Count"
        self.assertEqual(inspect()["count_status"], "unverified")
        sheet["F1"] = "A1_Read_Count"
        self.assertEqual(inspect()["count_status"], "unverified")

    def test_pairing_never_promotes_estimated_or_transformed_counts(self):
        for label in ("A_expected_read_count", "A_normalized_read_count", "A_log2_read_count"):
            with self.subTest(label=label):
                table = f"gene_id\t{label}\tA_TPM\nENSG001\t3\t2.3\n".encode()
                self.assertNotEqual(
                    self.screen({"expression_TPM.tsv": table})["count_status"], "raw_counts_reported"
                )
        table = b"gene_id\tA_Read_Count\tA_TPM\nENSG001\t3\t2.3\n"
        proof = self.screen({"expression_TPM.tsv": table})["count_verification"]
        self.assertEqual((proof["feature_level"], proof["unit"]), ("gene", "integer"))
        self.assertNotEqual(self.screen({"Salmon_TPM.tsv": table})["count_status"], "raw_counts_reported")

    def test_feature_level_uses_row_key_and_preserves_unknowns(self):
        for label, ids, expected in [
            ("gene_id", ["G1", "G2"], "gene"),
            ("transcript_id", ["T1", "T2"], "transcript"),
            ("ID", ["ENST001.1", "ENST002.2"], "transcript"),
            ("ID", ["ENST001", "ENSG002"], "mixed"),
            ("Symbol", ["TSPAN6", "A1BG"], "gene"),
            ("ID", ["ProbeA", "ProbeB"], "unknown"),
        ]:
            with self.subTest(label=label, ids=ids):
                data = f"{label}\tGSM101\n{ids[0]}\t1\n{ids[1]}\t3\n".encode()
                proof = self.screen({"raw_counts.tsv": data})["count_verification"]
                self.assertEqual(proof["feature_level"], expected)

    def test_raw_columns_in_rsem_export_win_only_if_they_validate(self):
        for value, unit in (("4", "integer"), ("0.1", "rsem_expected")):
            with self.subTest(value=value):
                content = f"gene_id\texpected_count\tA_raw_counts\nENSG001\t2.0\t{value}\n".encode()
                result = self.screen({"sample_RSEM.tsv": content})
                self.assertEqual(result["count_verification"]["unit"], unit)

    def test_raw_sheet_in_rsem_workbook_is_preferred(self):
        sheets = {
            "RSEM expected counts": [["gene_id", "expected_count"], ["GENE1", 1.25]],
            "Raw counts": [["gene_id", "GSM101"], ["GENE1", 12]],
        }
        result = checker.inspect_workbook_sheets(
            list(sheets), sheets.__getitem__, rsem=True, require_expected_column=True
        )
        self.assertTrue(result.available)
        self.assertEqual(result.kind, "raw")
        self.assertEqual(result.columns, ("GSM101",))

    def test_model_cannot_drop_fractional_values_from_identified_sample_columns(self):
        series = (
            "^SERIES = GSE12345\n!Series_type = Expression profiling by high throughput sequencing\n"
            "!Series_sample_id = GSM101\n!Series_sample_id = GSM102\n"
            "!Series_supplementary_file = https://ftp.ncbi.nlm.nih.gov/raw_counts.tsv\n"
        )
        records = {"GSM101": {"title": ["A"]}, "GSM102": {"title": ["B"]}}
        review = Mock(side_effect=AssertionError("The columns are already identified"))
        with patch.object(checker, "open_download", return_value=io.BytesIO(b"gene\tA\tB\nX\t4.3e-7\t0\n")):
            result = checker.supplementary_counts(
                "GSE12345",
                Mock(),
                series_metadata=series,
                sample_records=records,
                infer_sample_counts=True,
                review_preview=review,
            )
        self.assertIsNone(result.raw.available)
        review.assert_not_called()

    def test_author_priority_and_rsem_fallback(self):
        missing = checker.Check(False, "absent")
        integer = checker.Check(True, "author counts", "https://example.invalid/raw.tsv", columns=("GSM101",))
        rsem = checker.Check(True, "expected counts", "https://example.invalid/RSEM.tsv", columns=("GSM101",))
        unrelated = checker.Check(True, "other study", columns=("GSM999",))
        for supplement, series, ncbi, source, unit, calls in (
            (integer, integer, True, "submitter_supplementary", "integer", ["supplement"]),
            (unrelated, integer, True, "submitter_series_matrix", "integer", ["supplement", "series"]),
            (missing, missing, True, "ncbi_generated", "integer", ["supplement", "series", "ncbi"]),
            (
                missing,
                missing,
                False,
                "submitter_supplementary",
                "rsem_expected",
                ["supplement", "series", "ncbi"],
            ),
        ):
            order = []

            def read(label, result):
                def check(*args, **kwargs):
                    order.append(label)
                    return result

                return check

            with (
                self.subTest(source=source, unit=unit),
                patch.object(
                    checker, "supplementary_counts", read("supplement", checker.CountChecks(supplement, rsem))
                ),
                patch.object(
                    checker, "submitter_counts", read("series", checker.CountChecks(series, missing))
                ),
                patch.object(
                    checker,
                    "ncbi_counts",
                    read("ncbi", checker.Check(ncbi, "probe", "https://example.invalid")),
                ),
                patch.object(
                    checker,
                    "open_download",
                    return_value=io.BytesIO(gzip.compress(b"GeneID\tGSM101\n1\t15\n")),
                ),
            ):
                result = screening.verify_counts(
                    checker, "GSE12345", Mock(), series="", records={"GSM101": {}}, review_preview=None
                )
                proof = result["count_verification"]
                self.assertEqual((proof["source"], proof["unit"]), (source, unit))
                if source == "ncbi_generated":
                    self.assertEqual(proof["feature_level"], "gene")
                self.assertEqual(order, calls)

    def test_later_integer_supplement_beats_rsem_and_rejects_foreign_gsms(self):
        result = self.screen(
            {
                "RSEM.tsv": b"gene_id\texpected_count\nENSG001\t1.5\n",
                "bad_raw_counts.tsv": b"gene_id\tGSM999\nENSG001\t10\n",
                "good_raw_counts.tsv": b"gene_id\tGSM101\nENSG001\t12\n",
            }
        )
        self.assertEqual(result["count_verification"]["filename"], "good_raw_counts.tsv")
        self.assertEqual(result["count_terms"], "RAW")

    def test_mixed_sample_files_report_both_feature_levels(self):
        series = "^SERIES = GSE12345\n!Series_type = Expression profiling by high throughput sequencing\n"
        records = {}
        files = []
        for gsm, key, identifier in (
            ("GSM101", "gene_id", "ENSG001"),
            ("GSM102", "transcript_id", "ENST002"),
        ):
            series += f"!Series_sample_id = {gsm}\n"
            records[gsm] = {
                "library_strategy": ["RNA-Seq"],
                "supplementary_file": [f"https://ftp.ncbi.nlm.nih.gov/{gsm}_raw_counts.tsv"],
            }
            files.append(io.BytesIO(f"{key}\tcount\n{identifier}\t2\n".encode()))
        with patch.object(checker, "open_download", side_effect=files):
            result = screening.verify_counts(
                checker, "GSE12345", Mock(), series=series, records=records, review_preview=None
            )
        proof = result["count_verification"]
        self.assertEqual(proof["feature_level"], "mixed")
        self.assertIn("gene (1), transcript (1)", proof["detail"])

    def test_one_star_file_per_sample_is_not_three_samples(self):
        series = "^SERIES = GSE12345\n!Series_type = Expression profiling by high throughput sequencing\n"
        records = {}
        for gsm in ("GSM101", "GSM102"):
            series += f"!Series_sample_id = {gsm}\n"
            records[gsm] = {
                "library_strategy": ["RNA-Seq"],
                "supplementary_file": [f"https://ftp.ncbi.nlm.nih.gov/{gsm}_ReadsPerGene.out.tab.gz"],
            }
        header = "".join(f"{name}\t1\t1\t1\n" for name in checker.STAR_COUNT_ROWS)

        def table(value):
            return io.BytesIO(gzip.compress((header + f"GENE-A\t8\t1\t{value}\n").encode()))

        for last, expected, missing in (("7", 2, []), ("1.2", 1, ["GSM102"])):
            with (
                self.subTest(last=last),
                patch.object(checker, "open_download", side_effect=[table("7"), table(last)]),
                patch.object(checker, "submitter_counts", side_effect=AssertionError("unexpected series")),
                patch.object(checker, "ncbi_counts", side_effect=AssertionError("unexpected NCBI")),
            ):
                result = screening.verify_counts(
                    checker, "GSE12345", Mock(), series=series, records=records, review_preview=None
                )
                proof = result["count_verification"]
                self.assertEqual(proof["observed_samples"], expected)
                self.assertEqual(proof["feature_level"], "gene")
                self.assertEqual(proof["missing_samples"], missing)
                self.assertEqual(set(proof["sample_files"]), set(records) - set(missing))

    def screen(self, files, notes=(), *, ncbi=False):
        series = (
            "^SERIES = GSE12345\n!Series_type = Expression profiling by high throughput sequencing\n"
            "!Series_sample_id = GSM101\n"
        )
        for name in files:
            series += f"!Series_supplementary_file = https://ftp.ncbi.nlm.nih.gov/{name}\n"
        records = {"GSM101": {"library_strategy": ["RNA-Seq"], "data_processing": list(notes)}}

        def download(url, pace):
            content = files[url.rsplit("/", 1)[-1]]
            if isinstance(content, Exception):
                raise content
            return io.BytesIO(content)

        with (
            patch.object(
                checker, "submitter_counts", return_value=checker.CountChecks.shared(False, "Empty")
            ),
            patch.object(checker, "ncbi_counts", return_value=checker.Check(ncbi, "NCBI check")),
            patch.object(checker, "open_download", side_effect=download),
        ):
            return screening.verify_counts(
                checker, "GSE12345", Mock(), series=series, records=records, review_preview=None
            )

    def test_shared_normalized_description_covers_both_expression_tables(self):
        files = {
            "arm1_expressions.tsv.gz": gzip.compress(b"\tGroup A\nENSG001\t-1.6\n"),
            "arm2_expressions.tsv.gz": gzip.compress(b"\tGroup B\nENSG002\t5.8\n"),
        }
        notes = [
            "Raw counts were generated using STAR --quantMode GeneCounts",
            "Supplementary files format and content: tab-delimited text file of normalized expression "
            "values for each sample",
        ]
        result = self.screen(files, notes)
        self.assertEqual(result["count_status"], "not_available")
        self.assertEqual(result["count_evidence"], "Normalized expression only")
        detail = result["count_verification"]["detail"]
        self.assertIn("normalized expression", detail)
        for name in files:
            self.assertIn(name, detail)
        self.assertEqual(self.screen(files)["count_status"], "unverified")
        self.assertEqual(self.screen(files, notes, ncbi=None)["count_status"], "unverified")

    def test_tpm_workbook_with_coordinates_before_feature_id(self):
        book = Workbook()
        book.active.append(["Chromosome", "Start", "Stop", "Strand", "gene_id", "gene_name", "Group A"])
        book.active.append(["X", 100, 200, "-", "ENSG001", "GENE1", 1.95])
        notes = ["Supplementary files format and content: TPM values for all samples"]

        def verify():
            data = io.BytesIO()
            book.save(data)
            return self.screen({"all_TPM_normalized_counts.xlsx.gz": gzip.compress(data.getvalue())}, notes)

        result = verify()
        self.assertEqual(result["count_status"], "not_available")
        self.assertEqual(result["count_evidence"], "Normalized expression only")
        self.assertIn("TPM values", result["count_verification"]["detail"])
        sheet = book.create_sheet("Raw counts")
        sheet.append(["gene_id", "GSM101"])
        sheet.append(["ENSG001", 5])
        self.assertEqual(verify()["count_status"], "raw_counts_reported")

    def test_normalized_file_never_hides_another_source(self):
        for name, content, expected in [
            ("other.tsv", TimeoutError("offline"), "unverified"),
            ("other.tsv", b"gene_id\tUnknown\nGENE1\t1.5\n", "unverified"),
            ("raw_counts.tsv", b"gene_id\tGSM101\nGENE1\t-1\n", "unverified"),
            ("raw_counts.tsv", b"gene_id\tGSM101\nGENE1\t8\n", "raw_counts_reported"),
            ("RSEM.tsv", b"gene_id\texpected_count\nGENE1\t1.5\n", "estimated_count_candidate"),
        ]:
            with self.subTest(name=name, expected=expected):
                files = {"expression_TPM.tsv": b"gene_id\tGSM101\nGENE1\t2.1\n", name: content}
                result = self.screen(files, ["Supplementary files format and content: normalized expression"])
                self.assertEqual(result["count_status"], expected)

    def test_exclusively_normalized_columns_and_transformed_expression(self):
        for units in ("TPM", "FPKM", "log2-transformed expression"):
            with self.subTest(units=units):
                table = f"gene_id\tA_{units}\tB_{units}\nGENE1\t2.5\t1.2\n".encode()
                self.assertEqual(self.screen({"table.tsv": table})["count_status"], "not_available")

    def test_unreadable_or_conflicting_normalized_evidence_stays_unverified(self):
        for content in (
            TimeoutError("offline"),
            HTTPError("https://example.invalid", 404, "missing", {}, None),
            b"unknown\tGSM101\nGENE1\t1.5\n",
            b"gene_id\tGSM101_raw_counts\nGENE1\t1.5\n",
            b"gene_id\tGSM101\nGENE1\tgarbled\n",
        ):
            with self.subTest(content=content):
                result = self.screen({"expression_TPM.tsv": content})
                self.assertEqual(result["count_status"], "unverified")

    def test_raw_claim_contradicts_normalized_column_labels_or_deposit_description(self):
        for header in ("A_TPM", "GSM101"):
            with self.subTest(header=header):
                result = self.screen(
                    {"raw_counts.tsv": f"gene_id\t{header}\nGENE1\t1.5\n".encode()},
                    ["Supplementary files format and content: TPM values for all samples"],
                )
                self.assertEqual(result["count_status"], "unverified")

    def test_ncbi_missing_guess_vs_inaccessible_listed_matrix(self):
        url = (
            f"{checker.DOWNLOAD_PAGE}?type=rnaseq_counts&acc=GSE12345&format=file"
            "&file=GSE12345_raw_counts_GRCh38.p13_NCBI.tsv.gz"
        )
        for linked, expected in ((False, False), (True, None)):
            html = "<title>Download data for GSE12345</title>"
            if linked:
                html += f'<a href="{url}">Raw counts</a>'
            responses = [HTTPError(url, 404, "missing", {}, None), io.BytesIO(html.encode())]
            with self.subTest(linked=linked), patch.object(checker, "open_download", side_effect=responses):
                self.assertIs(checker.ncbi_counts("GSE12345", Mock()).available, expected)

    def test_no_eligible_files_and_normalized_sparse_matrices(self):
        self.assertEqual(self.screen({})["count_status"], "not_available")
        for datatype, value in (("integer", "5"), ("real", "1.75")):
            with self.subTest(datatype=datatype):
                matrix = f"%%MatrixMarket matrix coordinate {datatype} general\n2 1 1\n1 1 {value}\n"
                result = self.screen({"sample_TPM.mtx": matrix.encode()})
                self.assertEqual(result["count_status"], "not_available")
        self.assertEqual(self.screen({"sample_TPM.mtx": b"broken"})["count_status"], "unverified")

    def test_separate_raw_columns_in_a_normalized_file(self):
        table = b"gene_id\tGSM101_raw_counts\tGSM101_TPM\nENSG001\t20\t2.5\n"
        result = self.screen({"expression_TPM.tsv": table})
        self.assertEqual(result["count_status"], "raw_counts_reported")
        self.assertEqual(result["count_verification"]["observed_samples"], 1)


class ScientificPolicy(unittest.TestCase):
    def test_library_parity(self):
        config = {"library_strategy": ["RNA-Seq"]}
        for values, expected in [
            (["RNA-Seq", "ATAC-seq"], "mismatch"),
            (["RNA-Seq", ""], "unverified"),
            (["RNA-Seq", "RNA_Seq"], "matched"),
        ]:
            samples = {f"GSM{i}": {"library_strategy": [value]} for i, value in enumerate(values)}
            self.assertEqual(app.study_library_match(samples, {"library_strategy": {"rna seq"}}), expected)
            result = geo.screen_library_filters(samples, config)
            self.assertEqual(
                result[0] if result else "matched", {"mismatch": "excluded"}.get(expected, expected)
            )

    def test_multivalued_gsm_needs_every_value(self):
        for second, expected in [("ATAC-seq", "mismatch"), ("not reported", "unverified")]:
            records = {"GSM1": {"library_strategy": ["RNA-Seq", second]}}
            self.assertEqual(app.study_library_match(records, {"library_strategy": {"rna seq"}}), expected)
            status = geo.screen_library_filters(records, {"library_strategy": ["RNA-Seq"]})
            self.assertEqual(status[0], "excluded" if expected == "mismatch" else expected)

    def test_export_round_trip(self):
        draft, _ = app.draft_configuration(app.widget_defaults())
        data = yaml.safe_load(app.configuration_yaml(draft, 37))
        self.assertEqual(geo.validate_search_config(data)["limit"], 37)
        self.assertEqual(data["mode"], "discovery")
        with self.assertRaises(ValueError):
            geo.validate_search_config({**data, "limit": 0})

    def test_inconclusive_does_not_mean_absent(self):
        status = checker.availability_fields(
            [("NCBI", "ncbi_generated", checker.Check(None, "timeout"))], binary_label="raw counts"
        )
        self.assertIsNone(status[0])
        self.assertEqual(status[3], "unverified")

    def test_invented_crc_quote(self):
        payload = llm.prepare_payload(
            {"gse": "GSE1", "sample_count": 1}, [{"gsm": "GSM1", "title": "Sample 1"}]
        )
        claim = dict(
            decision="include",
            crc_samples_present="present",
            healthy_colorectal_samples_present="absent",
            other_disease_cohorts_present="absent",
            other_cancer_cohorts_present="absent",
            reason="Synthetic challenge",
            evidence=[dict(gsm="GSM1", field="title", quote="colorectal cancer sample", role="crc_cohort")],
        )
        claim[llm.POLYP_FIELD] = "absent"
        claim[llm.LYNCH_FIELD] = "absent"
        with self.assertRaisesRegex(ValueError, "evidence|quote"):
            llm.validate_result(claim, payload)

    def test_different_study_does_not_destroy_clarification(self):
        review = {
            "rows": {"GSE1": {"decision": "include"}, "GSE2": {"decision": "uncertain", "reason": "unsure"}},
            "metadata": {},
            "catalog_preview": {
                "condition_decisions": {
                    "GSE1": {"status": "clarified", "conditions_by_gsm": {"GSM1": "Tumor"}, "source": "Paper"}
                }
            },
        }
        controls = MagicMock(session_state={})
        controls.selectbox.return_value = "GSE2"
        controls.button.side_effect = lambda label, **opts: opts["key"] == "crc_manual_exclude"
        with patch.object(app, "st", controls):
            app.render_uncertain_review(["GSE1", "GSE2"], review)
        self.assertIn("GSE1", review["previous_preview"]["condition_decisions"])

    def test_retry_atlas_read(self):
        lookup = {"metadata": {"GSE1": {"records": {"GSM1": {}}}}, "sra_lookup": {}}
        with patch.object(app.supabase_catalog, "read_overlap_catalog", side_effect=[OSError("offline"), {}]):
            app.metadata_cache.refresh_overlap(lookup, Mock())
            app.metadata_cache.refresh_overlap(lookup, Mock())
        self.assertTrue(lookup["read_overlap"]["cohort_available"])

    def test_tpm_does_not_become_rsem_due_to_filename(self):
        series = (
            "^SERIES = GSE12345\n!Series_type = Expression profiling by high throughput sequencing\n"
            "!Series_supplementary_file = https://ftp.ncbi.nlm.nih.gov/GSE12345_RSEM.tsv\n"
        )
        with patch.object(
            checker, "open_download", return_value=io.BytesIO(b"gene_id\tTPM\nENSG00000000003\t22.5\n")
        ):
            result = checker.supplementary_counts(
                "GSE12345", Mock(), series_metadata=series, sample_records={}
            )
        self.assertIsNot(result.rsem.available, True)
