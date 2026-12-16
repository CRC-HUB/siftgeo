"""Scientific regression cases from the SiftGeo engineering review."""

import io
import unittest
from unittest.mock import MagicMock, Mock, patch

import yaml
from app import main as app

geo = app.geo
llm = app.relevance
checker = app.supp_file_checker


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
