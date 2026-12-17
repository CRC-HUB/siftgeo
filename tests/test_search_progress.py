"""Offline checks for the progress shown during GEO discovery."""

import threading
import unittest
from unittest.mock import patch

from app import main as app
from app.search_progress import SearchProgress


class SearchProgressTests(unittest.TestCase):
    def test_filtered_search_reports_actual_batches_on_the_script_thread(self):
        events = []
        script_thread = threading.get_ident()

        def report(stage, **counts):
            self.assertEqual(threading.get_ident(), script_thread)
            events.append((stage, counts))

        def saved_studies():
            self.assertEqual(events[-1][0], "catalog")
            return {"GSE1"}

        def accessions(query):
            for accession in ["GSE1", "GSE1", "GSE2", "GSE3"]:
                self.assertEqual(events[-1][0], "geo")
                yield accession

        def records(accession, pace):
            self.assertEqual(events[-1][0], "libraries")
            source = "GENOMIC" if accession == "GSE2" else "TRANSCRIPTOMIC"
            return {}, {"GSM1": {"library_source": [source]}}

        with (
            patch.object(app.supabase_catalog, "saved_studies", side_effect=saved_studies),
            patch.object(app.geo, "search_accessions", side_effect=accessions),
            patch.object(app, "discovery_geo_records", side_effect=records),
            patch.object(app.supabase_catalog, "read_overlap_catalog", return_value=None),
        ):
            result = app.discover_candidates("query", limit=1, library_sources=("TRANSCRIPTOMIC",),
                                             on_progress=report)
        self.assertEqual(result["candidates"], ["GSE3"])
        changes = [stage for i, (stage, _) in enumerate(events) if i == 0 or stage != events[i - 1][0]]
        self.assertEqual(changes, ["catalog", "geo", "libraries", "geo", "libraries", "results"])
        self.assertEqual(result["overlap_status"], "awaiting_screening")
        self.assertEqual(events[-1][1], {"seen": 3, "saved": 1, "checked": 2, "matched": 1})

    def test_completed_empty_runs_only_show_stages_that_applied(self):
        for filters in ((), ("TRANSCRIPTOMIC",)):
            with (
                self.subTest(filters=filters),
                patch("app.search_progress.st.html"),
                patch("app.search_progress.st.empty") as placeholder,
                patch.object(app.supabase_catalog, "saved_studies", return_value={"GSE1"}),
                patch.object(app.geo, "search_accessions", return_value=iter(["GSE1"])),
                patch.object(app, "discovery_geo_records") as read,
            ):
                view = SearchProgress(with_library_filters=bool(filters))
                app.discover_candidates("query", library_sources=filters, on_progress=view.update)
                body = placeholder.return_value.html.call_args.args[0]
                self.assertIn('data-state="complete"', body)
                self.assertNotIn('class="sift-search-current"', body)
                self.assertIn("0 new", body)
                self.assertEqual("Sample libraries" in body, bool(filters))
                self.assertIn('class="sift-search-skipped"', body)
                read.assert_not_called()

    def test_error_stops_at_last_stage_with_latest_count(self):
        def broken_accessions(query):
            yield "GSE1"
            raise OSError("GEO unavailable")

        with (
            patch("app.search_progress.st.html"),
            patch("app.search_progress.st.empty") as placeholder,
            patch("app.search_progress.monotonic", return_value=1),
            patch.object(app.supabase_catalog, "saved_studies", return_value=set()),
            patch.object(app.geo, "search_accessions", side_effect=broken_accessions),
        ):
            view = SearchProgress(with_library_filters=False)
            with self.assertRaises(OSError):
                app.discover_candidates("query", on_progress=view.update)
            view.stop()
            body = placeholder.return_value.html.call_args.args[0]
            self.assertIn('data-stage="geo" data-state="stopped"', body)
            self.assertIn("1 new", body)
            self.assertNotIn("Search complete", body)
