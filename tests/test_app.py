"""Offline regression tests for the Streamlit accession-discovery app."""

import csv
from gzip import compress
from io import BufferedReader, BytesIO
from pathlib import Path
import json
import os
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from threading import Barrier, Event
from types import SimpleNamespace
import unittest
from unittest.mock import MagicMock, Mock, call, patch

from streamlit.testing.v1 import AppTest
import yaml

from app import main as app
from tests import mock_assignments
import fetch_geo_data as geo
import llm_crc_relevance as relevance


APP = Path(__file__).resolve().parents[1] / "app.py"


def test_results_reruns_do_not_load_the_guide_or_watch_source_files():
    # Use a fresh interpreter so cached imports or a prior AppTest cannot hide a startup failure.
    probe = """
import sys
from unittest.mock import patch
import streamlit as st
from streamlit.testing.v1 import AppTest

assert st.get_option("server.fileWatcherType") == "none"
assert st.get_option("server.runOnSave") is False
sys.modules["app.how_it_works"] = None
from app import main
with patch.object(main.landing, "hosted_counts", return_value={"studies": 0, "samples": 0}):
    test = AppTest.from_file("app.py", default_timeout=25).run()
    assert not test.exception, test.exception
    test.switch_page("app/screening_results.py")
    for _ in range(3):
        test.run()
        assert not test.exception, test.exception
        assert any("No screening results yet" in message.value for message in test.info)
"""
    subprocess.run([sys.executable, "-B", "-c", probe], cwd=APP.parent, check=True, timeout=90)


class SearchBuilderTests(unittest.TestCase):
    def setUp(self):
        self.enterContext(patch('siftgeo.clients.OpenAIClient.request',
                                side_effect=AssertionError('App tests must use an offline model transport')))
        # Screening-only fixtures have no annotation response. Keep the automatic second step offline.
        self.enterContext(patch.object(app.supabase_catalog, "preview_inputs", return_value=(set(), {})))
        self.annotation = Mock(provenance=[], **{"classify_with_samples.side_effect": ValueError("No annotation fixture")})
        self.enterContext(patch.object(geo, "make_condition_classifier", return_value=self.annotation))
        cache = TemporaryDirectory()
        self.addCleanup(cache.cleanup)
        self.enterContext(patch.object(app.runs, "RUNS", Path(cache.name) / "runs"))
        patcher = patch.object(app.supp_file_checker, 'COUNT_CACHE_DIR', Path(cache.name))
        patcher.start()
        self.addCleanup(patcher.stop)
        checker = patch.object(app.supp_file_checker, 'check_rna_seq',
                               return_value={'has_rna_seq_counts': True, 'source': 'ncbi_generated'})
        self.count_checker = checker.start()
        self.addCleanup(checker.stop)
        counts = patch.object(app.landing, 'hosted_counts', return_value={'studies': 768, 'samples': 13631})
        counts.start()
        self.addCleanup(counts.stop)
        saved = patch.object(app.supabase_catalog, 'saved_studies', return_value=set())
        self.saved_studies = saved.start()
        self.addCleanup(saved.stop)
        # These tests isolate the existing discovery and LLM screens. The new
        # metadata/SRA phase has dedicated end-to-end tests below.
        overlap = patch.object(app.metadata_cache, 'populate')
        overlap.start()
        self.addCleanup(overlap.stop)

    def make_app(self):
        test = AppTest.from_file(str(APP), default_timeout=25).run()
        self.assertFalse(test.exception)
        return test

    def test_search_is_ready_on_entry_and_shows_catalog_context(self):
        with patch.object(geo, "search_accessions") as search:
            test = self.make_app()
            markup = "".join(block.proto.body for block in test.get("html"))
            self.assertIn("CRC Atlas catalog", markup)
            self.assertIn("768", markup)
            self.assertIn("13,631", markup)
            self.assertIn("https://crc-study-atlas.onrender.com/", markup)
            self.assertFalse(test.button(key="run_search").disabled)
            self.assertNotIn(app.DISCOVERY_RESULT_KEY, test.session_state)
            test.number_input(key="search_limit").set_value(3).run()
            self.assertEqual(test.number_input(key="search_limit").value, 3)
            search.assert_not_called()

    def test_defaults_use_the_existing_configuration_and_complete_vocabularies(self):
        test = self.make_app()
        self.assertEqual(test.text_input(key="search_species").value, "Homo sapiens")
        self.assertEqual(len(test.selectbox(key="search_experiment_type").options), 27)
        self.assertEqual(len(test.multiselect(key="search_library_source").options), 9)
        self.assertEqual({item.key for item in test.multiselect},
                         {"search_terms", "search_library_source", app.STRATEGY_KEY})
        self.assertEqual(len(test.multiselect(key="search_strategy_native").options), 48)
        self.assertFalse(test.button(key="run_search").disabled)
        exported = yaml.safe_load(test.get("code")[1].value)
        self.assertEqual(geo.validate_search_config(exported), geo.validate_search_config({
            **geo.load_search_config(geo.DEFAULT_SEARCH_CONFIG),
            "assay": test.selectbox(key="search_experiment_type").value,
        }))

    def test_editing_fields_updates_the_preview_without_any_network_or_catalog_writes(self):
        before = geo.DEFAULT_SEARCH_CONFIG.read_bytes()
        with patch.object(geo, "request_entrez", side_effect=AssertionError("Unexpected Entrez request")), \
             patch.object(geo, "fetch_geo_series", side_effect=AssertionError("Unexpected GEO retrieval")), \
             patch.object(geo, "fetch_study", side_effect=AssertionError("Unexpected GSM retrieval")):
            test = self.make_app()
            test.multiselect(key="search_terms").set_value(["colorectal cancer", "tumor transcriptome"]).run()
            test.multiselect(key="search_library_source").set_value([
                "TRANSCRIPTOMIC", "TRANSCRIPTOMIC SINGLE CELL"
            ]).run()
            test.multiselect(key="search_strategy_native").set_value(["RNA-Seq", "Spatial Transcriptomics"]).run()
            test.number_input(key="search_limit").set_value(25).run()
            self.assertFalse(test.exception)
            self.assertEqual({metric.label: metric.value for metric in test.metric}, {
                "Phrases": "2", "Sources": "2", "Strategies": "2",
            })
            query, export = [block.value for block in test.get("code")]
            self.assertIn('"colorectal cancer" OR "tumor transcriptome"', query)
            self.assertNotIn("[Library Strategy]", query)
            self.assertNotIn("[Library Source]", query)
            draft = yaml.safe_load(export)
            self.assertEqual(query, geo.build_search_query(geo.validate_search_config(draft)))
            self.assertEqual(draft["library_strategy"], ["RNA-Seq", "Spatial Transcriptomics"])
            self.assertEqual(len(geo.validate_search_config(draft)["library_strategy"]), 2)
            self.assertIn("# GEOsift maximum new studies: 25", export)
            self.assertFalse(test.button(key="run_search").disabled)
            test.button(key="reset_search").click().run()
            self.assertFalse(test.exception)
            defaults = app.widget_defaults()
            self.assertEqual(test.multiselect(key="search_terms").value, defaults["search_terms"])
            self.assertEqual(test.number_input(key="search_limit").value, defaults["search_limit"])
        self.assertEqual(before, geo.DEFAULT_SEARCH_CONFIG.read_bytes())
        self.saved_studies.assert_not_called()

    def test_resume_cli_assay_capitalization_preserves_query_and_detects_real_edits(self):
        config = geo.load_search_config(geo.DEFAULT_SEARCH_CONFIG)
        candidates = ["GSE900000001", "GSE900000002"]
        config.update(assay=app.GEO_SERIES_TYPES[0].lower(), search_terms=candidates,
                      library_source=["TRANSCRIPTOMIC"], library_strategy=["RNA-Seq"], limit=2)
        query = geo.build_search_query(config)
        discovery = dict(query=query, candidates=candidates, excluded=[],
                         library_sources=("TRANSCRIPTOMIC",), library_strategies=("RNA-Seq",), limit=2)
        app.runs.begin(discovery, config=config)
        path = app.runs.save(discovery, {})
        with patch.dict(os.environ, SIFTGEO_RESUME=str(path)), patch.object(geo, "search_accessions") as search:
            test = self.make_app()
            self.assertFalse(test.error)
            self.assertFalse(test.button(key="check_crc_relevance").disabled)
            self.assertEqual(test.session_state[app.DISCOVERY_RESULT_KEY]["query"], query)
            test.selectbox(key="search_experiment_type").set_value(app.GEO_SERIES_TYPES[1]).run()
            self.assertTrue(any("parameters have changed" in i.value for i in test.info))
            search.assert_not_called()

    def test_resume_grouped_search_uses_exact_effective_filter(self):
        config = geo.load_search_config(geo.DEFAULT_SEARCH_CONFIG)
        config.update(assay=app.GEO_SERIES_TYPES[0], library_strategy=["RNA-Seq", "ssRNA-Seq"], limit=10)
        discovery = dict(query=geo.build_search_query(config), candidates=["GSE1"], excluded=[],
                         library_sources=(), library_strategies=("RNA-Seq", "ssRNA-Seq"), limit=10)
        widgets = {**app.widget_defaults(), "search_strategy_categories": ["Transcriptomics"],
                   "search_strategy_subcategories": ["Conventional RNA-seq"], "search_strategy_native": []}
        app.runs.begin(discovery, config=config, widgets=widgets)
        path = app.runs.save(discovery, {})
        with patch.dict(os.environ, SIFTGEO_RESUME=str(path)):
            test = self.make_app()
            self.assertEqual(test.multiselect(key=app.STRATEGY_KEY).value, config["library_strategy"])
            self.assertFalse(test.button(key="check_crc_relevance").disabled)
            self.assertEqual(yaml.safe_load(test.get("code")[1].value)["library_strategy"], config["library_strategy"])

    def test_empty_search_terms_do_not_produce_an_exportable_draft(self):
        test = self.make_app()
        test.multiselect(key="search_terms").set_value([]).run()
        self.assertFalse(test.exception)
        self.assertTrue(any("add a study by GEO accession" in caption.value for caption in test.caption))
        self.assertFalse(test.get("code"))
        self.assertTrue(test.button(key="run_search").disabled)

    def test_add_study_by_link_without_keywords_then_append_and_restore(self):
        def records(gse, pace):
            return '^SERIES = ' + gse, {gse.replace("GSE", "GSM"): {"library_strategy": ["RNA-Seq"]}}

        with (patch.object(geo, 'search_accessions', side_effect=[
                  iter(['GSE99', 'GSE138202']), iter(['GSE55'])]) as lookup,
              patch.object(app, 'discovery_geo_records', side_effect=records) as fetch):
            test = self.make_app()
            test.multiselect(key="search_terms").set_value([]).run()
            test.multiselect(key="search_strategy_native").set_value(["RNA-Seq"]).run()
            test.text_input(key="study_accession").set_value(
                "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138202")
            test.button(key="add_study").click().run()
            self.assertFalse(test.exception or test.error)
            self.assertFalse(test.button(key="check_crc_relevance").disabled)
            self.assertEqual(test.session_state[app.DISCOVERY_RESULT_KEY]['candidates'], ['GSE138202'])
            self.assertIn('"GSE138202"', lookup.call_args.args[0])
            self.assertNotIn('colorectal cancer', lookup.call_args.args[0])
            self.assertEqual(fetch.call_args.args[0], 'GSE138202')
            test.text_input(key="study_accession").set_value(" gse55 ")
            test.button(key="add_study").click().run()
            self.assertFalse(test.exception or test.error)
            archive = test.session_state["checkpoint_bytes"]
            search, state = app.runs.replay(archive)
            self.assertEqual(search['candidates'], ['GSE138202', 'GSE55'])
            self.assertEqual(search['manual_accessions'], search['candidates'])
            self.assertEqual(search['run']['config']['search_terms'], search['candidates'])
            self.assertFalse(state.get("rows"))
            test.button(key="add_study").click().run()
            self.assertIn('already in this run', test.error[0].value)
            self.assertEqual(archive, test.session_state["checkpoint_bytes"])
            self.assertEqual(lookup.call_count, 2)
            self.count_checker.assert_not_called()
            test.button(key='reset_search').click().run()
            self.assertFalse(test.exception)
            self.assertNotIn(app.DISCOVERY_RESULT_KEY, test.session_state)

    def test_add_study_rejects_non_series_and_untrusted_links_before_network(self):
        with patch.object(geo, "search_accessions") as search:
            test = self.make_app()
            for value in ("GSM123", "GSE1 OR GSE2", "https://example.org/geo/query/acc.cgi?acc=GSE1",
                          "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1&acc=GSE2"):
                test.text_input(key="study_accession").set_value(value)
                test.button(key="add_study").click().run()
                self.assertFalse(test.exception)
                self.assertIn('Enter one GEO Series', test.error[0].value)
            self.saved_studies.assert_not_called()
            search.assert_not_called()

    def test_add_to_search_preserves_screening_and_checks_library_and_atlas(self):
        def records(gse, pace):
            strategy = 'ChIP-Seq' if gse == 'GSE3' else 'RNA-Seq'
            return '^SERIES = ' + gse, {gse.replace('GSE', 'GSM'): {'library_strategy': [strategy]}}

        classifier = Mock()
        classifier.classify_relevance.return_value = {'decision': 'exclude', 'reason': 'Other cohort'}
        self.saved_studies.return_value = {'GSE4'}
        with (patch.object(geo, "search_accessions", side_effect=[
                  iter(['GSE1']), iter(['GSE2']), iter(['GSE3']), iter(['GSE77'])]),
              patch.object(app, 'discovery_geo_records', side_effect=records),
              patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier)):
            test = self.make_app()
            test.number_input(key="search_limit").set_value(1)
            test.multiselect(key="search_strategy_native").set_value(["RNA-Seq"]).run()
            test.button(key='run_search').click().run()
            test.checkbox(key=app.CHECK_COUNTS_KEY).uncheck().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception or test.error)
            test.switch_page("app.py").run()
            test.text_input(key='study_accession').set_value('GSE2')
            test.button(key='add_study').click().run()
            self.assertFalse(test.exception or test.error)
            archive = test.session_state['checkpoint_bytes']
            search, state = app.runs.replay(archive)
            self.assertEqual(search['manual_accessions'], ['GSE2'])
            self.assertEqual(search['candidates'], ['GSE1', 'GSE2'])
            self.assertEqual(state['rows']['GSE1']['decision'], 'exclude')
            self.assertNotIn('GSE2', state['rows'])
            self.assertFalse(test.checkbox(key=app.CHECK_COUNTS_KEY).value)
            for value, message in [('GSE3', 'library filters'), ('GSE4', 'already saved'), ('GSE5', 'public')]:
                test.text_input(key='study_accession').set_value(value)
                test.button(key='add_study').click().run()
                self.assertFalse(test.exception)
                self.assertIn(message, test.error[0].value)
                self.assertEqual(test.session_state['checkpoint_bytes'], archive)
            classifier.classify_relevance.assert_called_once()

    def test_discovery_pages_until_the_limit_of_unique_new_accessions(self):
        accessions = [f"GSE{100000+i}" for i in range(405)]
        accessions[202] = accessions[200]
        saved = {*accessions[:200], accessions[201], "GSE999999"}

        search_accessions = geo.search_accessions

        def search_already_loaded_by_streamlit(query):
            return search_accessions(query)

        def entrez(endpoint, params, read, **kwargs):
            if endpoint == "esearch":
                self.assertEqual(params["retmax"], 0)
                self.assertEqual(params["usehistory"], "y")
                return {"esearchresult": {"count": str(len(accessions)), "querykey": "1", "webenv": "test-history"}}
            self.assertEqual(endpoint, "esummary")
            self.assertEqual(params["retmax"], 200)
            start = params["retstart"]
            stop = min(start + params["retmax"], len(accessions))
            entries = {str(index): {"accession": accessions[index]} for index in range(start, stop)}
            return {"result": {"uids": list(entries), **entries}}

        with patch.object(geo, "request_entrez", side_effect=entrez) as request, \
             patch.object(geo, "search_accessions", search_already_loaded_by_streamlit), \
             patch.object(app.supabase_catalog, "saved_studies", return_value=saved) as catalog, \
             patch.object(geo, "fetch_geo_series", side_effect=AssertionError("Unexpected GSE retrieval")), \
             patch.object(geo, "fetch_study", side_effect=AssertionError("Unexpected GSM retrieval")), \
             patch.object(geo, "make_condition_classifier", side_effect=AssertionError("Unexpected LLM")), \
             patch("supp_file_checker.check_rna_seq", side_effect=AssertionError("Unexpected count check")):
            test = self.make_app()
            test.number_input(key="search_limit").set_value(2).run()
            request.assert_not_called()
            catalog.assert_not_called()
            test.button(key="run_search").click().run()
            self.assertFalse(test.exception)
            self.assertFalse(test.error)
            result = test.session_state[app.DISCOVERY_RESULT_KEY]
            self.assertEqual(result["limit"], 2)
            self.assertEqual(result["excluded"], [*accessions[:200], accessions[201]])
            expected = [accessions[200], accessions[203]]
            self.assertEqual(result["candidates"], expected)
            self.assertEqual(test.dataframe[0].value["gse"].tolist(), expected)
            self.assertTrue(any("2 of 2 requested" in caption.value for caption in test.caption))
            self.assertEqual(test.number_input(key=app.RELEVANCE_LIMIT_KEY).max, 2)
            self.assertEqual(request.call_count, 3)
            catalog.assert_called_once_with()
            test.run()
            self.assertEqual(request.call_count, 3)
            test.number_input(key="search_limit").set_value(1).run()
            self.assertTrue(any("parameters have changed" in msg.value for msg in test.info))
            self.assertFalse(test.dataframe)
            self.assertEqual(request.call_count, 3)
            test.button(key="run_search").click().run()
            self.assertEqual(test.dataframe[0].value["gse"].tolist(), expected[:1])
            self.assertEqual(request.call_count, 6)
            test.multiselect(key="search_terms").set_value(["colon cancer"]).run()
            self.assertTrue(any("parameters have changed" in msg.value for msg in test.info))
            self.assertEqual(request.call_count, 6)

    def test_hosted_discovery_excludes_saved_studies_without_using_local_csv(self):
        with (
            patch.object(app.supabase_catalog, "saved_studies", return_value={"GSE9"}),
            patch.object(geo, "read_catalog", side_effect=AssertionError("Attempted a local CSV read")),
            patch.object(geo, "search_accessions", return_value=iter(["GSE9", "GSE10", "GSE11"])),
        ):
            result = app.discover_candidates("query", limit=1)
        self.assertEqual(result["candidates"], ["GSE10"])
        self.assertEqual(result["excluded"], ["GSE9"])

    def test_run_search_enforces_sample_fields_before_returning_any_accessions(self):
        sources = {
            'GSE701': [('transcriptomic single cell', 'RNA-Seq')],
            'GSE702': [('Transcriptomic', 'RNA-Seq'), ('Transcriptomic single cell', 'RNA-Seq')],
            'GSE703': [('Transcriptomic', 'scRNA-seq')],
            'GSE704': [('', 'RNA-Seq')],
            'GSE705': [('TRANSCRIPTOMIC', 'RNA-Seq'), ('transcriptomic', 'RNA-Seq')],
            'GSE706': [('Transcriptomic', 'RNA-Seq')],
        }
        def family(gse, pace):
            return '', {f'GSM{i}': {'library_source': [source], 'library_strategy': [strategy]}
                        for i, (source, strategy) in enumerate(sources[gse], 1)}

        with (
            patch.object(geo, 'fetch_series_and_samples', side_effect=family) as read,
            patch.object(geo, 'search_accessions', side_effect=lambda query: iter(['GSE700', 'GSE701', *sources])),
            patch.object(app.supabase_catalog, 'saved_studies', return_value={'GSE700'}),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', side_effect=AssertionError('Unexpected LLM')),
            patch.object(geo, 'make_condition_classifier', side_effect=AssertionError('Unexpected annotation')),
        ):
            test = self.make_app()
            test.multiselect(key='search_library_source').set_value(['TRANSCRIPTOMIC']).run()
            test.multiselect(key=app.STRATEGY_KEY).set_value(['RNA-Seq']).run()
            test.number_input(key='search_limit').set_value(2).run()
            test.button(key='run_search').click().run()
            self.assertFalse(test.error)
            self.assertFalse(test.exception)
            result = test.session_state[app.DISCOVERY_RESULT_KEY]
            self.assertEqual(result['candidates'], ['GSE705', 'GSE706'])
            self.assertEqual(result['excluded'], ['GSE700'])
            self.assertEqual(result['library_skipped'], {'mismatch': 3, 'unverified': 1})
            self.assertCountEqual([c.args[0] for c in read.call_args_list], sources)
            self.count_checker.assert_not_called()
            test.multiselect(key='search_library_source').set_value(['TRANSCRIPTOMIC SINGLE CELL']).run()
            self.assertFalse(test.dataframe)
            test.button(key='run_search').click().run()
            self.assertEqual(test.session_state[app.DISCOVERY_RESULT_KEY]['candidates'], ['GSE701'])

    def test_filtered_screen_resumes_with_previous_metadata_module(self):
        gse = 'GSE705'
        records = {'GSM1': {'library_source': ['transcriptomic'], 'library_strategy': ['RNA-Seq']}}
        samples = [{'gsm': 'GSM1', 'library_strategy': 'RNA-Seq'}]
        study = {'gse': gse, 'sample_count': 1}
        older_module = SimpleNamespace(fetch_candidate_metadata=Mock(return_value=(study, samples, '', records)))
        classifier = Mock()
        classifier.classify_relevance.return_value = {'decision': 'include', 'reason': 'CRC samples.'}
        state = {'rows': {}, 'metadata': {}}
        with patch.object(app, 'relevance', older_module), patch.object(app.st, 'session_state', {}), \
             patch.object(app.st, 'progress'), patch.object(app, 'discovery_geo_records') as cache:
            app.screen_relevance_candidates([gse], classifier, state, library_sources=('TRANSCRIPTOMIC',),
                                            library_strategies=('RNA-Seq',))
        cache.assert_not_called()
        older_module.fetch_candidate_metadata.assert_called_once()
        self.count_checker.assert_called_once()
        classifier.classify_relevance.assert_called_once_with(study, samples, check_raw_counts=True,
                                                             library_strategies=('RNA-Seq',))
        self.assertEqual(state['rows'][gse]['decision'], 'include')
        self.assertEqual(state['metadata'][gse]['records'], records)

    def test_hosted_review_uses_saved_sample_metadata_and_memberships(self):
        existing_sample = dict.fromkeys(app.supabase_catalog.SAMPLE_FIELDS, "")
        existing_sample.update(gsm="GSM20", gse_ids='["GSE9"]', title="Curated title")
        retained = {"GSE10": {
            "study": {"gse": "GSE10", "title": "New study", "sample_count": 1, "contain_cell_lines": False},
            "records": {"GSM20": {"title": ["GEO title"]}},
        }}
        classifier = Mock()
        classifier.classify_with_samples.return_value = ({
            "same_condition": True, "conditions": '["Baseline"]', "n_of_conditions": 1,
            "treatment_type": "not_reported", **mock_assignments("GSM20"),
        }, {"GSM20": "Baseline"})
        with (
            patch.object(app.supabase_catalog, "preview_inputs", return_value=(set(), {"GSM20": existing_sample})) as inputs,
            patch.object(geo, "read_catalog_rows", side_effect=AssertionError("Attempted a local CSV read")),
            patch.object(geo, "merge_accepted_samples", side_effect=AssertionError("Attempted a local CSV read")),
        ):
            result = app.prepare_catalog_preview(("GSE10",), retained, classifier)
        inputs.assert_called_once_with(("GSE10",), {"GSM20"})
        self.assertEqual(json.loads(result["samples"][0]["gse_ids"]), ["GSE10", "GSE9"])
        self.assertEqual(result["samples"][0]["title"], "Curated title")
        self.assertEqual(json.loads(result["samples"][0]["condition"]), {"GSE10": "Baseline"})
        self.assertEqual(result["studies"][0]["treatment_type"], "not_reported")

    def test_paired_csv_persists_assignments_across_studies(self):
        with TemporaryDirectory() as directory:
            studies = Path(directory) / 'studies.csv'
            samples = Path(directory) / 'samples.csv'
            for gse, label in [('GSE1', 'Vehicle'), ('GSE2', 'Control')]:
                row = {'gse': gse, 'sample_count': 1, 'conditions': json.dumps([label]),
                       'conditions_by_gsm': {'GSM1': label}}
                geo.save_accepted_results(studies, samples, [row], {gse: {'GSM1': {}}}, merge=studies.exists())
                _, records = geo.read_sample_export(samples)
                if gse == 'GSE1':
                    self.assertEqual(records['GSM1']['condition'], 'Vehicle')
            self.assertEqual(json.loads(records['GSM1']['condition']), {'GSE1': 'Vehicle', 'GSE2': 'Control'})
            self.assertNotIn('conditions_by_gsm', geo.read_catalog_rows(studies)[0])

    def test_discovery_error_is_visible_and_no_result_is_published(self):
        with patch.object(geo, "request_entrez", side_effect=OSError("Network unavailable")):
            test = self.make_app()
            test.button(key="run_search").click().run()
            self.assertFalse(test.exception)
            self.assertTrue(any("Network unavailable" in msg.value for msg in test.error))
            self.assertNotIn(app.DISCOVERY_RESULT_KEY, test.session_state)

    def test_missing_supabase_url_is_visible_and_blocks_discovery(self):
        with patch.dict(os.environ, {"SUPABASE_DATABASE_URL": ""}):
            with self.assertRaisesRegex(OSError, "Set SUPABASE_DATABASE_URL") as failure:
                app.supabase_catalog.counts()
        with (
            patch.object(app.landing, "hosted_counts", side_effect=failure.exception),
            patch.object(app.supabase_catalog, "saved_studies", side_effect=failure.exception),
            patch.object(geo, "search_accessions") as search,
        ):
            test = AppTest.from_file(str(APP), default_timeout=25).run()
            self.assertFalse(test.exception)
            self.assertIn("Set SUPABASE_DATABASE_URL", test.error[0].value)
            test.button(key="run_search").click().run()
            self.assertFalse(test.exception)
            self.assertTrue(any("GEO discovery failed" in msg.value and "Set SUPABASE_DATABASE_URL" in msg.value
                                for msg in test.error))
            self.assertNotIn(app.DISCOVERY_RESULT_KEY, test.session_state)
            search.assert_not_called()

    def test_crc_screening_requires_explicit_click_and_never_updates_catalog(self):
        classifier = Mock()
        both_started = Barrier(2, timeout=5)

        def classify(study, samples, **kwargs):
            both_started.wait()
            if study['gse'] == 'GSE1000':
                return {'decision': 'include', 'reason': 'Actual CRC cohort'}
            return {'decision': 'exclude', 'reason': 'Independent non-CRC cohort'}

        classifier.classify_relevance.side_effect = classify

        def metadata(gse, pace):
            return {'gse': gse}, [{'gsm': 'GSM1'}], 'series text', {'GSM1': {}}
        with patch.object(geo, 'search_accessions', return_value=iter(['GSE1000', 'GSE1001'])), \
             patch.object(relevance, 'fetch_candidate_metadata', side_effect=metadata) as fetch, \
             patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier) as factory, \
             patch.object(geo, 'make_condition_classifier', return_value=self.annotation) as annotate:
            test = self.make_app()
            test.button(key='run_search').click().run()
            annotate.assert_not_called()
            factory.assert_not_called()
            fetch.assert_not_called()
            self.count_checker.assert_not_called()
            self.assertFalse(test.button(key='check_crc_relevance').disabled)
            self.assertFalse({'Read overlap', 'Run record and reviewer'} & {e.label for e in test.expander})
            self.assertNotIn('reviewer', [field.key for field in test.text_input])
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception)
            result = test.session_state[app.RELEVANCE_RESULT_KEY]
            self.assertEqual({gse: row['decision'] for gse, row in result['rows'].items()},
                             {'GSE1000': 'include', 'GSE1001': 'exclude'})
            self.assertEqual(set(result['metadata']), {'GSE1000'})
            self.assertEqual(classifier.classify_relevance.call_count, 2)
            self.assertEqual(self.count_checker.call_count, 2)
            self.assertIs(fetch.call_args_list[0].args[1], fetch.call_args_list[1].args[1])
            annotate.assert_called_once_with("review")
            test.run()
            self.assertNotIn("run_search", [b.key for b in test.button])
            self.assertIn('Run record and reviewer', [e.label for e in test.expander])
            annotate.assert_called_once_with("review")
            test.switch_page("app.py").run()
            self.assertTrue(test.button(key='check_crc_relevance').disabled)
            test.number_input(key="search_limit").set_value(50).run()
            test.switch_page("app/screening_results.py").run()
            self.assertFalse(test.exception or test.error)
            self.assertIn("Overall run", [tab.label for tab in test.tabs])
            self.assertEqual(test.session_state[app.RELEVANCE_RESULT_KEY]['rows'], result['rows'])
            self.assertEqual(classifier.classify_relevance.call_count, 2)
            annotate.assert_called_once_with("review")
            self.assertEqual(fetch.call_count, 2)
        self.saved_studies.assert_called_once_with()

    def test_failed_review_setup_keeps_results_and_requires_explicit_retry(self):
        classifier = Mock(provenance=[], model="offline")
        classifier.classify_relevance.return_value = {"decision": "include", "reason": "Eligible"}
        with (
            patch.object(geo, "search_accessions", return_value=iter(["GSE1"])),
            patch.object(relevance, "fetch_candidate_metadata", return_value=({"gse": "GSE1"}, [], "", {})),
            patch.object(relevance.OpenAICRCRelevanceClassifier, "from_env", return_value=classifier),
            patch.object(geo, "make_condition_classifier", side_effect=ValueError("Review unavailable")) as factory,
        ):
            test = self.make_app()
            test.button(key="run_search").click().run()
            test.button(key="check_crc_relevance").click().run()
            self.assertFalse(test.exception)
            self.assertTrue(any("Review unavailable" in error.value for error in test.error))
            self.assertIn("Review tables", [tab.label for tab in test.tabs])
            self.assertNotIn("run_search", [button.key for button in test.button])
            test.switch_page("app.py").run()
            test.switch_page("app/screening_results.py").run()
            factory.assert_called_once_with("review")
            test.button(key="prepare_catalog_preview").click().run()
            self.assertEqual(factory.call_count, 2)
            classifier.classify_relevance.assert_called_once()
            _, state = app.runs.replay(test.session_state["checkpoint_bytes"])
            self.assertEqual(state["rows"]["GSE1"]["decision"], "include")
            self.assertEqual(len(state["annotation_failures"]), 2)

    def test_crc_classifier_failure_stops_remaining_requests(self):
        candidates = [f'GSE{1000 + i}' for i in range(app.RELEVANCE_WORKERS + 2)]
        started = Barrier(app.RELEVANCE_WORKERS, timeout=5)
        failure_reported = Event()
        classifier = Mock()

        def classify(study, samples, **kwargs):
            started.wait()
            if study['gse'] == candidates[0]:
                raise relevance.LLMClassificationError('API unavailable')
            self.assertTrue(failure_reported.wait(timeout=5))
            return {'decision': 'include', 'reason': 'Validated in-flight response'}

        classifier.classify_relevance.side_effect = classify
        warning = app.st.warning

        def capture_warning(message):
            if 'Stopped starting new studies' in message:
                failure_reported.set()
            return warning(message)

        def metadata(gse, pace):
            return {'gse': gse}, [], '', {}

        with patch.object(geo, 'search_accessions', return_value=iter(candidates)), \
             patch.object(relevance, 'fetch_candidate_metadata', side_effect=metadata) as fetch, \
             patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier), \
             patch.object(app.st, 'warning', side_effect=capture_warning):
            test = self.make_app()
            test.button(key='run_search').click().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception)
            result = test.session_state[app.RELEVANCE_RESULT_KEY]
            self.assertEqual(result['rows'][candidates[0]]['decision'], 'unverified')
            self.assertEqual(set(result['rows']), set(candidates[:app.RELEVANCE_WORKERS]))
            self.assertEqual(set(result['metadata']), set(candidates[1:app.RELEVANCE_WORKERS]))
            self.assertEqual(fetch.call_count, app.RELEVANCE_WORKERS)
            self.assertTrue(failure_reported.is_set())
            self.annotation.classify_with_samples.assert_not_called()

    def test_optional_counts_keep_independent_screening_results_and_review_tables(self):
        series = ('^SERIES = GSE8\n!Series_title = Biopsies\n'
                  '!Series_sample_id = GSM1\n!Series_sample_id = GSM2\n')
        records = {f'GSM{i}': {'title': [name], 'characteristics_ch1': [f'condition: {name}']}
                   for i, name in enumerate(['Control', 'Drug'], 1)}
        response = {'decision': 'include', 'crc_samples_present': 'present',
                    'healthy_colorectal_samples_present': 'absent', relevance.POLYP_FIELD: 'absent',
                    relevance.LYNCH_FIELD: 'absent',
                    'other_disease_cohorts_present': 'absent', 'other_cancer_cohorts_present': 'absent',
                    'reason': 'CRC cohort', 'evidence': [
                        {'gsm': 'GSM1', 'field': 'title', 'quote': 'Control', 'role': 'crc_cohort'}]}
        transport = Mock(return_value={'status': 'completed', 'output': [
            {'type': 'message', 'content': [{'type': 'output_text', 'text': json.dumps(response)}]}]})
        model = relevance.OpenAICRCRelevanceClassifier('', 'test-model', transport=transport)
        self.count_checker.return_value = {'has_rna_seq_counts': False, 'has_rsem_expected_counts': False}
        with (
            patch.object(geo, 'search_accessions', return_value=iter(['GSE8'])),
            patch.object(geo, 'fetch_series_and_samples', return_value=(series, records)) as fetch,
            patch.object(geo, 'make_condition_classifier', return_value=Mock(**{
                'classify_with_samples.return_value': (
                    {'condition_status': 'resolved', 'conditions': '["Control", "Drug"]', 'n_of_conditions': 2,
                     **mock_assignments('GSM1', 'GSM2')},
                    {'GSM1': 'Control', 'GSM2': 'Drug'})})),
            patch.object(app.supabase_catalog, 'preview_inputs', return_value=(set(), {})),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=model),
            patch.object(app.supp_file_checker, 'reported_raw_count_files', return_value={}) as reports,
            patch.object(app.st, 'download_button', wraps=app.st.download_button) as downloads,
        ):
            test = self.make_app()
            test.button(key='run_search').click().run()
            self.assertTrue(test.checkbox(key=app.CHECK_COUNTS_KEY).value)
            test.checkbox(key=app.CHECK_COUNTS_KEY).uncheck().run()
            transport.assert_not_called()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception or test.error)
            state = test.session_state[app.RELEVANCE_RESULT_KEY]
            self.assertFalse(state['check_raw_counts'])
            self.assertEqual(state['prompt_version'], relevance.PROMPT_VERSION)
            self.assertEqual(state['rows']['GSE8']['decision'], 'include')
            self.assertNotIn('counts', state['history'][0]['timing'])
            self.assertEqual(state['history'][0]['reason_code'], 'classification_include')
            self.assertEqual(test.dataframe[0].value.iloc[0]['raw_counts'], 'Not checked')
            self.count_checker.assert_not_called()
            reports.assert_not_called()
            transport.assert_called_once()
            request = transport.call_args.args[0]
            self.assertNotIn('raw_count_reports', json.loads(request['input']))
            self.assertNotIn('raw_count_file', request['text']['format']['schema']['properties'])
            self.assertNotIn(relevance.RAW_COUNT_INSTRUCTIONS, request['instructions'])
            exported = {c.kwargs['file_name']: c.kwargs['data'] for c in downloads.call_args_list}
            row = next(csv.DictReader(exported['geo_crc_relevance_review.csv'].splitlines()))
            self.assertEqual((row['check_raw_counts'], row['raw_counts'], row['counts_seconds']),
                             ('False', 'Not checked', ''))
            self.assertIn('geo_crc_candidates_counts_unchecked.csv', exported)
            self.assertFalse(test.exception or test.error)
            search, saved = app.runs.replay(test.session_state['checkpoint_bytes'])
            self.assertFalse(search['check_raw_counts'] or saved['check_raw_counts'])
            self.assertEqual(saved['catalog_preview']['studies'][0]['count_status'], 'not_checked')
            test.switch_page("app.py").run()
            test.checkbox(key=app.CHECK_COUNTS_KEY).check().run()
            self.assertFalse(test.button(key='check_crc_relevance').disabled)
            test.switch_page("app/screening_results.py").run()
            self.assertFalse(test.exception or test.error)
            self.assertIn("Review tables", [tab.label for tab in test.tabs])
            self.assertEqual(test.dataframe[0].value.iloc[0]['raw_counts'], 'Not checked')
            _, retained = app.runs.replay(test.session_state['checkpoint_bytes'])
            self.assertEqual(retained['rows'], saved['rows'])
            self.assertEqual(retained['catalog_preview']['samples'], saved['catalog_preview']['samples'])
            test.switch_page("app.py").run()
            self.assertTrue(test.checkbox(key=app.CHECK_COUNTS_KEY).value)
            with patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', side_effect=ValueError('Offline')):
                test.button(key='check_crc_relevance').click().run()
                self.assertIn('Offline', test.error[0].value)
                self.assertIn("Review tables", [tab.label for tab in test.tabs])
                self.assertEqual(test.dataframe[0].value.iloc[0]['raw_counts'], 'Not checked')
            test.switch_page("app.py").run()
            self.count_checker.assert_not_called()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception or test.error)
            self.assertEqual(test.session_state[app.RELEVANCE_RESULT_KEY]['rows']['GSE8']['decision'], 'exclude')
            self.count_checker.assert_called_once()
            test.switch_page("app.py").run()
            test.checkbox(key=app.CHECK_COUNTS_KEY).uncheck().run()
            self.assertFalse(test.exception or test.error)
            _, restored = app.runs.replay(test.session_state['checkpoint_bytes'])
            self.assertEqual(restored['rows'], saved['rows'])
            self.assertEqual(restored['catalog_preview']['accessions'], ('GSE8',))
            fetch.assert_called_once()
            transport.assert_called_once()
            self.assertFalse(app.runs.RUNS.exists())

    def test_optional_screen_reuses_validated_results_only_within_one_session(self):
        study = {'gse': 'GSE1000', 'title': 'Colorectal adenomas', 'sample_count': 1,
                 'geo_overall_design': 'A colorectal tubular adenoma was profiled.'}
        samples = [{'gsm': 'GSM1', 'title': 'FAP colorectal adenoma',
                    'characteristics': 'tissue: colorectal tubular adenoma; diagnosis: FAP',
                    'source_name': 'colon'}]
        result = {'decision': 'include', 'crc_samples_present': 'absent',
                  'healthy_colorectal_samples_present': 'absent', relevance.POLYP_FIELD: 'present',
                  relevance.LYNCH_FIELD: 'absent',
                  'other_disease_cohorts_present': 'absent', 'other_cancer_cohorts_present': 'absent',
                  'raw_count_file': '', 'reason': 'Colorectal FAP adenomas qualify', 'evidence': [
                      {'gsm': 'GSM1', 'field': 'characteristics', 'quote': samples[0]['characteristics'],
                       'role': relevance.POLYP_ROLE}]}
        transport = Mock(return_value={'id': 'mock-response', 'status': 'completed', 'output': [
            {'type': 'message', 'content': [{'type': 'output_text', 'text': json.dumps(result)}]}]})
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'test-model', folder, transport=transport)
            with patch.object(geo, 'search_accessions', side_effect=lambda query: iter(['GSE1000'])), \
                 patch.object(relevance, 'fetch_candidate_metadata', return_value=(study, samples, '', {})), \
                 patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier) as factory:
                test = self.make_app()
                self.assertFalse(any(button.key == 'check_crc_relevance' for button in test.button))
                test.button(key='run_search').click().run()
                factory.assert_not_called()
                transport.assert_not_called()
                test.button(key='check_crc_relevance').click().run()
                test.switch_page("app/screening_results.py")
                self.assertFalse(test.exception)
                state = test.session_state[app.RELEVANCE_RESULT_KEY]
                self.assertEqual(state['prompt_version'], relevance.PROMPT_VERSION + relevance.RAW_COUNT_PROMPT_SUFFIX)
                self.assertEqual(state['rows']['GSE1000']['decision'], 'include')
                self.assertIn('FAP', transport.call_args.args[0]['instructions'])
                transport.assert_called_once()
                # A previous policy's browser state cannot bypass the new policy.
                state['prompt_version'] = 'previous-policy'
                test.session_state[app.RELEVANCE_RESULT_KEY] = state
                test.switch_page("app.py").run()
                test.run()
                self.assertEqual(test.session_state[app.RELEVANCE_RESULT_KEY]['rows'], {})
                test.button(key='check_crc_relevance').click().run()
                test.switch_page("app/screening_results.py")
                self.assertEqual(test.session_state[app.RELEVANCE_RESULT_KEY]['rows']['GSE1000']['decision'], 'include')
                transport.assert_called_once()
                self.assertEqual(list(Path(folder).iterdir()), [])
                self.assertEqual(list(app.supp_file_checker.COUNT_CACHE_DIR.iterdir()), [])
                self.assertIsInstance(test.session_state["checkpoint_bytes"], bytes)
                other = self.make_app()
                other.button(key="run_search").click().run()
                other.button(key="check_crc_relevance").click().run()
                self.assertFalse(other.exception or other.error)
                self.assertEqual(transport.call_count, 2)
                self.assertEqual(list(Path(folder).iterdir()), [])
                self.assertEqual(list(app.supp_file_checker.COUNT_CACHE_DIR.iterdir()), [])

    def test_legacy_excel_count_preview_handles_gzip_and_checks_units(self):
        checker = app.supp_file_checker
        workbook_bytes = bytes.fromhex("d0 cf 11 e0 a1 b1 1a e1") + bytes(checker.PREVIEW_BYTES)
        filename = "GSE12345_counts.xls.gz"
        workbook = MagicMock()
        workbook.__enter__.return_value = workbook

        for title, value, expected in (("counts", 1554.0, True), ("TPM", 4.2, False)):
            with self.subTest(worksheet=title):
                worksheet = Mock(nrows=2)
                worksheet.row_values.side_effect = [["", "GSM1"], ["ENSG00000000003", value]]
                workbook.sheet_names.return_value = [title]
                workbook.sheet_by_name.return_value = worksheet
                self.assertTrue(checker.previewable_table(filename))
                with (
                    patch("xlrd.open_workbook", return_value=workbook) as open_workbook,
                    BufferedReader(BytesIO(compress(workbook_bytes))) as stream,
                ):
                    result = checker.inspect_attachment_stream(stream, filename)
                self.assertIs(result.available, expected)
                open_workbook.assert_called_once_with(file_contents=workbook_bytes, on_demand=True)

    def test_fpkm_attachment_checks_paired_integer_counts(self):
        checker = app.supp_file_checker
        filename = "GSE12345.all_fpkm.list.txt.gz"
        mixed = (
            b"# DESeq2 export\n"
            b"#ID\tSymbol\tA1_Count\tA2_Count\tA1_FPKM\tA2_FPKM\tFDR\n"
            b"ENSMUSG000001\tGeneA\t3164\t4200\t15.14\t15.05\t0.032\n"
        )
        for name, table, geo_reports_both_units, expected in (
            ("paired", mixed, True, True),
            ("undocumented", mixed, False, False),
            ("normalized only", mixed.replace(b"\tA1_Count\tA2_Count", b"").replace(b"\t3164\t4200", b""), True, False),
            ("unmatched", mixed.replace(b"A1_Count", b"B1_Count").replace(b"A2_Count", b"B2_Count"), True, False),
            ("fractional", mixed.replace(b"3164", b"3164.5"), True, None),
        ):
            with self.subTest(name=name), BufferedReader(BytesIO(compress(table))) as stream:
                result = checker.inspect_attachment_stream(
                    stream, filename, require_raw_column=True, documented_nonraw=True,
                    allow_paired_count_columns=geo_reports_both_units,
                )
                self.assertIs(result.available, expected)
                if expected is True:
                    self.assertIn("A1_Count | A2_Count", result.detail)
                    self.assertNotIn("FPKM", result.detail)

    def test_raw_counts_status_requires_file_verification_even_with_a_geo_report(self):
        candidates = ['GSE2000', 'GSE2001', 'GSE2002', 'GSE2003', 'GSE2004', 'GSE2005', 'GSE2006']
        filename = 'GSM1_raw_counts.tsv.gz'
        reported = f'Supplementary files: {filename} contains raw integer counts from RNA-seq.'

        def fetch_series(gse, **kwargs):
            gsm = f'GSM{candidates.index(gse) + 1}'
            return (f'^SERIES = {gse}\n!Series_title = Colorectal cancer study\n'
                    f'!Series_type = Expression profiling by high throughput sequencing\n!Series_sample_id = {gsm}\n')

        def family_file(request, **kwargs):
            gse = re.search(r'/(GSE\d+)_family.soft.gz$', request.full_url)[1]
            gsm = f'GSM{candidates.index(gse) + 1}'
            record = f'^SAMPLE = {gsm}\n!Sample_title = Colorectal cancer\n!Sample_library_strategy = RNA-Seq\n'
            if gse == 'GSE2000':
                record += (f'!Sample_supplementary_file_1 = ftp://ftp.ncbi.nlm.nih.gov/geo/samples/GSMnnn/GSM1/suppl/{filename}\n'
                           f'!Sample_data_processing = {reported}\n')
            response = BytesIO(compress((fetch_series(gse) + record).encode()))
            response.headers = {}
            return response

        def classify(body):
            payload = json.loads(body['input'])
            gse = payload['gse']
            self.assertEqual(payload['raw_count_reports'], {filename: reported} if gse == 'GSE2000' else {})
            selected_file = {'GSE2000': filename, 'GSE2001': 'invented_counts.tsv'}.get(gse, '')
            result = {'decision': 'include', 'crc_samples_present': 'present',
                      'healthy_colorectal_samples_present': 'absent', relevance.POLYP_FIELD: 'absent',
                      relevance.LYNCH_FIELD: 'absent',
                      'other_disease_cohorts_present': 'absent', 'other_cancer_cohorts_present': 'absent',
                      'reason': 'CRC samples profiled.', 'evidence': [
                          {'gsm': payload['samples'][0]['gsm'], 'field': 'title',
                           'quote': 'Colorectal cancer', 'role': 'crc_cohort'}],
                      'raw_count_file': selected_file}
            return {'id': 'mock', 'status': 'completed', 'output': [
                {'type': 'message', 'content': [{'type': 'output_text', 'text': json.dumps(result)}]}]}

        fixtures = {
            'GSE2000': {'has_rna_seq_counts': False, 'detail': f'{filename} could not be verified'},
            'GSE2001': {'has_rna_seq_counts': True, 'source': 'submitter_supplementary'},
            'GSE2002': {'has_rna_seq_counts': False, 'has_rsem_expected_counts': True, 'rsem_source': 'submitter_supplementary'},
            'GSE2003': {'has_rna_seq_counts': False, 'detail': 'No qualifying files'},
            'GSE2005': {'has_rna_seq_counts': True, 'source': 'ncbi_generated'},
            'GSE2006': {'has_rna_seq_counts': True, 'source': 'submitter_series_matrix'},
        }

        def verify(gse, pace, *, verify_rsem, review_preview, series_metadata, sample_records,
                   infer_sample_counts):
            self.assertTrue(verify_rsem)
            self.assertTrue(infer_sample_counts)
            self.assertTrue(callable(review_preview))
            self.assertIn(f'^SERIES = {gse}', series_metadata)
            self.assertEqual(list(sample_records), [f'GSM{candidates.index(gse) + 1}'])
            if gse == 'GSE2004':
                raise OSError('GEO lookup timed out')
            return fixtures[gse]

        transport = Mock(side_effect=classify)
        self.count_checker.side_effect = verify
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'test-model', folder, transport=transport)
            with (
                patch.object(geo, 'search_accessions', return_value=iter(candidates)),
                patch.object(geo, 'open_geo_metadata', side_effect=family_file) as fetch_family,
                patch.object(geo, 'request_geo_text', side_effect=AssertionError('Unexpected second GEO request')),
                patch.object(geo, 'sample_request_pacer', return_value=Mock()),
                patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier),
            ):
                test = self.make_app()
                test.button(key='run_search').click().run()
                transport.assert_not_called()
                self.count_checker.assert_not_called()
                test.button(key='check_crc_relevance').click().run()
                test.switch_page("app/screening_results.py")
                self.assertFalse(test.exception)
                transport.assert_called()
                self.assertEqual(fetch_family.call_count, len(candidates))
                self.assertCountEqual([json.loads(call.args[0]['input'])['gse'] for call in transport.call_args_list],
                                      ['GSE2001', 'GSE2002', 'GSE2005', 'GSE2006'])
                self.assertCountEqual([call.args[0] for call in self.count_checker.call_args_list], candidates)
                test.toggle(key='show_crc_screening_rationale').set_value(True).run()
                state = test.session_state[app.RELEVANCE_RESULT_KEY]
                table = test.dataframe[0].value.set_index('gse')
                self.assertEqual(table['decision'].to_dict(), {
                    'GSE2000': 'exclude', 'GSE2001': 'include', 'GSE2002': 'include',
                    'GSE2003': 'exclude', 'GSE2004': 'unverified', 'GSE2005': 'include',
                    'GSE2006': 'include',
                })
                self.assertEqual(table['raw_counts'].to_dict(), {
                    'GSE2000': 'Not available', 'GSE2001': 'Available', 'GSE2002': 'Available',
                    'GSE2003': 'Not available', 'GSE2004': 'Unverified', 'GSE2005': 'Available',
                    'GSE2006': 'Available',
                })
                self.assertEqual(table['count_evidence'].to_dict(), {
                    'GSE2000': '', 'GSE2001': 'Supplementary file', 'GSE2002': 'RSEM supplementary file',
                    'GSE2003': '', 'GSE2004': '', 'GSE2005': 'NCBI', 'GSE2006': 'Submitter Series Matrix',
                })
                self.assertEqual(table.loc['GSE2000', 'reason'],
                                 'Reason for exclusion: No raw integer counts or RSEM expected counts were verified.')
                self.assertEqual(table.loc['GSE2004', 'reason'], 'Reason unverified: Count verification failed.')
                self.assertEqual(table.loc['GSE2004', 'verification_issue'], 'GEO lookup timed out')
                self.assertEqual(table.loc['GSE2001', 'verification_issue'], '')
                self.assertTrue((table['screen_seconds'] >= 0).all())
                self.assertEqual(table.loc['GSE2000', 'feature_level'], '')
                self.assertEqual(set(state['metadata']), {'GSE2001', 'GSE2002', 'GSE2005', 'GSE2006'})
                self.assertEqual(state['metadata']['GSE2001']['study']['count_terms'], 'RAW')
                self.assertEqual(state['metadata']['GSE2002']['study']['count_terms'], 'RSEM')

                self.assertEqual(state['rows']['GSE2004']['count_status'], 'lookup_failed')
                test.switch_page("app.py").run()
                test.run()
                self.assertTrue(test.button(key='check_crc_relevance').disabled)

                # Results generated before counts became mandatory must be screened again.
                state.pop('screening_result_version')
                test.session_state[app.RELEVANCE_RESULT_KEY] = state
                test.run()
                self.assertEqual(test.session_state[app.RELEVANCE_RESULT_KEY]['rows'], {})
                self.assertFalse(test.button(key='check_crc_relevance').disabled)

    def test_screening_table_filters_by_clicked_outcome_and_exports_all(self):
        candidates = [f'GSE{2100 + index}' for index in range(12)]
        outcomes = dict(zip(candidates, ['include', 'exclude', 'uncertain', 'unverified', *(['include'] * 8)]))
        classifier = Mock()
        classifier.classify_relevance.side_effect = lambda study, samples, **kwargs: {
            'decision': outcomes[study['gse']], 'reason': f"Screened {study['gse']}",
            'evidence': [{'gsm': '', 'field': 'overall_design', 'quote': f"Design for {study['gse']}"}],
        }

        def metadata(gse, pace):
            return {'gse': gse}, [], '', {}

        with (
            patch.object(geo, 'search_accessions', return_value=iter(candidates)),
            patch.object(relevance, 'fetch_candidate_metadata', side_effect=metadata),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier),
            patch.object(app.st, 'download_button', wraps=app.st.download_button) as downloads,
        ):
            test = self.make_app()
            test.number_input(key='search_limit').set_value(len(candidates)).run()
            test.button(key='run_search').click().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception)
            table = test.dataframe[0]
            self.assertNotIn('reason', table.value.columns)
            self.assertEqual(table.value['verification_issue'].tolist()[:4],
                             ['', '', 'Screened GSE2102', 'Screened GSE2103'])
            self.assertFalse(any(widget.key == 'crc_rationale_study' for widget in test.selectbox))
            test.toggle(key='show_crc_screening_rationale').set_value(True).run()
            self.assertFalse(test.exception)
            prefixes = {'include': 'Reason for inclusion', 'exclude': 'Reason for exclusion',
                        'uncertain': 'Reason for review', 'unverified': 'Reason unverified'}
            self.assertEqual(test.dataframe[0].value['reason'].tolist(),
                             [f'{prefixes[outcomes[gse]]}: Screened {gse}' for gse in candidates])
            test.selectbox(key='crc_rationale_study').set_value(candidates[-1]).run()
            self.assertFalse(test.exception)
            self.assertIn(f'Reason for inclusion: Screened {candidates[-1]}', [block.value for block in test.text])
            self.assertEqual(test.dataframe[1].value.iloc[0].to_dict(), {
                'Accession': candidates[-1], 'GEO field': 'overall design',
                'Excerpt': f'Design for {candidates[-1]}',
            })
            test.toggle(key='show_crc_screening_rationale').set_value(False).run()
            self.assertFalse(test.exception)
            self.assertNotIn('reason', test.dataframe[0].value.columns)
            self.assertFalse(any(widget.key == 'crc_rationale_study' for widget in test.selectbox))
            for outcome, expected in (
                ('Accepted', [gse for gse in candidates if outcomes[gse] == 'include']),
                ('Excluded', [candidates[1]]),
                ('Needs review', candidates[2:4]),
            ):
                event = {'selection': {'screening_outcome': [{'outcome': outcome}]}}
                with self.subTest(outcome=outcome), patch.object(app.st, 'altair_chart', return_value=event):
                    test.run()
                    self.assertFalse(test.exception)
                    self.assertEqual(test.dataframe[0].value['gse'].tolist(), expected)
                    self.assertEqual(test.button(key='clear_screening_outcome').label, 'Show all studies')
            test.run()
            self.assertFalse(test.exception)
            self.assertEqual(test.dataframe[0].value['gse'].tolist(), candidates)
            self.assertEqual(classifier.classify_relevance.call_count, len(candidates))
            self.assertEqual(self.count_checker.call_count, len(candidates))

        self.assertEqual(table.value['gse'].tolist(), candidates)
        styles = table.proto.arrow_data.styler.styles
        selectors = {color: selector for selector, color in re.findall(r'([^{}]+)\{\s*background-color:\s*(#[a-f0-9]+)', styles)}
        for column in range(len(table.value.columns)):
            self.assertIn(f'_row0_col{column}', selectors['#e1f2e7'])
            self.assertIn(f'_row1_col{column}', selectors['#fbe8e9'])
            self.assertIn(f'_row2_col{column}', selectors['#fff3cd'])
            self.assertIn(f'_row3_col{column}', selectors['#fff3cd'])

        csv_downloads = {call.kwargs['file_name']: call.kwargs['data'] for call in downloads.call_args_list}
        review_csv = csv_downloads['geo_crc_relevance_review.csv'].splitlines()
        self.assertIn('reason', review_csv[0].split(','))
        self.assertEqual([line.split(',', 1)[0] for line in review_csv[1:]], candidates)
        included = csv_downloads['geo_crc_relevant_candidates.csv'].splitlines()[1:]
        self.assertEqual(included, [gse for gse in candidates if outcomes[gse] == 'include'])

    def test_manual_review_of_uncertain_studies_updates_decisions_and_preserves_evidence(self):
        candidates = ['GSE2100', 'GSE2101', 'GSE2102']
        classifier = Mock()
        classifier.classify_relevance.side_effect = lambda study, samples, **kwargs: {
            'decision': 'uncertain', 'reason': 'Conflicting cancer annotations.',
            'evidence': [{'gsm': '', 'field': 'overall_design', 'quote': 'Reported design'}],
        }

        def metadata(gse, pace):
            gsm = f'GSM{candidates.index(gse) + 1}'
            return {'gse': gse, 'title': gse, 'sample_count': 1, 'contain_cell_lines': False}, [], '', {gsm: {'title': ['A sample']}}

        def checker(gse, *args, **kwargs):
            return {'has_rna_seq_counts': gse != 'GSE2102', 'source': 'ncbi_generated'}

        self.count_checker.side_effect = checker
        annotation = Mock()
        annotation.classify_with_samples.return_value = ({
            **mock_assignments('GSM1'),
            'same_condition': True, 'conditions': '["Baseline"]', 'n_of_conditions': 1,
            'condition_status': 'resolved', 'condition_review_reason': '', 'sample_types': 'biospecimen',
            'seq_type': 'RNA-Seq', 'contain_treatment': False, 'treatment_type': 'not_reported',
            'technical_replicates': 'F', 'biological_replicates': 'F', 'study_category': 'Clinical Features',
        }, {'GSM1': 'Baseline'})
        with (
            patch.object(geo, 'search_accessions', return_value=iter(candidates)),
            patch.object(relevance, 'fetch_candidate_metadata', side_effect=metadata),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier),
            patch.object(app.st, 'download_button', wraps=app.st.download_button) as downloads,
            patch.object(app.supabase_catalog, 'preview_inputs', return_value=(set(), {})) as preview_inputs,
            patch.object(geo, 'make_condition_classifier', return_value=annotation),
        ):
            test = self.make_app()
            test.button(key='run_search').click().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception)
            self.assertEqual(test.selectbox(key='crc_manual_review_study').options, ['GSE2100', 'GSE2101'])
            test.selectbox(key='crc_manual_review_study').set_value('GSE2100').run()
            test.button(key='crc_manual_include').click().run()
            self.assertFalse(test.exception)
            state = test.session_state[app.RELEVANCE_RESULT_KEY]
            self.assertEqual(state['rows']['GSE2100']['decision'], 'uncertain')
            self.assertEqual(state['rows']['GSE2100']['reason'], 'Conflicting cancer annotations.')
            self.assertEqual(state['manual_decisions'], {'GSE2100': 'include'})
            self.assertEqual(test.dataframe[0].value.set_index('gse').loc['GSE2100', 'decision'], 'include')
            from app.screening_results import outcome_counts
            self.assertEqual(outcome_counts([app.effective_screening_row(state, gse) for gse in candidates]), [
                {'outcome': 'Accepted', 'studies': 1}, {'outcome': 'Excluded', 'studies': 1},
                {'outcome': 'Needs review', 'studies': 1},
            ])
            self.assertFalse(test.button(key='prepare_catalog_preview').disabled)
            test.button(key='prepare_catalog_preview').click().run()
            self.assertFalse(test.exception)
            self.assertFalse(test.error)
            preview_inputs.assert_called_once_with(('GSE2100',), {'GSM1'})
            self.assertEqual(annotation.classify_with_samples.call_args.args[0]['gse'], 'GSE2100')
            self.assertEqual(test.session_state[app.RELEVANCE_RESULT_KEY]['catalog_preview']['accessions'], ('GSE2100',))
            test.selectbox(key='crc_manual_review_study').set_value('GSE2101').run()
            test.button(key='crc_manual_exclude').click().run()
            self.assertFalse(test.exception)
            state = test.session_state[app.RELEVANCE_RESULT_KEY]
            self.assertEqual(state['manual_decisions'], {'GSE2100': 'include', 'GSE2101': 'exclude'})
            self.assertNotIn('catalog_preview', state)
            self.assertEqual(test.dataframe[0].value['decision'].tolist(), ['include', 'exclude', 'exclude'])
            audit = next(call.kwargs['data'] for call in reversed(downloads.call_args_list)
                         if call.kwargs['file_name'] == 'geo_crc_relevance_review.csv')
            self.assertIn('manual,uncertain,Conflicting cancer annotations.', audit)
            test.selectbox(key='crc_manual_review_study').set_value('GSE2100').run()
            test.button(key='crc_manual_reset').click().run()
            self.assertFalse(test.exception)
            self.assertEqual(test.dataframe[0].value['decision'].tolist(), ['uncertain', 'exclude', 'exclude'])
            self.assertCountEqual([call.args[0]['gse'] for call in classifier.classify_relevance.call_args_list],
                                  ['GSE2100', 'GSE2101'])

    def test_ncbi_raw_count_check_uses_documented_direct_download(self):
        checker = app.supp_file_checker
        pace = Mock()
        url = (f'{checker.DOWNLOAD_PAGE}?type=rnaseq_counts&acc=GSE132868&format=file'
               '&file=GSE132868_raw_counts_GRCh38.p13_NCBI.tsv.gz')
        with patch.object(checker, 'open_download', return_value=BytesIO(b'\x1f\x8b')) as download:
            result = checker.ncbi_counts('GSE132868', pace)

        self.assertTrue(result.available)
        self.assertEqual(result.url, url)
        download.assert_called_once_with(url, pace, probe=True)

    def test_ncbi_raw_count_check_falls_back_to_listed_assembly(self):
        checker = app.supp_file_checker
        pace = Mock()
        gse = 'GSE12345'
        download_base = f'{checker.DOWNLOAD_PAGE}?type=rnaseq_counts&acc={gse}&format=file&file='
        direct_url = f'{download_base}{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz'
        listed_url = f'{download_base}{gse}_raw_counts_GRCm39_NCBI.tsv.gz'
        listing = f'<title>Download data for {gse}</title><a href="{listed_url}">Raw counts</a>'
        responses = [BytesIO(b'<html>Unexpected response</html>'), BytesIO(listing.encode()), BytesIO(b'\x1f\x8b')]
        with patch.object(checker, 'open_download', side_effect=responses) as download:
            result = checker.ncbi_counts(gse, pace)

        self.assertTrue(result.available)
        self.assertEqual(result.url, listed_url)
        self.assertEqual(download.call_args_list, [
            call(direct_url, pace, probe=True),
            call(f'{checker.DOWNLOAD_PAGE}?acc={gse}', pace),
            call(listed_url, pace, probe=True),
        ])

    def test_count_checker_reuses_series_and_sample_supplementary_metadata(self):
        checker = app.supp_file_checker
        gse = 'GSE12345'
        gsm = 'GSM123'
        url = f'https://ftp.ncbi.nlm.nih.gov/{gsm}_raw_counts.tsv'
        series = (f'^SERIES = {gse}\n!Series_type = Expression profiling by high throughput sequencing\n'
                  f'!Series_sample_id = {gsm}\n')
        records = {gsm: {'title': ['RNA-seq sample'], 'library_strategy': ['RNA-Seq'],
                         'supplementary_file': [url], 'data_processing': ['File contains raw counts.']}}
        table = b'gene_id\tRaw_Count\nENSG00000000003\t1554\n'
        with (
            patch.object(geo, 'geo_metadata', side_effect=AssertionError('Repeated series fetch')),
            patch.object(geo, 'request_geo_text', side_effect=AssertionError('Repeated sample fetch')),
            patch.object(checker, 'open_download', return_value=BytesIO(table)) as download,
        ):
            checks = checker.supplementary_counts(gse, Mock(), series_metadata=series, sample_records=records)
        self.assertTrue(checks.raw.available)
        self.assertEqual(checks.raw.url, url)
        download.assert_called_once()

    def test_verified_count_cache_expires_and_invalidates_when_geo_metadata_changes(self):
        gse = 'GSE12345'
        series = f'^SERIES = {gse}\n'
        records = {'GSM123': {'supplementary_file': ['https://ftp.ncbi.nlm.nih.gov/counts.tsv']}}
        self.count_checker.return_value = {'has_rsem_expected_counts': True, 'rsem_source': 'submitter_supplementary'}
        pace = Mock()

        with patch.object(app, 'time', return_value=1000) as clock:
            first = app.screen_raw_counts(gse, pace, series=series, records=records)
            self.assertEqual(first['count_evidence'], 'RSEM supplementary file')
            self.assertEqual(app.screen_raw_counts(gse, pace, series=series, records=records), first)
            self.count_checker.assert_called_once()
            self.count_checker.assert_called_with(gse, pace, verify_rsem=True, review_preview=None,
                                                  series_metadata=series, sample_records=records,
                                                  infer_sample_counts=True)

            corrected = {'GSM123': {**records['GSM123'], 'data_processing': ['Updated count units']}}
            app.screen_raw_counts(gse, pace, series=series, records=corrected)
            self.assertEqual(self.count_checker.call_count, 2)

            clock.return_value += app.COUNT_CACHE_MAX_AGE
            app.screen_raw_counts(gse, pace, series=series, records=corrected)
            self.assertEqual(self.count_checker.call_count, 3)

    def test_count_cache_retries_unverified_results_and_read_failures(self):
        gse = 'GSE12345'
        series = f'^SERIES = {gse}\n'
        pace = Mock()
        self.count_checker.side_effect = [
            OSError('Timed out'),
            {'has_rna_seq_counts': False},
            {'has_rna_seq_counts': True, 'source': 'ncbi_generated'},
            {'has_rna_seq_counts': True, 'source': 'ncbi_generated'},
        ]
        for expected in ('Unverified', 'Not available', 'Available'):
            result = app.screen_raw_counts(gse, pace, series=series, records={})
            self.assertEqual(result['raw_counts'], expected)
        cached = app.supp_file_checker.COUNT_CACHE_DIR / f'{gse}.json'
        cached.write_text('{', encoding='utf-8')
        self.assertEqual(app.screen_raw_counts(gse, pace, series=series, records={})['raw_counts'], 'Available')
        self.assertEqual(self.count_checker.call_count, 4)

    def test_integer_gene_by_sample_tables_can_establish_raw_counts_without_units_in_geo(self):
        checker = app.supp_file_checker
        gse = 'GSE12345'
        url = f'https://ftp.ncbi.nlm.nih.gov/{gse}_expression.tsv'
        series = (f'^SERIES = {gse}\n!Series_type = Expression profiling by high throughput sequencing\n'
                  f'!Series_sample_id = GSM101\n!Series_sample_id = GSM102\n!Series_supplementary_file = {url}\n')
        headers = b'gene_id\tGSM101\tTreated Alpha\n'
        counts = b'ENSG00000000003\t1554\t20\nENSG00000000005\t0\t18\n'
        for name, table, note, expected_raw, expected_rsem in (
            ('integer sample columns', headers + counts, '', True, False),
            ('fractional sample value', headers + counts.replace(b'\t20\n', b'\t20.5\n'), '', False, False),
            ('negative sample value', headers + counts.replace(b'\t20\n', b'\t-20\n'), '', False, False),
            ('rounded TPM', headers.replace(b'Treated Alpha', b'Treated Alpha TPM') + counts, '', False, False),
            ('differential report', b'gene_id\tbaseMean\tlog2FoldChange\n' + counts, '', False, False),
            ('explicit normalization', headers + counts, 'Supplementary files contain rounded normalized values.', False, False),
            ('RSEM quantification', headers + counts, 'Supplementary files contain RSEM expected counts.', False, True),
        ):
            with self.subTest(name=name):
                records = {
                    'GSM101': {'title': ['Control Alpha'], 'library_strategy': ['RNA-Seq']},
                    'GSM102': {'title': ['Treated Alpha'], 'library_strategy': ['RNA-Seq'], 'data_processing': [note]},
                }
                with patch.object(checker, 'open_download', return_value=BytesIO(table)):
                    checks = checker.supplementary_counts(
                        gse, Mock(), verify_rsem=True, series_metadata=series, sample_records=records,
                        infer_sample_counts=True,
                    )
                self.assertIs(checks.raw.available is True, expected_raw)
                self.assertIs(checks.rsem.available is True, expected_rsem)

    def test_model_can_identify_raw_sample_columns_when_geo_leaves_units_unspecified(self):
        checker = app.supp_file_checker
        gse = 'GSE12345'
        url = f'https://ftp.ncbi.nlm.nih.gov/{gse}_expression.tsv'
        series = (f'^SERIES = {gse}\n!Series_type = Expression profiling by high throughput sequencing\n'
                  f'!Series_sample_id = GSM101\n!Series_sample_id = GSM102\n!Series_supplementary_file = {url}\n')
        records = {
            'GSM101': {'title': ['Control Alpha'], 'library_strategy': ['RNA-Seq']},
            'GSM102': {'title': ['Treated Alpha'], 'library_strategy': ['RNA-Seq']},
        }
        data = b'Feature Accession\tControl Alpha\tTreated Alpha\tLength\nENSG00000000003\t12\t13\t1947\n'
        mixed = data.replace(b'\t13\t', b'\t13.5\t')
        for selected, table, available in (([1, 2], data, True), ([3], data, False), ([1], mixed, False)):
            with self.subTest(selected=selected):
                reviewer = Mock(return_value={'header_row': 0, 'feature_column': 0, 'count_columns': selected})
                with patch.object(checker, 'open_download', return_value=BytesIO(table)):
                    result = checker.supplementary_counts(
                        gse, Mock(), series_metadata=series, sample_records=records,
                        review_preview=reviewer, infer_sample_counts=True,
                    )
                self.assertIs(result.raw.available is True, available)
                reviewer.assert_called_once()
                self.assertEqual(reviewer.call_args.args[0]['sample_labels'], ['Control Alpha', 'Treated Alpha'])

    def test_count_preview_review_uses_one_bounded_request_and_checks_selected_values(self):
        checker = app.supp_file_checker
        gse = 'GSE12345'
        filename = f'{gse}_raw_counts.tsv'
        url = f'https://ftp.ncbi.nlm.nih.gov/{filename}'
        series = (f'^SERIES = {gse}\n!Series_type = Expression profiling by high throughput sequencing\n'
                  f'!Series_supplementary_file = {url}\n')
        header = b'features_accession\tCtrl\tDrug\tTPM\tFDR\n'
        row = b'ENSG00000000003\t1554\t20\t884\t0\n'
        rows = row * 25
        response = {'id': 'mock', 'status': 'completed', 'output': [
            {'type': 'message', 'content': [{'type': 'output_text', 'text': ''}]}]}

        with TemporaryDirectory() as folder:
            for name, table, columns, expected in (
                ('valid', header + rows, [1, 2], True),
                ('normalized', header + rows, [3], False),
                ('statistic', header + rows, [4], False),
                ('fraction outside model preview', header + row * 7 + row.replace(b'\t20\t', b'\t20.5\t'), [1, 2], False),
                ('invalid indices', header + rows, [1000], False),
                ('already verified', b'gene_id\tCtrl_Count\tDrug_Count\tTPM\tFDR\n' + rows, [], True),
            ):
                with self.subTest(name=name):
                    result = {'header_row': 0, 'feature_column': 0, 'count_columns': columns}
                    response['output'][0]['content'][0]['text'] = json.dumps(result)
                    transport = Mock(return_value=response)
                    classifier = relevance.OpenAICRCRelevanceClassifier('', 'test-model', folder, transport=transport)
                    with (
                        patch.object(geo, 'geo_metadata', return_value=series),
                        patch.object(checker, 'open_download', side_effect=lambda *args, **kwargs: BytesIO(table)),
                    ):
                        checks = checker.supplementary_counts(gse, Mock(), verify_rsem=True,
                                                               review_preview=classifier.review_count_preview)
                    self.assertIs(checks.raw.available is True, expected)
                    if name == 'already verified':
                        transport.assert_not_called()
                    else:
                        transport.assert_called_once()
                        request = transport.call_args.args[0]
                        self.assertEqual(request['text']['format']['name'], 'geo_count_preview')
                        payload = json.loads(request['input'])
                        self.assertEqual(payload['filename'], filename)
                        self.assertEqual(len(payload['rows']), checker.LLM_PREVIEW_ROWS)
                        self.assertEqual(payload['rows'][0], ['features_accession', 'Ctrl', 'Drug', 'TPM', 'FDR'])

    def test_rsem_supplementary_filename_requires_verified_counts_for_screening(self):
        checker = app.supp_file_checker
        gse = 'GSE12345'
        url = f'https://ftp.ncbi.nlm.nih.gov/{gse}_RSEM.tsv'
        series = (f'^SERIES = {gse}\n!Series_type = Expression profiling by high throughput sequencing\n'
                  f'!Series_supplementary_file = {url}\n')
        for column, expected in ((b'expected_count', True), (b'TPM', False)):
            with self.subTest(column=column):
                table = b'gene_id\t' + column + b'\nENSG00000000003\t22.5\n'
                with (
                    patch.object(geo, 'geo_metadata', return_value=series),
                    patch.object(checker, 'open_download', return_value=BytesIO(table)),
                ):
                    result = checker.supplementary_counts(gse, Mock(), verify_rsem=True)
                self.assertIs(result.rsem.available is True, expected)

    def test_confirmed_line_keeps_count_gate_and_displays_column_mismatch(self):
        def metadata(gse, pace):
            gsm = 'GSM' + gse[3:]
            series = (f'^SERIES = {gse}\n!Series_sample_id = {gsm}\n'
                      '!Series_overall_design = RNA-seq of RKO cells.\n!Series_summary = HNSCC models.')
            return series, {gsm: {'title': ['Treated cells'], 'characteristics_ch1': ['cell line: RKO'],
                                  'source_name_ch1': ['RKO'], 'library_strategy': ['RNA-Seq'],
                                  'library_source': ['TRANSCRIPTOMIC'], 'library_selection': ['cDNA'],
                                  'molecule_ch1': ['total RNA'], 'data_processing': ['gene counts'],
                                  'extract_protocol_ch1': ['Total RNA was isolated for bulk RNA sequencing.']}}

        def verify(gse, *args, **kwargs):
            if gse == 'GSE22':
                return {'has_rna_seq_counts': False, 'has_rsem_expected_counts': False}
            return {'has_rna_seq_counts': True, 'source': 'submitter_supplementary',
                    'coverage': {'expected_samples': 1, 'observed_samples': 2, 'unresolved_columns': ['A', 'B']}}

        self.count_checker.side_effect = verify
        model = Mock(provenance=[])
        model.classify_relevance.return_value = {
            'decision': 'include', 'reason': 'GSM21 identifies RKO cells.',
            'evidence': [{'gsm': 'GSM21', 'field': 'characteristics', 'quote': 'cell line: RKO', 'role': 'crc_cohort'}],
            'strategy_check': {'status':'matched', 'gsm':'GSM21'},
            'actual_strategy_check': {'status':'matched', 'reason':'Bulk RNA sequencing', 'strategies':['RNA-Seq']}}
        with (
            patch.object(geo, 'search_accessions', return_value=iter(['GSE21', 'GSE22'])),
            patch.object(geo, 'fetch_series_and_samples', side_effect=metadata),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=model),
        ):
            test = self.make_app()
            test.multiselect(key=app.STRATEGY_KEY).set_value(['RNA-Seq', 'ssRNA-Seq']).run()
            test.button(key='run_search').click().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception)
            state = test.session_state[app.RELEVANCE_RESULT_KEY]
            self.assertEqual(state['rows']['GSE21']['decision'], 'include')
            self.assertEqual(state['rows']['GSE22']['decision'], 'exclude')
            self.assertIn('GSE21', state['metadata'])
            self.assertEqual(self.count_checker.call_count, 2)
            model.classify_relevance.assert_called_once()
            self.assertEqual(model.classify_relevance.call_args.args[0]['gse'], 'GSE21')
            self.assertTrue(any('GSE21' in w.value and 'column-to-sample' in w.value for w in test.warning))

    def test_screen_only_attempts_survive_rerender_csv_and_checkpoint(self):
        series = '^SERIES = GSE9\n!Series_sample_id = GSM9'
        records = {'GSM9': {'title': ['Biopsy'], 'characteristics_ch1': ['tissue: skeletal muscle']}}

        def answer(reason, quote):
            claim = {'decision': 'exclude', 'reason': reason, 'crc_samples_present': 'absent',
                     'healthy_colorectal_samples_present': 'absent', relevance.POLYP_FIELD: 'absent',
                     relevance.LYNCH_FIELD: 'absent', 'other_disease_cohorts_present': 'absent',
                     'other_cancer_cohorts_present': 'absent', 'evidence': [
                         {'gsm': 'GSM9', 'field': 'characteristics', 'quote': quote,
                          'role': 'exclude_no_eligible_specimens'}]}
            if reason == 'Corrected':
                claim = {k: claim[k] for k in ('reason', 'evidence')}
            return {'status': 'completed', 'output': [
                {'type': 'message', 'content': [{'type': 'output_text', 'text': json.dumps(claim)}]}]}

        transport = Mock(side_effect=[answer('Original claim', 'invented'), answer('Corrected', 'skeletal muscle'),
                                      answer('Confirmed', 'tissue: skeletal muscle')])
        classifier = relevance.OpenAICRCRelevanceClassifier('', 'offline', transport=transport)
        with (
            patch.object(geo, 'fetch_series_and_samples', return_value=(series, records)),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier),
            patch.object(app.st, 'download_button', wraps=app.st.download_button) as downloads,
        ):
            test = self.make_app()
            test.radio(key='study_source').set_value('list').run()
            test.text_area(key='audit_gse_input').set_value('GSE9').run()
            test.button(key='load_audit').click().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page('app/screening_results.py').run()
            test.toggle(key='show_crc_screening_rationale').set_value(True).run()
            self.assertFalse(test.exception or test.error)
            self.assertEqual(transport.call_count, 3)
            self.count_checker.assert_not_called()
            self.annotation.classify_with_samples.assert_not_called()
            exported = {c.kwargs['file_name']: c.kwargs['data'] for c in downloads.call_args_list}
            row = next(csv.DictReader(exported['geo_crc_relevance_review.csv'].splitlines()))
            self.assertEqual((row['decision'], row['exclusion_rechecks'], row['model_corrections']), ('exclude', '1', '1'))
            attempts = json.loads(row['screening_attempts'])
            self.assertEqual([a['stage'] for a in attempts], ['screen', 'repair', 'recheck'])
            self.assertIn('must quote', attempts[0]['validation_error'])
            displayed = ' '.join(t.value for t in test.text)
            for message in ('Original claim', 'must quote', 'Corrected', 'Confirmed'):
                self.assertIn(message, displayed)
            _, saved = app.runs.replay(test.session_state['checkpoint_bytes'])
            self.assertEqual(saved['rows']['GSE9']['screening_attempts'], attempts)

    def test_disease_exclusion_shows_model_checks_and_cited_sample(self):
        series = '^SERIES = GSE9\n!Series_sample_id = GSM9'
        records = {'GSM9': {'title': ['Specimen 1'], 'characteristics_ch1': ['diagnosis: gastric cancer'],
                            'library_strategy': ['RNA-Seq']}}
        classifier = Mock(provenance=[])
        classifier.classify_relevance.return_value = {
            'decision': 'exclude', 'reason': 'GSM9 identifies gastric cancer.',
            'strategy_check': {'status':'matched', 'gsm':'GSM9'},
            'actual_strategy_check': {'status':'uncertain', 'reason':'Unknown', 'strategies':[], 'evidence':[]},
            'evidence': [{'gsm': 'GSM9', 'field': 'characteristics', 'quote': 'diagnosis: gastric cancer',
                          'role': 'other_cancer'}]}
        with (
            patch.object(geo, 'search_accessions', return_value=iter(['GSE9'])),
            patch.object(geo, 'fetch_series_and_samples', return_value=(series, records)),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier),
        ):
            test = self.make_app()
            test.multiselect(key=app.STRATEGY_KEY).set_value(['RNA-Seq', 'ssRNA-Seq']).run()
            test.button(key='run_search').click().run()
            test.checkbox(key=app.CHECK_COUNTS_KEY).uncheck().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            test.toggle(key='show_crc_screening_rationale').set_value(True).run()
            self.assertFalse(test.exception)
            self.count_checker.assert_not_called()
            classifier.classify_relevance.assert_called_once()
            row = test.dataframe[0].value.iloc[0]
            self.assertEqual(row['decision'], 'exclude')
            self.assertEqual(row['raw_counts'], 'Not checked')
            self.assertEqual(row['library_strategy_match'], 'matched')
            self.assertEqual(row['actual_strategy_match'], 'uncertain')
            self.assertIn('GSM9', row['reason'])
            self.assertEqual(test.dataframe[1].value.iloc[0]['Excerpt'], 'diagnosis: gastric cancer')

    def test_crc_screening_requires_the_selected_library_strategy(self):
        strategies = {
            'GSE1000': {'GSM1': 'rna seq', 'GSM9': 'RNA-Seq'},
            'GSE1001': {'GSM2': 'ATAC-seq'},
            'GSE1002': {'GSM3': 'not reported'},
            'GSE1003': {'GSM4': 'RNA-Seq'},
            'GSE1004': {'GSM5': 'RNA-Seq', 'GSM6': 'RNA-Seq'},
            'GSE1005': {'GSM7': 'RNA-Seq', 'GSM8': 'RNA-Seq'},
            'GSE1006': {'GSM10': 'RNA-Seq'},
            'GSE1007': {'GSM11': 'RNA-Seq'},
            'GSE1008': {'GSM12': 'RNA-Seq'},
            'GSE1009': {'GSM13': 'RNA-Seq', 'GSM14': 'RNA-Seq'},
        }
        methods = {'GSM10': ('miRNA-Seq', 'Small RNA sequencing of microRNAs.'),
                   'GSM11': ('scRNA-seq', 'Single-cell RNA sequencing.'),
                   'GSM12': (None, 'Expression profiling.'),
                   'GSM14': ('miRNA-Seq', 'Sequencing of microRNAs.')}
        other_samples = {'GSM6': ('Breast cancer', 'other_cancer'), 'GSM8': ('Colitis', 'other_disease')}

        def fetch_series(gse, **kwargs):
            samples = '\n'.join(f'!Series_sample_id = {gsm}' for gsm in strategies[gse])
            return f'^SERIES = {gse}\n!Series_title = Cohort study\n{samples}\n'

        def fetch_series_and_samples(gse, pace):
            return (fetch_series(gse), {gsm: {'title': [other_samples.get(gsm, ('Colorectal cancer', 'crc_cohort'))[0]],
                                              'library_strategy': [strategy],
                                              'description': [methods.get(gsm, ('RNA-Seq', 'Bulk RNA sequencing.'))[1]]}
                                        for gsm, strategy in strategies[gse].items()})

        def classify(body):
            payload = json.loads(body['input'])
            defaults = payload.pop('sample_field_defaults', {})
            payload['samples'] = [{**defaults, **sample} for sample in payload['samples']]
            gse = payload['gse']
            self.assertIn('if even one profiled sample', body['instructions'])
            self.assertEqual({row['gsm']: row['library_strategy'] for row in payload['samples']}, strategies[gse])
            self.assertNotIn('strategy_check', body['text']['format']['schema']['properties'])
            if payload['requested_library_strategies'] == ['RNA-Seq', 'ssRNA-Seq']:
                check = {
                    'GSE1000': ('matched', 'GSM1'),
                    'GSE1001': ('mismatch', ''),
                    'GSE1002': ('uncertain', ''),
                    'GSE1003': ('matched', 'GSM99'),
                    'GSE1004': ('matched', 'GSM5'),
                    'GSE1005': ('matched', 'GSM7'),
                    'GSE1006': ('matched', 'GSM10'),
                    'GSE1007': ('matched', 'GSM11'),
                    'GSE1008': ('matched', 'GSM12'),
                    'GSE1009': ('matched', 'GSM13'),
                }[gse]
            else:
                self.assertIn('Bisulfite-Seq', payload['requested_library_strategies'])
                check = ('mismatch', '')
            other_cancer = gse == 'GSE1004'
            other_disease = gse == 'GSE1005'
            actual_evidence = []
            for sample in payload['samples']:
                strategy, quote = methods.get(sample['gsm'], ('RNA-Seq', 'Bulk RNA sequencing.'))
                if strategy is not None:
                    actual_evidence.append({'strategy': strategy, 'gsm': sample['gsm'],
                                            'field': 'description', 'quote': quote})
            actual_strategies = sorted({item['strategy'] for item in actual_evidence})
            coverage = 'complete' if len(actual_evidence) == len(payload['samples']) else 'uncertain'
            actual_status = ('mismatch' if set(actual_strategies) - set(payload['requested_library_strategies'])
                             else 'matched' if coverage == 'complete' else 'uncertain')
            result = {
                'decision': 'exclude' if other_cancer or other_disease else 'include',
                'crc_samples_present': 'present',
                'healthy_colorectal_samples_present': 'absent',
                relevance.POLYP_FIELD: 'absent',
                relevance.LYNCH_FIELD: 'absent',
                'other_disease_cohorts_present': 'present' if other_disease else 'absent',
                'other_cancer_cohorts_present': 'present' if other_cancer else 'absent',
                'reason': 'A different disease was profiled.' if other_cancer or other_disease else 'CRC was profiled.',
                'evidence': [{'gsm': sample['gsm'], 'field': 'title', 'quote': sample['title'],
                              'role': other_samples.get(sample['gsm'], ('', 'crc_cohort'))[1]}
                             for sample in payload['samples']],
                'strategy_check': {'status': check[0], 'gsm': check[1]},
                'actual_strategy_check': {'status': actual_status, 'coverage': coverage,
                                          'strategies': actual_strategies,
                                          'reason': 'Method evidence in sample descriptions.' if actual_strategies else 'Method is unclear.',
                                          'evidence': actual_evidence},
                'raw_count_file': '',
            }
            if other_disease:
                contradicted = {**result, 'decision': 'include', 'other_disease_cohorts_present': 'absent'}
                with self.assertRaisesRegex(relevance.LLMClassificationError, 'other_disease evidence'):
                    relevance.validate_result(contradicted, payload)
            return {'id': 'mock', 'status': 'completed', 'output': [
                {'type': 'message', 'content': [{'type': 'output_text', 'text': json.dumps(result)}]}]}

        transport = Mock(side_effect=classify)
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'test-model', folder, transport=transport)
            with (
                patch.object(geo, 'search_accessions', side_effect=lambda query: iter(strategies)) as search,
                patch.object(geo, 'fetch_series_and_samples', side_effect=fetch_series_and_samples) as fetch,
                patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier),
            ):
                test = self.make_app()
                test.multiselect(key=app.STRATEGY_KEY).set_value(['RNA-Seq', 'ssRNA-Seq']).run()
                test.button(key='run_search').click().run()
                transport.assert_not_called()
                self.assertEqual(test.session_state[app.DISCOVERY_RESULT_KEY]['candidates'],
                                 ['GSE1000', 'GSE1003', 'GSE1004', 'GSE1005', 'GSE1006', 'GSE1007', 'GSE1008', 'GSE1009'])
                self.assertEqual(fetch.call_count, 10)
                test.button(key='check_crc_relevance').click().run()
                test.switch_page("app/screening_results.py")
                self.assertFalse(test.exception)
                state = test.session_state[app.RELEVANCE_RESULT_KEY]
                self.assertEqual({gse: row['decision'] for gse, row in state['rows'].items()}, {
                    'GSE1000': 'include',
                    'GSE1003': 'unverified', 'GSE1004': 'exclude', 'GSE1005': 'exclude',
                    'GSE1006': 'exclude', 'GSE1007': 'exclude', 'GSE1008': 'uncertain', 'GSE1009': 'exclude',
                })
                self.assertEqual(set(state['metadata']), {'GSE1000', 'GSE1008'})
                self.assertEqual(fetch.call_count, 10)
                self.assertEqual(state['rows']['GSE1004']['reason'], 'A different disease was profiled.')
                table = test.dataframe[0].value.set_index('gse')
                self.assertEqual(table.loc['GSE1000', 'matching_gsm'], 'GSM1')
                self.assertEqual(table.loc['GSE1004', 'library_strategy_match'], 'matched')
                self.assertEqual(table.loc['GSE1005', 'library_strategy_match'], 'matched')
                self.assertEqual(table.loc['GSE1006', 'library_strategy_match'], 'matched')
                self.assertEqual(table.loc['GSE1006', 'actual_strategy_match'], 'mismatch')
                self.assertEqual(table.loc['GSE1006', 'actual_strategies'], 'miRNA-Seq')
                self.assertEqual(table.loc['GSE1007', 'actual_strategies'], 'scRNA-seq')
                self.assertEqual(table.loc['GSE1008', 'actual_strategy_match'], 'uncertain')
                self.assertEqual(table.loc['GSE1009', 'actual_strategies'], 'RNA-Seq; miRNA-Seq')
                # Two cohort exclusions get independent reassessments. Method mismatches do not.
                self.assertEqual(transport.call_count, 10)

                test.switch_page("app.py").run()
                test.multiselect(key=app.STRATEGY_KEY).set_value(['Bisulfite-Seq']).run()
                self.assertFalse(any(button.key == 'prepare_catalog_preview' for button in test.button))
                self.assertFalse(test.dataframe)
                test.button(key='run_search').click().run()
                self.assertEqual(test.session_state[app.DISCOVERY_RESULT_KEY]['candidates'], [])
                self.assertEqual(transport.call_count, 10)

                test.multiselect(key=app.STRATEGY_KEY).set_value(['RNA-Seq', 'ssRNA-Seq']).run()
                test.button(key='run_search').click().run()
                test.button(key='check_crc_relevance').click().run()
                test.switch_page("app/screening_results.py")
                self.assertEqual(test.session_state[app.RELEVANCE_RESULT_KEY]['rows']['GSE1000']['decision'], 'include')
                # The invalid strategy ID for GSE1003 cannot be fixed by a citation patch and is never cached.
                self.assertEqual(transport.call_count, 11)
                self.assertEqual(search.call_count, 3)
                self.assertEqual(list(Path(folder).iterdir()), [])  # Includes failed validation attempts.

    def test_invalid_study_response_does_not_stop_remaining_candidates(self):
        classifier = Mock()

        def classify(study, samples, **kwargs):
            if study['gse'] == 'GSE1000':
                raise relevance.CRCRelevanceValidationError('Invalid study response')
            return {'decision': 'include', 'reason': 'Colorectal sample cohort'}

        classifier.classify_relevance.side_effect = classify

        def metadata(gse, pace):
            return {'gse': gse}, [], '', {}

        with patch.object(geo, 'search_accessions', return_value=iter(['GSE1000', 'GSE1001'])), \
             patch.object(relevance, 'fetch_candidate_metadata', side_effect=metadata), \
             patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier):
            test = self.make_app()
            test.button(key='run_search').click().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception)
            rows = test.session_state[app.RELEVANCE_RESULT_KEY]['rows']
            self.assertEqual(rows['GSE1000']['decision'], 'unverified')
            self.assertEqual(rows['GSE1001']['decision'], 'include')
            table = test.dataframe[0].value.set_index('gse')
            self.assertEqual(table.loc['GSE1000', 'raw_counts'], 'Available')
            self.assertEqual(table.loc['GSE1000', 'verification_issue'], 'Invalid study response')
            test.run()
            self.assertNotIn("check_crc_relevance", [button.key for button in test.button])
            self.assertNotIn('Retry previously unverified studies', [checkbox.label for checkbox in test.checkbox])
            self.assertEqual(classifier.classify_relevance.call_count, 2)
            test.button(key='retry_unverified').click().run()
            self.assertFalse(test.exception or test.error)
            _, saved = app.runs.replay(test.session_state['checkpoint_bytes'])
            self.assertEqual(len(saved['batches']), 2)
            self.assertTrue(all('outcomes_elapsed' in b['timing'] for b in saved['batches']))
            self.assertTrue(any('across 2 batches' in m.value for m in test.markdown))
            # Older checkpoints recorded the eligibility phase only.
            state = test.session_state[app.RELEVANCE_RESULT_KEY]
            state['screen_timing'] = {'elapsed': 32.9, 'completed': 1, 'stages': {}}
            test.run()
            self.assertTrue(any('**Eligibility checks only** · 32.9 s' in m.value for m in test.markdown))
            self.assertFalse(any('**Screening time**' in m.value for m in test.markdown))

    def test_invalid_family_archives_fall_back_to_validated_brief_records(self):
        series = '^SERIES = GSE7\n!Series_sample_id = GSM8\n!Series_sample_id = GSM9\n'
        sample = '^SAMPLE = GSM8\n!Sample_title = Paired sample\n'
        complete = sample + sample.replace('GSM8', 'GSM9')
        for body, headers in ((compress((series + sample).encode()), {}),
                              (compress((series.replace('GSE7', 'GSE77') + complete).encode()), {}),
                              (b'corrupt', {}), (b'', {'Content-Length': str(geo.FAMILY_GZIP_LIMIT + 1)})):
            with self.subTest(headers=headers, size=len(body)):
                response = BytesIO(body)
                response.headers = headers
                pace = Mock()
                def brief(gse, target, timeout, before_request, **kwargs):
                    self.assertIs(before_request, pace)
                    return {'self': series, 'gsm': complete}[target]
                with patch.object(geo, 'open_geo_metadata', return_value=response), \
                     patch.object(geo, 'request_geo_text', side_effect=brief) as requests:
                    actual_series, records = geo.fetch_series_and_samples('GSE7', pace)
                self.assertEqual(actual_series, series)
                self.assertEqual(set(records), {'GSM8', 'GSM9'})
                self.assertEqual([c.args[1] for c in requests.call_args_list], ['self', 'gsm'])
                pace.assert_called_once()

    def test_review_refills_workers_and_returns_rows_in_selection_order(self):
        included = ('GSE7', 'GSE8', 'GSE9')
        retained = {gse: {'study': {'gse': gse, 'sample_count': 1, 'contain_cell_lines': False},
                          'records': {gse.replace('GSE', 'GSM'): {'title': ['Colorectal biopsy']}}}
                    for gse in included}
        third_started = Event()
        def annotate(study, samples):
            if study['gse'] == 'GSE7':
                self.assertTrue(third_started.wait(3), 'Free worker did not start the third study')
            if study['gse'] == 'GSE9':
                third_started.set()
            return {'conditions': '["Baseline"]', 'n_of_conditions': 1,
                    **mock_assignments(samples[0]['gsm'])}, {samples[0]['gsm']: 'Baseline'}
        classifier = Mock()
        classifier.classify_with_samples.side_effect = annotate
        with patch.object(app, 'RELEVANCE_WORKERS', 2), patch.object(app.st, 'progress'), \
             patch.object(app.supabase_catalog, 'preview_inputs', return_value=(set(), {})):
            preview = app.prepare_catalog_preview(included, retained, classifier)
        self.assertEqual([row['gse'] for row in preview['studies']], list(included))
        self.assertGreaterEqual(preview['timings']['elapsed'], preview['timings']['annotation'])

    def test_draft_shows_failed_annotations_separately_and_keeps_valid_tables(self):
        def metadata(gse, pace):
            study = {'gse': gse, 'title': gse, 'sample_count': 1, 'contain_cell_lines': False}
            return study, [], '', {gse.replace('GSE', 'GSM'): {'title': ['Public sample']}}

        def annotate(study, samples):
            if study['gse'] == 'GSE12':
                raise ValueError('GSE12: Invalid citation')
            return {'conditions': '["Control"]', 'condition_status': 'resolved',
                    'n_of_conditions': 1, **mock_assignments(samples[0]['gsm'])}, {samples[0]['gsm']: 'Control'}

        screen = Mock()
        screen.classify_relevance.return_value = {'decision': 'include', 'reason': 'Eligible'}
        classifier = Mock()
        classifier.classify_with_samples.side_effect = annotate
        classifier.partial_annotations = {'GSE12': {'seq_type': [{'label': 'RNA-Seq'}]}}
        with (
            patch.object(app.supabase_catalog, 'preview_inputs', return_value=(set(), {})),
            patch.object(geo, 'search_accessions', side_effect=lambda query: iter(['GSE11', 'GSE12'])),
            patch.object(relevance, 'fetch_candidate_metadata', side_effect=metadata),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=screen),
            patch.object(geo, 'make_condition_classifier', return_value=classifier),
        ):
            test = self.make_app()
            test.button(key='run_search').click().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(test.exception or test.error)
            self.assertTrue(any('Some annotations failed' in w.value for w in test.warning))
            self.assertEqual(test.selectbox(key='partial_review_study').value, 'GSE12')
            errors = next(frame.value for frame in test.dataframe if 'Annotation error' in frame.value.columns)
            self.assertEqual(errors.to_dict('records'), [{'GEO accession': 'GSE12', 'Annotation error': 'Invalid citation'}])
            self.assertEqual(test.dataframe[-2].value['gse'].tolist(), ['GSE11'])
            self.assertEqual(test.dataframe[-1].value['gsm'].tolist(), ['GSM11'])
            attempts = test.session_state[app.RELEVANCE_RESULT_KEY]["review_attempts"]
            self.assertEqual([entry["status"] for entry in attempts], ["Partial"])
            test.run()
            self.assertEqual(len(test.session_state[app.RELEVANCE_RESULT_KEY]["review_attempts"]), 1)
            test.button(key='prepare_catalog_preview').click().run()
            self.assertFalse(test.exception or test.error)
            self.assertNotIn("_review_time_history", test.session_state)
            self.assertEqual(len(test.session_state[app.RELEVANCE_RESULT_KEY]["review_attempts"]), 2)

    def test_review_corrections_are_scoped_to_run_details_and_survive_replay(self):
        def metadata(gse, pace):
            study = {'gse': gse, 'sample_count': 1, 'title': 'Example', 'contain_cell_lines': False}
            return study, [], '', {'GSM1': {'title': ['Control']}}
        screen = Mock()
        screen.classify_relevance.return_value = {'decision': 'include', 'reason': 'Eligible'}
        classifier = Mock(provenance=[])
        def annotate(study, samples):
            classifier.provenance.extend([
                {'gse': 'GSE11', 'attempt': 1},
                {'gse': 'GSE11', 'attempt': 2, 'citation_repair': {
                    'outcome': 'Corrected', 'seconds': 1.25, 'issues': [
                        {'path': 'axes[0].groups[0].evidence[0]', 'reason': 'Unknown passage ID', 'source_field': None},
                        {'path': 'study_category[0].evidence[0]', 'reason': 'Missing citation', 'source_field': None}
                    ]}}])
            return {'conditions': '["Control"]', 'condition_status': 'resolved',
                    'n_of_conditions': 1, **mock_assignments('GSM1')}, {'GSM1': 'Control'}
        classifier.classify_with_samples.side_effect = annotate
        with (
            patch.object(geo, 'search_accessions', side_effect=lambda query: iter(['GSE11'])),
            patch.object(relevance, 'fetch_candidate_metadata', side_effect=metadata),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=screen),
            patch.object(geo, 'make_condition_classifier', return_value=classifier),
        ):
            test = self.make_app()
            test.button(key='run_search').click().run()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            test.run()
            self.assertFalse(test.exception or test.error)
            self.assertTrue(any(e.label == "Review corrections (1)" for e in test.expander))
            table, = [df.value for df in test.dataframe if 'Final study status' in df.value.columns]
            self.assertEqual(table['Study'].tolist(), ['GSE11'])
            self.assertEqual(table['Time (s)'].tolist(), [1.25])
            self.assertEqual(table['Correction'].tolist(), ['Citations corrected'])
            self.assertEqual(table['Final study status'].tolist(), ['In tables'])
            self.assertNotIn('Correction path', table)
            self.assertNotIn('GEO field', table)
            self.assertTrue(any('Condition groups' in msg.value and 'Study category' in msg.value
                                for msg in test.text))
            _, saved = app.runs.replay(test.session_state['checkpoint_bytes'])
            attempt, = saved['review_attempts']
            self.assertEqual((attempt['calls'], attempt['repairs']), (2, 1))
            self.assertEqual(attempt['citation_repairs'][0]['gse'], 'GSE11')
            self.assertEqual(attempt['citation_repairs'][0]['issues'][0]['path'], 'axes[0].groups[0].evidence[0]')
            self.assertFalse(app.runs.RUNS.exists())
            self.assertNotIn('citation_repairs', saved['catalog_preview']['studies'][0])
            classifier.classify_with_samples.assert_called_once()

    def test_corrected_citation_is_independent_of_final_study_status(self):
        repair = {'gse': 'GSE11', 'seconds': 2.772, 'outcome': 'Corrected', 'issues': [
            {'path': 'intervention_groups[0].evidence[1]', 'source_field': None,
             'reason': 'No citation from a sample in this group'}]}
        for status in ('Condition review', 'Annotation error', 'Awaiting tables', 'Excluded', 'Screening review'):
            with self.subTest(status=status):
                row = app.review.correction_summary(repair, {'outcome': status, 'reason': 'Study-specific reason'})
                self.assertEqual(row['Correction'], 'Citation corrected')
                self.assertEqual(row['Final study status'], status)
                self.assertEqual(row['Time (s)'], 2.77)
                self.assertIn('sample in the intervention group', row['Details'])
                self.assertIn('Study-specific reason', row['Details'])
                self.assertNotIn('No further action', row['Details'])
        reason = 'intervention_groups[0] (insufficient): No treatment history. specimen_groups[1] (contradicted): Tissue mismatch.'
        held = app.review.correction_summary(repair, {'outcome': 'Condition review', 'reason': reason})
        self.assertIn('Insufficient evidence for intervention group 1. No treatment history.', held['Details'])
        self.assertIn('Conflicting evidence for specimen group 2. Tissue mismatch.', held['Details'])
        self.assertNotIn('intervention_groups[0]', held['Details'])
        row = app.review.correction_summary(repair, {'outcome': 'In tables', 'reason': 'Example title'})
        self.assertIn('No further action', row['Details'])
        limited = app.review.correction_summary(repair, {'outcome': 'In tables', 'reason': 'Provisional (codes)'})
        self.assertIn('Confirm', limited['Details'])
        self.assertNotIn('No further action', limited['Details'])
        repair['outcome'] = 'Validation failed'
        failed = app.review.correction_summary(repair, {'outcome': 'Annotation error', 'reason': 'Invalid quote'})
        self.assertNotIn('verified', failed['Details'])
        self.assertEqual(failed['Correction'], 'Validation failed')
        self.assertIsNone(repair['issues'][0]['source_field'])

    def test_sample_assignment_repairs_have_their_own_label(self):
        repair = {'gse': 'GSE11', 'seconds': 1, 'outcome': 'Corrected', 'issues': [
            {'path': 'axes[0][GSM1]', 'source_field': 'gsm', 'reason': 'Missing sample assignment'}]}
        final = {'outcome': 'In tables'}
        self.assertEqual(app.review.correction_summary(repair, final)['Correction'], 'Sample assignment corrected')
        repair['issues'].append({'path': 'seq_type[0].evidence[0]', 'reason': 'Unknown passage ID'})
        self.assertEqual(app.review.correction_summary(repair, final)['Correction'], 'Citations and assignments corrected')

    def test_review_always_uses_model_even_for_clear_sample_labels(self):
        records = {
            'GSM1': {'title': ['Control'], 'characteristics_ch1': ['condition: Control']},
            'GSM2': {'title': ['Drug'], 'characteristics_ch1': ['condition: Drug']},
        }
        def metadata(gse, pace):
            return {'gse': gse, 'title': gse, 'sample_count': 2, 'contain_cell_lines': False}, [], '', records

        screen = Mock()
        screen.classify_relevance.return_value = {'decision': 'include', 'reason': 'Eligible'}
        classifier = Mock(provenance=[])
        classifier.classify_with_samples.return_value = (
            {'condition_status': 'resolved', 'conditions': '["Control", "Drug"]', 'n_of_conditions': 2,
             'study_category': 'Treatments', 'contain_treatment': True,
             **mock_assignments('GSM1', 'GSM2')},
            {'GSM1': 'Control', 'GSM2': 'Drug'})
        with (
            patch.object(app.supabase_catalog, 'preview_inputs', return_value=(set(), {})),
            patch.object(geo, 'search_accessions', side_effect=lambda query: iter(['GSE11'])),
            patch.object(relevance, 'fetch_candidate_metadata', side_effect=metadata),
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=screen),
            patch.object(geo, 'make_condition_classifier', return_value=classifier) as create,
        ):
            test = self.make_app()
            test.button(key='run_search').click().run()
            create.assert_not_called()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            self.assertFalse(any(t.key == 'review_full_annotation' for t in test.toggle))
            self.assertNotIn('prepare_catalog_preview', [button.key for button in test.button])
            self.assertFalse(test.exception or test.error)
            create.assert_called_once_with('review')
            classifier.classify_with_samples.assert_called_once()
            state = test.session_state[app.RELEVANCE_RESULT_KEY]
            preview = state['catalog_preview']
            self.assertEqual(preview['grouping']['GSE11']['source'], 'full')
            self.assertEqual(preview['intervention_version'], app.interventions.MODEL_VERSION)
            _, saved = app.runs.replay(test.session_state['checkpoint_bytes'])
            self.assertFalse(app.runs.RUNS.exists())
            self.assertEqual(saved['catalog_preview']['grouping'], preview['grouping'])
            self.assertEqual(saved['review_attempts'], state['review_attempts'])
            self.assertFalse(any('How groups were assigned' in e.label for e in test.expander))
            self.assertFalse(any('Review corrections' in e.label for e in test.expander))
            self.assertEqual(test.dataframe[-2].value['study_category'].tolist(), ['Treatments'])
            self.assertEqual(test.dataframe[-2].value['multiple_specimen_types'].tolist(), ['Unresolved'])
            self.assertNotIn('sample_types', test.dataframe[-2].value.columns)
            self.assertEqual(test.dataframe[-1].value['specimen_type'].tolist(), ['Unresolved', 'Unresolved'])
            self.assertEqual(test.dataframe[-1].value['condition'].tolist(), ['Control', 'Drug'])

            # Extending discovery must leave a prepared draft available without re-annotation.
            with (patch.object(geo, 'search_accessions', return_value=iter(['GSE12'])),
                  patch.object(app, 'discovery_geo_records', return_value=(
                      '^SERIES = GSE12', {'GSM3': {'title': ['Control']}}))):
                test.switch_page("app.py").run()
                test.text_input(key='study_accession').set_value('GSE12')
                test.button(key='add_study').click().run()
            self.assertFalse(test.exception or test.error)
            search, extended = app.runs.replay(test.session_state['checkpoint_bytes'])
            self.assertEqual(search['candidates'], ['GSE11', 'GSE12'])
            self.assertEqual(extended['catalog_preview'], saved['catalog_preview'])
            test.switch_page("app/screening_results.py").run()
            self.assertEqual(test.dataframe[-1].value['condition'].tolist(), ['Control', 'Drug'])
            screen.classify_relevance.assert_called_once()
            classifier.classify_with_samples.assert_called_once()

    def test_catalog_preview_annotates_included_studies_and_preserves_sample_memberships(self):
        candidates = ['GSE10', 'GSE11', 'GSE12', 'GSE13']
        records = {
            'GSE10': {'GSM20': {'title': ['Public GEO title'], 'library_strategy': ['RNA-Seq']}},
            'GSE11': {'GSM20': {'title': ['Public GEO title']}, 'GSM21': {'title': ['New sample']}},
            'GSE12': {'GSM22': {'title': ['Excluded sample']}},
            'GSE13': {'GSM20': {'title': ['Public GEO title']}, 'GSM23': {'title': ['Coded sample']}},
        }

        def metadata(gse, pace):
            return {'gse': gse, 'title': gse, 'sample_count': len(records[gse]), 'contain_cell_lines': False}, [], '', records[gse]

        screening = Mock()
        screening.classify_relevance.side_effect = lambda study, samples, **kwargs: {
            'decision': 'exclude' if study['gse'] == 'GSE12' else 'include', 'reason': 'Screened',
        }
        annotation = Mock()
        base = {
            'same_condition': False, 'conditions': '["Tumor", "Normal"]', 'n_of_conditions': 2, 'sample_types': 'biospecimen',
            'condition_status': 'resolved', 'condition_review_reason': '',
            'seq_type': 'Bulk RNA-seq', 'contain_treatment': False, 'treatment_type': 'not_reported',
            'technical_replicates': 'F', 'biological_replicates': 'T', 'study_category': 'Molecular Genetics; Treatments',
            'replicate_details': {
                'technical_replicates': {'present': 'absent', 'evidence': [
                    {'gsm': '', 'field': 'overall_design', 'quote': 'No technical replicates.'}]},
                'biological_replicates': {'present': 'confirmed', 'evidence': [
                    {'gsm': '', 'field': 'overall_design', 'quote': 'Independent cultures.'}]},
            },
            'annotation_evidence': [
                {'annotation': 'technical_replicates', 'value': {'present': 'absent'}, 'assigned_gsms': [],
                 'citations': [{'source': 'GEO series', 'gsm': '', 'field': 'overall_design',
                                'quote': 'No technical replicates.'}]},
                {'annotation': 'biological_pooling', 'value': {}, 'assigned_gsms': [], 'citations': []},
            ],
        }
        def annotate(study, samples):
            resolved = {**base, **mock_assignments(*(s['gsm'] for s in samples))}
            if study['gse'] == 'GSE13':
                return {**resolved, 'conditions': '', 'n_of_conditions': None, 'condition_status': 'review',
                        'condition_review_reason': 'Study-design groups could not be matched to GSM metadata: Treatment'}, {}
            if study['gse'] == 'GSE10':
                return {**resolved, 'conditions': '["Tumor"]', 'n_of_conditions': 1, 'same_condition': True}, {'GSM20': 'Tumor'}
            return resolved, {'GSM20': 'Normal', 'GSM21': 'Tumor'}
        annotation.classify_with_samples.side_effect = annotate

        existing_sample = dict.fromkeys(app.supabase_catalog.SAMPLE_FIELDS, '')
        existing_sample.update(gsm='GSM20', gse_ids='["GSE9"]', title='Curated title',
                               sample_class='crc_tumor', cohort_group='colorectal_cancer')
        with (
            patch.object(app.supabase_catalog, 'preview_inputs', return_value=(set(), {'GSM20': existing_sample})) as inputs,
            patch.object(geo, 'search_accessions', side_effect=lambda query: iter(candidates)),
            patch.object(relevance, 'fetch_candidate_metadata', side_effect=metadata) as fetch,
            patch.object(relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=screening),
            patch.object(geo, 'make_condition_classifier', return_value=annotation) as create_classifier,
        ):
            test = self.make_app()
            test.button(key='run_search').click().run()
            create_classifier.assert_not_called()
            inputs.assert_not_called()
            test.button(key='check_crc_relevance').click().run()
            test.switch_page("app/screening_results.py")
            count_checks = self.count_checker.call_count
            self.assertFalse(test.exception)
            self.assertFalse(test.error)
            self.assertTrue(any('**Screening time**' in element.value for element in test.markdown))
            self.assertFalse(any('Review preparation time' in element.value for element in test.markdown))
            self.assertFalse(any(e.label.startswith(('Review preparation time breakdown', 'Review timing history',
                                                     'How groups were assigned')) for e in test.expander))
            self.assertFalse(any('Download review timings' in b.label for b in test.get('download_button')))
            create_classifier.assert_called_once_with('review')
            inputs.assert_called_once_with(('GSE10', 'GSE11', 'GSE13'), {'GSM20', 'GSM21', 'GSM23'})
            self.assertEqual(fetch.call_count, len(candidates))
            public_metadata = {call.args[0]['gse']: call.args[1] for call in annotation.classify_with_samples.call_args_list}
            self.assertEqual(set(public_metadata), {'GSE10', 'GSE11', 'GSE13'})
            self.assertEqual(test.dataframe[-3].value['GEO accession'].tolist(), ['GSE13'])
            self.assertEqual(test.dataframe[-3].value['Status'].tolist(), ['review'])
            self.assertIn('could not be matched', test.dataframe[-3].value['Reason'].iloc[0])
            self.assertTrue(any('conditions for all samples' in warning.value for warning in test.warning))
            self.assertEqual(public_metadata['GSE10'][0]['title'], 'Public GEO title')
            study_rows = test.dataframe[-2].value
            self.assertEqual(study_rows['gse'].tolist(), ['GSE10', 'GSE11'])
            self.assertEqual(study_rows['conditions'].tolist(), ['Tumor', 'Tumor · Normal'])
            self.assertEqual(study_rows['n_of_factors'].tolist(), [0, 1])
            draft = test.session_state[app.RELEVANCE_RESULT_KEY]['catalog_preview']
            self.assertEqual([json.loads(r['conditions']) for r in draft['studies']], [['Tumor'], ['Tumor', 'Normal']])
            self.assertNotIn('sample_condition', study_rows.columns)
            self.assertNotIn('comparisons', study_rows.columns)
            self.assertEqual(study_rows['treatment_status'].tolist(), ['Not reported', 'Not reported'])
            self.assertEqual(study_rows['treatment_type'].tolist(), ['', ''])
            self.assertNotIn('contain_treatment', study_rows.columns)
            for frame in (study_rows, test.dataframe[-1].value):
                self.assertTrue({'intervention_type', 'intervention_method', 'intervention_target',
                                 'treatment_status', 'treatment_type'} <= set(frame.columns))
            self.assertNotIn('biological_condition', study_rows.columns)
            self.assertEqual(study_rows['technical_replicates'].tolist(), ['No', 'No'])
            self.assertEqual(study_rows['biological_replicates'].tolist(), ['Yes', 'Yes'])
            self.assertEqual(study_rows['samples_per_group'].tolist(), ['1', '1, 1'])
            self.assertEqual(study_rows['study_category'].tolist(), ['Molecular Genetics; Treatments'] * 2)
            self.assertEqual(study_rows['count_evidence'].tolist(), ['NCBI', 'NCBI'])
            self.assertNotIn('count_status', study_rows.columns)
            self.assertNotIn('count_terms', study_rows.columns)
            self.assertEqual(self.count_checker.call_count, count_checks)
            sample_rows = test.dataframe[-1].value.set_index('gsm')
            self.assertEqual(sample_rows.loc['GSM21', 'condition'], 'Tumor')
            self.assertEqual(json.loads(sample_rows.loc['GSM20', 'condition']), {'GSE10': 'Tumor', 'GSE11': 'Normal'})
            self.assertEqual(set(sample_rows.index), {'GSM20', 'GSM21'})
            self.assertEqual(json.loads(sample_rows.loc['GSM20', 'gse_ids']), ['GSE10', 'GSE11', 'GSE9'])
            self.assertEqual(sample_rows.loc['GSM20', 'title'], 'Curated title')
            self.assertEqual(sample_rows.loc['GSM20', 'sample_class'], 'crc_tumor')
            self.assertEqual(sample_rows.loc['GSM21', 'cohort_group'], 'unresolved')
            self.assertNotIn('annotation_evidence', study_rows.columns)
            test.selectbox(key='annotation_evidence_gse').set_value('GSE13').run()
            self.assertFalse(test.exception)
            evidence = next(frame.value for frame in test.dataframe if 'Cited record' in frame.value.columns)
            self.assertEqual(evidence['Cited record'].tolist(), ['GSE13', ''])
            self.assertEqual(evidence['Source'].tolist(), ['GEO series', 'No citation'])
            self.assertEqual(evidence['Quotation'].tolist(), ['No technical replicates.', ''])
            self.assertEqual(annotation.classify_with_samples.call_count, 3)
            annotation.investigate_hold.assert_not_called()
            annotation.investigate_hold.return_value = 'Published source for manual checking'
            test.button(key='research_condition_GSE13').click().run()
            annotation.investigate_hold.assert_called_once()
            self.assertTrue(any('Published source' in item.value for item in test.text))
            self.assertEqual(draft['unresolved'], ['GSE13'])
            test.button(key='exclude_condition_GSE13').click().run()
            self.assertTrue(test.button(key='research_condition_GSE13').disabled)
            draft = test.session_state[app.RELEVANCE_RESULT_KEY]['catalog_preview']
            self.assertEqual(draft['unresolved'], [])
            self.assertEqual(draft['condition_reviews'][0]['Status'], 'excluded')
            self.assertFalse(app.runs.RUNS.exists())
            downloaded = app.runs.RUNS.parent / 'manual-download.zip'
            downloaded.write_bytes(test.session_state["checkpoint_bytes"])
            with patch.dict(os.environ, SIFTGEO_RESUME=str(downloaded)):
                reopened = self.make_app()
                reopened.switch_page("app/screening_results.py").run()
                self.assertFalse(app.runs.RUNS.exists())
                self.assertFalse(reopened.error)
                restored = reopened.session_state[app.RELEVANCE_RESULT_KEY]
                self.assertEqual(restored["catalog_preview"]["condition_decisions"],draft["condition_decisions"])
                self.assertEqual(restored["history"][-1]["stage"], "conditions")
                self.assertEqual(reopened.dataframe[-2].value["gse"].tolist(), ["GSE10","GSE11"])
                self.assertEqual(fetch.call_count,len(candidates))
                self.assertEqual(self.count_checker.call_count,count_checks)
                inputs.assert_called_once()
            self.assertEqual([row['gse'] for row in draft['studies']], ['GSE10', 'GSE11'])
            test.button(key='reset_condition_GSE13').click().run()
            self.assertFalse(test.session_state[app.RELEVANCE_RESULT_KEY]['catalog_preview']['condition_decisions'])
            test.toggle(key='clarify_conditions_GSE13').set_value(True).run()
            submit = 'FormSubmitter:condition_form_GSE13_review-Apply clarification'
            test.button(key=submit).click().run()
            self.assertTrue(any('Cite the source' in error.value for error in test.error))
            test.text_area(key='condition_source_GSE13_review').set_value('Supplementary table 1 defines both groups.')
            test.button(key=submit).click().run()
            self.assertTrue(any('condition for every sample' in error.value for error in test.error))
            mapping = [{'GSM': 'GSM20', 'Condition': 'Primary tumor'}, {'GSM': 'GSM23', 'Condition': 'Adjacent tissue'}]
            with patch.object(app.st, 'data_editor', return_value=mapping):
                test.button(key=submit).click().run()
            self.assertFalse(test.exception)
            draft = test.session_state[app.RELEVANCE_RESULT_KEY]['catalog_preview']
            self.assertEqual(draft['condition_reviews'][0]['Status'], 'clarified')
            self.assertEqual(draft['annotations']['GSE13']['condition_status'], 'review')
            self.assertEqual(draft['studies'][-1]['n_of_conditions'], 2)
            self.assertEqual(draft['studies'][-1]['n_of_factors'], 1)
            self.assertEqual(json.loads(draft['studies'][-1]['samples_per_group']), [1, 1])
            self.assertIsNone(draft['annotations']['GSE13']['n_of_factors'])
            self.assertEqual(json.loads(draft['studies'][-1]['conditions']), ['Primary tumor', 'Adjacent tissue'])
            samples = {row['gsm']: json.loads(row['gse_ids']) for row in draft['samples']}
            self.assertIn('GSE13', samples['GSM20'])
            self.assertEqual(samples['GSM23'], ['GSE13'])
            self.assertEqual(next(row['condition'] for row in draft['samples'] if row['gsm'] == 'GSM23'), 'Adjacent tissue')
            test.button(key='reset_condition_GSE13').click().run()
            draft = test.session_state[app.RELEVANCE_RESULT_KEY]['catalog_preview']
            self.assertEqual(draft['unresolved'], ['GSE13'])
            samples = {row['gsm']: json.loads(row['gse_ids']) for row in draft['samples']}
            self.assertEqual(samples['GSM20'], ['GSE10', 'GSE11', 'GSE9'])
            self.assertNotIn('GSM23', samples)
            self.assertEqual(annotation.classify_with_samples.call_count, 3)
            test.switch_page("app.py").run()
            test.button(key='run_search').click().run()
            self.assertFalse(any(button.key == 'prepare_catalog_preview' for button in test.button))

    def test_knowledge_map_resolves_valid_strategies_and_combines_sources(self):
        recommendations = app.load_strategy_recommendations()
        self.assertTrue(all(values <= set(app.NATIVE_STRATEGIES) for values in recommendations.values()))
        self.assertIn("RNA-Seq", recommendations["TRANSCRIPTOMIC"])
        self.assertIn("RNA-Seq", recommendations["TRANSCRIPTOMIC SINGLE CELL"])
        self.assertIn("scRNA-seq", recommendations["TRANSCRIPTOMIC SINGLE CELL"])
        self.assertNotIn("ATAC-seq", recommendations["TRANSCRIPTOMIC"])
        self.assertIn("scATAC-seq", recommendations["GENOMIC SINGLE CELL"])
        self.assertEqual(app.recommended_strategies(["TRANSCRIPTOMIC", "GENOMIC"], recommendations),
                         recommendations["TRANSCRIPTOMIC"] | recommendations["GENOMIC"])
        self.assertIsNone(app.recommended_strategies([], recommendations))
        self.assertIsNone(app.recommended_strategies(["TRANSCRIPTOMIC", "OTHER"], recommendations))

    def test_source_selection_narrows_exact_strategies_and_show_all_restores_them(self):
        test = self.make_app()
        test.multiselect(key="search_library_source").set_value(["TRANSCRIPTOMIC SINGLE CELL"]).run()
        self.assertFalse(test.exception)
        self.assertEqual(set(test.multiselect(key=app.STRATEGY_KEY).options),
                         app.load_strategy_recommendations()["TRANSCRIPTOMIC SINGLE CELL"])
        # Recommendations do not automatically add a library-strategy filter.
        self.assertEqual(yaml.safe_load(test.get("code")[1].value)["library_strategy"], [])
        test.checkbox(key=app.SHOW_ALL_STRATEGIES_KEY).check().run()
        self.assertEqual(len(test.multiselect(key=app.STRATEGY_KEY).options), 48)
        self.assertEqual(yaml.safe_load(test.get("code")[1].value)["library_strategy"], [])
        test.checkbox(key=app.SHOW_ALL_STRATEGIES_KEY).uncheck().run()
        test.multiselect(key="search_library_source").set_value(["TRANSCRIPTOMIC", "GENOMIC"]).run()
        self.assertEqual(set(test.multiselect(key=app.STRATEGY_KEY).options),
                         app.recommended_strategies(["TRANSCRIPTOMIC", "GENOMIC"], app.load_strategy_recommendations()))
        test.multiselect(key="search_library_source").set_value(["TRANSCRIPTOMIC", "OTHER"]).run()
        self.assertEqual(len(test.multiselect(key=app.STRATEGY_KEY).options), 48)
        test.button(key="reset_search").click().run()
        self.assertFalse(test.exception)
        self.assertNotIn(app.SHOW_ALL_STRATEGIES_KEY, [box.key for box in test.checkbox])
        self.assertEqual(test.multiselect(key="search_library_source").value, app.widget_defaults()["search_library_source"])

    def test_exact_strategy_is_retained_across_source_changes(self):
        test = self.make_app()
        test.multiselect(key="search_library_source").set_value(["TRANSCRIPTOMIC SINGLE CELL"]).run()
        test.multiselect(key=app.STRATEGY_KEY).set_value(["scRNA-seq"]).run()
        initial = yaml.safe_load(test.get("code")[1].value)
        self.assertEqual(initial["library_strategy"], ["scRNA-seq"])
        test.multiselect(key="search_library_source").set_value(["GENOMIC"]).run()
        self.assertFalse(test.exception)
        self.assertEqual(test.multiselect(key=app.STRATEGY_KEY).value, ["scRNA-seq"])
        self.assertIn("scRNA-seq", test.multiselect(key=app.STRATEGY_KEY).options)
        self.assertTrue(any("Existing selections outside the recommendations" in warning.value for warning in test.warning))
        self.assertEqual(yaml.safe_load(test.get("code")[1].value)["library_strategy"], initial["library_strategy"])
        test.multiselect(key=app.STRATEGY_KEY).set_value([]).run()
        self.assertNotIn("scRNA-seq", test.multiselect(key=app.STRATEGY_KEY).options)


if __name__ == "__main__":
    unittest.main()
