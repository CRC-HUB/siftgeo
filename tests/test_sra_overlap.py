"""Offline regression tests for the shared metadata cache and read-overlap review."""

import csv
from contextlib import contextmanager
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock, patch

from streamlit.testing.v1 import AppTest

from app import main as app
import fetch_geo_data as geo
import sra_overlap as sra


def run(accession, experiment, read_hash, **fields):
    return {**dict.fromkeys(sra.RUN_FIELDS, ''), 'Run': accession, 'Experiment': experiment,
            'ReadHash': read_hash, **fields}


def runinfo_csv(runs):
    output = StringIO()
    writer = csv.DictWriter(output, fieldnames=sra.RUN_FIELDS)
    writer.writeheader()
    writer.writerows(runs)
    return output.getvalue()


def study(gsm, runs, status='verified'):
    return {'records': {gsm: {'sra': {'status': status, 'runs': runs, 'reason': ''}}}}


def geo_metadata(gse, *, relation=True):
    number = int(gse[3:])
    gsm = f'GSM{number}'
    series = (f'^SERIES = {gse}\n!Series_geo_accession = {gse}\n!Series_title = Colorectal tumors\n'
              '!Series_summary = Human tissue study\n!Series_overall_design = Paired biopsies\n'
              '!Series_type = Expression profiling by high throughput sequencing\n'
              f'!Series_sample_id = {gsm}\n!Series_sample_organism = Homo sapiens\n'
              '!Series_sample_taxid = 9606\n!Series_status = Public\n'
              '!Series_supplementary_file_1 = https://example.invalid/counts.tsv\n'
              '!Series_contact_name = Removed from cache\n')
    records = {gsm: {'title': ['Tumor biopsy'], 'library_source': ['TRANSCRIPTOMIC'],
                     'library_strategy': ['RNA-Seq'], 'relation': [f'SRA: SRX{number}'] if relation else []}}
    return series, records


class RunInfoTests(unittest.TestCase):
    def test_batching_maps_every_experiment_run_and_reuses_duplicate_uids(self):
        requested = {f'SRX{i}' for i in range(1, 102)} | {'SRR1', 'SRX999'}
        rows = [run('SRR1', 'SRX1', 'abc', BioSample='SAMN1', RunHash='run1', LibraryStrategy='RNA-Seq'),
                run('SRR2', 'SRX1', 'def', RunHash='run2', LibraryLayout='PAIRED'),
                run('ERR3', 'ERX3', 'unrelated')]

        def request(endpoint, params, read, **kwargs):
            self.assertEqual(params['db'], 'sra')
            if endpoint == 'esearch':
                self.assertTrue(kwargs['post'])
                self.assertLessEqual(len(params['term'].split(' OR ')), sra.SEARCH_BATCH_SIZE)
                return {'esearchresult': {'count': '1', 'idlist': ['7']}}
            self.assertEqual(endpoint, 'efetch')
            self.assertFalse(kwargs.get('post', False))
            self.assertEqual(params['id'], '7')
            self.assertEqual(params['rettype'], 'runinfo')
            return runinfo_csv(rows)

        with patch.object(geo, 'request_entrez', side_effect=request) as transport:
            lookup = sra.lookup_runinfo(requested, Mock())
        expected_searches = (len(requested) + sra.SEARCH_BATCH_SIZE - 1) // sra.SEARCH_BATCH_SIZE
        self.assertEqual([call.args[0] for call in transport.call_args_list], ['esearch'] * expected_searches + ['efetch'])
        self.assertEqual([r['Run'] for r in lookup['SRX1']['runs']], ['SRR1', 'SRR2'])
        self.assertEqual([r['Run'] for r in lookup['SRR1']['runs']], ['SRR1'])
        self.assertEqual(lookup['SRX999']['runs'], [])
        self.assertTrue(lookup['SRX999']['reason'])
        self.assertEqual(set(lookup['SRX1']['runs'][0]), set(sra.RUN_FIELDS))
        self.assertEqual(lookup['SRX1']['runs'][0]['BioSample'], 'SAMN1')

    def test_failed_fetch_and_missing_hash_never_become_verified(self):
        with patch.object(sra, 'search_uids', return_value=['1']), \
             patch.object(geo, 'request_entrez', side_effect=OSError('unavailable')):
            lookup = sra.lookup_runinfo({'SRX1'}, Mock())
        self.assertEqual(sra.sample_run_metadata({'SRX1'}, lookup)['status'], 'unverified')
        lookup = {'SRX1': {'runs': [run('SRR1', 'SRX1', 'N/A')], 'reason': ''}}
        self.assertEqual(sra.sample_run_metadata({'SRX1'}, lookup)['status'], 'unverified')
        self.assertEqual(sra.linked_accessions({'relation': ['BioSample: SAMN1']}), set())
        self.assertEqual(sra.sample_run_metadata(set(), {})['status'], 'unverified')

    def test_failed_runinfo_batch_does_not_invalidate_unrelated_successful_batch(self):
        links = [f'SRX{i}' for i in range(100, 140)]
        first, second = links[:20], links[20:]
        first_uids = [str(i) for i in range(1000, 1020)]
        second_uids = [str(i) for i in range(2000, 2020)]

        def request(endpoint, params, read, **kwargs):
            self.assertEqual(endpoint, 'efetch')
            if params['id'].startswith('1000'):
                raise OSError('temporary failure')
            return runinfo_csv([run(f'SRR{i}', f'SRX{i}', f'hash{i}') for i in range(120, 140)])

        with patch.object(sra, 'search_uids', side_effect=[first_uids, second_uids]), \
             patch.object(geo, 'request_entrez', side_effect=request):
            result = sra.lookup_runinfo(links, Mock())
        self.assertTrue(all(result[link]['reason'] for link in first))
        self.assertTrue(all(not result[link]['reason'] and result[link]['runs'] for link in second))

    def test_search_pages_are_complete_before_fetching(self):
        ids = [str(i) for i in range(1, 104)]

        def request(endpoint, params, read, **kwargs):
            start = params['retstart']
            return {'esearchresult': {'count': str(len(ids)), 'idlist': ids[start:start + params['retmax']]}}

        with patch.object(geo, 'request_entrez', side_effect=request) as transport:
            self.assertEqual(sra.search_uids(['SRX1'], Mock()), ids)
        self.assertEqual([c.args[1]['retstart'] for c in transport.call_args_list], list(range(0, len(ids), sra.FETCH_BATCH_SIZE)))

    def test_shared_gsm_and_experiment_are_looked_up_only_once(self):
        a = {'relation': ['SRA: SRX1', 'SRA: SRR1']}
        b = {'relation': ['SRA: SRX1']}
        studies = {'GSE1': {'records': {'GSM1': a}}, 'GSE2': {'records': {'GSM1': b}}}
        rows = [run('SRR1', 'SRX1', 'abc'), run('SRR2', 'SRX1', 'def')]
        response = {'SRX1': {'runs': rows, 'reason': ''}, 'SRR1': {'runs': rows[:1], 'reason': ''}}
        cache = {}
        with patch.object(sra, 'lookup_runinfo', return_value=response) as lookup:
            sra.enrich_candidate_records(studies, Mock(), cache)
            sra.enrich_candidate_records(studies, Mock(), cache)
        lookup.assert_called_once()
        self.assertEqual(lookup.call_args.args[0], {'SRX1', 'SRR1'})
        self.assertEqual(a['sra']['runs'], rows)
        self.assertEqual(b['sra']['runs'], rows)
        self.assertEqual(a['sra']['status'], 'verified')
        # When a later study is recovered, an already retrieved experiment can
        # resolve a direct run link without another request.
        c = {'relation': ['SRA: SRR2']}
        studies['GSE3'] = {'records': {'GSM2': c}}
        with patch.object(sra, 'lookup_runinfo') as lookup:
            sra.enrich_candidate_records(studies, Mock(), cache)
        lookup.assert_not_called()
        self.assertEqual(c['sra']['runs'], rows[1:])

    def test_overlap_statuses_and_memberships(self):
        a = study('GSM1', [run('SRR1', 'SRX1', 'abc'), run('SRR2', 'SRX1', 'def')])
        b = study('GSM2', [run('SRR3', 'SRX2', 'ABC'), run('SRR4', 'SRX2', 'def')])
        c = study('GSM3', [run('SRR5', 'SRX3', 'abc'), run('SRR6', 'SRX3', 'xyz')])
        atlas = {'GSE4': study('GSM4', [run('SRR7', 'SRX4', 'abc'), run('SRR8', 'SRX4', '')], 'unverified')}
        result = sra.compare_candidates({'GSE1': a, 'GSE2': b, 'GSE3': c}, atlas)
        pairs = {(r['gse'], r['matching_gse']): r for r in result['pairs']}
        self.assertEqual(pairs[('GSE1', 'GSE2')]['status'], 'Complete overlap')
        self.assertEqual(pairs[('GSE1', 'GSE3')]['status'], 'Partial overlap')
        self.assertEqual(pairs[('GSE1', 'GSE3')]['shared_hashes'], 1)
        self.assertEqual(pairs[('GSE1', 'GSE3')]['left_matching_runs'], 1)
        self.assertEqual(pairs[('GSE1', 'GSE4')]['status'], 'Unverified')
        self.assertEqual(pairs[('GSE1', 'GSE4')]['matches'][0]['right'], [('GSM4', 'SRR7')])
        self.assertEqual(pairs[('GSE1', 'GSE4')]['matches'][0]['left'], [('GSM1', 'SRR1')])
        self.assertNotIn(('GSE1', 'GSE1'), pairs)
        no = study('GSM9', [run('SRR9', 'SRX9', 'different')])
        result = sra.compare_candidates({'GSE1': a, 'GSE9': no}, None)
        self.assertEqual(app.read_overlap_counts(result, 2), (0, None))
        statuses = {(r['gse'], r['scope']): r['status'] for r in result['summaries']}
        self.assertEqual(statuses[('GSE1', 'New studies')], 'No detected overlap')
        self.assertEqual(statuses[('GSE1', 'CRC Atlas')], 'Unverified')
        result = sra.compare_candidates({'GSE1': a, 'GSE4': atlas['GSE4'], 'GSE9': no}, {})
        self.assertEqual(next(r['status'] for r in result['summaries']
                              if r['gse'] == 'GSE9' and r['scope'] == 'New studies'), 'Unverified')


class MetadataCacheTests(unittest.TestCase):
    def setUp(self):
        folder = self.enterContext(TemporaryDirectory())
        self.enterContext(patch.object(app.runs, "RUNS", Path(folder)))

    def test_all_fifty_filtered_candidates_are_retained_and_screened_without_refetch(self):
        accessions = [f'GSE{i}' for i in range(1, 51)]
        classifier = Mock()
        classifier.classify_relevance.return_value = {'decision': 'include', 'reason': 'CRC study'}

        def run_lookup(links, pace):
            return {link: {'runs': [run(f'SRR{link[3:]}', link, 'shared')], 'reason': ''}
                    for link in links}

        with (patch.object(app.supabase_catalog, 'saved_studies', return_value=set()),
              patch.object(app.supabase_catalog, 'read_overlap_catalog', return_value=None) as atlas,
              patch.object(geo, 'search_accessions', return_value=iter(accessions)),
              patch.object(geo, 'fetch_series_and_samples', side_effect=lambda gse, pace: geo_metadata(gse)) as fetch,
              patch.object(sra, 'lookup_runinfo', side_effect=run_lookup) as lookup,
              patch.object(app.st, 'session_state', {}), patch.object(app.st, 'progress'),
              patch.object(app, 'screen_raw_counts', return_value={'raw_counts': 'Available', 'count_status': 'raw_counts_reported',
                                                                  'count_terms': 'RAW', 'count_evidence': 'test'})):
            result = app.discover_candidates('query', limit=50, library_sources=('TRANSCRIPTOMIC',))
            self.assertEqual(list(result['metadata']), accessions)
            self.assertEqual(fetch.call_count, 50)
            lookup.assert_not_called()
            atlas.assert_not_called()
            self.assertNotIn('Series_contact_name', result['metadata']['GSE1']['series'])
            self.assertIn('Series_supplementary_file_1', result['metadata']['GSE1']['series'])
            self.assertNotIn('sra', result['metadata']['GSE1']['records']['GSM1'])
            state = {'rows': {}, 'metadata': {}}
            app.screen_relevance_candidates(accessions, classifier, state, discovery=result,
                                            library_sources=('TRANSCRIPTOMIC',))
            self.assertEqual(fetch.call_count, 50)
            lookup.assert_called_once()
            self.assertEqual(len(lookup.call_args.args[0]), 50)
            self.assertEqual(result['metadata']['GSE1']['records']['GSM1']['sra']['runs'][0]['Run'], 'SRR1')
            atlas.assert_called_once()
            self.assertEqual(set(state['rows']), set(accessions))
            self.assertTrue(all(row['decision'] == 'include' for row in state['rows'].values()))
            self.assertEqual(len(result['read_overlap']['pairs']), 50 * 49 // 2)

    def test_unfiltered_candidates_are_cached_and_metadata_errors_are_unverified(self):
        def fetch(gse, pace):
            if gse == 'GSE2':
                raise OSError('metadata unavailable')
            return geo_metadata(gse, relation=False)

        with (patch.object(app.supabase_catalog, 'saved_studies', return_value=set()),
              patch.object(app.supabase_catalog, 'read_overlap_catalog', return_value=None),
              patch.object(geo, 'search_accessions', return_value=iter(['GSE1', 'GSE2'])),
              patch.object(geo, 'fetch_series_and_samples', side_effect=fetch)):
            result = app.discover_candidates('query', limit=2)
            self.assertNotIn('read_overlap', result)
            app.workflow.finish_retrieval(result, {}, geo=geo, atlas=None, read_records=fetch,
                                          cache=app.metadata_cache)
        self.assertEqual(result['candidates'], ['GSE1', 'GSE2'])
        self.assertIn('error', result['metadata']['GSE2'])
        self.assertEqual(result['metadata']['GSE1']['records']['GSM1']['sra']['status'], 'unverified')
        self.assertEqual(result['read_overlap']['candidate_verified'], 0)

    def test_cohort_reader_preserves_unindexed_samples_and_complete_rosters(self):
        connection = Mock()
        connection.execute.side_effect = [Mock(fetchone=Mock(return_value={'available': True})),
            Mock(fetchall=Mock(return_value=[{'gse': 'GSE1', 'sample_count': '2'}])),
            Mock(fetchall=Mock(return_value=[{'gsm': 'GSM1', 'gse_ids': ['GSE1'], 'status': 'verified',
                                             'reason': '', 'runs': [run('SRR1', 'SRX1', 'abc')]},
                                            {'gsm': 'GSM2', 'gse_ids': ['GSE1'], 'status': None,
                                             'reason': None, 'runs': None}]))]

        @contextmanager
        def reader():
            yield connection

        with patch.object(app.supabase_catalog, 'reader', reader):
            cohort = app.supabase_catalog.read_overlap_catalog()
        self.assertTrue(cohort['GSE1']['complete'])
        self.assertEqual(cohort['GSE1']['records']['GSM2']['sra']['status'], 'unverified')
        self.assertFalse(sra.study_profiles(cohort)['GSE1']['verified'])

    def test_search_displays_distinct_study_counts_without_overlap_tables_or_exclusions(self):
        def lookup(links, pace):
            return {link: {'runs': [run(f'SRR{link[3:]}', link, 'shared')] +
                                    ([run('SRR20', link, '')] if link == 'SRX2' else []), 'reason': ''}
                    for link in links}

        classifier = Mock()
        classifier.classify_relevance.return_value = {'decision': 'include', 'reason': 'CRC study'}
        cohort = {'GSE9': study('GSM9', [run('SRR9', 'SRX9', 'shared')]),
                  'GSE10': study('GSM10', [run('SRR10', 'SRX10', 'shared')])}
        with (TemporaryDirectory() as directory,
              patch.object(app.landing, 'hosted_counts', return_value={'studies': 2, 'samples': 2}),
              patch.object(app.supabase_catalog, 'saved_studies', return_value={'GSE9', 'GSE10'}),
              patch.object(app.supabase_catalog, 'read_overlap_catalog', return_value=cohort),
              patch.object(app.supabase_catalog, 'preview_inputs', return_value=(set(), {})),
              patch.object(geo, 'make_condition_classifier', return_value=Mock(
                  provenance=[], **{'classify_with_samples.side_effect': ValueError('No annotation fixture')})),
              patch.object(geo, 'search_accessions', return_value=iter(['GSE1', 'GSE2'])),
              patch.object(geo, 'fetch_series_and_samples', side_effect=lambda gse, pace: geo_metadata(gse)) as fetch,
              patch.object(sra, 'lookup_runinfo', side_effect=lookup) as run_lookup,
              patch.object(app.supp_file_checker, 'COUNT_CACHE_DIR', Path(directory)),
              patch.object(app.supp_file_checker, 'check_rna_seq',
                           return_value={'has_rna_seq_counts': True, 'source': 'ncbi_generated'}),
              patch.object(app.relevance.OpenAICRCRelevanceClassifier, 'from_env', return_value=classifier) as factory):
            test = AppTest.from_file(str(Path(__file__).resolve().parents[1] / "app.py"), default_timeout=25).run()
            test.number_input(key='search_limit').set_value(2).run()
            test.button(key='run_search').click().run()
            self.assertFalse(test.exception)
            self.assertFalse(test.error)
            result = test.session_state[app.DISCOVERY_RESULT_KEY]
            self.assertEqual(result['candidates'], ['GSE1', 'GSE2'])
            run_lookup.assert_not_called()
            self.assertNotIn('read_overlap', result)
            self.assertNotIn('finish_retrieval', [button.key for button in test.button])
            self.assertFalse({'Read overlap', 'Run record and reviewer'} & {e.label for e in test.expander})
            test.switch_page('app/screening_results.py').run()
            self.assertIn('Discovery details', [e.label for e in test.expander])
            self.assertNotIn('reviewer', [field.key for field in test.text_input])
            test.button(key='finish_retrieval').click().run()
            result = test.session_state[app.DISCOVERY_RESULT_KEY]
            self.assertEqual(result['overlap_scope'], 'all')
            self.assertEqual(len(result['read_overlap']['pairs']), 5)
            self.assertEqual(app.read_overlap_counts(result['read_overlap'], 2), (1, 2))
            metrics = {metric.label: metric.value for metric in test.metric}
            self.assertEqual(metrics['New studies with missing ReadHash'], '1')
            self.assertEqual(metrics['New studies overlapping CRC Atlas'], '2')
            test.switch_page('app.py').run()
            self.assertEqual(len(test.dataframe), 1)  # Discovery table only.
            factory.assert_not_called()
            test.button(key='check_crc_relevance').click().run()
            self.assertFalse(test.exception)
            state = test.session_state[app.RELEVANCE_RESULT_KEY]
            self.assertEqual({gse: row['decision'] for gse, row in state['rows'].items()},
                             {'GSE1': 'include', 'GSE2': 'include'})
            self.assertEqual(fetch.call_count, 2)
            run_lookup.assert_called_once()


if __name__ == '__main__':
    unittest.main()
