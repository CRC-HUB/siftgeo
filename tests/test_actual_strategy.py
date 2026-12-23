"""Validation and cache regression tests for independent sequencing-method assessment."""

import copy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock

from app import main as app  # noqa: F401 - configure legacy script imports
from siftgeo.execution import track_model_calls
import llm_crc_relevance as relevance


class ActualStrategyValidationTests(unittest.TestCase):
    def setUp(self):
        self.study = {'gse': 'GSE9000', 'sample_count': 2,
                      'geo_overall_design': 'Bulk RNA sequencing of both colorectal biopsies.'}
        self.samples = [{'gsm': f'GSM{number}', 'title': 'Colorectal tumor biopsy',
                         'library_strategy': 'RNA-Seq', 'description': 'Bulk RNA sequencing.'}
                        for number in (1, 2)]
        self.payload = relevance.prepare_payload(self.study, self.samples, library_strategies=['RNA-Seq'])
        self.result = {
            'decision': 'include', 'crc_samples_present': 'present',
            'healthy_colorectal_samples_present': 'absent', relevance.POLYP_FIELD: 'absent',
            relevance.LYNCH_FIELD: 'absent',
            'other_disease_cohorts_present': 'absent', 'other_cancer_cohorts_present': 'absent',
            'reason': 'Colorectal tumor biopsies.',
            'evidence': [{'gsm': 'GSM1', 'field': 'title', 'quote': 'Colorectal tumor biopsy', 'role': 'crc_cohort'}],
            'strategy_check': {'status': 'matched', 'gsm': 'GSM1'},
            'actual_strategy_check': {'status': 'matched', 'coverage': 'complete', 'strategies': ['RNA-Seq'],
                                      'reason': 'Bulk RNA sequencing of both biopsies.',
                                      'evidence': [{'strategy': 'RNA-Seq', 'gsm': '', 'field': 'overall_design',
                                                    'quote': 'Bulk RNA sequencing of both colorectal biopsies.'}]},
        }

    def test_sample_protocol_citation_requires_a_real_gsm_even_for_shared_fields(self):
        item = self.result['actual_strategy_check']['evidence'][0]
        item.update(field='description', quote='Bulk RNA sequencing.')
        with self.assertRaisesRegex(relevance.LLMClassificationError, 'requires a specific GSM'):
            relevance.validate_result(copy.deepcopy(self.result), self.payload)
        item['gsm'] = 'GSM2'
        self.assertEqual(relevance.validate_result(self.result, self.payload)['decision'], 'include')

    def test_independent_method_evidence_must_be_real_and_complete(self):
        self.assertEqual(relevance.apply_strategy_check(relevance.validate_result(copy.deepcopy(self.result), self.payload))['decision'], 'include')
        for changes in ({'quote': 'Made up evidence'}, {'gsm': 'GSM999'}, {'field': 'library_strategy', 'gsm': 'GSM1'}):
            with self.subTest(changes=changes):
                bad = copy.deepcopy(self.result)
                bad['actual_strategy_check']['evidence'][0].update(changes)
                with self.assertRaises(relevance.LLMClassificationError):
                    relevance.validate_result(bad, self.payload)
        bad = copy.deepcopy(self.result)
        bad['actual_strategy_check']['evidence'] = []
        with self.assertRaisesRegex(relevance.LLMClassificationError, 'independent methodological evidence'):
            relevance.validate_result(bad, self.payload)

    def test_partial_method_coverage_requires_review(self):
        result = copy.deepcopy(self.result)
        result['actual_strategy_check'].update(coverage='uncertain', status='uncertain', reason='One sample method is unclear.')
        checked = relevance.apply_strategy_check(relevance.validate_result(result, self.payload))
        self.assertEqual(checked['decision'], 'uncertain')
        result['actual_strategy_check']['status'] = 'matched'
        with self.assertRaisesRegex(relevance.LLMClassificationError, 'conflicts with the inferred strategies or coverage'):
            relevance.validate_result(result, self.payload)

    def test_luna_terminal_punctuation_does_not_invalidate_real_evidence(self):
        study = {**self.study, 'geo_overall_design': 'Bulk RNA sequencing of both colorectal biopsies, followed by analysis.'}
        result = copy.deepcopy(self.result)
        result['actual_strategy_check']['evidence'][0]['quote'] = 'Bulk RNA sequencing of both colorectal biopsies.'
        response = self.model_response(result)
        transport = Mock(return_value=response)
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'gpt-6-luna', folder, transport=transport)
            checked = classifier.classify_relevance(study, self.samples, library_strategies=['RNA-Seq'])
            self.assertEqual(checked['decision'], 'include')
            self.assertEqual(checked['actual_strategy_check']['evidence'][0]['quote'],
                             'Bulk RNA sequencing of both colorectal biopsies')
            transport.assert_called_once()
            self.assertFalse((Path(folder) / 'validation_failures').exists())

    def test_evidence_recovery_preserves_source_case_spacing_and_words(self):
        source = 'Bulk RNA\n sequencing of biopsies, followed by analysis.'
        self.assertEqual(relevance.source_evidence_quote(source, 'bulk RNA sequencing of biopsies.'),
                         'Bulk RNA\n sequencing of biopsies')
        for quote in ('Bulk RNA sequencing of organoids.', 'Bulk RNA, sequencing of biopsies.',
                      'Bulk RNA sequencing of biops.', '...', 'Bulk RNA sequencing followed by analysis.'):
            with self.subTest(quote=quote):
                self.assertIsNone(relevance.source_evidence_quote(source, quote))

    @staticmethod
    def model_response(result):
        return {'id': 'test-response', 'status': 'completed', 'usage': {'input_tokens': 10},
                'output': [{'type': 'message', 'content': [{'type': 'output_text', 'text': json.dumps(result)}]}]}

    def test_failed_evidence_is_logged_and_retried_once_then_cached(self):
        bad = copy.deepcopy(self.result)
        bad['actual_strategy_check']['evidence'][0]['quote'] = 'Invented method evidence.'
        transport = Mock(side_effect=[self.model_response(bad), self.model_response(self.result)])
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'gpt-6-luna', folder, transport=transport)
            first, repeat = {}, {}
            for metrics in (first, repeat):
                with track_model_calls(metrics):
                    self.assertEqual(classifier.classify_relevance(self.study, self.samples, library_strategies=['RNA-Seq'])['decision'], 'include')
            self.assertEqual(first['model_corrections'], 1)
            self.assertEqual(repeat, {'model_cache_hits': 1})
            self.assertEqual(transport.call_count, 2)
            retry = transport.call_args_list[1].args[0]
            self.assertIn('previous structured result failed validation', retry['instructions'])
            self.assertIn('Actual strategy evidence must quote', retry['instructions'])
            self.assertEqual(retry['input'], transport.call_args_list[0].args[0]['input'])
            logs = list((Path(folder) / 'validation_failures').glob('*.json'))
            self.assertEqual(len(logs), 1)
            diagnostic = json.loads(logs[0].read_text(encoding='utf-8'))
            self.assertEqual(diagnostic['attempt'], 1)
            self.assertEqual(diagnostic['model'], 'gpt-6-luna')
            self.assertEqual(diagnostic['raw_result'], bad)
            self.assertEqual(diagnostic['cited_source_fields'][0]['source_text'], self.payload['overall_design'])

    def test_invalid_retry_stays_unverified_and_never_enters_success_cache(self):
        bad = copy.deepcopy(self.result)
        bad['actual_strategy_check']['evidence'][0]['gsm'] = 'GSM999'
        transport = Mock(return_value=self.model_response(bad))
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'gpt-6-luna', folder, transport=transport)
            with self.assertRaises(relevance.CRCRelevanceValidationError):
                classifier.classify_relevance(self.study, self.samples, library_strategies=['RNA-Seq'])
            self.assertEqual(transport.call_count, 2)
            self.assertEqual(len(list((Path(folder) / 'validation_failures').glob('*.json'))), 2)
            self.assertEqual(list(Path(folder).glob('*.json')), [])

    def test_refusal_is_not_retried(self):
        response = {'status': 'completed', 'output': [{'type': 'message', 'content': [
            {'type': 'refusal', 'refusal': 'Unable to classify.'}]}]}
        transport = Mock(return_value=response)
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'gpt-6-luna', folder, transport=transport)
            with self.assertRaises(relevance.CRCRelevanceValidationError):
                classifier.classify_relevance(self.study, self.samples, library_strategies=['RNA-Seq'])
            transport.assert_called_once()
            self.assertEqual(len(list((Path(folder) / 'validation_failures').glob('*.json'))), 1)

    def test_any_nonmatching_reported_strategy_fails(self):
        payload = copy.deepcopy(self.payload)
        payload['samples'][1]['library_strategy'] = 'miRNA-Seq'
        with self.assertRaisesRegex(relevance.LLMClassificationError, 'disagrees with the reported GEO metadata'):
            relevance.validate_result(copy.deepcopy(self.result), payload)
        result = copy.deepcopy(self.result)
        result['strategy_check'] = {'status': 'mismatch', 'gsm': ''}
        self.assertEqual(relevance.apply_strategy_check(relevance.validate_result(result, payload))['decision'], 'exclude')

    def test_compact_method_inference_preserves_full_checks_and_reuses_validated_result(self):
        compact = copy.deepcopy(self.result)
        del compact['strategy_check'], compact['actual_strategy_check']['status']
        transport = Mock(return_value=self.model_response(compact))
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'gpt-6-luna', folder, transport=transport)
            for _ in range(2):
                result = classifier.classify_relevance(self.study, self.samples, library_strategies=['RNA-Seq'])
                attempts = result.pop('screening_attempts')
                self.assertEqual([item['stage'] for item in attempts], ['screen'])
                self.assertEqual(result, self.result)
            transport.assert_called_once()
            request = transport.call_args.args[0]
            self.assertEqual(request['reasoning'], {'effort': 'low'})
            properties = request['text']['format']['schema']['properties']
            self.assertNotIn('strategy_check', properties)
            self.assertNotIn('status', properties['actual_strategy_check']['properties'])
            self.assertIn('evidence', properties['actual_strategy_check']['required'])
            self.assertEqual(relevance.screening_options('another-model'), {})

    def test_compact_method_requires_real_evidence_and_checks_all_samples(self):
        compact = copy.deepcopy(self.result)
        del compact['strategy_check'], compact['actual_strategy_check']['status']
        schema = relevance.response_schema(relevance.STRATEGY_RESULT_SCHEMA)
        for invalid in (None, [], {}, {'actual_strategy_check': None}):
            with self.assertRaisesRegex(relevance.LLMClassificationError, 'schema'):
                relevance.expand_strategy_result(invalid, self.payload, schema)
        for value, status in [('ChIP-Seq', 'mismatch'), ('', 'uncertain')]:
            payload = copy.deepcopy(self.payload)
            payload['samples'][-1]['library_strategy'] = value
            full = relevance.expand_strategy_result(copy.deepcopy(compact), payload, schema)
            self.assertEqual(full['strategy_check'], {'status': status, 'gsm': ''})
            self.assertEqual(relevance.apply_strategy_check(relevance.validate_result(full, payload))['decision'],
                             'exclude' if status == 'mismatch' else 'uncertain')
        compact['actual_strategy_check']['evidence'][0]['quote'] = 'Fabricated'
        with self.assertRaisesRegex(relevance.LLMClassificationError, 'independent GEO'):
            relevance.validate_result(relevance.expand_strategy_result(compact, self.payload, schema), self.payload)

    def test_one_request_includes_method_fields_and_cached_result(self):
        response = {'status': 'completed', 'output': [{'type': 'message', 'content': [
            {'type': 'output_text', 'text': json.dumps(self.result)}]}]}
        transport = Mock(return_value=response)
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'test-model', folder, transport=transport)
            for _ in range(2):
                result = classifier.classify_relevance(self.study, self.samples, library_strategies=['RNA-Seq'])
                self.assertEqual(result['decision'], 'include')
            transport.assert_called_once()
            request = transport.call_args.args[0]
            self.assertIn('actual_strategy_check', request['text']['format']['schema']['properties'])
            wire = json.loads(request['input'])
            defaults = wire.get('sample_field_defaults', {})
            self.assertEqual(({**defaults, **wire['samples'][0]})['description'], 'Bulk RNA sequencing.')
            self.assertNotEqual(relevance.STRATEGY_PROMPT_VERSION, relevance.PROMPT_VERSION + '-strategy-v1')

    def test_no_strategy_filter_does_not_impose_a_new_restriction(self):
        payload = relevance.prepare_payload(self.study, self.samples)
        result = {key: value for key, value in self.result.items() if key not in ('strategy_check', 'actual_strategy_check')}
        self.assertNotIn('requested_library_strategies', payload)
        self.assertEqual(relevance.apply_strategy_check(relevance.validate_result(result, payload))['decision'], 'include')

    def cell_line_case(self, line='RKO'):
        study = {**self.study, 'title': 'Colorectal cancer cell models',
                 'geo_summary': 'Background work used unrelated HNSCC cells.',
                 'geo_overall_design': f'{line} RNA-seq libraries were prepared from treated and untreated cultures.'}
        samples = [
            {**s, 'title': f'{line} replicate {i}', 'characteristics': f'cell line: {line}',
             'source_name': line, 'description': 'RNA-seq of cell cultures',
             'library_source': 'transcriptomic', 'library_selection': 'cDNA', 'molecule': 'total RNA',
             'extract_protocol': 'Total RNA was isolated from pooled cells for RNA-seq.',
             'data_processing': 'Gene counts were obtained with featureCounts.'}
            for i, s in enumerate(self.samples)
        ]
        return study, samples

    def test_sample_design_agreement_ignores_summary_and_cites_each_gsm(self):
        study, samples = self.cell_line_case('HCT116')
        study['geo_overall_design'] = 'RNA-seq data for treated and untreated human CRC cells.'
        for sample in samples:
            sample['characteristics'] += '\ncell type: Human colorectal cancer cells'
            sample['extract_protocol'] = 'TRIzol reagent for extraction.\nRNAseq.'
            sample['molecule'] = 'polyA RNA'
        payload = relevance.prepare_payload(study, samples, library_strategies=['RNA-Seq'])
        self.assertNotIn('HNSCC', json.dumps(payload))
        self.assertEqual(payload, relevance.prepare_payload(
            {**study, 'geo_summary': 'Different background.'}, samples, library_strategies=['RNA-Seq']))
        transport = Mock(side_effect=AssertionError('unnecessary model call'))
        classifier = relevance.OpenAICRCRelevanceClassifier('', 'offline', transport=transport)
        result = classifier.classify_relevance(study, samples, library_strategies=['RNA-Seq'], check_raw_counts=True)
        self.assertEqual(result['decision'], 'include')
        self.assertEqual(result['screening_method'], 'sample_design_v1')
        self.assertEqual(result['actual_strategy_check']['status'], 'matched')
        self.assertEqual([item['gsm'] for item in result['evidence']], ['GSM1', 'GSM2', ''])
        self.assertEqual(result['evidence'][-1]['field'], 'overall_design')
        self.assertTrue(all(e['quote'] == 'cell line: HCT116' for e in result['evidence'][:-1]))
        transport.assert_not_called()

    def test_known_line_with_matched_rna_libraries_keeps_independent_strategy_checks(self):
        study, samples = self.cell_line_case()
        study['geo_overall_design'] += ' RNA-seq libraries are matched to separate ribosome profiling samples.'
        samples[-1]['description'] = 'Matched RNA-seq for ribosome profiling'
        # With a second assay mentioned, a generic RNA-seq label is insufficient.
        payload = relevance.prepare_payload(study, samples, library_strategies=['RNA-Seq'])
        self.assertIsNone(relevance.verified_cell_line_result(payload))
        for sample in samples:
            sample['extract_protocol'] += ' Bulk RNA sequencing using a stranded RNA library kit.'
        payload = relevance.prepare_payload(study, samples, library_strategies=['RNA-Seq'])
        result = relevance.verified_cell_line_result(payload)
        self.assertEqual(result['decision'], 'include')
        self.assertEqual(result['evidence'][0]['quote'], 'cell line: RKO')
        for change in ({'description': 'Ribosome profiling'}, {'description': 'Single-cell RNA-seq'},
                       {'library_strategy': 'miRNA-Seq'}, {'extract_protocol': ''}, {'data_processing': ''}):
            with self.subTest(change=change):
                changed = [samples[0], {**samples[1], **change}]
                payload = relevance.prepare_payload(study, changed, library_strategies=['RNA-Seq'])
                self.assertIsNone(relevance.verified_cell_line_result(payload))
        payload = relevance.prepare_payload(study, samples, library_strategies=['miRNA-Seq'])
        self.assertIsNone(relevance.verified_cell_line_result(payload))

    def test_citation_recovery_requires_real_agreeing_samples_and_method_validation(self):
        study, samples = self.cell_line_case()
        samples[1]['extract_protocol'] = ''
        response = copy.deepcopy(self.result)
        response['evidence'] = [{'gsm': '', 'field': 'title', 'quote': study['title'], 'role': 'crc_cohort'}]
        response['actual_strategy_check']['evidence'] = [
            {'strategy': 'RNA-Seq', 'gsm': '', 'field': 'overall_design', 'quote': 'RKO RNA-seq libraries'}]
        payload = relevance.prepare_payload(study, samples, library_strategies=['RNA-Seq'])
        transport = Mock(return_value=self.model_response(response))
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'offline', folder, transport=transport)
            for _ in range(2):
                row = classifier.classify_relevance(study, samples, library_strategies=['RNA-Seq'])
                self.assertEqual([e['gsm'] for e in row['evidence'] if e['gsm']], ['GSM1', 'GSM2'])
        transport.assert_called_once()
        self.assertNotIn('HNSCC', transport.call_args.args[0]['input'])
        bad = copy.deepcopy(response)
        bad['evidence'][0]['quote'] = 'Invented title'
        with self.assertRaisesRegex(ValueError, 'must quote'):
            relevance.validate_result(bad, payload)
        bad = copy.deepcopy(response)
        bad['actual_strategy_check']['evidence'] = []
        with self.assertRaisesRegex(ValueError, 'independent methodological evidence'):
            relevance.validate_result(bad, payload)
        for change in ({'characteristics': ''}, {'characteristics': 'cell line: RKO-extra'},
                       {'characteristics': 'cell line: RKO\ndisease: gastric cancer'},
                       {'source_name': 'HeLa'}, {'title': 'lung adenocarcinoma'}):
            with self.subTest(change=change):
                mixed = [samples[0], {**samples[1], **change}]
                payload = relevance.prepare_payload(study, mixed, library_strategies=['RNA-Seq'])
                self.assertEqual(payload['summary'], study['geo_summary'])
                self.assertIsNone(relevance.verified_cell_line_result(payload))
                with self.assertRaisesRegex(ValueError, 'title alone'):
                    relevance.validate_result(copy.deepcopy(response), payload)

    def test_design_disagreement_or_incomplete_roster_prevents_local_inclusion(self):
        study, samples = self.cell_line_case()
        for change in ({'geo_overall_design': 'RNA-seq of HeLa cells.'}, {'sample_count': 3},
                       {'geo_overall_design': 'RNA-seq of RKO cells and gastric cancer samples.'},
                       {'geo_overall_design': ''}):
            with self.subTest(change=change):
                payload = relevance.prepare_payload({**study, **change}, samples)
                self.assertEqual(payload['summary'], study['geo_summary'])
                self.assertIsNone(relevance.verified_cell_line_result(payload))

    def test_missing_sample_roster_remains_uncertain_without_a_request(self):
        transport = Mock()
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'test-model', folder, transport=transport)
            result = classifier.classify_relevance(self.study, self.samples[:1], library_strategies=['RNA-Seq'])
        self.assertEqual(result['decision'], 'uncertain')
        self.assertEqual(result['actual_strategy_check']['status'], 'uncertain')
        transport.assert_not_called()

    def test_repeated_alternate_protocol_is_lossless_and_never_replaces_original_evidence(self):
        protocols = ['Protocol A. ' * 50] * 4 + ['Protocol B. ' * 50] * 3 + ['', '{"ref":"0"}']
        samples = [{**self.samples[0], 'gsm': f'GSM{i}', 'extract_protocol': text}
                   for i, text in enumerate(protocols, 1)]
        payload = relevance.prepare_payload({**self.study, 'sample_count': len(samples)}, samples,
                                            library_strategies=['RNA-Seq'])
        original = copy.deepcopy(payload)
        data, hint = relevance.screening_input(payload)
        self.assertLess(len(data) + len(hint), sum(map(len, relevance.serialize_study_input(payload))))
        wire = json.loads(data)
        self.assertIn('shared_text', hint)
        decoded = []
        for sample in wire['samples']:
            fields = {**wire['sample_field_defaults'], **sample}
            decoded.append({k: wire['shared_text'][v['ref']] if isinstance(v, dict) else v
                            for k, v in fields.items()})
        self.assertEqual(decoded, original['samples'])
        self.assertEqual(payload, original)

    def test_multiple_known_lines_need_independent_evidence_for_each_sample(self):
        study, samples = self.cell_line_case('LoVo')
        samples[1] = self.cell_line_case('SW480')[1][1]
        study['geo_overall_design'] = 'RNA-seq of LoVo and SW480 colorectal cancer cell lines.'
        for s in samples:
            s['characteristics'] += '\ncell type: epithelial cell'
            s['extract_protocol'] = 'Total RNA was extracted. Stranded mRNA libraries were prepared.'
            s['data_processing'] = 'Reads were aligned with STAR.'
        def local(rows, design=study['geo_overall_design']):
            return relevance.verified_cell_line_result(relevance.prepare_payload(
                {**study, 'geo_overall_design': design}, rows, library_strategies=['RNA-Seq']))
        result = local(samples)
        self.assertEqual(result['decision'], 'include')
        self.assertEqual([e['gsm'] for e in result['evidence']], ['GSM1', 'GSM2', ''])
        self.assertEqual({e['gsm'] for e in result['actual_strategy_check']['evidence']}, {'GSM1', 'GSM2'})
        self.assertIsNone(local(samples, 'RNA-seq of LoVo colorectal cancer cells.'))
        for change in ({'source_name': 'HeLa'}, {'characteristics': 'cell line: Unknown'},
                       {'characteristics': 'cell line: SW480\ntissue: liver'},
                       {'data_processing': ''}, {'description': 'Single nucleus RNA-seq'},
                       {'library_strategy': 'miRNA-Seq'}, {'title': 'LoVo sample'},
                       {'extract_protocol': 'RNA was extracted.'}):
            with self.subTest(change=change):
                self.assertIsNone(local([samples[0], {**samples[1], **change}]))


if __name__ == '__main__':
    unittest.main()
