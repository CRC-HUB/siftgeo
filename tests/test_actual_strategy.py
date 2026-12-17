"""Validation and cache regression tests for independent sequencing-method assessment."""

import copy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock

from app import main as app  # noqa: F401 - configure legacy script imports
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
            for _ in range(2):
                self.assertEqual(classifier.classify_relevance(self.study, self.samples, library_strategies=['RNA-Seq'])['decision'], 'include')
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

    def test_missing_sample_roster_remains_uncertain_without_a_request(self):
        transport = Mock()
        with TemporaryDirectory() as folder:
            classifier = relevance.OpenAICRCRelevanceClassifier('', 'test-model', folder, transport=transport)
            result = classifier.classify_relevance(self.study, self.samples[:1], library_strategies=['RNA-Seq'])
        self.assertEqual(result['decision'], 'uncertain')
        self.assertEqual(result['actual_strategy_check']['status'], 'uncertain')
        transport.assert_not_called()


if __name__ == '__main__':
    unittest.main()
