"""Validation and cache regression tests for independent sequencing-method assessment."""

import copy
import json
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import Mock

from app import main as app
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
