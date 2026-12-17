import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'api_scripts'))

from llm_condition_classifier import (  # noqa: E402
    CATEGORY_FILE, LLMClassificationError, OpenAIConditionClassifier, format_study_classification,
    format_study_and_samples, json_text, prepare_payload, serialize_study_input, validate_result,
)


class ConditionCountTests(unittest.TestCase):
    clear = {'interpretable': True, 'reason': ''}

    def setUp(self):
        self.samples = [
            {'gsm': 'GSM1', 'title': 'Adjacent normal biopsy'},
            {'gsm': 'GSM2', 'title': 'Tumor biopsy'},
            {'gsm': 'GSM3', 'title': 'Primary CRC organoid'},
            {'gsm': 'GSM4', 'title': 'Metastatic CRC organoid'},
        ]
        self.payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4}, self.samples)

    def axis(self, name, groups):
        return {
            'axis': name,
            'basis': 'observed',
            'groups': [
                {'label': label, 'interpretation': self.clear, 'gsms': [self.samples[i]['gsm'] for i in members],
                 'evidence': [self.title_evidence(members[0])]}
                for label, members in groups.items()
            ],
            'contrasts': [],
        }

    def test_compact_inputs_round_trip_all_samples_and_evidence_for_both_classifiers(self):
        import llm_crc_relevance as relevance
        study = {'gse': 'GSE1', 'sample_count': 24}
        samples = [{'gsm': f'GSM{i}', 'title': f'Sample {i}', 'source_name': 'Colorectal biopsy',
                    'characteristics': ('Primary lesion' if i % 2 else 'Adjacent tissue') if i != 24 else '',
                    'description': 'Paired “biopsy”\ncollected at surgery', 'library_strategy': 'RNA-Seq'}
                   for i in range(1, 25)]
        for payload in (prepare_payload(study, samples),
                        relevance.prepare_payload(study, samples, library_strategies=['RNA-Seq'])):
            serialized, hint = serialize_study_input(payload)
            self.assertTrue(hint)
            wire = json.loads(serialized)
            shared = wire.pop('sample_field_defaults')
            self.assertIn('source_name', shared)
            self.assertEqual(wire['samples'][-1]['characteristics'], '')
            wire['samples'] = [{**shared, **row} for row in wire['samples']]
            self.assertEqual(wire, payload)
            self.assertLess(len(serialized) + len(hint), len(json_text(payload)))

    def title_evidence(self, index):
        sample = self.samples[index]
        return {'gsm': sample['gsm'], 'field': 'title', 'quote': sample['title']}

    def result(self, axes, condition_axes):
        return {
            'study_category': [{'label': 'clinical', 'evidence': [self.title_evidence(0)]}],
            'same_condition': 'mixed',
            'condition_evidence': [self.title_evidence(0)],
            'unclear_condition_reason': '',
            'uniform_condition': '',
            'uniform_interpretation': None,
            'axes': axes,
            'condition_axes': condition_axes,
            'sample_types': [],
            'seq_type': [{'label': 'OTHER', 'evidence': []}],
            'contain_treatment': 'none_reported',
            'treatment_type': [{'label': 'not_reported', 'evidence': []}],
            'technical_replicates': {'present': False, 'evidence': []},
            'biological_replicates': {'present': False, 'evidence': []},
        }

    def formatted(self, axes, condition_axes):
        result = self.result(axes, condition_axes)
        return format_study_classification(validate_result(result, self.payload), self.payload)

    def test_study_classifier_exports_all_supported_categories_in_catalog_order(self):
        categories = json.loads(CATEGORY_FILE.read_text(encoding='utf-8'))['categories']
        result = self.result([], [])
        result['study_category'] = [
            {'label': 'treatment', 'evidence': [{'gsm': '', 'field': 'overall_design', 'quote': 'drug response'}]},
            {'label': 'genes', 'evidence': [{'gsm': '', 'field': 'overall_design', 'quote': 'gene knockdown'}]},
        ]

        def transport(body):
            schema = body['text']['format']['schema']['properties']['study_category']
            self.assertEqual(schema['items']['properties']['label']['enum'], [c['id'] for c in categories])
            self.assertNotIn('biological_condition', body['text']['format']['schema']['properties'])
            self.assertEqual(len(categories), 6)
            for category in categories:
                self.assertNotIn('subcategories', category)
                self.assertIn(category['description'], body['instructions'])
            return {'status': 'completed', 'output': [{'type': 'message', 'content': [
                {'type': 'output_text', 'text': json.dumps(result)}]}]}

        with TemporaryDirectory() as cache:
            classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
            study = {'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': 'We compare drug response after gene knockdown.'}
            self.assertEqual(classifier.classify_study(study, self.samples)['study_category'], 'Molecular Genetics; Treatments')

    def test_condition_quote_recovers_only_source_text_from_the_cited_field(self):
        self.payload['series_summary'] = 'We compared the two\nsample groups at baseline.'
        result = self.result([], [])
        evidence = {'field': 'series_summary', 'gsm': '', 'quote': 'we compared the two sample groups'}
        result['study_category'][0]['evidence'] = [evidence]
        validated = validate_result(result, self.payload)
        self.assertEqual(validated['study_category'][0]['evidence'][0]['quote'],
                         'We compared the two\nsample groups')
        evidence['quote'] = 'we compared the two sample groups.'
        validate_result(result, self.payload)
        self.assertEqual(evidence['quote'], 'We compared the two\nsample groups')
        for field, gsm, quote in [('series_summary', '', 'we compared the three sample groups'),
                                  ('series_summary', '', 'we compared the two sample gro.'),
                                  ('title', 'GSM1', 'tumor biopsy')]:
            evidence.update(field=field, gsm=gsm, quote=quote)
            with self.assertRaisesRegex(LLMClassificationError, 'quote is not present'):
                validate_result(result, self.payload)

    @staticmethod
    def response(result):
        return {'status': 'completed', 'output': [{'type': 'message', 'content': [
            {'type': 'output_text', 'text': json.dumps(result)}]}]}

    def test_correction_uses_same_payload_and_caches_only_validated_output(self):
        study = {'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': 'Compare biopsies with organoids.'}
        axis = self.axis('Material', {'Biopsy': [0, 1], 'Organoid': [2, 3]})
        citation = {'gsm': '', 'field': 'description', 'quote': 'a generated comparison'}
        axis['contrasts'] = [{'basis': 'explicit', 'groups': ['Biopsy', 'Organoid'], 'evidence': [citation]}]
        result = self.result([axis], ['Material'])
        invalid = self.response(result)
        citation.update(field='overall_design', quote='Compare biopsies with organoids')
        transport = Mock(side_effect=[invalid, self.response(result)])
        with TemporaryDirectory() as cache:
            classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
            answer = classifier.classify_with_samples(study, self.samples)
            self.assertEqual(answer[0]['condition_status'], 'resolved')
            self.assertEqual(answer[1], {'GSM1': 'Biopsy', 'GSM2': 'Biopsy', 'GSM3': 'Organoid', 'GSM4': 'Organoid'})
            self.assertEqual(classifier.classify_with_samples(study, self.samples), answer)
            first, retry = [call.args[0] for call in transport.call_args_list]
            self.assertEqual(first['input'], retry['input'])
            self.assertIn('axes[0].contrasts[0].evidence[0]', retry['instructions'])
            self.assertIn('invalid GSE field', retry['instructions'])
            self.assertNotIn('a generated comparison', retry['instructions'])
            failed, corrected, hit = classifier.provenance
            self.assertIn('validation_error', failed)
            self.assertEqual(corrected['attempt'], 2)
            self.assertTrue(hit['cache'])
            self.assertEqual(hit['record']['prompt_sha256'], corrected['prompt_sha256'])
            self.assertEqual(hit['record']['classification'], result)

    def test_repeated_unsupported_quote_has_one_retry_and_no_cache(self):
        axis = self.axis('Material', {'Biopsy': [0, 1], 'Organoid': [2, 3]})
        axis['groups'][0]['evidence'][0]['quote'] = 'not a source excerpt'
        transport = Mock(return_value=self.response(self.result([axis], ['Material'])))
        with TemporaryDirectory() as cache:
            classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
            with self.assertRaisesRegex(LLMClassificationError, 'GSE1: .*quote is not present'):
                classifier.classify_with_samples({'gse': 'GSE1', 'sample_count': 4}, self.samples)
            self.assertEqual(transport.call_count, 2)
            self.assertTrue(all('validation_error' in entry for entry in classifier.provenance))
            self.assertEqual(list(Path(cache).iterdir()), [])

    def test_no_correction_for_transport_failure_refusal_or_incomplete_output(self):
        refusal = {'type': 'message', 'content': [{'type': 'refusal'}]}
        for reply in ({'status': 'incomplete'}, {'status': 'completed', 'output': [refusal]},
                      {'status': 'completed', 'output': []}, self.response(None), OSError('offline')):
            with self.subTest(reply=reply), TemporaryDirectory() as cache:
                transport = Mock(side_effect=[reply])
                classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
                with self.assertRaises((LLMClassificationError, OSError)):
                    classifier.classify_with_samples({'gse': 'GSE1'}, self.samples)
                transport.assert_called_once()
                self.assertFalse(list(Path(cache).iterdir()))

    def test_study_categories_require_distinct_known_ids_and_evidence_for_each(self):
        result = self.result([], [])
        valid = result['study_category'][0]
        columns = format_study_classification(validate_result(result, self.payload), self.payload)
        self.assertEqual(columns['study_category'], 'Clinical Features')
        for categories in (
            [], [valid, valid],
            [valid, {'label': 'new_category', 'evidence': [self.title_evidence(0)]}],
            [valid, {'label': 'genes', 'evidence': []}],
            [valid, {'label': 'genes', 'evidence': [{'gsm': 'GSM1', 'field': 'title', 'quote': 'Absent quote'}]}],
        ):
            with self.subTest(categories=categories), self.assertRaises(LLMClassificationError):
                validate_result({**result, 'study_category': categories}, self.payload)

    def test_counts_study_groups_with_partial_secondary_axes(self):
        axes = [
            self.axis('Study groups', {'Normal biopsy': (0,), 'Tumor biopsy': (1,), 'CRC organoids': (2, 3)}),
            self.axis('Biopsy status', {'Normal': (0,), 'Tumor': (1,)}),
            self.axis('Organoid source', {'Primary CRC': (2,), 'Metastatic CRC': (3,)}),
        ]
        columns = self.formatted(axes, ['Study groups'])
        self.assertEqual(json.loads(columns['conditions']), ['Normal biopsy', 'Tumor biopsy', 'CRC organoids'])
        self.assertEqual(columns['n_of_conditions'], 3)
        self.assertNotIn('comparisons', columns)

    def test_counts_only_combinations_present_in_the_roster(self):
        axes = [
            self.axis('Treatment', {'Control': (0, 1, 2), 'Treated': (3,)}),
            self.axis('Exposure', {'No exposure': (0, 1), 'Exposed': (2, 3)}),
        ]
        columns = self.formatted(axes, ['Treatment', 'Exposure'])
        self.assertEqual(json.loads(columns['conditions']), [
            'Treatment: Control + Exposure: No exposure',
            'Treatment: Control + Exposure: Exposed',
            'Treatment: Treated + Exposure: Exposed',
        ])
        self.assertEqual(columns['n_of_conditions'], 3)

    def test_four_crossed_conditions_have_four_labels(self):
        axes = [
            self.axis('Tissue', {'Normal': (0, 1), 'Tumor': (2, 3)}),
            self.axis('Treatment', {'Control': (0, 2), 'Treated': (1, 3)}),
        ]
        columns = self.formatted(axes, ['Tissue', 'Treatment'])
        self.assertEqual(json.loads(columns['conditions']), [
            'Tissue: Normal + Treatment: Control', 'Tissue: Normal + Treatment: Treated',
            'Tissue: Tumor + Treatment: Control', 'Tissue: Tumor + Treatment: Treated',
        ])
        self.assertEqual(columns['n_of_conditions'], 4)
        result = validate_result(self.result(axes, ['Tissue', 'Treatment']), self.payload)
        _, mapping = format_study_and_samples(result, self.payload)
        self.assertEqual(mapping['GSM3'], 'Tissue: Tumor + Treatment: Control')
        self.assertEqual(set(mapping), {s['gsm'] for s in self.samples})

    def test_conflicting_source_only_assignments_are_held_before_export(self):
        samples = [{**s, 'source_name': source} for s, source in zip(self.samples,
                   ['primary tumor', 'peritoneal metastasis', 'peritoneal metastasis', 'liver metastasis'])]
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4}, samples)
        axis = self.axis('Tumor source', {'Primary tumor': (0, 1), 'Metastasis': (2, 3)})
        for group, i in zip(axis['groups'], [0, 2]):
            group['evidence'] = [{'gsm': samples[i]['gsm'], 'field': 'source_name', 'quote': samples[i]['source_name']}]
        result = validate_result(self.result([axis], ['Tumor source']), payload)
        columns, mapping = format_study_and_samples(result, payload)
        self.assertEqual(mapping, {})
        self.assertEqual(columns['condition_status'], 'review')
        self.assertIn('peritoneal metastasis', columns['condition_review_reason'])

    def test_uniform_study_exports_one_evidence_backed_label(self):
        samples = [{'gsm': 'GSM1', 'title': 'Adjacent normal biopsy'}]
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 1}, samples)
        result = {**self.result([], []), 'same_condition': 'same', 'uniform_condition': 'Adjacent normal biopsy',
                  'uniform_interpretation': self.clear}
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(json.loads(columns['conditions']), ['Adjacent normal biopsy'])
        self.assertEqual(columns['n_of_conditions'], 1)
        self.assertTrue(columns['same_condition'])
        self.assertEqual(columns['condition_status'], 'resolved')
        self.assertEqual(columns['condition_review_reason'], '')
        with self.assertRaisesRegex(LLMClassificationError, 'invalid group label'):
            validate_result({**result, 'uniform_condition': ''}, payload)

    def test_complete_roster_with_unexplained_fractions_is_held_even_when_mapped(self):
        codes = ('F1', 'F3', 'Pt')
        self.samples = [{'gsm': f'GSM{i}', 'title': f'SW480 fraction {code}', 'source_name': f'SW480 {code}'}
                        for i, code in enumerate(codes, 1)]
        payload = prepare_payload({'gse': 'GSE342462', 'sample_count': 3}, self.samples)
        axis = self.axis('Fraction', {code: (i,) for i, code in enumerate(codes)})
        for i, group in enumerate(axis['groups']):
            group['evidence'].append({'gsm': self.samples[i]['gsm'], 'field': 'source_name',
                                      'quote': self.samples[i]['source_name']})
            group['interpretation'] = {'interpretable': False, 'reason': 'How this fraction was isolated is unspecified.'}
        for selection in (['Fraction'], []):
            with self.subTest(selection=selection):
                result = validate_result(self.result([axis], selection), payload)
                columns = format_study_classification(result, payload)
                self.assertEqual(columns['condition_status'], 'review')
                self.assertEqual(columns['conditions'], '')
                self.assertIsNone(columns['n_of_conditions'])
                for code in codes:
                    self.assertIn(f'{code}: How this fraction', columns['condition_review_reason'])

        with TemporaryDirectory() as cache:
            response = {'status': 'completed', 'output': [{'type': 'message', 'content': [
                {'type': 'output_text', 'text': json.dumps(self.result([axis], ['Fraction']))}]}]}
            transport = Mock(return_value=response)
            classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
            study = {'gse': 'GSE342462', 'sample_count': 3}
            flagged = classifier.classify_study(study, self.samples)
            self.assertEqual(flagged['condition_status'], 'review')
            self.assertEqual(classifier.classify_study(study, self.samples), flagged)
            transport.assert_called_once()

        for bad in ({}, {'interpretable': False, 'reason': ''}, {'interpretable': True, 'reason': 'Undefined'}):
            axis['groups'][0]['interpretation'] = bad
            with self.subTest(bad=bad), self.assertRaises(LLMClassificationError):
                validate_result(self.result([axis], ['Fraction']), payload)

    def test_only_condition_defining_groups_can_block_an_otherwise_resolved_study(self):
        self.samples = [{'gsm': f'GSM{i}', 'title': f'{drug} {lot}'}
                        for i, (drug, lot) in enumerate([('DMSO', 'A'), ('DMSO', 'B'), ('5-FU', 'A'), ('5-FU', 'B')], 1)]
        self.payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4}, self.samples)
        drug = self.axis('Treatment', {'DMSO': (0, 1), '5-FU': (2, 3)})
        lot = self.axis('Lot', {'A': (0, 2), 'B': (1, 3)})
        lot['groups'][0]['interpretation'] = {'interpretable': False, 'reason': 'Lot A has no definition.'}
        columns = self.formatted([drug, lot], ['Treatment'])
        self.assertEqual(json.loads(columns['conditions']), ['DMSO', '5-FU'])
        columns = self.formatted([drug, lot], ['Treatment', 'Lot'])
        self.assertEqual(columns['condition_status'], 'review')
        self.assertIn('Lot A has no definition.', columns['condition_review_reason'])
        self.assertNotIn('DMSO', columns['condition_review_reason'])

    def test_uniform_undefined_label_is_held_and_assessment_is_required(self):
        self.samples = [{'gsm': 'GSM1', 'title': 'Pt'}]
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 1}, self.samples)
        result = {**self.result([], []), 'same_condition': 'same', 'uniform_condition': 'Pt',
                  'uniform_interpretation': {'interpretable': False, 'reason': 'Pt is undefined.'}}
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(columns['condition_status'], 'review')
        self.assertFalse(columns['same_condition'])
        self.assertIsNone(columns['n_of_conditions'])
        self.assertIn('Pt is undefined.', columns['condition_review_reason'])
        for invalid in (None, {}, {'interpretable': False, 'reason': ' '}, {'interpretable': True, 'reason': 'Unclear'}):
            with self.subTest(invalid=invalid), self.assertRaises(LLMClassificationError):
                validate_result({**result, 'uniform_interpretation': invalid}, payload)

    def test_unmapped_opaque_codes_keep_the_specific_reason_without_an_axis(self):
        result = {**self.result([], []), 'same_condition': 'unclear',
                  'unclear_condition_reason': 'The design does not define F1, F3 or Pt.'}
        columns = format_study_classification(validate_result(result, self.payload), self.payload)
        self.assertEqual(columns['condition_status'], 'review')
        self.assertEqual(columns['condition_review_reason'], result['unclear_condition_reason'])

    def test_cell_line_identity_does_not_create_a_condition_by_itself(self):
        samples = [
            {'gsm': f'GSM{index + 1}', 'title': f'{line} {treatment}',
             'characteristics': f'cell line: {line},treatment: {treatment}'}
            for index, (line, treatment) in enumerate([
                ('HCT116', 'Vehicle'), ('HCT116', 'Drug'), ('SW480', 'Vehicle'), ('SW480', 'Drug'),
            ])
        ]
        self.samples = samples
        study = {'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': 'Drug exposure in a panel of CRC cell lines.'}
        payload = prepare_payload(study, samples)
        cell_line = self.axis('Model', {'HCT116': (0, 1), 'SW480': (2, 3)})
        for group in cell_line['groups']:
            group['evidence'][0].update(field='characteristics', quote=f"cell line: {group['label']}")
        treatment = self.axis('Treatment', {'Vehicle': (0, 2), 'Drug': (1, 3)})

        for selected in ([], ['Model']):
            result = self.result([cell_line], selected)
            columns = format_study_classification(validate_result(result, payload), payload)
            self.assertEqual(columns['conditions'], '')
            self.assertIsNone(columns['n_of_conditions'])

        result = self.result([cell_line, treatment], ['Model', 'Treatment'])
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(json.loads(columns['conditions']), ['Vehicle', 'Drug'])

        design = 'HCT116 and SW480 were directly compared.'
        payload = prepare_payload({**study, 'geo_overall_design': design}, samples)
        cell_line['contrasts'] = [{'groups': ['HCT116', 'SW480'], 'basis': 'explicit',
                                   'evidence': [{'gsm': '', 'field': 'overall_design', 'quote': design}]}]
        result = self.result([cell_line], ['Model'])
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(json.loads(columns['conditions']), ['HCT116', 'SW480'])

    def test_partial_selected_axis_leaves_count_blank(self):
        axis = self.axis('Biopsy status', {'Normal': (0,), 'Tumor': (1,)})
        columns = self.formatted([axis], ['Biopsy status'])
        self.assertIsNone(columns['n_of_conditions'])
        self.assertEqual(columns['conditions'], '')
        self.assertEqual(columns['condition_status'], 'review')

    def test_design_only_study_groups_are_flagged_for_manual_review(self):
        cases = (
            ('GSE280384', 'CMS2 and CMS4 subtyped CRC patients.', 'CMS subtype', ['CMS2', 'CMS4'], 'CRC'),
            ('GSE275628', 'Roswell Park treated cohort and TAS-102 monotherapy controls.',
             'Clinical cohort', ['Roswell Park cohort', 'TAS-102 monotherapy controls'], 'patient '),
        )
        for gse, design, name, labels, prefix in cases:
            with self.subTest(gse=gse):
                self.samples = [{'gsm': f'GSM{i}', 'title': f'{prefix}{i}', 'characteristics': 'tissue: colorectal'}
                                for i in range(1, 5)]
                payload = prepare_payload({'gse': gse, 'sample_count': 4, 'geo_overall_design': design}, self.samples)
                evidence = [{'gsm': '', 'field': 'overall_design', 'quote': design}]
                axis = {'axis': name, 'basis': 'design_only', 'groups': [
                {'label': label, 'interpretation': self.clear, 'gsms': [], 'evidence': evidence} for label in labels], 'contrasts': []}
                result = {**self.result([axis], []), 'same_condition': 'unclear',
                          'unclear_condition_reason': 'The design does not identify which GSMs belong to each group.'}
                columns = format_study_classification(validate_result(result, payload), payload)
                self.assertEqual(columns['condition_status'], 'review')
                self.assertIn(name, columns['condition_review_reason'])
                self.assertEqual(columns['conditions'], '')
                self.assertIsNone(columns['n_of_conditions'])
                self.assertFalse(columns['same_condition'])

    def test_design_only_axis_cannot_be_hidden_by_another_mapped_axis(self):
        design = 'Samples were compared across two treatment groups.'
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': design}, self.samples)
        evidence = [{'gsm': '', 'field': 'overall_design', 'quote': design}]
        unresolved = {'axis': 'Treatment', 'basis': 'design_only', 'groups': [
            {'label': label, 'interpretation': self.clear, 'gsms': [], 'evidence': evidence} for label in ('A', 'B')], 'contrasts': []}
        observed = self.axis('Material', {'Biopsy': (0, 1), 'Organoid': (2, 3)})
        result = self.result([unresolved, observed], ['Material'])
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(columns['condition_status'], 'review')
        self.assertIn('Treatment', columns['condition_review_reason'])
        self.assertEqual(columns['conditions'], '')
        self.assertIsNone(columns['n_of_conditions'])

    def test_inferred_groups_with_documented_sample_code_mapping_are_resolved(self):
        self.samples = [{'gsm': f'GSM{i}', 'title': title} for i, title in enumerate(
            ('A replicate 1', 'A replicate 2', 'B replicate 1', 'B replicate 2'), 1)]
        design = 'Group A is untreated; group B is treated.'
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': design}, self.samples)
        axis = self.axis('Treatment', {'Untreated': (0, 1), 'Treated': (2, 3)})
        axis['basis'] = 'inferred'
        for group in axis['groups']:
            group['evidence'].append({'gsm': '', 'field': 'overall_design', 'quote': design})
        result = self.result([axis], ['Treatment'])
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(columns['condition_status'], 'resolved')
        self.assertEqual(json.loads(columns['conditions']), ['Untreated', 'Treated'])
        self.assertEqual(columns['n_of_conditions'], 2)

    def test_recovers_one_unselected_grouping_supported_by_sample_metadata(self):
        samples = [{**sample, 'source_name': sample['title']} for sample in self.samples]
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': len(samples)}, samples)
        axis = self.axis('Specimen', {'Biopsy': (0, 1), 'Organoid': (2, 3)})
        for group in axis['groups']:
            group['evidence'][0]['field'] = 'source_name'
        result = self.result([axis], [])
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(json.loads(columns['conditions']), ['Biopsy', 'Organoid'])
        self.assertEqual(columns['n_of_conditions'], 2)

        axis['groups'][1]['gsms'].remove('GSM4')
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(columns['conditions'], '')
        self.assertIsNone(columns['n_of_conditions'])

    def test_unselected_groups_need_more_than_sample_titles(self):
        axis = self.axis('Sample-title prefixes', {'Prefix A': (0, 1), 'Prefix B': (2, 3)})
        columns = self.formatted([axis], [])
        self.assertEqual(columns['conditions'], '')
        self.assertIsNone(columns['n_of_conditions'])

    def test_recovers_design_supported_grouping_but_does_not_choose_among_multiple_axes(self):
        design = 'Biopsy and organoid specimens were compared.'
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': design}, self.samples)
        axis = self.axis('Specimen', {'Biopsy': (0, 1), 'Organoid': (2, 3)})
        axis['contrasts'] = [{'groups': ['Biopsy', 'Organoid'], 'basis': 'explicit', 'evidence': [
            {'gsm': '', 'field': 'overall_design', 'quote': design},
        ]}]
        result = self.result([axis], [])
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(json.loads(columns['conditions']), ['Biopsy', 'Organoid'])
        result['axes'].append(self.axis('Disease status', {'Normal': (0,), 'Tumor-derived': (1, 2, 3)}))
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(columns['conditions'], '')

    def test_undefined_or_duplicate_selected_axes_fail_validation(self):
        axis = self.axis('Biopsy status', {'Normal': (0,), 'Tumor': (1,)})
        for selected in (['Unknown axis'], ['Biopsy status', 'Biopsy status']):
            with self.subTest(selected=selected):
                with self.assertRaisesRegex(LLMClassificationError, 'undefined or duplicate axes'):
                    self.formatted([axis], selected)

    def test_gene_perturbation_and_treatment_have_independent_values(self):
        study = {'gse': 'GSE1', 'sample_count': 4,
                 'geo_summary': 'The experiment compared controls with MDM4 overexpression.'}
        payload = prepare_payload(study, self.samples)
        evidence = {'gsm': '', 'field': 'series_summary', 'quote': 'MDM4 overexpression'}
        result = self.result([], [])
        result['study_category'] = [{'label': 'genes', 'evidence': [evidence]}]
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(columns['study_category'], 'Molecular Genetics')
        self.assertNotIn('biological_condition', columns)
        self.assertEqual(columns['treatment_type'], 'not_reported')
        self.assertFalse(columns['contain_treatment'])

        with self.assertRaisesRegex(LLMClassificationError, 'classification schema'):
            validate_result({**result, 'treatment_type': [{'label': 'gene_overexpression', 'evidence': [evidence]}]}, payload)

    def test_treatment_type_can_be_not_reported_with_or_without_confirmed_treatment(self):
        result = self.result([], [])
        study = {'gse': 'GSE1', 'sample_count': 4,
                 'geo_summary': 'Biopsies from the profiled cohort were collected after neoadjuvant therapy. '
                                'Some related cohorts may have received treatment.'}
        payload = prepare_payload(study, self.samples)
        for status, quote, expected_flag in (
            ('present', 'collected after neoadjuvant therapy', True),
            ('unclear', 'may have received treatment', False),
        ):
            with self.subTest(status=status):
                result['contain_treatment'] = status
                result['treatment_type'] = [{'label': 'not_reported', 'evidence': []}]
                with self.assertRaisesRegex(LLMClassificationError, 'missing evidence'):
                    validate_result(result, payload)
                result['treatment_type'][0]['evidence'] = [{'gsm': '', 'field': 'series_summary', 'quote': quote}]
                columns = format_study_classification(validate_result(result, payload), payload)
                self.assertEqual(columns['treatment_type'], 'not_reported')
                self.assertEqual(columns['contain_treatment'], expected_flag)

        result['treatment_type'][0]['label'] = 'unknown'
        with self.assertRaisesRegex(LLMClassificationError, 'classification schema'):
            validate_result(result, payload)

    def test_replicate_flags_are_independent_and_require_evidence_when_true(self):
        study = {'gse': 'GSE1', 'sample_count': 4,
                 'geo_summary': 'Each condition included two biological replicates of the HCT116 cell line. '
                                'Each RNA sample was measured twice.'}
        payload = prepare_payload(study, self.samples)
        result = self.result([], [])
        result['sample_types'] = [{'label': 'cell_line', 'evidence': [
            {'gsm': '', 'field': 'series_summary', 'quote': 'HCT116 cell line'},
        ]}]
        result['biological_replicates'] = {'present': True, 'evidence': [
            {'gsm': '', 'field': 'series_summary', 'quote': 'two biological replicates'},
        ]}
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual((columns['technical_replicates'], columns['biological_replicates']), ('F', 'T'))

        result['technical_replicates']['present'] = True
        with self.assertRaisesRegex(LLMClassificationError, 'missing evidence'):
            validate_result(result, payload)

        result['technical_replicates']['evidence'] = [
            {'gsm': '', 'field': 'series_summary', 'quote': 'Each RNA sample was measured twice'},
        ]
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual((columns['technical_replicates'], columns['biological_replicates']), ('T', 'T'))

        result['condition_evidence'] = result['biological_replicates']['evidence']
        with self.assertRaisesRegex(LLMClassificationError, 'classification schema'):
            validate_result(result, payload)

    def test_gastrocnemius_accepts_skeletal_muscle_label(self):
        samples = [{'gsm': 'GSM1', 'title': 'Gastrocnemius sample',
                    'characteristics': 'tissue: Gastrocnemius'}]
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 1}, samples)
        result = self.result([], [])
        evidence = {'gsm': 'GSM1', 'field': 'characteristics', 'quote': 'tissue: Gastrocnemius'}
        result['study_category'][0]['evidence'] = [evidence]
        result['condition_evidence'] = [evidence]
        result['sample_types'] = [{'label': 'skeletal_muscle', 'evidence': [evidence]}]
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(columns['sample_types'], 'skeletal_muscle')

    def test_biopsy_source_name_supports_biospecimen(self):
        samples = [dict(self.samples[0], source_name='adjacent normal colorectal biopsy',
                        private_note='local note')]
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 1}, samples)
        self.assertEqual(payload['samples'][0], {
            'gsm': 'GSM1', 'title': 'Adjacent normal biopsy', 'characteristics': '',
            'source_name': 'adjacent normal colorectal biopsy', 'description': '',
        })
        result = self.result([], [])
        result['sample_types'] = [{'label': 'biospecimen', 'evidence': [
            {'gsm': 'GSM1', 'field': 'source_name', 'quote': 'adjacent normal colorectal biopsy'},
        ]}]
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(columns['sample_types'], 'biospecimen')
        result['sample_types'][0]['label'] = 'biopsy'
        with self.assertRaisesRegex(LLMClassificationError, 'classification schema'):
            validate_result(result, payload)

    def test_metastatic_site_is_excluded_from_sample_type(self):
        samples = [{'gsm': 'GSM1', 'description': 'Stroma derived from metastasis in the ovary'}]
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 1}, samples)
        result = self.result([], [])
        evidence = {'gsm': 'GSM1', 'field': 'description', 'quote': samples[0]['description']}
        result['study_category'][0]['evidence'] = [evidence]
        result['condition_evidence'] = [evidence]
        result['sample_types'] = [{'label': 'stromal', 'evidence': [evidence]}]
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(columns['sample_types'], 'stromal')
        self.assertNotIn('sample_condition', columns)

        metastatic_site = [{'label': 'ovarian_metastasis', 'evidence': [evidence]}]
        with self.assertRaisesRegex(LLMClassificationError, 'classification schema'):
            validate_result({**result, 'sample_types': metastatic_site}, payload)
        with self.assertRaisesRegex(LLMClassificationError, 'classification schema'):
            validate_result({**result, 'sample_condition': metastatic_site}, payload)

    def test_sample_descriptions_can_distinguish_groups_with_identical_characteristics(self):
        samples = [
            {'gsm': 'GSM1', 'title': 'Sample A', 'characteristics': 'tissue: colorectal',
             'source_name': 'colorectal', 'description': 'colorectal cancer tissues'},
            {'gsm': 'GSM2', 'title': 'Sample B', 'characteristics': 'tissue: colorectal',
             'source_name': 'colorectal', 'description': 'adjacent normal tissues'},
        ]
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 2}, samples)
        groups = [
            {'label': label, 'interpretation': self.clear, 'gsms': [sample['gsm']], 'evidence': [
                {'gsm': sample['gsm'], 'field': 'description', 'quote': sample['description']},
            ]}
            for label, sample in zip(('Colorectal cancer tissue', 'Adjacent normal tissue'), samples)
        ]
        axis = {'axis': 'Tissue status', 'basis': 'observed', 'groups': groups, 'contrasts': []}
        result = self.result([axis], [])
        result['condition_evidence'] = [group['evidence'][0].copy() for group in groups]
        result['study_category'][0]['evidence'] = result['condition_evidence']
        columns = format_study_classification(validate_result(result, payload), payload)
        self.assertEqual(json.loads(columns['conditions']), ['Colorectal cancer tissue', 'Adjacent normal tissue'])
        self.assertEqual(columns['n_of_conditions'], 2)

        groups[0]['evidence'][0]['quote'] = samples[1]['description']
        with self.assertRaisesRegex(LLMClassificationError, 'quote is not present'):
            validate_result(result, payload)

    def test_unsupported_sample_type_is_blank_and_unknown_is_invalid(self):
        result = self.result([], [])
        columns = format_study_classification(validate_result(result, self.payload), self.payload)
        self.assertEqual(columns['sample_types'], '')

        result['sample_types'] = [{'label': 'unknown', 'evidence': []}]
        with self.assertRaisesRegex(LLMClassificationError, 'classification schema'):
            validate_result(result, self.payload)


if __name__ == '__main__':
    unittest.main()
