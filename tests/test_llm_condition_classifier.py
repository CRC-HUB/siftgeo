import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'api_scripts'))

from llm_condition_classifier import (  # noqa: E402
    CATEGORY_FILE, LLMClassificationError, OpenAIConditionClassifier, OpenAIReviewClassifier, format_study_classification,
    expand_review, format_study_and_samples, indexed_review_input, json_text, prepare_payload, serialize_study_input, validate_result,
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
        }

    def formatted(self, axes, condition_axes):
        result = self.result(axes, condition_axes)
        return format_study_classification(validate_result(result, self.payload), self.payload)

    def review_result(self):
        axis = self.axis('Material', {'Biopsies': [0, 1], 'Organoids': [2, 3]})
        result = self.result([axis], ['Material'])
        result['factor_plan'] = [self.factor('Material')]
        del result['contain_treatment'], result['treatment_type']
        del result['sample_types']
        result['specimen_groups'] = [
            {'gsms': ['GSM1', 'GSM2'], 'specimen_type': 'Tissue', 'anatomical_site': 'Unresolved',
             'experimental_model': 'Direct specimen',
             'evidence': [self.title_evidence(0)]},
            {'gsms': ['GSM3', 'GSM4'], 'specimen_type': '3D culture', 'anatomical_site': 'Unresolved',
             'experimental_model': 'Organoid',
             'evidence': [self.title_evidence(2)]},
        ]
        result['cohort_only'] = None
        result['biological_pooling'] = None
        result['biological_replicates'] = None
        result['technical_replicates'] = None
        result['intervention_groups'] = [
            {'gsms': ['GSM1', 'GSM2'], 'interventions': [
                {'type': 'No intervention', 'method': '', 'target': ''}],
             'treatments': ['not_reported'],
             'evidence': [self.title_evidence(0), self.title_evidence(1)]},
            {'gsms': ['GSM3', 'GSM4'], 'interventions': [
                {'type': 'Unknown', 'method': '', 'target': ''}],
             'treatments': ['not_reported'], 'evidence': []},
        ]
        return result

    def test_review_requires_disjoint_complete_specimen_assignments_and_member_evidence(self):
        for change in (
            {'gsms': ['GSM1']},
            {'gsms': ['GSM1', 'GSM2', 'GSM3']},
            {'gsms': ['GSM1', 'GSM2', 'GSM99']},
            {'evidence': [self.title_evidence(2)]},
            {'evidence': []},
            {'specimen_type': 'invented'},
        ):
            with self.subTest(change=change):
                result = self.review_result()
                result['specimen_groups'][0].update(change)
                with self.assertRaises(LLMClassificationError):
                    validate_result(result, self.payload, fields='review')
        result = self.review_result()
        result['specimen_groups'][0].update(specimen_type='Unresolved', experimental_model='Unresolved', evidence=[])
        validate_result(result, self.payload, fields='review')

    @staticmethod
    def factor(name, kind='other', role='primary', evidence=None, experiment=''):
        return dict(name=name, experiment=experiment, kind=kind, role=role, reason='Study design', evidence=evidence or [])

    def indexed_answer(self, result, study):
        _, passages = indexed_review_input(prepare_payload(study, self.samples))
        def convert(value):
            if isinstance(value, list):
                return [convert(v) for v in value]
            if isinstance(value, dict):
                if set(value) == {'gsm', 'field', 'quote'}:
                    return next((i for i, record in passages.items() if record == value), -1)
                return {k: convert(v) for k, v in value.items()}
            return value
        answer = convert(result)
        selected = answer.pop('condition_axes')
        if selected != [f['name'] for f in answer['factor_plan'] if f['role'] == 'primary']:
            answer['factor_plan'] = [self.factor(name) for name in selected]
        reason = answer.pop('unclear_condition_reason')
        for item in answer['factor_plan']:
            item.setdefault('assessment', 'mapped' if item['role'] == 'primary' else 'context')
        if answer['uniform_interpretation']:
            meaning = answer['uniform_interpretation']
            answer['uniform_interpretation'] = 'clear' if meaning['interpretable'] else {'unclear_reason': meaning['reason']}
        if answer['same_condition'] == 'unclear':
            answer['same_condition'] = {'unclear_reason': reason}
        for axis in answer['axes']:
            for group in axis['groups']:
                meaning = group['interpretation']
                group['interpretation'] = 'clear' if meaning['interpretable'] else {'unclear_reason': meaning['reason']}
        for group in answer['intervention_groups']:
            if not group['treatments']:
                group['treatments'] = 'not_reported'
            elif group['treatments'][0] in ('absent', 'not_reported', 'unclear', 'present_unspecified'):
                group['treatments'] = group['treatments'][0]
            if group['interventions'][0]['type'] in ('No intervention', 'Unknown'):
                group['interventions'] = group['interventions'][0]['type']
        return answer

    def test_review_counts_defining_factors_not_arms_or_secondary_comparisons(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        result = self.review_result()
        result['axes'] = [
            self.axis('Genotype', {'Parental': [0, 1], 'Resistant': [2, 3]}),
            self.axis('Treatment', {'Control': [0, 2], 'Drug': [1, 3]}),
            self.axis('Batch', {'First': [0, 3], 'Second': [1, 2]}),
        ]
        result['condition_axes'] = ['Genotype', 'Treatment']
        result['factor_plan'] = [self.factor('Genotype'), self.factor('Treatment'),
                                 self.factor('Batch', 'batch', 'blocking', [self.title_evidence(0)])]
        wire = self.indexed_answer(result, study)
        transport = Mock(return_value={'status': 'completed', 'output': [{'type': 'message', 'content': [
            {'type': 'output_text', 'text': json.dumps(wire)}]}]})
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            row, _ = model.classify_with_samples(study, self.samples)
        self.assertEqual((row['n_of_factors'], row['n_of_conditions']), (2, 4))
        self.assertEqual(json.loads(row['samples_per_group']), [1, 1, 1, 1])
        self.assertEqual(transport.call_count, 1)

    def independent_result(self):
        result = self.review_result()
        result.update(
            axes=[self.axis('State', {'Normal': [0], 'Tumor': [1]}),
                  self.axis('Exposure', {'Vehicle': [2], 'Drug': [3]})],
            condition_axes=['State', 'Exposure'],
            factor_plan=[self.factor('State', 'disease', experiment='Tissue'),
                         self.factor('Exposure', 'treatment', experiment='Organoids')],
            condition_evidence=[])
        return result

    def test_independent_experiments_resolve_in_one_response(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        wire = self.indexed_answer(self.independent_result(), study)
        transport = Mock(return_value={'status': 'completed', 'output': [{'type': 'message', 'content': [
            {'type': 'output_text', 'text': json.dumps(wire)}]}]})
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            row, labels = model.classify_with_samples(study, self.samples)
        self.assertEqual(transport.call_count, 1)
        self.assertEqual((row['n_of_factors'], row['n_of_conditions']), (2, 4))
        self.assertEqual(json.loads(row['samples_per_group']), [1, 1, 1, 1])
        self.assertEqual(labels, {'GSM1': 'Tissue — Normal', 'GSM2': 'Tissue — Tumor',
                                  'GSM3': 'Organoids — Vehicle', 'GSM4': 'Organoids — Drug'})

    def test_uniform_panel_and_separate_tissue_comparison_cover_every_sample(self):
        result = self.independent_result()
        result['axes'][1] = self.axis('Material', {'Baseline organoids': [2, 3]})
        result['factor_plan'][1] = self.factor('Material', 'model', experiment='Panel')
        result['condition_axes'][1] = 'Material'
        study = {'gse': 'GSE1', 'sample_count': 4}
        transport = Mock(return_value=self.response(self.indexed_answer(result, study)))
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            row, labels = model.classify_with_samples(study, self.samples)
        self.assertEqual(row['n_of_factors'], 1)
        self.assertEqual(json.loads(row['samples_per_group']), [1, 1, 2])
        self.assertEqual(labels['GSM3'], labels['GSM4'])
        self.assertEqual(transport.call_count, 1)
        result['axes'][1]['groups'][0]['gsms'].pop()
        self.assertFalse(format_study_and_samples(result, self.payload)[1])
        result['factor_plan'][1]['experiment'] = ''
        with self.assertRaisesRegex(LLMClassificationError, 'at least two groups'):
            validate_result(result, self.payload, fields='review')

    def test_unclear_outcome_needs_explicit_model_reported_only_status(self):
        result = self.review_result()
        axis = self.axis('Clinical benefit', {'Ineligible': [0, 1], 'No': [2, 3]})
        axis['groups'][0]['interpretation'] = {'interpretable': False, 'reason': 'No reason reported.'}
        result.update(axes=[axis], condition_axes=['Clinical benefit'],
                      factor_plan=[self.factor('Clinical benefit', 'response')])
        for i, sample in enumerate(self.payload['samples']):
            sample['characteristics'] = 'clinicalbenefit: ' + ('Ineligible' if i < 2 else 'No')
        row, labels = format_study_and_samples(result, self.payload)
        self.assertEqual(labels, {})
        self.assertEqual(row['condition_status'], 'review')
        result['factor_plan'][0].update(assessment='reported_only', reason='No reason reported.')
        row, labels = format_study_and_samples(result, self.payload)
        self.assertEqual(labels['GSM1'], 'Ineligible')
        self.assertEqual(row['n_of_conditions'], 2)

    def test_luna_reassigns_only_missing_or_duplicate_members(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        for field in ('axes', 'specimen_groups', 'intervention_groups'):
            for duplicate in (False, True):
                with self.subTest(field=field, duplicate=duplicate), TemporaryDirectory() as cache:
                    result = self.review_result()
                    groups = result['axes'][0]['groups'] if field == 'axes' else result[field]
                    if duplicate:
                        groups[0]['gsms'].append('GSM4')
                    else:
                        groups[1]['gsms'].remove('GSM4')
                    transport = Mock(side_effect=[self.response(self.indexed_answer(result, study)),
                                                  self.response({'assignment_0': 1})])
                    model = OpenAIReviewClassifier('test', model='other', cache_dir=cache, transport=transport)
                    row, labels = model.classify_with_samples(study, self.samples)
                    self.assertEqual((row, labels), model.classify_with_samples(study, self.samples))
                    self.assertEqual(transport.call_count, 2)
                    request = transport.call_args.args[0]
                    self.assertEqual(request['model'], 'gpt-6-luna')
                    self.assertEqual(request['text']['format']['name'], 'geo_review_repair')
                    data = json.loads(request['input'])
                    self.assertEqual([s['gsm'] for s in data['samples']], ['GSM4'])
                    self.assertEqual(data['assignment_requests']['assignment_0']['gsm'], 'GSM4')
                    self.assertEqual(labels, {'GSM1': 'Biopsies', 'GSM2': 'Biopsies',
                                              'GSM3': 'Organoids', 'GSM4': 'Organoids'})
                    self.assertEqual(row['specimens_by_gsm']['GSM4']['experimental_model'], 'Organoid')

    def test_luna_repairs_both_kinds_of_slots_in_one_request_or_holds(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        result = self.review_result()
        result['axes'][0]['groups'][1]['gsms'].remove('GSM4')
        result['study_category'][0]['evidence'] = []
        for answer in (0, None, 2, False, '1'):
            with self.subTest(answer=answer), TemporaryDirectory() as cache:
                patch = {'assignment_0': answer, 'citation_0': self.title_evidence(0)}
                transport = Mock(side_effect=[self.response(self.indexed_answer(result, study)),
                                              self.response(patch)])
                model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
                if type(answer) is int and answer == 0:
                    _, labels = model.classify_with_samples(study, self.samples)
                    self.assertEqual(labels['GSM4'], 'Biopsies')
                    self.assertEqual(labels['GSM3'], 'Organoids')
                else:
                    with self.assertRaises(LLMClassificationError):
                        model.classify_with_samples(study, self.samples)
                self.assertEqual(transport.call_count, 2)
                self.assertEqual(len(model.provenance[1]['repair_paths']), 2)

    def test_secondary_and_required_evidence_are_repaired_together(self):
        result = self.review_result()
        result['factor_plan'].append(self.factor('Duration', 'time', 'secondary'))
        result['study_category'][0]['evidence'] = []
        study = {'gse': 'GSE1', 'sample_count': 4}
        transport = Mock(side_effect=[self.response(self.indexed_answer(result, study)),
                                      self.response({'citation_0': self.title_evidence(0), 'citation_1': self.title_evidence(0)})])
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            row, labels = model.classify_with_samples(study, self.samples)
            self.assertEqual((row, labels), model.classify_with_samples(study, self.samples))
        self.assertNotIn('omitted_secondary_factors', model.provenance[0])
        self.assertEqual(model.provenance[1]['repair_paths'], ['factor_plan[1].evidence[0]', 'study_category[0].evidence[0]'])
        self.assertEqual(len(row['factor_plan']), 2)
        self.assertEqual(len(labels), 4)
        self.assertEqual(transport.call_count, 2)

    def test_uniform_label_requires_model_evidence_without_python_trimming(self):
        study = {'gse': 'GSE1', 'sample_count': 4, 'geo_summary': 'Treatment-naive patients.'}
        study['geo_overall_design'] = 'Treatment-naive tumor biopsies'
        for sample in self.samples:
            sample['title'] = 'Tumor biopsy'
        result = self.review_result()
        result.update(axes=[], condition_axes=[], factor_plan=[], same_condition='same',
                      uniform_interpretation=self.clear, uniform_condition='Treatment-naive tumor biopsy',
                      condition_evidence=[self.title_evidence(1),
                                          dict(gsm='', field='series_summary', quote=study['geo_summary'])])
        citation = dict(gsm='', field='overall_design', quote=study['geo_overall_design'])
        transport = Mock(side_effect=[self.response(self.indexed_answer(result, study)),
                                      self.response({'citation_0': citation})])
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            row, labels = model.classify_with_samples(study, self.samples)
        self.assertEqual(set(labels.values()), {'Treatment-naive tumor biopsy'})
        self.assertEqual(transport.call_count, 2)
        result['uniform_condition'] = 'Treatment-naive xenograft'
        transport = Mock(side_effect=[self.response(self.indexed_answer(result, study)),
                                      self.response({'citation_0': None})])
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            with self.assertRaisesRegex(LLMClassificationError, 'No supported correction'):
                model.classify_with_samples(study, self.samples)

    def test_experiment_scopes_do_not_rescue_missing_or_overlapping_assignments(self):
        for fault in ('overlap', 'gap', 'unnamed', 'same scope', 'no scopes'):
            with self.subTest(fault=fault):
                result = self.independent_result()
                result['condition_evidence'] = [self.title_evidence(0)]
                payload = self.payload
                if fault == 'overlap':
                    result['axes'][1]['groups'][0]['gsms'].append('GSM1')
                elif fault == 'gap':
                    payload = prepare_payload({'gse': 'GSE1', 'sample_count': 5},
                                              self.samples + [{'gsm': 'GSM5', 'title': 'Other'}])
                    result['specimen_groups'][0]['gsms'].append('GSM5')
                    result['intervention_groups'][0]['gsms'].append('GSM5')
                else:
                    result['factor_plan'][1]['experiment'] = 'Tissue' if fault == 'same scope' else ''
                    if fault == 'no scopes':
                        result['factor_plan'][0]['experiment'] = ''
                validated = validate_result(result, payload, fields='review')
                row, labels = format_study_and_samples(validated, payload)
                self.assertFalse(labels)
                self.assertEqual(row['condition_status'], 'review')

    def test_distinct_model_experiments_keep_shared_arm_names_separate(self):
        from siftgeo import factors
        result = self.independent_result()
        result['factor_plan'] = []
        result['axes'] = []
        for i, name in enumerate(['HT29', 'HCT116']):
            axis = name + ' silencing'
            result['factor_plan'].append(self.factor(axis, 'perturbation', experiment=name + ' genetics'))
            result['axes'].append(self.axis(axis, {'Control': [2*i], 'Knockdown': [2*i+1]}))
            for j, level in enumerate(['Control', 'Knockdown']):
                self.samples[2*i+j].update(source_name=name, characteristics='genotype: ' + level)
        result['condition_axes'] = factors.primary_names(result['factor_plan'])
        result['factor_plan'].append(self.factor('Cell line', 'cell_line', 'secondary'))
        row, mapping = format_study_and_samples(result, self.payload)
        self.assertEqual(row['n_of_conditions'], 4)
        self.assertNotEqual(mapping['GSM1'], mapping['GSM3'])
        self.assertEqual(len(result['axes']), 2)

    def test_numbered_background_experiments_preserve_reciprocal_cocultures(self):
        from siftgeo import factors
        result = self.review_result()
        for arm in ('Coculture', 'Drug'):
            result['factor_plan'] = [self.factor('Cell line', 'cell_line', 'secondary')]
            result['axes'] = []
            for i, line in enumerate(['HT29', 'HCT116']):
                block = f'Experiment {i + 1}'
                name = f'{block}: {line} treatment'
                result['factor_plan'].append(self.factor(name, 'treatment', experiment=block))
                result['axes'].append(self.axis(name, {'Control': [2*i], arm: [2*i+1]}))
                for j, level in enumerate(['Control', arm]):
                    self.samples[2*i+j].update(source_name=line, characteristics='treatment: ' + level)
            result['condition_axes'] = factors.primary_names(result['factor_plan'])
            row, mapping = format_study_and_samples(result, self.payload)
            self.assertEqual(row['n_of_conditions'], 4)
            self.assertTrue(mapping['GSM4'].startswith('Experiment 2'))
            self.assertTrue(mapping['GSM4'].endswith(arm))

    def test_tissue_codes_stay_literal_until_the_model_reports_conflict(self):
        result = self.review_result()
        result['axes'] = [self.axis('Material', {'AA': [0,1], 'BB': [2,3]})]
        result['factor_plan'][0].update(kind='tissue', assessment='reported_only')
        _, labels = format_study_and_samples(result, self.payload)
        self.assertEqual(list(labels.values()), ['AA','AA','BB','BB'])
        result['factor_plan'][0].update(assessment='conflict', reason='GSM2 has a reversed code.')
        row, labels = format_study_and_samples(result, self.payload)
        self.assertFalse(labels)
        self.assertIn('GSM2', row['condition_review_reason'])

    def test_distinct_control_assignments_are_preserved(self):
        result = self.review_result()
        result['axes'] = [self.axis('Material', {'WT': [0], 'Vector': [1], 'KO': [2,3]})]
        row, labels = format_study_and_samples(result, self.payload)
        self.assertEqual(list(labels.values()), ['WT','Vector','KO','KO'])
        self.assertEqual(json.loads(row['samples_per_group']), [1,1,2])

    def test_repeated_characteristic_preserves_the_model_partition(self):
        result = self.review_result()
        for i, sample in enumerate(self.payload['samples']):
            sample['characteristics'] = 'material: colon\nmaterial: ' + ('Biopsies' if i < 2 else 'Organoids')
        row, labels = format_study_and_samples(result, self.payload)
        self.assertEqual(len(labels), 4)
        self.payload['samples'][0]['characteristics'] += '\nmaterial: Organoids'
        self.assertEqual(format_study_and_samples(result, self.payload)[1], labels)

    def test_factor_roles_use_only_primary_axes_in_the_wire_response(self):
        for role, kind in [('secondary', 'cell_line'), ('secondary', 'reagent'), ('blocking', 'donor'),
                           ('technical', 'technical_id'), ('secondary', 'dose')]:
            with self.subTest(role=role, kind=kind):
                result = self.review_result()
                result['factor_plan'].append(self.factor('Background', kind, role, [self.title_evidence(0)]))
                wire = self.indexed_answer(result, {'gse': 'GSE1', 'sample_count': 4})
                self.assertNotIn('condition_axes', wire)
                _, passages = indexed_review_input(self.payload)
                validated = validate_result(expand_review(wire, passages), self.payload, fields='review')
                row, mapping = format_study_and_samples(validated, self.payload)
                self.assertEqual(validated['condition_axes'], ['Material'])
                self.assertEqual(len(mapping), 4)
                self.assertEqual(row['n_of_conditions'], 2)

    def test_response_characteristics_cannot_rewrite_existing_assignments(self):
        result = self.review_result()
        result.update(axes=[self.axis('Response', {'Responder': [0], 'Non-responder': [1, 2, 3]})],
                      condition_axes=['Response'], factor_plan=[self.factor('Response', 'response')])
        for sample, value in zip(self.samples, ['Responder', 'Non-responder', 'Responder', 'Non-responder']):
            sample['characteristics'] = 'response responder vs. non-responder: ' + value
        payload = {'samples': self.samples, 'expected_sample_count': 4}
        row, labels = format_study_and_samples(result, payload)
        self.assertEqual(labels['GSM3'], 'Non-responder')
        self.assertEqual(json.loads(row['samples_per_group']), [1, 3])
        self.samples[1]['characteristics'] = ''
        self.assertEqual(format_study_and_samples(result, payload)[1], labels)

    def test_background_names_do_not_trigger_merging(self):
        result = self.review_result()
        groups = {'A1 Vehicle': [0], 'A1 Drug': [1], 'B2 Vehicle': [2], 'B2 Drug': [3]}
        result.update(axes=[self.axis('Arm', groups)], condition_axes=['Arm'],
                      factor_plan=[self.factor('Arm'), self.factor('Line', 'cell_line', 'secondary')])
        for sample, name in zip(self.samples, groups):
            line, agent = name.split()
            sample.update(source_name=line + ' Cells', characteristics='agent: ' + agent)
        payload = {'samples': self.samples, 'expected_sample_count': 4}
        row, labels = format_study_and_samples(result, payload)
        self.assertEqual(json.loads(row['samples_per_group']), [1, 1, 1, 1])
        self.assertEqual(list(labels.values()), list(groups))

    def test_cell_line_axis_is_used_only_when_selected_by_model(self):
        result = self.review_result()
        result['axes'].append(self.axis('Cell line', {'HCT116': [0,2], 'SW480': [1,3]}))
        result['factor_plan'].append(self.factor('Cell line', 'cell_line', 'secondary', [self.title_evidence(0)]))
        valid = validate_result(result, self.payload, fields='review')
        self.assertEqual(format_study_and_samples(valid, self.payload)[0]['n_of_conditions'], 2)
        result['factor_plan'][1]['role'] = 'primary'
        result['condition_axes'].append('Cell line')
        valid = validate_result(result, self.payload, fields='review')
        self.assertEqual(format_study_and_samples(valid, self.payload)[0]['n_of_conditions'], 4)

    def test_assay_metadata_is_scoped_to_technical_assay_factors(self):
        result = self.review_result()
        evidence = [dict(field='assay_methods', gsm='', quote='Sequenced RNA')]
        result['factor_plan'].append(self.factor('Protocol', 'assay', 'technical', evidence))
        payload = {**self.payload, 'assay_methods': 'Sequenced RNA'}
        validate_result(result, payload, fields='review')
        result['factor_plan'][-1]['role'] = 'secondary'
        with self.assertRaisesRegex(LLMClassificationError, 'invalid GSE field'):
            validate_result(result, payload, fields='review')

    def test_factor_plan_needs_evidence_and_consistent_roles(self):
        result = self.review_result()
        result['factor_plan'].append(self.factor('Donor', 'donor', 'blocking'))
        with self.assertRaisesRegex(LLMClassificationError, 'missing evidence'):
            validate_result(result, self.payload, fields='review')
        result['factor_plan'][1]['evidence'] = [self.title_evidence(0)]
        result['condition_axes'] = []
        with self.assertRaisesRegex(LLMClassificationError, 'primary factors'):
            validate_result(result, self.payload, fields='review')

    def test_species_axis_is_applied_only_if_the_model_selected_it(self):
        result = self.review_result()
        for i, sample in enumerate(self.samples):
            sample['organism'] = 'Human' if i % 2 else 'Mouse'
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4}, self.samples)
        row, mapping = format_study_and_samples(validate_result(result, payload, fields='review'), payload)
        self.assertEqual(row['n_of_conditions'], 2)
        self.assertEqual(len(mapping), 4)
        result['axes'].append(self.axis('Species', {'Mouse': [0, 2], 'Human': [1, 3]}))
        result['condition_axes'].append('Species')
        result['factor_plan'].append(self.factor('Species', 'species'))
        row, mapping = format_study_and_samples(validate_result(result, payload, fields='review'), payload)
        self.assertEqual(row['n_of_conditions'], 4)

    def test_optional_contrasts_do_not_change_model_reagent_groups(self):
        for kind in ('siRNA', 'shRNA', 'sgRNA', 'clone'):
            labels = [f'{kind} #{i} to gene A' for i in [1, 2]]
            design = 'We compared ' + ' versus '.join(labels)
            payload = {**self.payload, 'overall_design': design}
            result = self.review_result()
            axis = self.axis('Perturbation', {labels[0]: [0,1], labels[1]: [2,3]})
            result.update(axes=[axis], condition_axes=['Perturbation'],
                          factor_plan=[self.factor('Perturbation', 'perturbation')])
            row, mapping = format_study_and_samples(validate_result(result, payload, fields='review'), payload)
            self.assertEqual(set(mapping.values()), set(labels))
            axis['contrasts'] = [dict(groups=labels, basis='explicit',
                                      evidence=[dict(field='overall_design', gsm='', quote=design)])]
            row, mapping = format_study_and_samples(validate_result(result, payload, fields='review'), payload)
            self.assertEqual(row['n_of_conditions'], 2)

    def test_numeric_thresholds_remain_verbatim_across_units(self):
        for low, high in [('<=3 cycles', '>=6 cycles'), ('<7 days', '>=7 days'), ('<=2.5 mg','>2.5 mg')]:
            result = self.review_result()
            result['axes'] = [self.axis('Material', {low: [0,1], high: [2,3]})]
            self.payload['samples'][0]['characteristics'] = 'time: 9 hours'
            row, mapping = format_study_and_samples(result, self.payload)
            self.assertEqual(list(mapping.values()), [low, low, high, high])
            self.assertEqual(row['n_of_conditions'], 2)

    def test_numeric_membership_gap_is_referred_to_luna_even_when_measurement_is_explicit(self):
        from siftgeo.model_review import membership_issues
        result = self.review_result()
        result['axes'] = [self.axis('Material', {'<7 days': [0,1], '>=7 days': [2]})]
        self.payload['samples'][3]['characteristics'] = 'time: 8 days'
        issue, = membership_issues(result, self.payload)
        self.assertEqual(issue.gsm, 'GSM4')
        self.assertEqual(issue.request()['field'], 'Material')
        self.assertEqual(result['axes'][0]['groups'][1]['gsms'], ['GSM3'])
        self.assertFalse(format_study_and_samples(result, self.payload)[1])

    def test_treatment_protocol_cannot_assign_a_sample_to_a_condition(self):
        text = 'Drug mixtures were incubated with cultures for two hours.'
        for sample in self.samples:
            sample['treatment_protocol'] = text
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4}, self.samples)
        evidence = [dict(gsm='', field='treatment_protocols', quote=text)]
        result = self.review_result()
        result['factor_plan'].append(self.factor('Duration', 'time', 'secondary', evidence))
        validate_result(result, payload, fields='review')
        result['axes'][0]['groups'][0]['evidence'] = evidence
        with self.assertRaisesRegex(LLMClassificationError, 'invalid GSE field'):
            validate_result(result, payload, fields='review')

    def test_primary_clinical_factors_keep_response_and_timing_separate(self):
        result = self.review_result()
        result.update(axes=[self.axis('Time', {'Pre': [0,1], 'Post': [2,3]}),
                            self.axis('Response', {'Complete': [0,2], 'Partial': [1,3]})],
                      condition_axes=['Time','Response'],
                      factor_plan=[self.factor('Time','time'), self.factor('Response','response'),
                                   self.factor('Patient', 'donor','blocking',[self.title_evidence(0)])])
        row, mapping = format_study_and_samples(validate_result(result,self.payload,fields='review'),self.payload)
        self.assertEqual(row['n_of_conditions'], 4)
        self.assertIn('Response: Complete', mapping['GSM1'])
        self.assertNotIn('Patient', mapping['GSM1'])

    def test_review_uses_one_full_model_answer_and_reuses_only_matching_cache(self):
        result = self.review_result()
        study = {'gse': 'GSE1', 'sample_count': 4, 'title': 'Biopsies and organoids'}
        def response(data):
            return {'status': 'completed', 'output': [{'type': 'message', 'content': [
                {'type': 'output_text', 'text': json.dumps(data)}]}]}
        legacy = self.result(result['axes'], result['condition_axes'])
        transport = Mock(side_effect=[response(legacy), response(self.indexed_answer(result, study))])
        with TemporaryDirectory() as cache:
            OpenAIConditionClassifier('test', cache_dir=cache, transport=transport).classify_study(study, self.samples)
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            annotation, labels = model.classify_with_samples(study, self.samples)
            self.assertEqual((annotation, labels), model.classify_with_samples(study, self.samples))
        self.assertEqual(transport.call_count, 2)
        request = transport.call_args.args[0]
        self.assertNotIn('sample_types', request['text']['format']['schema']['properties'])
        self.assertIn('specimen_groups', request['text']['format']['schema']['required'])
        self.assertNotIn('compartment', request['instructions'])
        self.assertNotIn('cell_compartment', json.dumps(request['text']['format']['schema']))
        self.assertNotIn('cell_compartments', annotation)
        self.assertEqual(annotation['specimens_by_gsm']['GSM3']['experimental_model'], 'Organoid')
        self.assertEqual(annotation['sample_types'], 'biospecimen; organoid')
        self.assertEqual(annotation['n_specimen_types'], 2)
        self.assertEqual(annotation['n_of_factors'], 1)
        self.assertTrue(annotation['factor_plan'][0]['evidence'])
        self.assertIs(annotation['multiple_specimen_types'], True)
        self.assertIn('intervention_groups', request['text']['format']['schema']['required'])
        schema = request['text']['format']['schema']['properties']['intervention_groups']['items']
        choices = schema['properties']['interventions']['anyOf'][1]['items']['properties']['type']['enum']
        self.assertIn('Gene perturbation', choices)
        self.assertNotIn('Genetic perturbation', choices)
        self.assertNotIn('Gene expression perturbation', choices)
        self.assertEqual(json.loads(request['input'])['title'][0][1], study['title'])
        self.assertNotIn('contain_treatment', request['text']['format']['schema']['properties'])
        self.assertNotIn('treatment_type', request['text']['format']['schema']['properties'])
        self.assertEqual(labels, {'GSM1': 'Biopsies', 'GSM2': 'Biopsies', 'GSM3': 'Organoids', 'GSM4': 'Organoids'})
        self.assertEqual(annotation['interventions_by_gsm']['GSM1']['intervention_type'], 'No intervention')
        self.assertEqual(annotation['interventions_by_gsm']['GSM4']['intervention_type'], 'Unknown')

    def test_intervention_citation_repair_keeps_the_model_assignments(self):
        self.samples[2]['title'] = 'Primary CRC organoid with BACH1 knockdown'
        self.samples[3]['title'] = 'Metastatic CRC organoid with BACH1 knockdown'
        result = self.review_result()
        group = result['intervention_groups'][1]
        group['interventions'] = [{'type': 'Gene perturbation', 'method': 'Knockdown', 'target': 'BACH1'}]
        group['evidence'] = [dict(self.title_evidence(2), quote='BACH1 silencing')]
        def response(data):
            return {'status': 'completed', 'output': [{'type': 'message', 'content': [
                {'type': 'output_text', 'text': json.dumps(data)}]}]}
        indexed = self.indexed_answer(result, {'gse': 'GSE1', 'sample_count': 4})
        transport = Mock(side_effect=[response(indexed), response({'citation_0': self.title_evidence(2)})])
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            annotation, _ = model.classify_with_samples({'gse': 'GSE1', 'sample_count': 4}, self.samples)
        self.assertEqual(transport.call_count, 2)
        self.assertEqual(model.provenance[1]['repair_paths'], ['intervention_groups[1].evidence[0]'])
        diagnostic = model.provenance[1]['citation_repair']
        self.assertEqual(diagnostic['outcome'], 'Corrected')
        self.assertGreaterEqual(diagnostic['seconds'], 0)
        self.assertEqual(diagnostic['issues'], [
            {'path': 'intervention_groups[1].evidence[0]', 'reason': 'Unknown passage ID', 'source_field': None}
        ])
        assignments = annotation['interventions_by_gsm']
        self.assertEqual(assignments['GSM4']['intervention_target'], 'BACH1')
        self.assertEqual(assignments['GSM1']['intervention_target'], '')

    def test_review_rejects_missing_repeated_or_unsupported_interventions(self):
        for update in ({'gsms': ['GSM3']}, {'gsms': ['GSM2', 'GSM3', 'GSM4']},
                       {'gsms': ['GSM3', 'GSM4', 'GSM5']}, {'interventions': []},
                       {'treatments': ['drug_treatment', 'absent']}, {'evidence': [self.title_evidence(0)]},
                       {'interventions': [{'type': 'Gene perturbation', 'method': 'Knockout', 'target': 'ABC'}]}):
            result = self.review_result()
            result['intervention_groups'][1].update(update)
            with self.subTest(change=update), self.assertRaises(LLMClassificationError):
                validate_result(result, self.payload, fields='review')
        with self.assertRaises(LLMClassificationError):
            validate_result(self.result([], []), self.payload, fields='review')

    def test_review_does_not_infer_axes_when_model_leaves_them_unresolved(self):
        result = self.review_result()
        result['condition_axes'] = []
        result['factor_plan'] = []
        annotation, labels = format_study_and_samples(validate_result(result, self.payload, fields='review'), self.payload)
        self.assertEqual(labels, {})
        self.assertEqual(annotation['condition_status'], 'review')

    def test_treatment_summary_uses_only_model_exposures_and_preserves_controls(self):
        study = {'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': 'Some patients received therapy.'}
        for codes, presence, modality, status in [
            ([], False, 'not_reported', 'not_reported'),
            (['absent'], False, 'not_reported', 'absent'),
            (['unclear'], '', 'not_reported', 'unclear'),
            (['present_unspecified'], True, 'not_reported', 'present'),
            (['drug_treatment'], True, 'drug_treatment', 'present'),
            (['immunotherapy', 'chemotherapy'], True, 'chemotherapy; immunotherapy', 'present'),
        ]:
            with self.subTest(codes=codes), TemporaryDirectory() as cache:
                result = self.review_result()
                result['intervention_groups'][0]['treatments'] = ['absent']
                result['intervention_groups'][1].update(treatments=codes, evidence=[self.title_evidence(2)])
                wire = self.indexed_answer(result, study)
                transport = Mock(return_value={'status': 'completed', 'output': [{'type': 'message', 'content': [
                    {'type': 'output_text', 'text': json.dumps(wire)}]}]})
                model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
                row, _ = model.classify_with_samples(study, self.samples)
                self.assertEqual((row['contain_treatment'], row['treatment_type']), (presence, modality))
                samples = row['interventions_by_gsm']
                self.assertEqual(samples['GSM1']['treatment_status'], 'absent')
                self.assertEqual(samples['GSM3']['treatment_status'], status)
                transport.assert_called_once()

    def test_cohort_treatment_requires_series_source_and_never_labels_controls(self):
        study = {'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': 'Some patients received therapy.'}
        payload = prepare_payload(study, self.samples)
        result = self.review_result()
        result['cohort_only'] = {'treatments': ['present_unspecified'], 'evidence': [self.title_evidence(0)]}
        with self.assertRaises(LLMClassificationError):
            validate_result(result, payload, fields='review')
        result['cohort_only']['evidence'] = [
            {'gsm': '', 'field': 'overall_design', 'quote': study['geo_overall_design']}]
        wire = self.indexed_answer(result, study)
        with TemporaryDirectory() as cache:
            transport = Mock(return_value={'status': 'completed', 'output': [{'type': 'message', 'content': [
                {'type': 'output_text', 'text': json.dumps(wire)}]}]})
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            row, _ = model.classify_with_samples(study, self.samples)
        self.assertTrue(row['contain_treatment'])
        self.assertEqual({v['treatment_status'] for v in row['interventions_by_gsm'].values()}, {'not_reported'})

    def test_passages_preserve_every_character_and_bound_the_source(self):
        self.samples[1]['description'] = 'Long text with spaces. ' * 75 + 'end'
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4}, self.samples)
        data, passages = indexed_review_input(payload)
        chunks = json.loads(data)['samples'][1]['description']
        self.assertEqual(''.join(text for _, text in chunks), self.samples[1]['description'])
        for index, text in chunks:
            self.assertLessEqual(len(text), 500)
            self.assertEqual(passages[index], {'gsm': 'GSM2', 'field': 'description', 'quote': text})

    def test_observed_sirna_groups_do_not_retry_optional_comparison_citations(self):
        study = {'gse': 'GSE1', 'sample_count': 6, 'geo_summary': 'We compared control siRNA and AF339830 siRNA.',
                 'geo_overall_design': 'RNA sequencing after knockdown.'}
        names = ['Control siRNA', 'lncRNA-AF339830 siRNA']
        self.samples = [{'gsm': f'GSM{i+1}', 'title': f'SW480_{names[i//3]}{i%3+1}'} for i in range(6)]
        result = self.review_result()
        for key in ('specimen_groups', 'intervention_groups'):
            result[key][1]['gsms'].extend(['GSM5', 'GSM6'])
        axis = self.axis('Treatment', {names[0]: [0, 1, 2], names[1]: [3, 4, 5]})
        summary = {'gsm': '', 'field': 'series_summary', 'quote': study['geo_summary']}
        result.update(axes=[axis], condition_axes=['Treatment'], condition_evidence=[self.title_evidence(0), summary])
        axis['groups'][0]['evidence'].append(summary)
        for evidence, supported in [([summary], True), ([], False), ([self.title_evidence(0)], False),
                                    ([{**summary, 'quote': 'Not in GEO'}], False)]:
            with self.subTest(evidence=evidence), TemporaryDirectory() as cache:
                axis['contrasts'] = [{'groups': names, 'basis': 'explicit', 'evidence': evidence}]
                wire = self.indexed_answer(result, study)
                transport = Mock(return_value={'status': 'completed', 'output': [{'type': 'message', 'content': [
                    {'type': 'output_text', 'text': json.dumps(wire)}]}]})
                model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
                valid, payload = model._classify_result(study, self.samples, fields='review')
                self.assertEqual(bool(valid['axes'][0]['contrasts']), supported)
                self.assertEqual(valid['condition_evidence'], [self.title_evidence(0)])
                row, labels = format_study_and_samples(valid, payload)
                self.assertEqual(row['condition_status'], 'resolved')
                self.assertEqual(labels, {s['gsm']: names[i//3] for i, s in enumerate(self.samples)})
                self.assertEqual(transport.call_count, 1)

    def test_observed_control_does_not_require_an_invented_procedure(self):
        groups = {'Control': [0, 1], 'GENE KO': [2], 'GENE putback': [3]}
        result = self.review_result()
        axis = self.axis('Genotype', groups)
        for group in axis['groups']:
            value = 'genotype/variation: ' + group['label']
            for i in groups[group['label']]:
                self.samples[i].update(characteristics=value)
            group['evidence'] = [{'gsm': group['gsms'][0], 'field': 'characteristics', 'quote': value}]
        result.update(axes=[axis], condition_axes=['Genotype'], condition_evidence=[])
        result['intervention_groups'][0].update(interventions=[{'type': 'Unknown', 'method': '', 'target': ''}],
                                                evidence=[])
        study = {'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': 'RKO with GENE KO or putback.'}
        wire = self.indexed_answer(result, study)
        transport = Mock(return_value={'status': 'completed', 'output': [{'type': 'message', 'content': [
            {'type': 'output_text', 'text': json.dumps(wire)}]}]})
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            row, labels = model.classify_with_samples(study, self.samples)
        self.assertEqual(list(labels.values()), ['Control', 'Control', 'GENE KO', 'GENE putback'])
        self.assertEqual(row['interventions_by_gsm']['GSM1']['intervention_type'], 'Unknown')
        self.assertEqual(row['interventions_by_gsm']['GSM1']['treatment_status'], 'not_reported')
        self.assertEqual(transport.call_count, 1)

    def test_optional_summary_citations_require_exact_text_without_keyword_inference(self):
        for text in ('We compared normal and unrelated tissue.', 'Normal and primary samples.',
                     'We did not compare normal and primary samples.', 'We compared normal and metastatic samples.'):
            with self.subTest(text=text):
                result = self.review_result()
                result['condition_evidence'] = []
                axis = self.axis('Material', {'Normal': [0, 1], 'Primary': [2, 3]})
                result['axes'] = [axis]
                axis['contrasts'] = [{'groups': ['Normal', 'Primary'], 'basis': 'explicit',
                                      'evidence': [{'field': 'series_summary', 'quote': text, 'gsm': ''}]}]
                valid = validate_result(result, {**self.payload, 'series_summary': text}, fields='review')
                self.assertEqual(valid['axes'][0]['contrasts'][0]['evidence'][0]['quote'], text)
                checked = validate_result(result, self.payload, fields='review')
                self.assertEqual(checked['axes'][0]['contrasts'], [])
                self.assertEqual(valid['condition_evidence'], [self.title_evidence(0), self.title_evidence(2)])

    def test_dropping_optional_contrasts_keeps_identity_and_inferred_mapping_safeguards(self):
        result = self.review_result()
        axis = result['axes'][0]
        axis['axis'] = 'cell line'
        result['condition_axes'] = ['cell line']
        result['factor_plan'] = [self.factor('cell line', 'cell_line')]
        axis['contrasts'] = [{'groups': ['Biopsies', 'Organoids'], 'basis': 'explicit', 'evidence': []},
                             {'groups': ['Biopsies', 'Unknown'], 'basis': 'explicit', 'evidence': []}]
        valid = validate_result(result, self.payload, fields='review')
        row, labels = format_study_and_samples(valid, self.payload)
        self.assertEqual(valid['axes'][0]['contrasts'], [])
        self.assertEqual(len(labels), 4)
        axis['basis'] = 'inferred'
        with self.assertRaisesRegex(LLMClassificationError, 'overall-design evidence'):
            validate_result(result, self.payload, fields='review')

    def test_disallowed_series_passage_triggers_only_scoped_citation_repair(self):
        study = {'gse': 'GSE1', 'sample_count': 4, 'geo_summary': 'Background only'}
        for field in ('series_summary', 'overall_design'):
            with self.subTest(field=field), TemporaryDirectory() as cache:
                study['geo_overall_design'] = 'We compared biopsies and organoids'
                payload = prepare_payload(study, self.samples)
                result = self.review_result()
                group = result['axes'][0]['groups'][0]
                group['evidence'] = [{'gsm': '', 'field': field, 'quote': payload[field]}]
                result['axes'][0]['contrasts'] = [
                    {'groups': ['Biopsies', 'Organoids'], 'basis': 'explicit', 'evidence': []}]
                wire = self.indexed_answer(result, study)
                def response(data):
                    return {'status': 'completed', 'output': [{'type': 'message', 'content': [
                        {'type': 'output_text', 'text': json.dumps(data)}]}]}
                transport = Mock(side_effect=[response(wire), response({'citation_0': self.title_evidence(0)})])
                model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
                _, labels = model.classify_with_samples(study, self.samples)
                self.assertEqual(labels['GSM1'], 'Biopsies')
                self.assertEqual(transport.call_count, 2)
                requests = json.loads(transport.call_args.args[0]['input'])['citation_requests']
                self.assertEqual(list(requests), ['citation_0'])
                repair = requests['citation_0']
                self.assertEqual(repair['allowed_gsms'], ['GSM1', 'GSM2'])
                self.assertNotIn('series_summary', repair['study_fields'])
                issue, = model.provenance[1]['citation_repair']['issues']
                if field == 'series_summary':
                    self.assertEqual(issue['reason'], 'Study field not allowed for this annotation')
                    self.assertEqual(issue['source_field'], field)
                else:
                    self.assertEqual(issue['reason'], 'No citation from a sample in this group')
                    self.assertIsNone(issue['source_field'])

    def test_omitted_member_is_never_filled_from_metadata_by_python(self):
        from siftgeo.model_review import membership_issues
        result = self.review_result()
        group = result['axes'][0]['groups'][1]
        group['gsms'].pop()
        for value in ['Biopsies', 'unknown', 'Organoids', '']:
            self.payload['samples'][3]['characteristics'] = 'Material: ' + value
            issue, = membership_issues(result, self.payload)
            self.assertEqual((issue.gsm, issue.reason), ('GSM4', 'Missing sample assignment'))
            self.assertEqual(group['gsms'], ['GSM3'])
            self.assertFalse(format_study_and_samples(result, self.payload)[1])

    def test_design_totals_never_generate_an_extra_factor(self):
        result = self.review_result()
        self.payload['overall_design'] = 'The samples comprise 2 untreated (UNT) and 2 treated (TRT) samples.'
        row, mapping = format_study_and_samples(result, self.payload)
        self.assertEqual(set(mapping.values()), {'Biopsies', 'Organoids'})
        self.assertEqual(row['n_of_conditions'], 2)
        self.assertEqual([f['name'] for f in result['factor_plan']], ['Material'])

    def test_duplicate_or_empty_factor_identifiers_are_rejected(self):
        for name in ('Material', ' material ', '', ' '):
            with self.subTest(name=name):
                result = self.review_result()
                result['factor_plan'].append(self.factor(name, 'other', 'secondary', [self.title_evidence(0)]))
                with self.assertRaisesRegex(LLMClassificationError, 'distinct name'):
                    validate_result(result, self.payload, fields='review')

    def test_primary_context_role_is_inconsistent(self):
        result = self.review_result()
        result['factor_plan'][0].update(assessment='context')
        with self.assertRaisesRegex(LLMClassificationError, 'context'):
            validate_result(result, self.payload, fields='review')

    def test_independent_factor_selection_preserves_membership_and_unavailable_comparisons(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        _, passages = indexed_review_input(self.payload)
        wire = self.indexed_answer(self.review_result(), study)
        evidence = wire['axes'][0]['groups'][0]['evidence']
        missing = dict(self.factor('Response', 'response', evidence=evidence),
                       assessment='missing', reason='No sample key for response')
        wire['factor_plan'].append(missing)
        wire['same_condition'] = {'limited_reason': 'Response unavailable. Material is documented.'}
        result = validate_result(expand_review(wire, passages), self.payload, fields='review')
        row, mapping = format_study_and_samples(result, self.payload)
        self.assertEqual(len(mapping), 4)
        self.assertEqual(row['n_of_conditions'], 2)
        self.assertEqual(result['condition_axes'], ['Material'])
        self.assertIn('No sample key for response', result['condition_limitation'])
        self.assertEqual(result['factor_plan'][1]['assessment'], 'missing')
        from siftgeo import factors
        self.assertEqual(factors.factor_count(result), 1)
        for kind, assessment in [('response', 'conflict'), ('species', 'missing'), ('fraction', 'missing')]:
            missing.update(kind=kind, assessment=assessment)
            wire['same_condition'] = 'mixed' if assessment == 'conflict' else {'missing_reason': 'Missing key'}
            result = validate_result(expand_review(wire, passages), self.payload, fields='review')
            self.assertFalse(format_study_and_samples(result, self.payload)[1])

    def test_missing_only_factor_cannot_become_uniform(self):
        result = self.review_result()
        result.update(same_condition='same', uniform_condition='Baseline', uniform_interpretation=self.clear,
                      axes=[], condition_axes=[])
        result['factor_plan'][0].update(assessment='missing', reason='No sample key')
        row, mapping = format_study_and_samples(result, self.payload)
        self.assertFalse(mapping)
        self.assertIn('No sample key', row['condition_review_reason'])

    def test_reported_factor_preserves_literal_levels_and_reason(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        _, passages = indexed_review_input(self.payload)
        wire = self.indexed_answer(self.review_result(), study)
        wire['factor_plan'][0].update(assessment='reported_only', reason='Original codes only')
        result = validate_result(expand_review(wire, passages), self.payload, fields='review')
        self.assertIn('Original codes only', result['condition_limitation'])
        self.assertEqual(len(format_study_and_samples(result, self.payload)[1]), 4)
        wire['axes'][0]['groups'][0]['gsms'].pop()
        result = expand_review(wire, passages)
        self.assertFalse(format_study_and_samples(result, self.payload)[1])

    def test_missing_or_conflicting_keys_block_even_complete_partitions(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        _, passages = indexed_review_input(self.payload)
        wire = self.indexed_answer(self.review_result(), study)
        for key in ('conflict_reason', 'missing_reason'):
            wire['same_condition'] = {key: 'Verify exposure for GSM2.'}
            result = validate_result(expand_review(wire, passages), self.payload, fields='review')
            row, mapping = format_study_and_samples(result, self.payload)
            self.assertEqual(row['condition_status'], 'review')
            self.assertIn('GSM2', row['condition_review_reason'])
            self.assertFalse(mapping)
        wire['same_condition'] = {'limited_reason': ' '}
        with self.assertRaises(LLMClassificationError):
            expand_review(wire, passages)

    def test_unmapped_design_arm_is_permitted_only_on_held_review(self):
        result = self.review_result()
        self.payload['overall_design'] = 'Biopsies versus organoids'
        group = result['axes'][0]['groups'][1]
        group.update(gsms=[], evidence=[dict(gsm='', field='overall_design', quote='organoids')])
        with self.assertRaises(LLMClassificationError):
            validate_result(result, self.payload, fields='review')
        result.update(same_condition='unclear', unclear_condition_reason='Missing specimen key')
        validate_result(result, self.payload, fields='review')
        self.assertFalse(format_study_and_samples(result, self.payload)[1])

    def test_limited_membership_keeps_literal_codes_and_shows_note(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        for i, sample in enumerate(self.samples):
            sample['title'] = ['Neg_1', 'Neg_2', 'Pos_1', 'Pos_2'][i]
        result = self.review_result()
        result['axes'] = [self.axis('Treatment', {'Neg': [0, 1], 'Pos': [2, 3]})]
        result['factor_plan'] = [self.factor('Treatment', 'treatment')]
        result['condition_axes'] = ['Treatment']
        wire = self.indexed_answer(result, study)
        wire['factor_plan'][0].update(assessment='reported_only', reason='Original codes only')
        note = 'Signs distinguish arms but the agent key is missing.'
        wire['same_condition'] = {'limited_reason': note}
        wire['axes'][0]['groups'][0]['interpretation'] = {'unclear_reason': 'Code has no expansion.'}
        response = {'status': 'completed', 'output': [{'type': 'message', 'content': [
            {'type': 'output_text', 'text': json.dumps(wire)}]}]}
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=Mock(return_value=response))
            row, mapping = model.classify_with_samples(study, self.samples)
        self.assertEqual(row['condition_status'], 'resolved')
        self.assertEqual(set(mapping.values()), {'Neg', 'Pos'})
        row['conditions_by_gsm'] = mapping
        self.assertIn(note, row['condition_limitation'])
        self.payload = prepare_payload(study, self.samples)
        self.payload['samples'][0]['title'] = 'Pos_5'
        result['condition_limitation'] = note
        result['axes'][0]['groups'][0]['interpretation'] = dict(interpretable=False, reason='Undefined.')
        self.assertFalse(format_study_and_samples(result, self.payload)[1])

    def test_disputed_titles_never_cause_python_reassignment(self):
        result = self.review_result()
        result['axes'] = [self.axis('Treatment', {'Vehicle': [0, 1], 'Treated': [2, 3]})]
        result['condition_axes'] = ['Treatment']
        result['factor_plan'] = [self.factor('Treatment', 'treatment')]
        for index, sample in enumerate(self.payload['samples']):
            sample['characteristics'] = 'Treatment: ' + ('Treated' if index < 2 else 'Vehicle')
            sample['title'] = ('Vehicle' if index < 2 else 'Treated') + ' rep1'
        row, mapping = format_study_and_samples(result, self.payload)
        self.assertEqual(row['n_of_conditions'], 2)
        self.assertEqual(mapping['GSM1'], result['axes'][0]['groups'][0]['label'])
        result.update(same_condition='unclear', unclear_condition_reason='Conflicting evidence')
        self.assertFalse(format_study_and_samples(result, self.payload)[1])

    def test_redundant_category_citation_is_sent_for_repair_instead_of_dropped(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        result = self.review_result()
        result['study_category'][0]['evidence'].append(dict(gsm='', field='title', quote=''))
        transport = Mock(side_effect=[self.response(self.indexed_answer(result, study)),
                                      self.response({'citation_0': self.title_evidence(1)})])
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            model.classify_with_samples(study, self.samples)
        self.assertEqual(model.provenance[1]['repair_paths'], ['study_category[0].evidence[1]'])

    def test_agent_code_keeps_the_model_interpretation(self):
        result = self.review_result()
        result['factor_plan'][0]['kind'] = 'treatment'
        group = result['axes'][0]['groups'][0]
        group['label'] = 'X82'
        self.assertEqual(format_study_and_samples(result, self.payload)[1]['GSM1'], 'X82')
        group['interpretation'] = dict(interpretable=False, reason='Undocumented code')
        self.payload['overall_design'] = 'X82 versus vehicle'
        row, mapping = format_study_and_samples(result, self.payload)
        self.assertFalse(mapping)
        self.assertIn('Undocumented code', row['condition_review_reason'])

    def test_review_reason_is_exclusive_to_unresolved_groups(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        _, passages = indexed_review_input(self.payload)
        wire = self.indexed_answer(self.review_result(), study)
        group = wire['axes'][0]['groups'][0]
        self.assertEqual(group['interpretation'], 'clear')
        group['interpretation'] = {'interpretable': True, 'reason': 'contradictory'}
        with self.assertRaises(LLMClassificationError):
            expand_review(wire, passages)
        group['interpretation'] = {'unclear_reason': 'The source is ambiguous'}
        result = validate_result(expand_review(wire, passages), self.payload, fields='review')
        row, mapping = format_study_and_samples(result, self.payload)
        self.assertIn('The source is ambiguous', row['condition_review_reason'])
        self.assertFalse(mapping)
        group['interpretation'] = {'unclear_reason': '   '}
        with self.assertRaises(LLMClassificationError):
            validate_result(expand_review(wire, passages), self.payload, fields='review')

    def test_review_rejects_incompatible_intervention_and_treatment_combinations(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        _, passages = indexed_review_input(self.payload)
        for change in [
            {'interventions': [{'type': 'Unknown', 'target': 'GENE1', 'method': 'Editing'}]},
            {'treatments': ['absent', 'drug_treatment']},
            {'treatments': ['present_unspecified', 'chemotherapy']},
        ]:
            wire = self.indexed_answer(self.review_result(), study)
            wire['intervention_groups'][0].update(change)
            with self.subTest(change=change), self.assertRaises(LLMClassificationError):
                expand_review(wire, passages)
        conflicting = self.review_result()
        for group in conflicting['intervention_groups']:
            group['treatments'] = ['absent']
        conflicting['cohort_only'] = {'treatments': ['chemotherapy'], 'evidence': []}
        with self.assertRaisesRegex(LLMClassificationError, 'conflicts with absence'):
            validate_result(conflicting, self.payload, fields='review')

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
        transport = Mock(side_effect=[invalid, self.response({'citation_0': citation})])
        with TemporaryDirectory() as cache:
            classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
            answer = classifier.classify_with_samples(study, self.samples)
            self.assertEqual(answer[0]['condition_status'], 'resolved')
            self.assertEqual(answer[1], {'GSM1': 'Biopsy', 'GSM2': 'Biopsy', 'GSM3': 'Organoid', 'GSM4': 'Organoid'})
            self.assertEqual(classifier.classify_with_samples(study, self.samples), answer)
            first, retry = [call.args[0] for call in transport.call_args_list]
            retried = json.loads(retry['input'])
            jobs = retried.pop('citation_requests')
            self.assertEqual(json.loads(first['input']), retried)
            self.assertEqual(list(jobs), ['citation_0'])
            self.assertEqual(retry['text']['format']['name'], 'geo_citation_repair')
            self.assertEqual(list(retry['text']['format']['schema']['properties']), ['citation_0'])
            self.assertIn('axes[0].contrasts[0].evidence[0]', retry['instructions'])
            self.assertIn('invalid GSE field', retry['instructions'])
            self.assertNotIn('a generated comparison', retry['instructions'])
            failed, corrected, hit = classifier.provenance
            self.assertIn('validation_error', failed)
            self.assertEqual(corrected['attempt'], 2)
            self.assertTrue(hit['cache'])
            self.assertEqual(hit['record']['prompt_sha256'], failed['prompt_sha256'])
            self.assertEqual(hit['record']['citation_repair']['prompt_sha256'], corrected['prompt_sha256'])
            self.assertEqual(hit['record']['classification'], result)

    def test_one_repair_for_multiple_slots_preserves_valid_quotes_and_assignments(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        axis = self.axis('Material', {'Biopsy': [0, 1], 'Organoid': [2, 3]})
        result = self.result([axis], ['Material'])
        result['study_category'][0]['evidence'] = []
        axis['groups'][0]['evidence'].append({'gsm': '', 'field': 'overall_design', 'quote': 'incorrect'})
        patch = {'citation_0': self.title_evidence(1), 'citation_1': self.title_evidence(1)}
        transport = Mock(side_effect=[self.response(result), self.response(patch)])
        with TemporaryDirectory() as cache:
            classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
            classifier.classify_with_samples(study, self.samples)
            self.assertEqual(classifier.provenance[1]['repair_paths'], [
                'study_category[0].evidence[0]', 'axes[0].groups[0].evidence[1]'])
            diagnostic = classifier.provenance[1]['citation_repair']
            self.assertEqual(diagnostic['outcome'], 'Corrected')
            self.assertEqual(diagnostic['issues'], [
                {'path': 'study_category[0].evidence[0]', 'reason': 'Missing citation', 'source_field': None},
                {'path': 'axes[0].groups[0].evidence[1]', 'reason': 'Quote does not match the cited field',
                 'source_field': 'overall_design'}])
            self.assertNotIn('incorrect', json.dumps(diagnostic))
            result['study_category'][0]['evidence'] = [patch['citation_0']]
            axis['groups'][0]['evidence'][1] = patch['citation_1']
            cached = json.loads(next(Path(cache).glob('*.json')).read_text(encoding='utf-8'))
            self.assertEqual(cached['classification'], result)

    def test_repair_cannot_rewrite_a_claim_or_move_a_named_sample_citation(self):
        axis = self.axis('Material', {'Biopsy': [0, 1], 'Organoid': [2, 3]})
        axis['groups'][0]['evidence'][0]['quote'] = 'invented'
        bad = self.response(self.result([axis], ['Material']))
        for patch in ({'citation_0': self.title_evidence(0), 'axes': []},
                      {'citation_0': self.title_evidence(1)}, {'citation_0': self.title_evidence(3)},
                      {'citation_0': None}):
            with self.subTest(patch=patch), TemporaryDirectory() as cache:
                transport = Mock(side_effect=[bad, self.response(patch)])
                classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
                with self.assertRaises(LLMClassificationError):
                    classifier.classify_with_samples({'gse': 'GSE1', 'sample_count': 4}, self.samples)
                self.assertEqual(transport.call_count, 2)
                self.assertFalse(list(Path(cache).iterdir()))

    def test_structural_error_prevents_repair_even_if_a_quote_also_failed(self):
        axis = self.axis('Material', {'Biopsy': [0, 1], 'Organoid': [1, 2, 3]})
        axis['groups'][0]['evidence'][0]['quote'] = 'invented'
        transport = Mock(return_value=self.response(self.result([axis], ['Material'])))
        with TemporaryDirectory() as cache:
            classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
            with self.assertRaisesRegex(LLMClassificationError, 'overlapping'):
                classifier.classify_with_samples({'gse': 'GSE1', 'sample_count': 4}, self.samples)
            transport.assert_called_once()

    def test_pending_citation_cannot_bypass_required_contrast_design_evidence(self):
        axis = self.axis('Material', {'Biopsy': [0, 1], 'Organoid': [2, 3]})
        axis['contrasts'] = [{'basis': 'explicit', 'groups': ['Biopsy', 'Organoid'], 'evidence': []}]
        transport = Mock(side_effect=[self.response(self.result([axis], ['Material'])),
                                      self.response({'citation_0': self.title_evidence(1)})])
        with TemporaryDirectory() as cache:
            classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
            with self.assertRaisesRegex(LLMClassificationError, 'requires overall-design evidence'):
                classifier.classify_with_samples({'gse': 'GSE1', 'sample_count': 4}, self.samples)
            self.assertEqual(transport.call_count, 2)
            self.assertFalse(list(Path(cache).iterdir()))

    def test_repeated_unsupported_quote_has_one_retry_and_no_cache(self):
        axis = self.axis('Material', {'Biopsy': [0, 1], 'Organoid': [2, 3]})
        axis['groups'][0]['evidence'][0]['quote'] = 'not a source excerpt'
        transport = Mock(side_effect=[self.response(self.result([axis], ['Material'])),
                                      self.response({'citation_0': axis['groups'][0]['evidence'][0]})])
        with TemporaryDirectory() as cache:
            classifier = OpenAIConditionClassifier('test', cache_dir=cache, transport=transport)
            with self.assertRaisesRegex(LLMClassificationError, 'GSE1: .*quote is not present'):
                classifier.classify_with_samples({'gse': 'GSE1', 'sample_count': 4}, self.samples)
            self.assertEqual(transport.call_count, 2)
            self.assertTrue(all('validation_error' in entry for entry in classifier.provenance))
            self.assertEqual(classifier.provenance[1]['citation_repair']['outcome'], 'Validation failed')
            self.assertEqual(list(Path(cache).iterdir()), [])

    def test_failed_repair_request_retains_only_diagnostic_fields_in_timings(self):
        from siftgeo import execution, review_timing
        study = {'gse': 'GSE1', 'sample_count': 4}
        result = self.review_result()
        result['specimen_groups'][0]['evidence'] = [self.title_evidence(2)]
        transport = Mock(side_effect=[self.response(self.indexed_answer(result, study)), OSError('private detail')])
        with execution.session_storage({}):
            classifier = OpenAIReviewClassifier('test', transport=transport)
            with self.assertRaises(OSError):
                classifier.classify_with_samples(study, self.samples)
        details, = review_timing.study_times(['GSE1'], classifier.provenance, {'GSE1': 1}, {'GSE1': 'failed'})
        self.assertTrue(details['failed'])
        self.assertEqual(details['requests'], 2)
        diagnostic, = details['citation_repairs']
        self.assertEqual(diagnostic['outcome'], 'Request failed')
        self.assertGreaterEqual(diagnostic['seconds'], 0)
        self.assertEqual(diagnostic['issues'], [
            {'path': 'specimen_groups[0].evidence[0]', 'source_field': 'title',
             'reason': 'Sample outside the assigned group'}])
        self.assertNotIn('private detail', json.dumps(details))
        self.assertNotIn('GSM3', json.dumps(details))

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

    def test_matching_author_labels_are_independent_of_procedural_interpretation(self):
        for sample, label in zip(self.payload['samples'], ['mock', 'MOCK', 'wild type', 'WT']):
            sample['characteristics'] = 'genotype: ' + label
        axis = self.axis('Genotype', {'mock control': (0, 1), 'wild-type': (2, 3)})
        expected = self.formatted([axis], ['Genotype'])
        self.assertEqual(json.loads(expected['conditions']), ['MOCK', 'WT'])
        axis['groups'][0]['interpretation'] = {'interpretable': False, 'reason': 'Procedure unspecified.'}
        self.assertEqual(self.formatted([axis], ['Genotype']), expected)
        self.payload['samples'][0]['characteristics'] = ''
        self.assertEqual(self.formatted([axis], ['Genotype'])['condition_status'], 'review')
        self.payload['samples'][0]['characteristics'] = 'genotype: WT'
        axis['groups'][0]['interpretation'] = self.clear
        conflict = self.formatted([axis], ['Genotype'])
        self.assertEqual(conflict['condition_status'], 'review')
        self.assertIn('GSM1', conflict['condition_review_reason'])

    def test_uniform_vehicle_preserves_unspecified_procedure_and_detects_conflicts(self):
        for sample in self.payload['samples']:
            sample['characteristics'] = 'treatment: vehicle control'
        result = {**self.result([], []), 'same_condition': 'same', 'uniform_condition': 'vehicle',
                  'uniform_interpretation': {'interpretable': False, 'reason': 'Solvent not specified.'}}
        columns, labels = format_study_and_samples(validate_result(result, self.payload), self.payload)
        self.assertTrue(columns['same_condition'])
        self.assertEqual(set(labels.values()), {'Vehicle'})
        self.payload['samples'][0]['characteristics'] = 'treatment: untreated'
        result['uniform_interpretation'] = self.clear
        self.assertEqual(format_study_classification(result, self.payload)['condition_status'], 'review')

    def test_opaque_codes_and_merged_aliases_always_require_review(self):
        for labels in [('Pt', 'F1'), ('wild type', 'WT')]:
            axis = self.axis('Group', {labels[0]: (0, 1), labels[1]: (2, 3)})
            self.assertEqual(self.formatted([axis], ['Group'])['condition_status'], 'review')

    def test_numbered_knockout_clones_are_grouped_only_for_genotype_comparisons(self):

        source = ['Parental', 'MOCK', 'GENE KO#3', 'GENE KO#4']
        for sample, label in zip(self.payload['samples'], source):
            sample['characteristics'] = f'cell line: Model\ngenotype: {label}'
        split = self.axis('Genotype', {name: (i,) for i, name in enumerate(source)})
        grouped = self.axis('Genotype', {'Parental': (0,), 'mock': (1,), 'GENE knockout': (2, 3)})
        for axis in [split, grouped]:
            columns = self.formatted([axis], ['Genotype'])
            self.assertEqual(json.loads(columns['conditions']), ['Parental', 'MOCK', 'GENE KO'])
        self.assertEqual([g['label'] for g in split['groups']], source)
        split['axis'] = 'Clone'
        self.assertEqual(self.formatted([split], ['Clone'])['n_of_conditions'], 4)
        split['axis'] = 'Genotype'
        design = 'Compare clone three with clone four.'
        self.payload['overall_design'] = design
        split['contrasts'] = [{'basis': 'explicit', 'groups': source[2:],
                               'evidence': [{'gsm': '', 'field': 'overall_design', 'quote': design}]}]
        self.assertEqual(self.formatted([split], ['Genotype'])['n_of_conditions'], 4)
        split['contrasts'] = []
        self.payload['samples'][3]['characteristics'] += '\ntreatment: different drug'
        self.assertEqual(self.formatted([split], ['Genotype'])['n_of_conditions'], 4)

    def test_structured_labels_preserve_treatment_details_and_crossed_fractions(self):
        drug = self.axis('Treatment', {'Control': (0, 1), 'Drug': (2, 3)})
        fraction = self.axis('RNA population', {'Input': (0, 2), 'Heavy': (1, 3)})
        for i, sample in enumerate(self.payload['samples']):
            dose = 'vehicle control' if i < 2 else '5 uM drug for 4 h'
            part = 'heavy fraction' if i % 2 else 'total lysate'
            sample['characteristics'] = f'treatment: {dose}\npolysome fraction: {part}'
        columns = self.formatted([drug, fraction], ['Treatment', 'RNA population'])
        self.assertEqual(columns, self.formatted([fraction, drug], ['RNA population', 'Treatment']))
        self.assertEqual(columns['n_of_conditions'], 4)
        self.assertEqual(json.loads(columns['conditions'])[-1],
                         'Treatment: 5 uM drug for 4 h + Polysome fraction: heavy fraction')

    def test_confounded_metadata_cannot_relabel_an_unrelated_comparison(self):
        axis = self.axis('Tissue', {'Normal': (0, 1), 'Tumor': (2, 3)})
        for sample, genotype in zip(self.payload['samples'], ['WT', 'WT', 'KO', 'KO']):
            sample['characteristics'] = 'genotype: ' + genotype
        self.assertEqual(json.loads(self.formatted([axis], ['Tissue'])['conditions']), ['Normal', 'Tumor'])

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
            ('unclear', 'may have received treatment', ''),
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

    def test_review_separates_primary_culture_from_established_line_in_one_request(self):
        study = {'gse': 'GSE1', 'sample_count': 4}
        for i, sample in enumerate(self.samples):
            sample['title'] = f'Isolate {i}' if i < 2 else f'SW480 replicate {i}'
            sample['source_name'] = 'primary tumor cells' if i < 2 else 'SW480'
            if i < 2:
                sample['growth_protocol'] = 'Patient-derived cells were maintained in culture.'
        result = self.review_result()
        result['specimen_groups'][0].update(specimen_type='Primary cells', experimental_model='Primary culture',
                                            anatomical_site='Colon')
        result['specimen_groups'][1].update(specimen_type='Cultured cells', experimental_model='Cell line')
        wire = self.indexed_answer(result, study)
        del wire['specimen_groups'][1]['anatomical_site']

        def answer(body):
            # Wire IDs move when a growth passage is present. Bind by original GSM and field.
            samples = json.loads(body['input'])['samples']
            self.assertEqual(samples[-1]['growth_protocol'], [])
            self.assertIn('Primary culture', body['instructions'])
            for group, intervention, arm, sample in zip(wire['specimen_groups'], wire['intervention_groups'],
                                                         wire['axes'][0]['groups'], samples[::2], strict=True):
                ref = sample['title'][0][0]
                group['evidence'] = [ref]
                arm['evidence'] = [ref]
                intervention['evidence'] = [ref]
            wire['specimen_groups'][0]['evidence'].append(samples[0]['growth_protocol'][0][0])
            return {'status': 'completed', 'output': [{'type': 'message', 'content': [
                {'type': 'output_text', 'text': json.dumps(wire)}]}]}

        transport = Mock(side_effect=answer)
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            row, _ = model.classify_with_samples(study, self.samples)
        self.assertEqual(row['specimens_by_gsm']['GSM1']['experimental_model'], 'Primary culture')
        self.assertEqual(row['specimens_by_gsm']['GSM2']['anatomical_site'], 'Colon')
        self.assertEqual(row['specimens_by_gsm']['GSM3']['anatomical_site'], 'Not applicable')
        self.assertEqual(row['specimens_by_gsm']['GSM4']['experimental_model'], 'Cell line')
        self.assertEqual(transport.call_count, 1)

    def test_shared_growth_is_context_only_and_does_not_define_conditions(self):
        protocol = 'Patient-derived cells were maintained in culture.'
        payload = dict(self.payload, shared_growth_protocol=protocol)
        result = self.review_result()
        evidence = {'gsm': '', 'field': 'shared_growth_protocol', 'quote': protocol}
        result['specimen_groups'][1]['evidence'].append(evidence)
        validate_result(result, payload, fields='review')
        result['axes'][0]['groups'][0]['evidence'].append(evidence)
        with self.assertRaisesRegex(LLMClassificationError, 'invalid GSE field'):
            validate_result(result, payload, fields='review')

    def test_varying_resistance_is_separate_from_constant_selection_marker(self):
        from siftgeo.factors import varying_resistance
        samples = [{'characteristics': 'selection resistance: yes\nresponse resistance: sensitive'}
                   for _ in range(2)]
        self.assertFalse(varying_resistance(samples))
        samples[1]['characteristics'] = 'selection resistance: resistant\nresponse resistance: resistant'
        self.assertTrue(varying_resistance(samples))

    def test_review_combines_replicates_and_pooling_in_one_request_and_derives_sizes(self):
        self.samples[0]['source_name'] = self.samples[1]['source_name'] = 'HCT116'
        for sample in self.samples:
            sample['extract_protocol'] = 'Cultures were treated separately. RNA was pooled before library preparation.'
        study = {'gse': 'GSE138202', 'sample_count': 4}
        payload = prepare_payload(study, self.samples)
        self.assertIn('seven CRC patients', payload['replication_excerpt'])
        text = payload['pooling_protocols']
        self.assertEqual(text.count('RNA was pooled'), 1)
        self.assertNotIn('treated separately', text)
        result = self.review_result()
        result['biological_replicates'] = {'present': 'confirmed', 'evidence': [
            {'gsm': '', 'field': 'replication_excerpt', 'quote': payload['replication_excerpt']}]}
        result['biological_pooling'] = {'libraries_per_condition': None, 'evidence': [
            {'gsm': '', 'field': 'pooling_protocols', 'quote': text}]}
        result['specimen_groups'][0].update(specimen_type='Cultured cells', experimental_model='Cell line')
        wire = self.indexed_answer(result, study)
        del wire['specimen_groups'][0]['anatomical_site']
        transport = Mock(return_value={'status': 'completed', 'output': [{'type': 'message', 'content': [
            {'type': 'output_text', 'text': json.dumps(wire)}]}]})
        with TemporaryDirectory() as cache:
            model = OpenAIReviewClassifier('test', cache_dir=cache, transport=transport)
            row, _ = model.classify_with_samples(study, self.samples)
        self.assertEqual(row['specimens_by_gsm']['GSM1']['anatomical_site'], 'Not applicable')
        self.assertEqual(row['pooling_details'], result['biological_pooling'])
        self.assertEqual(json.loads(row['samples_per_group']), [2, 2])
        request = json.dumps(transport.call_args.args[0])
        self.assertNotIn('samples_per_group', request)
        self.assertIn('technical_replicates', request)
        self.assertIn('biological_replicates', request)
        self.assertEqual(row['technical_replicates'], '')
        self.assertEqual(row['biological_replicates'], 'T')
        self.assertEqual(row['replicate_details']['biological_replicates'], result['biological_replicates'])
        self.assertEqual(transport.call_count, 1)

    def test_replicates_require_evidence_even_for_absence_and_probable(self):
        for field in ('technical_replicates', 'biological_replicates'):
            for status in ('confirmed', 'absent', 'probable'):
                result = self.review_result()
                result[field] = {'present': status, 'evidence': []}
                with self.subTest(field=field, status=status), self.assertRaisesRegex(
                        LLMClassificationError, 'missing evidence'):
                    validate_result(result, self.payload, fields='review')

    def test_replication_protocols_are_scoped_and_flags_have_distinct_meanings(self):
        from siftgeo import replicates
        for sample in self.samples:
            sample['extract_protocol'] = ('No technical replicates were prepared. '
                                          'RNA from three cultures was pooled. A transfection mix was used.')
        study = {'gse': 'GSE1', 'sample_count': 4, 'geo_overall_design': 'Cultures appear to be independent.'}
        payload = prepare_payload(study, self.samples)
        self.assertEqual(payload['replication_excerpt'], '')
        self.assertEqual(payload['replication_protocols'],
                         'extract_protocol (all GSMs): No technical replicates were prepared.')
        result = self.review_result()
        result['technical_replicates'] = {'present': 'absent', 'evidence': [
            {'gsm': '', 'field': 'replication_protocols', 'quote': payload['replication_protocols']}]}
        result['biological_replicates'] = {'present': 'probable', 'evidence': [
            {'gsm': '', 'field': 'overall_design', 'quote': payload['overall_design']}]}
        model = OpenAIReviewClassifier('test', transport=Mock())
        model._classify_result = Mock(return_value=(validate_result(result, payload, fields='review'), payload))
        row, _ = model.classify_with_samples(study, self.samples)
        self.assertEqual((row['technical_replicates'], row['biological_replicates']), ('F', ''))
        shown = replicates.review_values(row, row['replicate_details'], replicates.VERSION)
        self.assertEqual((shown['technical_replicates'], shown['biological_replicates']), ('No', 'Probable'))
        result['intervention_groups'][0]['evidence'] = result['technical_replicates']['evidence']
        with self.assertRaisesRegex(LLMClassificationError, 'invalid GSE field'):
            validate_result(result, payload, fields='review')

    def test_pooling_counts_libraries_separately_and_needs_its_own_evidence(self):
        from siftgeo import replicates
        design = 'Three biological replicates were pooled into one library per condition.'
        payload = {**self.payload, 'overall_design': design}
        result = self.review_result()
        citation = {'gsm': '', 'field': 'overall_design', 'quote': design}
        pool = result['biological_pooling'] = {'libraries_per_condition': 1, 'evidence': []}
        with self.assertRaisesRegex(LLMClassificationError, 'missing evidence'):
            validate_result(result, payload, fields='review')
        pool['evidence'] = [citation]
        valid = validate_result(result, payload, fields='review')
        self.assertEqual(replicates.pooling_label(valid['biological_pooling']), 'Pooled (1 library per condition)')
        self.assertIsNone(valid['biological_replicates'])

    def test_pool_contributors_cannot_be_cited_as_independent_measurements(self):
        text = 'RNA from three biological replicates was pooled into one library per group.'
        for sample in self.samples:
            sample['extract_protocol'] = text
        payload = prepare_payload({'gse': 'GSE1', 'sample_count': 4}, self.samples)
        self.assertEqual(payload['replication_protocols'], '')
        self.assertIn(text, payload['pooling_protocols'])
        result = self.review_result()
        result['biological_replicates'] = {'present': 'confirmed', 'evidence': [
            {'gsm': '', 'field': 'pooling_protocols', 'quote': text}]}
        with self.assertRaisesRegex(LLMClassificationError, 'invalid GSE field'):
            validate_result(result, payload, fields='review')

    def test_rejects_model_generated_sizes_and_unstructured_replicate_flags(self):
        for field in ('technical_replicates', 'biological_replicates', 'samples_per_group'):
            for mode, data in [(None, self.result([], [])), ('review', self.review_result())]:
                with self.subTest(field=field, mode=mode), self.assertRaises(LLMClassificationError):
                    validate_result({**data, field: 'T'}, self.payload, fields=mode)

    def test_pooling_protocol_cannot_define_a_condition(self):
        payload = {**self.payload, 'pooling_protocols': 'RNA was pooled.'}
        result = self.review_result()
        result['condition_evidence'] = [{'gsm': '', 'field': 'pooling_protocols', 'quote': 'RNA was pooled.'}]
        with self.assertRaisesRegex(LLMClassificationError, 'invalid GSE field'):
            validate_result(result, payload, fields='review')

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
            'source_name': 'adjacent normal colorectal biopsy', 'description': '', 'organism': '',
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
