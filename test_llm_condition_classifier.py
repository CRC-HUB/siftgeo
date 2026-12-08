import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / 'scripts' / 'api_scripts'))

from llm_condition_classifier import (  # noqa: E402
    LLMClassificationError, format_study_classification, prepare_payload, validate_result,
)


class ConditionCountTests(unittest.TestCase):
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
                {'label': label, 'gsms': [self.samples[i]['gsm'] for i in members],
                 'evidence': [self.title_evidence(members[0])]}
                for label, members in groups.items()
            ],
            'contrasts': [],
        }

    def title_evidence(self, index):
        sample = self.samples[index]
        return {'gsm': sample['gsm'], 'field': 'title', 'quote': sample['title']}

    def count(self, axes, condition_axes):
        result = {
            'same_condition': 'mixed',
            'condition_evidence': [self.title_evidence(0)],
            'axes': axes,
            'condition_axes': condition_axes,
            'sample_types': [{'label': 'unknown', 'evidence': []}],
            'seq_type': [{'label': 'unknown', 'evidence': []}],
            'contain_treatment': 'none_reported',
            'treatment_type': [{'label': 'none_reported', 'evidence': []}],
        }
        return format_study_classification(validate_result(result, self.payload), self.payload)['n_of_conditions']

    def test_counts_study_groups_with_partial_secondary_axes(self):
        axes = [
            self.axis('Study groups', {'Normal biopsy': (0,), 'Tumor biopsy': (1,), 'CRC organoids': (2, 3)}),
            self.axis('Biopsy status', {'Normal': (0,), 'Tumor': (1,)}),
            self.axis('Organoid source', {'Primary CRC': (2,), 'Metastatic CRC': (3,)}),
        ]
        self.assertEqual(self.count(axes, ['Study groups']), 3)

    def test_counts_only_combinations_present_in_the_roster(self):
        axes = [
            self.axis('Treatment', {'Control': (0, 1, 2), 'Treated': (3,)}),
            self.axis('Exposure', {'No exposure': (0, 1), 'Exposure': (2, 3)}),
        ]
        self.assertEqual(self.count(axes, ['Treatment', 'Exposure']), 3)

    def test_partial_selected_axis_leaves_count_blank(self):
        axis = self.axis('Biopsy status', {'Normal': (0,), 'Tumor': (1,)})
        self.assertIsNone(self.count([axis], ['Biopsy status']))

    def test_undefined_or_duplicate_selected_axes_fail_validation(self):
        axis = self.axis('Biopsy status', {'Normal': (0,), 'Tumor': (1,)})
        for selected in (['Unknown axis'], ['Biopsy status', 'Biopsy status']):
            with self.subTest(selected=selected):
                with self.assertRaisesRegex(LLMClassificationError, 'undefined or duplicate axes'):
                    self.count([axis], selected)


if __name__ == '__main__':
    unittest.main()
