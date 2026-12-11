"""Offline tests for the selectable three-outcome chart."""

import unittest

from app.screening_results import COLORS, OUTCOMES, filter_outcome, outcome_chart, outcome_counts, selected_outcome


class ScreeningResultsTests(unittest.TestCase):
    def test_chart_has_three_ordered_colors_counts_and_click_selection(self):
        rows = [{'decision': 'include'}, {'decision': 'exclude'}, {'decision': 'uncertain'}, {'decision': 'unverified'}]
        self.assertEqual(outcome_counts(rows), [
            {'outcome': 'Accepted', 'studies': 1}, {'outcome': 'Excluded', 'studies': 1},
            {'outcome': 'Needs review', 'studies': 2},
        ])
        spec = outcome_chart(rows).to_dict()
        self.assertEqual(spec['layer'][0]['mark']['type'], 'bar')
        self.assertEqual(spec['layer'][0]['encoding']['color']['scale']['domain'], list(OUTCOMES))
        self.assertEqual(spec['layer'][0]['encoding']['color']['scale']['range'], list(COLORS))
        self.assertEqual(spec['params'][0]['name'], 'screening_outcome')
        self.assertEqual(spec['params'][0]['select']['fields'], ['outcome'])
        self.assertEqual(spec['params'][0]['select']['on'], 'click')
        self.assertEqual(outcome_counts([]), [{'outcome': outcome, 'studies': 0} for outcome in OUTCOMES])

    def test_chart_event_filters_only_selected_outcome(self):
        rows = [{'gse': f'GSE{i}', 'decision': status} for i, status in enumerate(('include', 'exclude', 'uncertain', 'unverified'))]
        for outcome, expected in (('Accepted', rows[:1]), ('Excluded', rows[1:2]), ('Needs review', rows[2:])):
            event = {'selection': {'screening_outcome': [{'outcome': outcome}]}}
            self.assertEqual(selected_outcome(event), outcome)
            self.assertEqual(filter_outcome(rows, outcome), expected)
        self.assertIsNone(selected_outcome({'selection': {'screening_outcome': []}}))
        self.assertIsNone(selected_outcome({'selection': {'screening_outcome': [{'outcome': 'unknown'}]}}))
        self.assertEqual(filter_outcome(rows, None), rows)


if __name__ == '__main__':
    unittest.main()
