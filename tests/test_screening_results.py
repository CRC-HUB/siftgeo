"""Offline tests for the selectable screening and run charts."""

import unittest

from app.screening_results import (
    COLORS, OUTCOMES, RUN_SELECTION, filter_outcome, outcome_chart, outcome_counts,
    run_chart, run_outcomes, selected_outcome,
)


class ScreeningResultsTests(unittest.TestCase):
    def test_run_assigns_each_candidate_once_and_separates_review_stages(self):
        candidates = [f'GSE{i}' for i in range(8)]
        decisions = ['include'] * 4 + ['uncertain', 'unverified', 'exclude']
        preview = {
            'accessions': tuple(candidates[:4]),
            'annotations': {g: {'conditions_by_gsm': {}} for g in candidates[:3]},
            'studies': [{'gse': 'GSE0', 'title': 'Clarified'}],
            'samples': [{}, {}],
            'condition_reviews': [
                {'GEO accession': 'GSE0', 'Status': 'clarified', 'Reason': 'Original reason'},
                {'GEO accession': 'GSE1', 'Status': 'excluded', 'Reason': 'Conflicting conditions'},
                {'GEO accession': 'GSE2', 'Status': 'review', 'Reason': 'Missing treatment'},
            ],
            'annotation_errors': {'GSE3': 'Missing ID'},
        }
        state = {'rows': {g: {'decision': d, 'reason': d} for g, d in zip(candidates, decisions)},
                 'catalog_preview': preview}
        rows, samples = run_outcomes(candidates, state)
        self.assertEqual(samples, 2)
        self.assertEqual([r['gse'] for r in rows], candidates)
        self.assertEqual([r['outcome'] for r in rows], [
            'In tables', 'Excluded', 'Condition review', 'Annotation error',
            'Screening review', 'Screening review', 'Excluded', 'Not screened',
        ])
        self.assertEqual(rows[2]['reason'], 'Missing treatment')
        self.assertEqual(rows[3]['reason'], 'Missing ID')
        spec = run_chart(rows).to_dict()
        self.assertEqual(spec['params'][0]['name'], RUN_SELECTION)
        self.assertEqual(sum(r['studies'] for r in next(iter(spec['datasets'].values()))), 8)
        event = {'selection': {RUN_SELECTION: [{'outcome': 'Annotation error'}]}}
        self.assertEqual(selected_outcome(event, RUN_SELECTION), 'Annotation error')
        self.assertIsNone(selected_outcome(event))

        state['changed_studies'] = ['GSE0']
        pending, samples = run_outcomes(candidates, state)
        self.assertEqual(samples, 0)
        self.assertEqual([r['outcome'] for r in pending[:4]], ['Awaiting tables'] * 4)

    def test_screening_alone_does_not_imply_table_membership(self):
        state = {'rows': {'GSE1': {'decision': 'include'}, 'GSE2': {'decision': 'uncertain'}},
                 'manual_decisions': {'GSE2': 'exclude'}}
        rows, samples = run_outcomes(['GSE1', 'GSE2'], state)
        self.assertEqual(samples, 0)
        self.assertEqual([r['outcome'] for r in rows], ['Awaiting tables', 'Excluded'])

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
