"""Interactive screening and whole-run outcomes."""

from collections import Counter

import altair as alt
import pandas as pd

from siftgeo.workflow import effective_screening_row


OUTCOMES = ('Accepted', 'Excluded', 'Needs review')
COLORS = ('#2E7D4F', '#C64348', '#E5B326')
DECISION_OUTCOMES = {
    'include': 'Accepted',
    'exclude': 'Excluded',
    'uncertain': 'Needs review',
    'unverified': 'Needs review',
}
SELECTION_NAME = 'screening_outcome'
RUN_SELECTION = 'run_outcome'
RUN_COLORS = {
    'In tables': COLORS[0],
    'Excluded': COLORS[1],
    'Screening review': COLORS[2],
    'Condition review': '#CF742D',
    'Annotation error': '#8556A0',
    'Awaiting tables': '#407FA4',
    'Not screened': '#839195',
}


def current_preview(state, included):
    """Only count a draft that the review tab can actually display."""
    preview = state.get('catalog_preview')
    if (preview and not state.get('changed_studies') and preview['accessions'] == included
            and 'annotations' in preview
            and all('conditions_by_gsm' in row for row in preview['annotations'].values())):
        return preview
    return None


def run_outcomes(candidates, state):
    """Assign each candidate once, using the latest screening and condition decisions."""
    screened = {gse: effective_screening_row(state, gse) for gse in candidates if gse in state['rows']}
    included = tuple(gse for gse, row in screened.items() if row['decision'] == 'include')
    preview = current_preview(state, included) or {}
    studies = {row['gse']: row for row in preview.get('studies', [])}
    errors = preview.get('annotation_errors', {})
    reviews = {row['GEO accession']: row for row in preview.get('condition_reviews', [])}
    notes = preview.get('interpretation_notes', {})
    rows = []
    for gse in candidates:
        row = screened.get(gse)
        if not row:
            outcome, reason = 'Not screened', 'No screening decision yet.'
        elif row['decision'] == 'exclude':
            outcome, reason = 'Excluded', row['reason']
        elif row['decision'] != 'include':
            outcome, reason = 'Screening review', row['reason']
        elif gse in errors:
            outcome, reason = 'Annotation error', errors[gse]
        elif gse in studies:
            outcome, reason = 'In tables', notes.get(gse) or studies[gse].get('title', '')
        elif gse in reviews:
            review = reviews[gse]
            outcome = 'Excluded' if review['Status'] == 'excluded' else 'Condition review'
            reason = ('Excluded from draft. ' if outcome == 'Excluded' else '') + review['Reason']
        else:
            outcome, reason = 'Awaiting tables', 'No current review table entry.'
        rows.append({'gse': gse, 'outcome': outcome, 'reason': reason})
    return rows, len(preview.get('samples', []))


def screening_outcome(row):
    return DECISION_OUTCOMES[row['decision']]


def outcome_counts(rows):
    counts = Counter(screening_outcome(row) for row in rows)
    return [{'outcome': outcome, 'studies': counts[outcome]} for outcome in OUTCOMES]


def outcome_chart(rows):
    """Show all three outcomes even if one has zero studies."""
    return _chart(outcome_counts(rows), COLORS, SELECTION_NAME)


def run_chart(rows):
    totals = Counter(row['outcome'] for row in rows)
    counts = [{'outcome': label, 'studies': totals[label]} for label in RUN_COLORS
              if totals[label] or label not in ('Not screened', 'Awaiting tables')]
    return _chart(counts, [RUN_COLORS[row['outcome']] for row in counts], RUN_SELECTION)


def _chart(counts, colors, selection_name):
    labels = [row['outcome'] for row in counts]
    largest = max(row['studies'] for row in counts)
    selection = alt.selection_point(name=selection_name, fields=['outcome'],
                                    on='click', toggle=False, clear='dblclick')
    axis = alt.Axis(labelAngle=0, labelFontSize=13, labelPadding=10)
    if selection_name == RUN_SELECTION:
        axis.labelExpr = "width < 135 * " + str(len(labels)) + " ? split(datum.label, ' ') : datum.label"
    base = alt.Chart(pd.DataFrame(counts)).encode(
        x=alt.X('outcome:N', title=None, sort=labels, axis=axis),
        y=alt.Y('studies:Q', title='Studies', scale=alt.Scale(domain=[0, max(1, largest * 1.18 + 0.5)]),
                axis=alt.Axis(tickMinStep=1, format='d')),
        tooltip=[alt.Tooltip('outcome:N', title='Outcome'), alt.Tooltip('studies:Q', title='Studies', format=',d')],
    )
    bars = base.mark_bar(width=alt.RelativeBandSize(0.52), cornerRadiusTopLeft=5,
                         cornerRadiusTopRight=5, cursor='pointer').encode(
        color=alt.Color('outcome:N', scale=alt.Scale(domain=labels, range=list(colors)), legend=None),
        opacity=alt.condition(selection, alt.value(1), alt.value(0.3)),
    )
    labels = base.mark_text(dy=-10, fontSize=14, fontWeight='bold', cursor='pointer').encode(
        text=alt.Text('studies:Q', format=',d'),
        opacity=alt.condition(selection, alt.value(1), alt.value(0.45)),
    )
    return (bars + labels).add_params(selection).properties(height=235).configure_view(strokeWidth=0)


def selected_outcome(event, selection_name=SELECTION_NAME):
    selections = event.get('selection', {}).get(selection_name, []) if event else []
    if len(selections) != 1:
        return None
    outcome = selections[0].get('outcome')
    choices = RUN_COLORS if selection_name == RUN_SELECTION else OUTCOMES
    return outcome if outcome in choices else None


def filter_outcome(rows, outcome):
    return [row for row in rows if outcome is None or screening_outcome(row) == outcome]
