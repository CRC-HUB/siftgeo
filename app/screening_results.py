"""Interactive eligibility-outcome chart and study filtering."""

from collections import Counter

import altair as alt
import pandas as pd


OUTCOMES = ('Accepted', 'Excluded', 'Needs review')
COLORS = ('#2E7D4F', '#C64348', '#E5B326')
DECISION_OUTCOMES = {
    'include': 'Accepted',
    'exclude': 'Excluded',
    'uncertain': 'Needs review',
    'unverified': 'Needs review',
}
SELECTION_NAME = 'screening_outcome'


def screening_outcome(row):
    return DECISION_OUTCOMES[row['decision']]


def outcome_counts(rows):
    counts = Counter(screening_outcome(row) for row in rows)
    return [{'outcome': outcome, 'studies': counts[outcome]} for outcome in OUTCOMES]


def outcome_chart(rows):
    """Show all three outcomes even if one has zero studies."""
    counts = outcome_counts(rows)
    largest = max(row['studies'] for row in counts)
    selection = alt.selection_point(name=SELECTION_NAME, fields=['outcome'],
                                    on='click', toggle=False, clear='dblclick')
    base = alt.Chart(pd.DataFrame(counts)).encode(
        x=alt.X('outcome:N', title=None, sort=list(OUTCOMES),
                axis=alt.Axis(labelAngle=0, labelFontSize=13, labelPadding=10)),
        y=alt.Y('studies:Q', title='Studies', scale=alt.Scale(domain=[0, max(1, largest * 1.18 + 0.5)]),
                axis=alt.Axis(tickMinStep=1, format='d')),
        tooltip=[alt.Tooltip('outcome:N', title='Outcome'), alt.Tooltip('studies:Q', title='Studies', format=',d')],
    )
    bars = base.mark_bar(width=alt.RelativeBandSize(0.52), cornerRadiusTopLeft=5,
                         cornerRadiusTopRight=5, cursor='pointer').encode(
        color=alt.Color('outcome:N', scale=alt.Scale(domain=list(OUTCOMES), range=list(COLORS)), legend=None),
        opacity=alt.condition(selection, alt.value(1), alt.value(0.3)),
    )
    labels = base.mark_text(dy=-10, fontSize=14, fontWeight='bold', cursor='pointer').encode(
        text=alt.Text('studies:Q', format=',d'),
        opacity=alt.condition(selection, alt.value(1), alt.value(0.45)),
    )
    return (bars + labels).add_params(selection).properties(height=235).configure_view(strokeWidth=0)


def selected_outcome(event):
    selections = event.get('selection', {}).get(SELECTION_NAME, []) if event else []
    if len(selections) != 1:
        return None
    outcome = selections[0].get('outcome')
    return outcome if outcome in OUTCOMES else None


def filter_outcome(rows, outcome):
    return [row for row in rows if outcome is None or screening_outcome(row) == outcome]
