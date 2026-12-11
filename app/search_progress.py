"""Render GEO discovery progress from events emitted on the Streamlit script thread."""

from pathlib import Path
from time import monotonic

import streamlit as st


STEPS = {
    "catalog": "Atlas catalog",
    "geo": "GEO search",
    "libraries": "Sample libraries",
    "metadata": "Study metadata",
    "sra": "Read overlap",
    "results": "Results",
}
HEADINGS = {
    "catalog": "Reading saved Atlas accessions",
    "geo": "Finding new studies in GEO",
    "libraries": "Checking sample libraries",
    "metadata": "Retrieving study and sample metadata",
    "sra": "Checking SRA run metadata and read overlap",
    "results": "Search complete",
}


class SearchProgress:
    def __init__(self, *, with_library_filters):
        st.html(Path(__file__).with_suffix(".css"))
        self.region = st.empty()
        self.steps = [step for step in STEPS if (step != "libraries" or with_library_filters)
                      and (step != "metadata" or not with_library_filters)]
        self.visited = set()
        self.stage = "catalog"
        self.counts = (0, 0, 0, 0)
        self.last_render = None

    def update(self, stage, *, seen, saved, checked, matched):
        first_or_changed = self.last_render is None or self.stage != stage
        self.stage = stage
        self.visited.add(stage)
        self.counts = (seen, saved, checked, matched)
        now = monotonic()
        # Cached and unfiltered batches can yield thousands of accessions per second.
        # Publish stage transitions immediately; coalesce changes to counters.
        if not first_or_changed and now - self.last_render < .35:
            return
        self.last_render = now
        self.render("complete" if stage == "results" else "running")

    def stop(self):
        self.render("stopped")

    def render(self, state):
        steps = []
        for step in self.steps:
            if step == self.stage and state != "complete":
                status = "current" if state == "running" else "stopped"
            elif step not in self.visited:
                status = "skipped" if state == "complete" else "pending"
            elif step == "catalog" or state == "complete":
                status = "done"
            else:
                # GEO pagination and sample filtering alternate until the limit is reached.
                status = "visited"
            mark = {"done": "✓", "stopped": "!", "skipped": "–"}.get(status, "")
            steps.append(
                f'<li class="sift-search-{status}"><span class="sift-search-dot" aria-hidden="true">{mark}</span>'
                f'{STEPS[step]}<span class="sift-search-sr"> ({status})</span></li>'
            )
        heading = f"Stopped during {STEPS[self.stage]}" if state == "stopped" else HEADINGS[self.stage]
        seen, saved, checked, matched = self.counts
        details = [f"{seen:,} seen", f"{saved:,} already saved"]
        if "libraries" in self.steps:
            details.append(f"{checked:,} checked for library filters")
        details.append(f"{matched:,} new")
        counts = f'<p class="sift-search-counts">{" · ".join(details)}</p>' if self.stage != "catalog" else ""
        self.region.html(
            f'<section class="sift-search-progress" data-stage="{self.stage}" data-state="{state}" '
            'aria-label="GEO search progress">'
            f'<p class="sift-search-status" role="status" aria-live="polite">{heading}</p>'
            f'<ol>{"".join(steps)}</ol>{counts}</section>'
        )
