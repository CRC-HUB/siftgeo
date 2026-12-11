"""Build the search-session GEO/SRA cache before screening begins."""

from http.client import HTTPException
from threading import Event

import sra_overlap
import supabase_catalog


def populate(result, pace, report, fetch_records, completed_studies):
    """Keep metadata for every candidate, including incomplete retrieval results."""
    metadata = result['metadata']
    pending = [gse for gse in result['candidates'] if gse not in metadata]
    if pending:
        report('metadata')

        def fetch(gse):
            try:
                series, records = fetch_records(gse, pace)
                return {'series': series, 'records': records}
            except (OSError, HTTPException, ValueError, KeyError, TypeError) as error:
                return {'records': {}, 'error': str(error)}

        for gse, record in completed_studies(pending, fetch, Event()):
            metadata[gse] = record
    result['metadata'] = {gse: metadata[gse] for gse in result['candidates']}
    report('sra')
    refresh_overlap(result, pace)


def refresh_overlap(discovery, pace):
    """Reuse run lookups and the hosted catalog snapshot throughout this search."""
    metadata = discovery['metadata']
    changed = sra_overlap.enrich_candidate_records(metadata, pace, discovery['sra_lookup'])
    if not changed and 'read_overlap' in discovery:
        return
    if 'cohort_metadata' not in discovery:
        try:
            discovery['cohort_metadata'] = supabase_catalog.read_overlap_catalog()
        except OSError:
            discovery['cohort_metadata'] = None
    discovery['read_overlap'] = sra_overlap.compare_candidates(metadata, discovery['cohort_metadata'])
