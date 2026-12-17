"""Build the search-session GEO/SRA cache before screening begins."""

from concurrent.futures import CancelledError
from http.client import HTTPException
from threading import Event

import sra_overlap
import supabase_catalog
from siftgeo.clients import SRAClient, AtlasRepository
from siftgeo.screening import supports_screening


def populate(result, pace, report, fetch_records, completed_studies, *, cancel=None, journal=None):
    """Preserve GEO results independently of the optional read-overlap operation."""
    cancel = cancel or Event()
    metadata = result["metadata"]
    pending = [gse for gse in result["candidates"] if gse not in metadata]
    if pending:
        report("metadata")

        def fetch(gse):
            try:
                series, records = fetch_records(gse, pace)
                return {"series": series, "records": records}
            except (OSError, HTTPException, ValueError, KeyError, TypeError) as error:
                return {"records": {}, "error": str(error)}

        for gse, record in completed_studies(pending, fetch, cancel):
            metadata[gse] = record
            if journal:
                journal.append("metadata", gse, record)
    result["metadata"] = {g: metadata[g] for g in result["candidates"] if g in metadata}
    result["overlap_status"] = "pending"
    if cancel.is_set():
        return
    result.pop("pending_stage", None)
    if result.get("defer_overlap"):
        return
    if supports_screening(result):
        result["overlap_scope"] = "eligible"
        result["overlap_status"] = "awaiting_screening"
    else:
        report("sra")
        refresh_overlap(result, pace, cancel=cancel, journal=journal)


def refresh_overlap(discovery, pace, *, retry=False, cancel=None, journal=None):
    """Use bounded SRA batches and retain only the comparison and Atlas revision in a run."""

    def before_request():
        if cancel and cancel.is_set():
            raise CancelledError()
        pace()

    try:
        return _compare(discovery, before_request, retry, cancel, journal)
    except CancelledError:
        if not cancel or not cancel.is_set():
            raise
        discovery["overlap_status"] = "pending"


def _compare(discovery, pace, retry, cancel, journal):
    metadata = discovery["metadata"]
    if "overlap_candidates" in discovery:
        metadata = {g: metadata[g] for g in discovery["overlap_candidates"]}
    lookup = discovery["sra_lookup"]
    sra = SRAClient(sra_overlap)
    if retry:
        # Retry failed lookups, keeping known partial matches if the service is still down.
        links = {link for study in metadata.values() for record in study.get("records", {}).values()
                 for link in sra_overlap.linked_accessions(record)}
        failed = {key: value for key, value in lookup.items() if key in links and value.get("reason")}
        if failed:
            updates = sra_overlap.lookup_runinfo(set(failed), pace)
            for key, value in updates.items():
                if not value["reason"] or not failed[key]["runs"]:
                    lookup[key] = value
            for study in metadata.values():
                for record in study.get("records", {}).values():
                    if sra_overlap.linked_accessions(record).intersection(failed):
                        record.pop("sra", None)
    changed = False
    for group in sra_overlap.batches(list(metadata), 100):
        if cancel and cancel.is_set():
            discovery["overlap_status"] = "pending"
            return
        batch = {g: metadata[g] for g in group}
        if sra.enrich(batch, pace, lookup):
            changed = True
            if journal:
                links = {
                    link
                    for entry in batch.values()
                    for record in entry.get("records", {}).values()
                    for link in sra_overlap.linked_accessions(record)
                }
                journal.append("sra", batch, {k: lookup[k] for k in links if k in lookup})
    if (
        not changed
        and not retry
        and discovery.get("overlap_status") in ("ready", "unavailable")
        and "read_overlap" in discovery
    ):
        return
    if cancel and cancel.is_set():
        discovery["overlap_status"] = "pending"
        return
    discovery.pop("atlas_index_sha256", None)
    try:
        cohort = AtlasRepository(supabase_catalog).overlap()
    except OSError:
        cohort = None
        discovery["overlap_status"] = "failed"
    else:
        discovery["overlap_status"] = "ready" if cohort is not None else "unavailable"
        if isinstance(cohort, sra_overlap.AtlasIndex):
            discovery["atlas_index_sha256"] = cohort.revision
    discovery["read_overlap"] = sra.compare(metadata, cohort)
