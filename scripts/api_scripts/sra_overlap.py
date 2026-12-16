"""Compare public SRA RunInfo read hashes for CRC GEO catalog memberships."""

import csv
from collections import defaultdict
from http.client import HTTPException
from io import StringIO
import json
import re

import fetch_geo_data as geo


RUN_FIELDS = ('Run', 'Experiment', 'BioSample', 'ReadHash', 'RunHash', 'LibraryStrategy',
              'LibrarySource', 'LibrarySelection', 'LibraryLayout')
RUN_ACCESSION = re.compile(r'[SED]RR\d+', re.I)
EXPERIMENT_ACCESSION = re.compile(r'[SED]RX\d+', re.I)
LINK_ACCESSION = re.compile(r'\b[SED]R[RX]\d+\b', re.I)
MISSING_HASHES = {'', '-', 'na', 'n/a', 'none', 'null', 'unknown', 'not available', 'not reported'}
LOOKUP_ERRORS = (OSError, HTTPException, ValueError, TypeError, KeyError, csv.Error)
# The cohort audit recovered missing RunInfo responses by using twenty-link
# batches. Keep both search and fetch requests bounded to that size.
SEARCH_BATCH_SIZE = 20
FETCH_BATCH_SIZE = 20


def linked_accessions(record):
    """Use explicit experiment or run links; a BioSample alone is not a run assignment."""
    return {accession.upper() for relation in record.get('relation', ())
            for accession in LINK_ACCESSION.findall(relation)}


def read_hash(run):
    value = str(run.get('ReadHash') or '').strip().lower()
    return '' if value in MISSING_HASHES else value


def batches(values, size):
    for start in range(0, len(values), size):
        yield values[start:start + size]


def search_uids(accessions, pace):
    """Resolve a batch of SRA accessions to Entrez UIDs, without truncating results."""
    term = ' OR '.join(f'{value}[ACCN]' for value in accessions)
    ids = []
    total = None
    while total is None or len(ids) < total:
        params = {'db': 'sra', 'term': term, 'retmode': 'json', 'retstart': len(ids),
                  'retmax': FETCH_BATCH_SIZE}
        result = geo.request_entrez('esearch', params, json.load, before_request=pace, post=True)
        if result.get('error') or result.get('ERROR'):
            raise ValueError('SRA search returned an error.')
        record = result['esearchresult']
        count = int(record['count'])
        page = record['idlist']
        if (count < 0 or (total is not None and total != count)
                or len(page) != min(FETCH_BATCH_SIZE, count - len(ids))
                or any(not isinstance(uid, str) or not uid.isdigit() for uid in page)):
            raise ValueError('Incomplete SRA search results.')
        total = count
        ids.extend(page)
    if len(set(ids)) != len(ids):
        raise ValueError('SRA search returned duplicate UIDs.')
    return ids


def parse_runinfo(text):
    reader = csv.DictReader(StringIO(text.lstrip('\ufeff')), strict=True)
    fields = reader.fieldnames or []
    if not {'Run', 'Experiment'} <= set(fields) or len(fields) != len(set(fields)):
        raise ValueError('Invalid SRA RunInfo header.')
    records = {}
    for row in reader:
        if None in row or any(value is None for value in row.values()):
            raise ValueError('Incomplete SRA RunInfo row.')
        result = {field: row.get(field, '').strip() for field in RUN_FIELDS}
        result['Run'] = result['Run'].upper()
        result['Experiment'] = result['Experiment'].upper()
        if not RUN_ACCESSION.fullmatch(result['Run']):
            raise ValueError('Invalid run accession in SRA RunInfo.')
        if result['Experiment'] and not EXPERIMENT_ACCESSION.fullmatch(result['Experiment']):
            raise ValueError('Invalid experiment accession in SRA RunInfo.')
        previous = records.setdefault(result['Run'], result)
        if previous != result:
            raise ValueError('Conflicting metadata for one SRA run.')
    return list(records.values())


def lookup_runinfo(accessions, pace):
    """Batch searches and fetch each resulting UID once across all candidate samples."""
    wanted = set(accessions)
    if any(not LINK_ACCESSION.fullmatch(value) for value in wanted):
        raise ValueError('Invalid SRA lookup accession.')
    uids = set()
    failed_links = set()
    searched_groups = []
    for batch in batches(sorted(wanted), SEARCH_BATCH_SIZE):
        try:
            found = set(search_uids(batch, pace))
            uids.update(found)
            searched_groups.append((set(batch), found))
        except LOOKUP_ERRORS:
            failed_links.update(batch)

    by_accession = defaultdict(dict)
    failed_uids = set()
    for batch in batches(sorted(uids), FETCH_BATCH_SIZE):
        try:
            params = {'db': 'sra', 'id': ','.join(batch), 'rettype': 'runinfo', 'retmode': 'text'}
            text = geo.request_entrez('efetch', params, lambda response: response.read().decode('utf-8-sig'),
                                      before_request=pace)
            for run in parse_runinfo(text):
                for accession in {run['Run'], run['Experiment']} & wanted:
                    old = by_accession[accession].setdefault(run['Run'], run)
                    if old != run:
                        failed_links.add(accession)
        except LOOKUP_ERRORS:
            failed_uids.update(batch)

    for links, found in searched_groups:
        if found & failed_uids:
            failed_links.update(links)

    result = {}
    for accession in sorted(wanted):
        runs = list(by_accession[accession].values())
        reason = ''
        if accession in failed_links:
            reason = 'An SRA lookup could not be completed.'
        elif not runs:
            reason = 'No RunInfo row matched the explicit accession.'
        result[accession] = {'runs': runs, 'reason': reason}
    return result


def sample_run_metadata(links, lookup):
    if not links:
        return {'status': 'unverified', 'reason': 'No explicit SRA experiment or run link in GEO.', 'runs': []}
    runs_by_id = {}
    reasons = set()
    for link in sorted(links):
        result = lookup.get(link, {'runs': [], 'reason': 'RunInfo was not retrieved.'})
        if result['reason']:
            reasons.add(result['reason'])
        for run in result['runs']:
            previous = runs_by_id.setdefault(run['Run'], run)
            if previous != run:
                reasons.add('Conflicting RunInfo records.')
    runs = list(runs_by_id.values())
    if not runs or any(not read_hash(run) for run in runs):
        reasons.add('One or more runs have no usable ReadHash.')
    return {'status': 'unverified' if reasons else 'verified',
            'reason': ' '.join(sorted(reasons)), 'runs': runs}


def enrich_candidate_records(metadata, pace, lookup):
    """Retain SRA results under each GSM, sharing lookups across candidate GSEs."""
    records = [record for study in metadata.values() for record in study.get('records', {}).values()]
    linked = [(record, linked_accessions(record)) for record in records if 'sra' not in record]
    missing = {link for _, links in linked for link in links if link not in lookup}
    # A previously retrieved experiment can also resolve a later explicit run link.
    if missing:
        known_runs = {run['Run']: run for result in lookup.values() if not result['reason']
                      for run in result['runs']}
        for accession in missing & known_runs.keys():
            lookup[accession] = {'runs': [known_runs[accession]], 'reason': ''}
        missing -= known_runs.keys()
    if missing:
        lookup.update(lookup_runinfo(missing, pace))
    for record, links in linked:
        record['sra'] = sample_run_metadata(links, lookup)
    return bool(linked)


def sample_hits(gsm, status, runs):
    """Keep known hits even when another run prevents full verification."""
    runs = runs if isinstance(runs, list) else []
    valid = bool(runs) and status == 'verified'
    hits = []
    for run in runs:
        if (isinstance(run, dict) and (value := read_hash(run))
                and RUN_ACCESSION.fullmatch(str(run.get('Run') or ''))):
            hits.append((value, (gsm, run['Run'])))
        else:
            valid = False
    return valid, hits


def study_profiles(metadata):
    """Index distinct nonempty read hashes and their sample/run memberships."""
    profiles = {}
    for gse, study in metadata.items():
        records = study.get('records', {})
        hashes = defaultdict(set)
        verified = bool(records) and study.get('complete', True) and not study.get('error')
        verified_samples = 0
        for gsm, record in records.items():
            sra = record.get('sra', {})
            sample_verified, hits = sample_hits(gsm, sra.get("status"), sra.get("runs"))
            for value, member in hits:
                hashes[value].add(member)
            verified = verified and sample_verified
            verified_samples += int(sample_verified)
        profiles[gse] = {'hashes': hashes, 'verified': bool(verified and hashes),
                         'samples': len(records), 'verified_samples': verified_samples}
    return profiles


def inverted_hashes(profiles):
    index = defaultdict(set)
    for gse, profile in profiles.items():
        for value in profile['hashes']:
            index[value].add(gse)
    return index


class AtlasIndex:
    """Shared, read-only index. No sample records, model data or connection details."""

    def __init__(self, profiles, revision):
        self.revision = revision
        self.profiles = profiles
        self.hashes = inverted_hashes(profiles)
        self.verified = frozenset(gse for gse, profile in profiles.items() if profile["verified"])

    @classmethod
    def from_rows(cls, studies, samples, revision):
        profiles = {row['gse']: {'hashes': defaultdict(set), 'samples': 0, 'verified_samples': 0}
                    for row in studies}
        for row in samples:
            valid, hits = sample_hits(row["gsm"], row["status"], row["runs"])
            for gse in set(row["gse_ids"]):
                if gse in profiles:
                    profile = profiles[gse]
                    profile["samples"] += 1
                    profile["verified_samples"] += int(valid)
                    for value, member in hits:
                        profile["hashes"][value].add(member)
        for row in studies:
            profile = profiles[row["gse"]]
            try:
                expected = int(row["sample_count"])
            except (TypeError, ValueError):
                expected = -1
            profile["verified"] = 0 < expected == profile["samples"] == profile["verified_samples"]
        return cls(profiles, revision)


def overlap_pair(gse, other, left, right, scope):
    shared = sorted(left['hashes'].keys() & right['hashes'].keys())
    verified = left['verified'] and right['verified']
    if not verified:
        status = 'Unverified'
    elif len(shared) == len(left['hashes']) == len(right['hashes']):
        status = 'Complete overlap'
    else:
        status = 'Partial overlap'
    def count_runs(profile, values):
        return len({run for value in values for _, run in profile['hashes'][value]})

    return {'gse': gse, 'matching_gse': other, 'scope': scope, 'status': status,
            'shared_hashes': len(shared), 'left_hashes': len(left['hashes']), 'right_hashes': len(right['hashes']),
            'left_matching_runs': count_runs(left, shared), 'right_matching_runs': count_runs(right, shared),
            'left_runs': count_runs(left, left['hashes']), 'right_runs': count_runs(right, right['hashes']),
            'matches': [{'read_hash': value, 'left': sorted(left['hashes'][value]),
                         'right': sorted(right['hashes'][value])} for value in shared]}


def compare_candidates(metadata, cohort):
    """Flag exact nonempty hash matches and distinguish incomplete comparison coverage."""
    candidates = study_profiles(metadata)
    atlas = cohort if isinstance(cohort, AtlasIndex) else AtlasIndex(study_profiles(cohort or {}), None)
    candidate_index = inverted_hashes(candidates)
    pairs = []
    summaries = []
    for scope, others, index in [('New studies', candidates, candidate_index), ('CRC Atlas', atlas.profiles, atlas.hashes)]:
        verified_others = (atlas.verified if others is atlas.profiles else
                           {gse for gse, profile in others.items() if profile['verified']})
        for gse, profile in candidates.items():
            matched = {other for value in profile['hashes'] for other in index.get(value, ()) if other != gse}
            matches = [overlap_pair(gse, other, profile, others[other], scope) for other in sorted(matched)]
            pairs.extend(pair for pair in matches if scope == 'CRC Atlas' or gse < pair['matching_gse'])
            remaining = len(others) - int(gse in others)
            coverage = (remaining > 0 and profile['verified']
                        and len(verified_others) - int(gse in verified_others) == remaining)
            statuses = {pair['status'] for pair in matches}
            if 'Complete overlap' in statuses:
                status = 'Complete overlap'
            elif 'Partial overlap' in statuses:
                status = 'Partial overlap'
            elif matches or not coverage:
                status = 'Unverified'
            else:
                status = 'No detected overlap'
            summaries.append({'gse': gse, 'scope': scope, 'status': status, 'matching_studies': len(matched),
                              'known_hashes': len(profile['hashes']), 'coverage_verified': coverage,
                              'verified_samples': f"{profile['verified_samples']}/{profile['samples']}"})
    return {'summaries': summaries, 'pairs': pairs, 'cohort_available': cohort is not None,
            'cohort_studies': len(atlas.profiles), 'cohort_verified': len(atlas.verified),
            'candidate_verified': sum(p['verified'] for p in candidates.values())}
