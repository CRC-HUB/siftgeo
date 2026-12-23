"""Read the private Atlas catalog through a read-only Postgres login."""

from contextlib import contextmanager
from hashlib import sha256
import json
import os
from threading import Lock

from psycopg import Error, IsolationLevel, connect, sql
from psycopg.rows import dict_row


from siftgeo.catalog import MEMBERSHIP_FIELDS, SAMPLE_FIELDS, STUDY_FIELDS  # noqa: F401
from siftgeo import interventions, specimens


@contextmanager
def reader():
    database_url = os.environ.get("SUPABASE_DATABASE_URL", "").strip()
    if not database_url:
        raise OSError("Set SUPABASE_DATABASE_URL to the read-only CRC Atlas connection string.")
    try:
        with connect(
            database_url, sslmode="require", connect_timeout=10, row_factory=dict_row,
        ) as connection:
            connection.read_only = True
            connection.isolation_level = IsolationLevel.REPEATABLE_READ
            connection.execute("SET LOCAL statement_timeout = '15s'")
            yield connection
    except Error:
        raise OSError("Could not read the Atlas catalog in Supabase. Check the read-only connection and catalog import.") from None


def counts():
    with reader() as connection:
        result = connection.execute("""
            SELECT (SELECT count(*) FROM crc_catalog.studies) AS studies,
                   (SELECT count(*) FROM crc_catalog.samples) AS samples
        """).fetchone()
    if not result["studies"] or not result["samples"]:
        raise OSError("The Atlas catalog in Supabase is empty.")
    return result


def saved_studies():
    with reader() as connection:
        rows = connection.execute("SELECT gse FROM crc_catalog.studies").fetchall()
    if not rows:
        raise OSError("The Atlas study table in Supabase is empty.")
    return {row["gse"] for row in rows}


_index_lock = Lock()
_index_cache = {}


def _compact_index(connection):
    """Version the data visible to this login inside the reader's repeatable-read snapshot."""
    import sra_overlap

    # The hosted schema has no revision column. Include roster-only edits and
    # corrections to old runs, which count(*) or max(checked_at) would miss.
    version = connection.execute("""
        SELECT current_user AS role, current_database() AS db,
               (SELECT md5(string_agg(md5(jsonb_build_array(gse, sample_count)::text), '' ORDER BY gse))
                FROM crc_catalog.studies) AS studies,
               (SELECT md5(string_agg(md5(jsonb_build_array(s.gsm, s.gse_ids, m.status, m.runs)::text),
                                      '' ORDER BY s.gsm))
                FROM crc_catalog.samples s
                LEFT JOIN crc_catalog.sample_sra_metadata m ON m.gsm = s.gsm) AS samples
    """).fetchone()
    revision = sha256(json.dumps(version, sort_keys=True).encode()).hexdigest()
    scope = sha256(os.environ["SUPABASE_DATABASE_URL"].encode()).digest()
    key = (scope, revision)
    with _index_lock:
        if key not in _index_cache:
            studies = connection.execute("SELECT gse, sample_count FROM crc_catalog.studies").fetchall()
            samples = connection.execute("""
                SELECT s.gsm, s.gse_ids, m.status,
                       (SELECT jsonb_agg(jsonb_build_object('Run', r->'Run', 'ReadHash', r->'ReadHash'))
                        FROM jsonb_array_elements(CASE WHEN jsonb_typeof(m.runs::jsonb) = 'array'
                                                 THEN m.runs::jsonb ELSE '[]'::jsonb END) AS r) AS runs
                FROM crc_catalog.samples s
                LEFT JOIN crc_catalog.sample_sra_metadata m ON m.gsm = s.gsm
            """)
            index = sra_overlap.AtlasIndex.from_rows(studies, samples, revision)
            _index_cache.clear()
            _index_cache[key] = index
        return _index_cache[key]


def read_overlap_catalog(*, compact=False):
    """Read the optional private SRA index in one consistent catalog snapshot.

    A missing index means the cohort has not been backfilled. Missing GSM index
    rows remain in the comparison with unverified status.
    """
    with reader() as connection:
        available = connection.execute(
            "SELECT to_regclass('crc_catalog.sample_sra_metadata') IS NOT NULL AS available"
        ).fetchone()
        if not available['available']:
            return None
        if compact:
            return _compact_index(connection)
        studies = connection.execute("SELECT gse, sample_count FROM crc_catalog.studies").fetchall()
        samples = connection.execute("""
            SELECT s.gsm, s.gse_ids, m.status, m.reason, m.runs
            FROM crc_catalog.samples s
            LEFT JOIN crc_catalog.sample_sra_metadata m ON m.gsm = s.gsm
        """).fetchall()

    result = {row['gse']: {'records': {}, 'expected': row['sample_count']} for row in studies}
    for sample in samples:
        runs = sample['runs']
        sra = {'status': sample['status'] or 'unverified',
               'reason': (sample['reason'] or '') if sample['status'] else 'No saved SRA verification.',
               'runs': runs if isinstance(runs, list) else []}
        for gse in sample['gse_ids']:
            if gse in result:
                result[gse]['records'][sample['gsm']] = {'sra': sra}
    for study in result.values():
        try:
            study['complete'] = int(study.pop('expected')) == len(study['records'])
        except (TypeError, ValueError):
            study['complete'] = False
    return result


def preview_inputs(accessions, sample_ids):
    with reader() as connection:
        existing = connection.execute(
            "SELECT gse FROM crc_catalog.studies WHERE gse = ANY(%s)", (list(accessions),),
        ).fetchall()
        # Optional review fields may be missing on older hosted catalogs.
        sample_columns = sql.SQL(", ").join(
            sql.SQL("COALESCE(to_jsonb(s)->>{}, '') AS {}").format(sql.Literal(field), sql.Identifier(field))
            if field == 'condition' or field in interventions.SAMPLE_FIELDS or field in specimens.SAMPLE_FIELDS
            else sql.Identifier(field) for field in (*SAMPLE_FIELDS, *interventions.SAMPLE_FIELDS, *specimens.SAMPLE_FIELDS))
        samples = connection.execute(
            sql.SQL("SELECT {} FROM crc_catalog.samples AS s WHERE gsm = ANY(%s)").format(sample_columns),
            (sorted(sample_ids),),
        ).fetchall()
    for sample in samples:
        for field in MEMBERSHIP_FIELDS:
            sample[field] = json.dumps(sample[field])
    return {row["gse"] for row in existing}, {row["gsm"]: row for row in samples}
