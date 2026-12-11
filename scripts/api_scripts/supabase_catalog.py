"""Read the private Atlas catalog through a read-only Postgres login."""

from contextlib import contextmanager
import json
import os

from psycopg import Error, IsolationLevel, connect, sql
from psycopg.rows import dict_row


STUDY_FIELDS = (
    "gse", "title", "geo_release_status", "sample_count", "geo_experiment_type",
    "geo_overall_design", "geo_species", "count_status", "count_terms", "count_evidence",
    "seq_type", "contain_treatment", "contain_cell_lines", "sample_types",
    "same_condition", "comparisons", "treatment_type",
)
SAMPLE_FIELDS = (
    "gsm", "gse_ids", "queried_gse_ids", "title", "characteristics", "organism",
    "source_name", "library_strategy", "platform_id", "instrument_model", "description",
    "data_processing", "submission_date", "library_source", "library_selection", "molecule",
    "sample_class", "cohort_group", "biosample", "biological_material", "condition",
)
MEMBERSHIP_FIELDS = ("gse_ids", "queried_gse_ids")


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


def read_overlap_catalog():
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
        # Older hosted catalogs lack the condition column. A missing JSON key yields NULL.
        sample_columns = sql.SQL(", ").join(
            sql.SQL("COALESCE(to_jsonb(s)->>'condition', '') AS condition") if field == 'condition'
            else sql.Identifier(field) for field in SAMPLE_FIELDS)
        samples = connection.execute(
            sql.SQL("SELECT {} FROM crc_catalog.samples AS s WHERE gsm = ANY(%s)").format(sample_columns),
            (sorted(sample_ids),),
        ).fetchall()
    for sample in samples:
        for field in MEMBERSHIP_FIELDS:
            sample[field] = json.dumps(sample[field])
    return {row["gse"] for row in existing}, {row["gsm"]: row for row in samples}
