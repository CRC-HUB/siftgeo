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
    "sample_class", "cohort_group", "biosample", "biological_material",
)
MEMBERSHIP_FIELDS = ("gse_ids", "queried_gse_ids")


def enabled():
    return bool(os.environ.get("SUPABASE_DATABASE_URL"))


@contextmanager
def reader():
    try:
        with connect(
            os.environ["SUPABASE_DATABASE_URL"], sslmode="require", connect_timeout=10, row_factory=dict_row,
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


def overview():
    with reader() as connection:
        studies = connection.execute(
            "SELECT gse, title, geo_experiment_type, sample_count FROM crc_catalog.studies",
        ).fetchall()
        sample_count = connection.execute("SELECT count(*) AS samples FROM crc_catalog.samples").fetchone()["samples"]
    return studies, sample_count


def saved_studies():
    with reader() as connection:
        rows = connection.execute("SELECT gse FROM crc_catalog.studies").fetchall()
    if not rows:
        raise OSError("The Atlas study table in Supabase is empty.")
    return {row["gse"] for row in rows}


def preview_inputs(accessions, sample_ids):
    with reader() as connection:
        existing = connection.execute(
            "SELECT gse FROM crc_catalog.studies WHERE gse = ANY(%s)", (list(accessions),),
        ).fetchall()
        sample_columns = sql.SQL(", ").join(map(sql.Identifier, SAMPLE_FIELDS))
        samples = connection.execute(
            sql.SQL("SELECT {} FROM crc_catalog.samples WHERE gsm = ANY(%s)").format(sample_columns),
            (sorted(sample_ids),),
        ).fetchall()
    for sample in samples:
        for field in MEMBERSHIP_FIELDS:
            sample[field] = json.dumps(sample[field])
    return {row["gse"] for row in existing}, {row["gsm"]: row for row in samples}
