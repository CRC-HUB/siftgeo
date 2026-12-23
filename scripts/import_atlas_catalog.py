"""Import the two Atlas catalog CSVs into an empty private Supabase schema."""

import argparse
import csv
from getpass import getpass
import json
import os
from pathlib import Path
import re
import sys

from psycopg import Error, connect, sql
from psycopg.types.json import Jsonb

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from siftgeo.catalog import (  # noqa: E402
    MEMBERSHIP_FIELDS, IMPORT_SAMPLE_FIELDS as SAMPLE_FIELDS, IMPORT_STUDY_FIELDS as STUDY_FIELDS,
    LEGACY_STUDY_FIELDS, V2_STUDY_FIELDS, REPLICATE_FIELDS,
    EXTENDED_FIELDS, DESIGN_FIELDS, CLI_FIELDS, ATLAS_FIELDS, validate_frames,
)
from siftgeo import interventions, specimens  # noqa: E402


def read_rows(path, fields, accession_pattern, *, optional=()):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        names = reader.fieldnames or []
        valid = set(fields).difference(optional) <= set(names) <= set(fields)
        if fields == STUDY_FIELDS:
            # Version 7 and the standalone grouping export omit the replicate assessments.
            base = set(names).difference(DESIGN_FIELDS)
            if 'samples_per_group' in names and not base.intersection(REPLICATE_FIELDS):
                base.update(REPLICATE_FIELDS)
            valid = base in (set(LEGACY_STUDY_FIELDS), set(V2_STUDY_FIELDS), CLI_FIELDS, ATLAS_FIELDS,
                                   set(V2_STUDY_FIELDS).union(interventions.STUDY_FIELDS),
                                   set(V2_STUDY_FIELDS).union(interventions.STUDY_FIELDS, specimens.STUDY_FIELDS),
                                   CLI_FIELDS.union(interventions.STUDY_FIELDS, specimens.IMPORT_STUDY_FIELDS),
                                   set(STUDY_FIELDS).difference(DESIGN_FIELDS), CLI_FIELDS.union(interventions.STUDY_FIELDS),
                                   CLI_FIELDS.union(interventions.STUDY_FIELDS, specimens.STUDY_FIELDS))
        if not valid or len(names) != len(set(names)):
            raise ValueError(f"{path.name} columns do not match the Atlas import schema.")
        rows = []
        for row in reader:
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path.name} has an inconsistent row at CSV line {reader.line_num}.")
            rows.append(tuple(row.get(field, '') for field in fields))
    ids = {row[0] for row in rows}
    if not rows or len(ids) != len(rows) or any(not re.fullmatch(accession_pattern, accession) for accession in ids):
        raise ValueError(f"{path.name} has missing, invalid, or duplicate accessions.")
    return rows, ids


def load_catalog(directory):
    if directory.is_file():
        study_path = directory
        sample_path = directory.with_name(f"{directory.stem}_samples.csv")
    else:
        study_path, sample_path = directory / "Geo_studies_metadata.csv", directory / "geo_sample_metadata.csv"
    studies, study_ids = read_rows(study_path, STUDY_FIELDS, r"GSE[0-9]+")
    samples, _ = read_rows(sample_path, SAMPLE_FIELDS, r"GSM[0-9]+",
                           optional=('condition','sample_class','cohort_group', *interventions.SAMPLE_FIELDS,
                                     *specimens.IMPORT_SAMPLE_FIELDS))
    validate_frames([dict(zip(STUDY_FIELDS,row)) for row in studies],
                    [dict(zip(SAMPLE_FIELDS,row)) for row in samples])
    columns = [SAMPLE_FIELDS.index(field) for field in MEMBERSHIP_FIELDS]
    prepared_samples = []
    for row in samples:
        values = list(row)
        for index in columns:
            try:
                accessions = json.loads(values[index])
            except ValueError:
                raise ValueError(f"{row[0]} has invalid {SAMPLE_FIELDS[index]}.") from None
            if (
                not isinstance(accessions, list)
                or (SAMPLE_FIELDS[index] == "gse_ids" and not accessions)
                or any(not isinstance(item, str) or item not in study_ids for item in accessions)
                or len(accessions) != len(set(accessions))
            ):
                raise ValueError(f"{row[0]} has invalid study memberships in {SAMPLE_FIELDS[index]}.")
            values[index] = Jsonb(accessions)
        prepared_samples.append(tuple(values))
    return studies, prepared_samples


def create_table(connection, table, fields):
    columns = [
        sql.SQL("{} {} NOT NULL").format(
            sql.Identifier(field), sql.SQL("jsonb" if field in MEMBERSHIP_FIELDS else "text"),
        )
        for field in fields
    ]
    columns.append(sql.SQL("PRIMARY KEY ({})").format(sql.Identifier(fields[0])))
    identifiers = sql.Identifier("crc_catalog", table)
    connection.execute(
        sql.SQL("CREATE TABLE IF NOT EXISTS {} ({})").format(identifiers, sql.SQL(", ").join(columns)),
    )


def import_table(connection, table, fields, rows):
    target = sql.Identifier("crc_catalog", table)
    columns = sql.SQL(", ").join(map(sql.Identifier, fields))
    with connection.cursor().copy(sql.SQL("COPY {} ({}) FROM STDIN").format(target, columns)) as copy:
        for row in rows:
            copy.write_row(row)
    count, = connection.execute(sql.SQL("SELECT count(*) FROM {}").format(target)).fetchone()
    if count != len(rows):
        raise ValueError(f"Imported {count} {table}; expected {len(rows)}.")


def configure_reader(connection, password):
    exists = connection.execute("SELECT 1 FROM pg_roles WHERE rolname = %s", ("siftgeo_reader",)).fetchone()
    if exists:
        raise ValueError("The siftgeo_reader role already exists. Review its grants before reusing it.")
    connection.execute(
        sql.SQL("CREATE ROLE siftgeo_reader LOGIN PASSWORD {}").format(sql.Literal(password)),
    )
    connection.execute("GRANT USAGE ON SCHEMA crc_catalog TO siftgeo_reader")
    connection.execute("GRANT SELECT ON crc_catalog.studies, crc_catalog.samples TO siftgeo_reader")


def import_catalog(dsn, studies, samples, reader_password=None):
    with connect(dsn, sslmode="require", connect_timeout=10) as connection:
        connection.execute("CREATE SCHEMA IF NOT EXISTS crc_catalog")
        create_table(connection, "studies", STUDY_FIELDS)
        create_table(connection, "samples", SAMPLE_FIELDS)
        connection.execute("LOCK TABLE crc_catalog.studies, crc_catalog.samples IN SHARE ROW EXCLUSIVE MODE")
        already_loaded = connection.execute("""
            SELECT EXISTS (SELECT FROM crc_catalog.studies)
                OR EXISTS (SELECT FROM crc_catalog.samples)
        """).fetchone()[0]
        if already_loaded:
            raise ValueError("The target catalog already contains rows. The seed import requires empty tables.")
        connection.execute("""ALTER TABLE crc_catalog.samples ADD COLUMN IF NOT EXISTS "condition" text NOT NULL DEFAULT ''""")
        for field in (*interventions.SAMPLE_FIELDS, *specimens.IMPORT_SAMPLE_FIELDS):
            connection.execute(sql.SQL("ALTER TABLE crc_catalog.samples ADD COLUMN IF NOT EXISTS {} text NOT NULL DEFAULT ''").format(sql.Identifier(field)))
        for field in (*EXTENDED_FIELDS, *interventions.STUDY_FIELDS, *specimens.IMPORT_STUDY_FIELDS, *DESIGN_FIELDS):
            connection.execute(sql.SQL("ALTER TABLE crc_catalog.studies ADD COLUMN IF NOT EXISTS {} text NOT NULL DEFAULT ''").format(sql.Identifier(field)))
        import_table(connection, "studies", STUDY_FIELDS, studies)
        import_table(connection, "samples", SAMPLE_FIELDS, samples)
        if reader_password is not None:
            configure_reader(connection, reader_password)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Atlas directory or the study CSV from a paired SiftGeo export")
    parser.add_argument("--check", action="store_true", help="Validate the source catalog without connecting")
    parser.add_argument("--create-reader", action="store_true", help="Create a login with SELECT on the imported tables")
    args = parser.parse_args()
    try:
        studies, samples = load_catalog(args.directory)
        if args.check:
            print(f"Validated {len(studies):,} studies and {len(samples):,} samples.")
            return 0
        dsn = os.environ.get("SUPABASE_IMPORT_DATABASE_URL") or getpass("Supabase administrator connection URI: ")
        password = None
        if args.create_reader:
            password = getpass("Password for siftgeo_reader: ")
            if not password or password != getpass("Confirm the siftgeo_reader password: "):
                raise ValueError("The reader passwords must match and cannot be empty.")
        import_catalog(dsn, studies, samples, password)
    except (OSError, ValueError) as error:
        print(f"Import stopped. {error}", file=sys.stderr)
        return 1
    except Error:
        print("Import rolled back. Check the database connection and the administrator's schema permissions.", file=sys.stderr)
        return 1
    print(f"Imported {len(studies):,} studies and {len(samples):,} samples into crc_catalog.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
