"""Portable run commands. The replay and matrix paths do not import Streamlit."""

import argparse
import csv
from functools import partial
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import zipfile
import zlib

from . import runs, screening, workflow
from .clients import AtlasRepository
from .matrix import verify_file


def adapters():
    folder = str(runs.ROOT / "scripts" / "api_scripts")
    if folder not in sys.path:
        sys.path.insert(0, folder)
    import fetch_geo_data as geo
    import metadata_cache
    import supabase_catalog

    return geo, metadata_cache, AtlasRepository(supabase_catalog)


def discover(config, *, original=None, output=None, exclude=None, parent=None, previous=None, widgets=None):
    geo, cache, atlas = adapters()
    if output and Path(output).exists():
        raise ValueError(f"{output} already exists. Choose a new discovery CSV.")

    def read(gse, pace):
        series, records = geo.fetch_series_and_samples(gse, pace)
        return geo.retain_series_metadata(series), records

    found = workflow.discover(
        geo.build_search_query(config),
        geo=geo,
        atlas=atlas,
        read_records=read,
        populate=cache.populate,
        complete=workflow.completed_studies,
        limit=config["limit"],
        library_sources=tuple(sorted(config["library_source"])),
        library_strategies=tuple(sorted(config["library_strategy"])),
        excluded_ids=exclude,
    )
    found["exclusion_source"] = "atlas" if exclude is None else "provided"
    runs.begin(found, config=config, original=original or config, parent=parent, widgets=widgets)
    if previous is not None:
        old, new = set(previous["candidates"]), set(found["candidates"])
        changes = {
            "added": sorted(new - old),
            "removed": sorted(old - new),
            "metadata_changed": sorted(
                g
                for g in old & new
                if runs.source_id(previous["metadata"][g]) != runs.source_id(found["metadata"][g])
            ),
            "order_changed": previous["candidates"] != found["candidates"],
            "saved_added": sorted(set(found["saved"]) - set(previous["saved"])),
            "saved_removed": sorted(set(previous["saved"]) - set(found["saved"])),
        }
        found["changes"] = changes
        print(json.dumps(changes, indent=2))
    path = runs.save(found, {})
    if output:
        with Path(output).open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["gse"])
            writer.writerows((gse,) for gse in found["candidates"])
    return path


def screen(path, limit, retry=False):
    discovery, state = runs.replay(path)
    if not screening.supports_screening(discovery):
        raise ValueError("This assay supports discovery only. RNA-Seq count verification is unavailable.")
    geo, cache, _ = adapters()
    import llm_crc_relevance as relevance
    import supp_file_checker

    old = discovery["run"]
    runs.begin(
        discovery,
        config=old["config"],
        original=old["original"],
        parent=old["run_id"],
        widgets=old["widgets"],
    )
    discovery["frozen"] = True
    strategies = discovery["library_strategies"]
    version = (
        relevance.STRATEGY_PROMPT_VERSION if strategies else relevance.PROMPT_VERSION
    ) + relevance.RAW_COUNT_PROMPT_SUFFIX
    for key, value in {
        "screening_result_version": screening.SCREENING_RESULT_VERSION,
        "raw_count_result_version": screening.RAW_COUNT_RESULT_VERSION,
        "library_strategies": strategies,
        "prompt_version": version,
    }.items():
        if state.setdefault(key, value) != value:
            raise ValueError("Incompatible screening versions. Refresh discovery first.")
    rows = state.setdefault("rows", {})
    state.setdefault("metadata", {})
    selected = [
        g
        for g in discovery["candidates"]
        if (rows.get(g, {}).get("decision") == "unverified" if retry else g not in rows)
    ][:limit]
    if not selected:
        raise ValueError("No matching pending studies")
    classifier = relevance.OpenAICRCRelevanceClassifier.from_env()
    if state.get("model", classifier.model) != classifier.model:
        raise ValueError("The requested model changed. Refresh or restore GEO_LLM_MODEL.")
    screening.screen(
        selected,
        classifier,
        state,
        geo=geo,
        relevance=relevance,
        discovery=discovery,
        discovery_geo_records=None,
        library_strategies=strategies,
        library_sources=discovery["library_sources"],
        completed_studies=workflow.completed_studies,
        screen_raw_counts=partial(screening.verify_counts, supp_file_checker),
        report=lambda n, w: print(w or f"Screened {n}/{len(selected)}"),
        refresh=cache.refresh_overlap,
    )
    return runs.save(discovery, state)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m siftgeo")
    commands = parser.add_subparsers(dest="action", required=True)
    for name, help_text in [
        ("replay", "Verify and regenerate scientific tables offline"),
        ("resume", "Open a trusted run in a private local Streamlit session"),
        ("refresh", "Repeat discovery against current sources in a new run"),
        ("screen", "Screen pending candidates using OpenAI and live count evidence"),
    ]:
        sub = commands.add_parser(name, help=help_text)
        sub.add_argument("archive", type=Path)
        if name == "replay":
            sub.add_argument("--output", type=Path)
        if name == "screen":
            sub.add_argument("--limit", type=int, required=True)
            sub.add_argument("--retry", action="store_true", help="Only retry unverified decisions")
    matrix = commands.add_parser("verify-matrix", help="Validate a complete gzipped NCBI count matrix")
    matrix.add_argument("gse")
    matrix.add_argument("matrix", type=Path)
    matrix.add_argument("--roster", type=Path, required=True, help="Study-specific CSV with a gsm column")
    args = parser.parse_args(argv)
    try:
        if args.action == "verify-matrix":
            with args.roster.open(encoding="utf-8-sig", newline="") as stream:
                ids = [row["gsm"] for row in csv.DictReader(stream)]
            if not ids or any(not re.fullmatch(r"GSM[0-9]+", g) for g in ids) or len(ids) != len(set(ids)):
                raise ValueError("Provide a nonempty, unique GSM roster")
            print(verify_file(args.matrix, args.gse, ids).model_dump_json(indent=2))
        elif args.action == "screen":
            if args.limit < 1:
                parser.error("--limit must be positive")
            print(screen(args.archive, args.limit, args.retry))
        else:
            result, _ = runs.replay(args.archive, getattr(args, "output", None))
            run = result["run"]
            if args.action == "resume":
                return subprocess.call(
                    [
                        sys.executable,
                        "-m",
                        "streamlit",
                        "run",
                        str(runs.ROOT / "app.py"),
                        "--server.address=127.0.0.1",
                        "--server.headless=true",
                    ],
                    cwd=runs.ROOT,
                    env={**os.environ, "SIFTGEO_RESUME": str(args.archive.resolve())},
                )
            if args.action == "refresh":
                excluded = result["saved"] if result.get("exclusion_source") == "provided" else None
                print(
                    discover(
                        run["config"],
                        original=run["original"],
                        parent=run["run_id"],
                        previous=result,
                        widgets=run["widgets"],
                        exclude=excluded,
                    )
                )
            else:
                print(f"Verified {run['run_id']} and regenerated scientific tables offline.")
    except (
        ValueError,
        KeyError,
        TypeError,
        OSError,
        EOFError,
        zipfile.BadZipFile,
        csv.Error,
        zlib.error,
    ) as error:
        parser.error(str(error))
    return 0
