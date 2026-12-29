"""Portable run commands. The replay and matrix paths do not import Streamlit."""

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

import typer
import yaml

from . import runs, screening, workflow
from .cache import CacheRepository
from .clients import AtlasRepository
from .matrix import verify_file
from .progress import recover


def adapters():
    folder = str(runs.ROOT / "scripts" / "api_scripts")
    if folder not in sys.path:
        sys.path.insert(0, folder)
    import fetch_geo_data as geo
    import metadata_cache
    import supabase_catalog

    return geo, metadata_cache, AtlasRepository(supabase_catalog)


def discover(
    config,
    *,
    original=None,
    output=None,
    exclude=None,
    parent=None,
    previous=None,
    widgets=None,
    defer_overlap=False,
):
    geo, cache, atlas = adapters()
    if output and Path(output).exists():
        raise ValueError(f"{output} already exists. Choose a new discovery CSV.")

    found = workflow.discover(
        geo.build_search_query(config),
        geo=geo,
        atlas=atlas,
        read_records=partial(workflow.read_geo_records, geo),
        populate=cache.populate,
        complete=workflow.completed_studies,
        limit=config["limit"],
        library_sources=tuple(sorted(config["library_source"])),
        library_strategies=tuple(sorted(config["library_strategy"])),
        excluded_ids=exclude,
        defer_overlap=defer_overlap,
        manual_accessions=(previous or {}).get("manual_accessions", ()),
        manual_only=(previous or {}).get("manual_only", False),
        run_options=dict(config=config, original=original or config, parent=parent, widgets=widgets),
    )
    if previous is not None:
        old, new = set(previous["candidates"]), set(found["candidates"])
        changes = {
            "added": sorted(new - old),
            "removed": sorted(old - new),
            "metadata_changed": sorted(
                g
                for g in old & new
                if runs.source_id(previous["metadata"].get(g, {})) != runs.source_id(found["metadata"][g])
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


def screen(path, limit, retry=False, *, check_raw_counts=None):
    discovery, state = runs.replay(path)
    if discovery.get("pending_stage"):
        raise ValueError("Continue the interrupted discovery before screening.")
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
    saved_mode = state.get("check_raw_counts", discovery.get("check_raw_counts", True))
    if check_raw_counts is None:
        check_raw_counts = saved_mode
    if state.get("rows") and check_raw_counts != saved_mode:
        raise ValueError(
            "Changing count verification requires a discovery checkpoint without screening decisions."
        )
    if not state.get("rows") and check_raw_counts != saved_mode:
        # A discovery-only download may already have the checkbox's initial policy.
        state = {}
    for key, value in screening.policy_versions(
        relevance, strategies, check_raw_counts=check_raw_counts
    ).items():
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
        screen_raw_counts=CacheRepository(supp_file_checker, relevance).verify,
        report=lambda n, w: print(w or f"Screened {n}/{len(selected)}"),
        refresh=cache.refresh_overlap,
    )
    return runs.save(discovery, state)


app = typer.Typer(
    add_completion=False,
    pretty_exceptions_enable=False,
    no_args_is_help=True,
    help="Discover GEO studies, screen candidates and replay private checkpoints.",
)


@app.command("discover")
def discover_command(
    config: Path,
    output: Path | None = None,
    defer_overlap: bool = typer.Option(
        False,
        help="Use continue for a manual comparison of all candidates instead of checking included studies after screening.",
    ),
):
    """Discover candidates from a YAML file and save a private checkpoint."""
    geo, _, _ = adapters()
    raw = yaml.safe_load(config.read_text(encoding="utf-8-sig"))
    resolved = geo.validate_search_config(raw, config)
    resolved["mode"] = "discovery"
    print(discover(resolved, original=raw, output=output, defer_overlap=defer_overlap))


@app.command("screen")
def screen_command(
    archive: Path,
    limit: int = typer.Option(..., min=1),
    retry: bool = False,
    check_raw_counts: bool | None = typer.Option(
        None,
        "--check-raw-counts/--no-check-raw-counts",
        help="Verify count availability by default. Continuing a screen retains its original setting.",
    ),
):
    """Screen pending candidates. Retry only unverified studies."""
    print(screen(archive, limit, retry, check_raw_counts=check_raw_counts))


@app.command()
def replay(archive: Path, output: Path | None = None):
    """Verify and regenerate scientific tables offline."""
    result, _ = runs.replay(archive, output)
    print(f"Verified {result['run']['run_id']} and regenerated scientific tables offline.")


@app.command()
def resume(archive: Path):
    """Open a trusted run in a private local Streamlit session."""
    runs.replay(archive)
    code = subprocess.call(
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
        env={**os.environ, "SIFTGEO_RESUME": str(archive.resolve())},
    )
    raise typer.Exit(code)


@app.command()
def refresh(archive: Path):
    """Repeat discovery against current sources in a new run."""
    result, _ = runs.replay(archive)
    run = result["run"]
    if source := result.get("audit_source"):
        ids = adapters()[2].saved() if source == "atlas" else result["candidates"]
        print(runs.save(workflow.audit_selection(ids, source, parent=run["run_id"]), {}))
        return
    excluded = result["saved"] if result.get("exclusion_source") == "provided" else None
    print(
        discover(
            run["config"],
            original=run["original"],
            parent=run["run_id"],
            previous=result,
            widgets=run["widgets"],
            exclude=excluded,
            defer_overlap=result.get("defer_overlap", False),
        )
    )


@app.command("recover")
def recover_command(journal: Path):
    """Convert an interrupted progress.jsonl into a new offline checkpoint."""
    print(recover(journal))


@app.command("continue")
def continue_command(archive: Path):
    """Continue interrupted discovery or perform a pending or failed overlap check."""
    search, state = runs.replay(archive)
    geo, cache, atlas = adapters()
    old = search["run"]
    if search.get("pending_stage") != "selection":
        runs.begin(
            search,
            config=old["config"],
            original=old["original"],
            widgets=old["widgets"],
            parent=old["run_id"],
        )

    found = workflow.finish_retrieval(
        search, state, geo=geo, atlas=atlas, cache=cache, read_records=partial(workflow.read_geo_records, geo)
    )
    print(runs.save(found, state))


def _report(data, output):
    text = json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n"
    if output is None:
        print(text, end="")
    else:
        with output.open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(text)
        print(output)


@app.command("review-sheet")
def review_sheet(archive: Path, output: Path = typer.Option(...)):
    """Create a blank, blinded CSV for independent study eligibility review."""
    from .validation import write_sheet

    write_sheet(archive, output)
    print(output)


@app.command()
def evaluate(
    archive: Path, reference: Path | None = None, baseline: Path | None = None, output: Path | None = None
):
    """Audit original decisions offline. Supply a completed review CSV to score accuracy."""
    from .validation import evaluate as evaluate_checkpoint

    _report(evaluate_checkpoint(archive, reference, baseline), output)


@app.command()
def evaluate_annotations(archive: Path, reference: Path, output: Path | None = None):
    """Compare original group membership and intervention methods with independent JSON reviews."""
    from .validation import evaluate_annotations as score

    _report(score(archive, reference), output)


@app.command()
def benchmark(
    repeats: int = typer.Option(5, min=1, max=100),
    workers: int = typer.Option(6, min=1, max=32),
    output: Path | None = None,
):
    """Run the frozen policy cases and measure cold and warm runs without network access."""
    from .benchmark import benchmark as run_benchmark

    _report(run_benchmark(repeats=repeats, workers=workers), output)


@app.command("compare-annotations")
def compare_annotations_command(archives: list[Path], output: Path | None = typer.Option(None)):
    """Compare review tables, decisions and sample assignments across local checkpoints."""
    from .consistency import compare_annotations

    _report(compare_annotations(archives), output)


@app.command("verify-matrix")
def verify_matrix(
    gse: str, matrix: Path, roster: Path = typer.Option(..., help="Study CSV with a gsm column")
):
    """Validate a complete gzipped NCBI count matrix."""
    with roster.open(encoding="utf-8-sig", newline="") as stream:
        ids = [row["gsm"] for row in csv.DictReader(stream)]
    if not ids or any(not re.fullmatch(r"GSM[0-9]+", g) for g in ids) or len(ids) != len(set(ids)):
        raise ValueError("Provide a nonempty, unique GSM roster")
    print(verify_file(matrix, gse, ids).model_dump_json(indent=2))


def main(argv=None):
    try:
        app(args=argv, prog_name="python -m siftgeo")
    except SystemExit as exc:
        return exc.code
    except (
        ValueError,
        KeyError,
        TypeError,
        OSError,
        EOFError,
        zipfile.BadZipFile,
        csv.Error,
        zlib.error,
        yaml.YAMLError,
    ) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 2
