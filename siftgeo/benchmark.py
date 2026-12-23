"""Repeatable offline benchmark, independent of the hosted app and local study files."""

from collections import Counter
from functools import partial
from math import ceil
from pathlib import Path
import platform
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter
import tracemalloc

from . import frozen, runs, screening, validation, workflow
from .cache import CacheRepository


def require_equal(label, actual, expected):
    if actual != expected:
        raise ValueError(f"Frozen check failed for {label}. Expected {expected!r}, received {actual!r}")


def check_results(search, state, expected, overlap, warm):
    require_equal(
        "discovery order",
        search["visited"],
        [[g, row.get("discovery", "candidate")] for g, row in expected.items()],
    )
    selected = [g for g, row in expected.items() if "decision" in row]
    require_equal("candidate order", search["candidates"], selected)
    require_equal("screening coverage", sorted(state["rows"]), sorted(selected))
    for g in selected:
        rule = expected[g]
        row = state["rows"][g]
        attempts = [
            event for event in state["history"] if event["stage"] == "screening" and event["gse"] == g
        ]
        sequence = [rule["decision"]]
        if not warm and "first" in rule:
            sequence.insert(0, rule["first"])
        require_equal(g + " attempts", [e["after"]["decision"] for e in attempts], sequence)
        require_equal(g + " decision", row["decision"], rule["decision"])
        if rule.get("reason_code") == "sample_exclusion":
            require_equal(g + " decisive sample", row["evidence"][0]["gsm"], rule["evidence_gsm"])
            require_equal(g + " count status", row["count_status"], "not_checked")
            require_equal(g + " count evidence", row.get("count_verification"), None)
        else:
            evidence = row["count_verification"]
            require_equal(g + " count unit", evidence["unit"], rule["unit"])
            require_equal(g + " count status", evidence["status"], rule.get("status", "present"))
            require_equal(g + " missing samples", evidence["missing_samples"], rule.get("missing", []))
        if "actual" in rule:
            require_equal(g + " method", row["actual_strategy_check"]["status"], rule["actual"])
        if "reason_code" in rule:
            require_equal(g + " reason", attempts[-1]["reason_code"], rule["reason_code"])
    result = search["read_overlap"]
    require_equal(
        "SRA eligibility",
        search["overlap_candidates"],
        [g for g in selected if expected[g]["decision"] == "include"],
    )
    require_equal("SRA coverage", result["candidate_verified"], overlap["verified_candidates"])
    pairs = [[p[k] for k in ("gse", "matching_gse", "scope", "status")] for p in result["pairs"]]
    require_equal("overlap pairs", sorted(pairs), sorted(overlap["pairs"]))
    require_equal(
        "review flags",
        validation.audit(search, state)["flags"],
        {"incomplete_matrix": [g for g in selected if expected[g].get("missing")]},
    )


def run_once(providers, root, workers):
    """Execute real selection, screening, count caching, checkpoint and offline replay."""
    clock = {}

    def candidates(ids):
        clock["candidates_ms"] = (perf_counter() - start) * 1000

    complete = partial(workflow.completed_studies, workers=workers)
    start = perf_counter()
    search = workflow.discover(
        "frozen cases",
        geo=providers,
        atlas=providers,
        read_records=providers.records,
        populate=providers.populate,
        complete=complete,
        limit=len(providers.observations),
        library_strategies=frozen.STRATEGIES,
        workers=workers,
        on_candidates=candidates,
    )
    clock["discovery_ms"] = (perf_counter() - start) * 1000
    search["frozen"] = True
    state = {"rows": {}, "metadata": {}, **screening.policy_versions(providers.relevance, frozen.STRATEGIES)}
    cache = CacheRepository(providers, providers.relevance)

    def screen(selected):
        screening.screen(
            selected,
            providers.classifier,
            state,
            geo=providers.geo,
            relevance=providers.relevance,
            discovery=search,
            discovery_geo_records=None,
            screen_raw_counts=cache.verify,
            completed_studies=complete,
            report=lambda n, warning: None,
            refresh=providers.refresh_overlap,
            library_strategies=frozen.STRATEGIES,
        )
        for stage, seconds in state["screen_timing"]["stages"].items():
            key = stage + "_worker_ms"
            clock[key] = clock.get(key, 0.0) + seconds * 1000

    t = perf_counter()
    screen(search["candidates"])
    retry = [g for g, row in state["rows"].items() if row.get("count_status") == "lookup_failed"]
    if retry:
        screen(retry)
    clock["screen_ms"] = (perf_counter() - t) * 1000
    t = perf_counter()
    runs.begin(search, config={"assay": frozen.ASSAY, "species": "Homo sapiens"})
    archive = runs.save(search, state, root=root)
    clock["checkpoint_ms"] = (perf_counter() - t) * 1000
    t = perf_counter()
    restored, replayed = runs.replay(archive)
    clock["replay_ms"] = (perf_counter() - t) * 1000
    clock["wall_ms"] = (perf_counter() - start) * 1000
    calls = providers.calls.copy()
    calls["count_retries"] = len(retry)
    calls["model_validation_failures"] = sum("validation_error" in m for m in state.get("models", []))
    calls["exclusion_rechecks"] = sum(m.get("stage") == "recheck" for m in state.get("models", []))
    calls["sample_exclusions"] = sum(e.get("reason_code") == "sample_exclusion" for e in state["history"])
    checked = sum("counts" in e.get("timing", {}) for e in state["history"])
    calls["count_cache_hits"] = checked - calls["count_reads"]
    calls["model_cache_hits"] = sum(m.get("cache") is True for m in state.get("models", []))
    return restored, replayed, clock, dict(calls)


def summarize(samples):
    values = sorted(samples)
    return {"median": median(values), "p95": values[ceil(0.95 * len(values)) - 1], "samples": samples}


def benchmark(*, repeats=5, workers=6):
    if repeats < 1 or workers < 1:
        raise ValueError("Positive repeat and worker counts are required.")
    cases, expected, overlap, digest = frozen.corpus()
    environment = runs.environment()
    timings = {"cold": [], "warm": []}
    counters = {}
    decisions = None
    # One untimed pair initializes imports and measures Python allocations. Do
    # not include tracing overhead in the subsequent latency samples.
    peak = {}
    if tracemalloc.is_tracing():
        raise ValueError("Run the benchmark without an existing tracemalloc session.")
    for iteration in range(repeats + 1):
        with TemporaryDirectory(prefix="siftgeo-benchmark-") as directory:
            root = Path(directory)
            for mode in timings:
                providers = frozen.Providers(cases, root)
                if iteration == 0:
                    tracemalloc.start()
                try:
                    search, state, clock, calls = run_once(providers, root, workers)
                    if iteration == 0:
                        peak[mode] = tracemalloc.get_traced_memory()[1]
                finally:
                    if iteration == 0:
                        tracemalloc.stop()
                check_results(search, state, expected, overlap, warm=mode == "warm")
                require_equal(mode + " call counts", calls, counters.setdefault(mode, calls))
                for key, budget in {
                    "metadata_reads": 17,
                    "unique_sra_links": 6,
                    "model_validation_failures": 2,
                    "sample_exclusions": 1,
                    "count_reads": 15 if mode == "cold" else 2,
                    "model_requests": 14 if mode == "cold" else 2,
                    "exclusion_rechecks": 2 if mode == "cold" else 0,
                    "model_cache_hits": 0 if mode == "cold" else 10,
                    "count_cache_hits": 0 if mode == "cold" else 12,
                }.items():
                    require_equal(mode + " " + key, calls[key], budget)
                current = {g: row["decision"] for g, row in state["rows"].items()}
                if decisions is not None:
                    require_equal("repeatability", current, decisions)
                decisions = current
                if iteration:
                    timings[mode].append(clock)

    return {
        "schema_version": 1,
        "fixture_sha256": digest,
        "provider": "synthetic",
        "environment": {**environment, "os": platform.system(), "architecture": platform.machine()},
        "workers": workers,
        "repeats": repeats,
        "visits": len(cases),
        "screened": len(decisions),
        "expected_decisions_passed": dict(sorted(Counter(decisions.values()).items())),
        "cases": {
            g: {"discovery": rule.get("discovery", "candidate"), "automated": decisions.get(g)}
            for g, rule in expected.items()
        },
        "stages": {
            mode: {
                "calls": counters[mode],
                "peak_python_bytes": peak[mode],
                "timings": {key: summarize([row[key] for row in samples]) for key in samples[0]},
            }
            for mode, samples in timings.items()
        },
    }
