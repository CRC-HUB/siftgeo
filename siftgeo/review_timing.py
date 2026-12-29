"""Private timing summaries for the review step, independent of scientific exports."""

from collections import Counter, defaultdict
import csv
from io import StringIO
from statistics import median
from threading import Lock

from . import runs
from .execution import session_cache

_log_lock = Lock()


def study_times(included, calls, elapsed, errors, decisions=None):
    """Count only this attempt's calls, including work that finished during cancellation."""
    cached = set()
    requests = Counter()
    corrections = defaultdict(list)
    assessments = {}
    independent = {}
    retries = Counter()
    for call in calls:
        if call.get("cache"):
            cached.add(call.get("input", {}).get("gse"))
        elif call.get("gse"):
            requests[call["gse"]] += 1
            if call.get("independent_design"):
                independent[call["gse"]] = call.get("seconds")
            if call.get("output_limit_retry"):
                retries[call["gse"]] += 1
            if repair := call.get("citation_repair"):
                corrections[call["gse"]].append(repair)
            if review := call.get("factor_review"):
                assessments[call["gse"]] = {k: review.get(k) for k in ("decision", "seconds")}
    return [
        dict(
            gse=g,
            elapsed=elapsed.get(g),
            cached=g in cached,
            requests=requests[g],
            **({"independent_design_seconds": independent[g]} if g in independent else {}),
            **({"output_limit_retries": retries[g]} if g in retries else {}),
            **({"citation_repairs": corrections[g]} if g in corrections else {}),
            **({"factor_review": assessments[g]} if g in assessments else {}),
            failed=g in errors,
            local=(decisions or {}).get(g, {}).get("source") == "samples"
            and not (decisions or {}).get(g, {}).get("model_fields"),
        )
        for g in included
        if g in elapsed or g in cached or g in requests
    ]


def summary(timing, included, metadata, model, status):
    """A batch is timed once. Never add overlapping per-study durations."""
    details = timing.get("studies")
    cached = fresh = calls = repairs = local = None
    source = "Unknown"
    corrections = []
    if details is not None:
        cached = sum(d["cached"] for d in details)
        fresh = sum(d["requests"] > 0 for d in details)
        local = sum(d.get("local", False) for d in details)
        calls = sum(d["requests"] for d in details)
        # Count requests, even when one fixes several citations. Older timings have only totals.
        repairs = sum(
            len(d["citation_repairs"])
            if "citation_repairs" in d
            else max(
                0,
                d["requests"]
                - 1
                - int("factor_review" in d)
                - int("independent_design_seconds" in d)
                - d.get("output_limit_retries", 0),
            )
            for d in details
        )
        corrections = [
            {"gse": d["gse"], **repair} for d in details for repair in d.get("citation_repairs", [])
        ]
        if local == len(included) and local:
            source = "Local"
        elif (cached and fresh) or (local and (cached or fresh)):
            source = "Mixed"
        elif cached == len(included):
            source = "Cached"
        elif fresh == len(included):
            source = "Fresh"
        elif calls or cached:
            source = "Partial"
        else:
            source = "No calls"
    return {
        "started": timing.get("started"),
        "status": status,
        "model": model if isinstance(model, str) else "",
        "source": source,
        "studies": len(included),
        "samples": len({gsm for g in included for gsm in metadata.get(g, {}).get("records", {})}),
        "cached": cached,
        "local": local,
        "fresh": fresh,
        "calls": calls,
        "independent_designs": sum("independent_design_seconds" in d for d in details or []),
        "workers": timing.get("workers"),
        "model_limit": timing.get("model_limit"),
        "repairs": repairs,
        "output_limit_retries": sum(d.get("output_limit_retries", 0) for d in details or []),
        "citation_repairs": corrections,
        "factor_reviews": [
            {"gse": d["gse"], **d["factor_review"]} for d in details or [] if "factor_review" in d
        ],
        **{key: timing.get(key) for key in ("elapsed", "catalog", "annotation", "tables")},
    }


def history_for(state):
    """Preserve the previous single measurement when resuming an older workspace."""
    if "review_attempts" not in state:
        history = []
        previous = state.get("catalog_preview") or state.get("previous_preview") or {}
        if timing := previous.get("timings"):
            status = "Partial" if previous.get("annotation_errors") else "Complete"
            entry = summary(timing, previous["accessions"], state["metadata"], state.get("model"), status)
            entry["id"] = runs.fingerprint([previous.get("fingerprints"), timing])
            history.append(entry)
        state["review_attempts"] = history
    return state["review_attempts"]


def typical_times(history, current):
    """Only compare successful batches of the same size and model, split by source."""
    matches = [
        h
        for h in history
        if h["status"] == "Complete"
        and all(h[key] == current[key] for key in ("studies", "samples", "model"))
    ]
    for source in ("Local", "Sample only", "Fresh", "Cached"):
        durations = [h["elapsed"] for h in matches if h["source"] == source]
        if durations:
            yield source, len(durations), median(durations)


def history_csv(history, *, include_header=True):
    """Keep full timing precision in the download and omit study IDs and metadata."""
    fields = [
        "started",
        "model",
        "status",
        "source",
        "studies",
        "samples",
        "fresh",
        "cached",
        "calls",
        "repairs",
        "elapsed",
        "catalog",
        "annotation",
        "tables",
    ]
    stream = StringIO()
    writer = csv.writer(stream)
    if include_header:
        writer.writerow(["started_utc", *fields[1:10], *(f"{k}_seconds" for k in fields[10:])])
    for item in history:
        values = [item[k] for k in fields]
        writer.writerow(
            [
                "'" + v if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@")) else v
                for v in values
            ]
        )
    return stream.getvalue()


def append_local(item):
    """Write once per preparation. Never serve the host-wide log to browser sessions."""
    if session_cache.get() is not None:
        return
    try:
        with _log_lock:
            runs.RUNS.mkdir(exist_ok=True, parents=True)
            with (runs.RUNS / "review_timings.csv").open("a", encoding="utf-8", newline="") as stream:
                stream.write(history_csv([item], include_header=stream.tell() == 0))
    except OSError:
        # A read-only filesystem or a locked CSV must not invalidate the review.
        item["log_unavailable"] = True
