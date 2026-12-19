"""Incremental, private recovery log for work between two portable run archives."""

from collections import Counter
import json
from pathlib import Path
from uuid import UUID

from . import runs, workflow
from .execution import session_cache


class Journal:
    """Only the coordinator writes. Each line is independently checksummed and flushed."""

    def __init__(self, search, state):
        self.path = None
        if session_cache.get() is None and search and "run" in search:
            folder = runs.RUNS / str(UUID(search["run"]["run_id"]))
            folder.mkdir(parents=True, exist_ok=True)
            self.path = folder / "progress.jsonl"
            self.append("start", search, state)

    def append(self, kind, *fields):
        if self.path is None:
            return
        data = runs.encode([kind, *fields], sort=False)
        with self.path.open("wb" if kind == "start" else "ab") as stream:
            stream.write(b'{"sha256":"' + runs.digest(data).encode() + b'","data":' + data + b"}\n")


def _events(path):
    with Path(path).open("rb") as stream:
        for line in stream:
            if not line.endswith(b"\n"):
                break  # Only the last write can have been torn during shutdown.
            record = json.loads(line)
            if record["sha256"] != runs.digest(runs.encode(record["data"], sort=False)):
                raise ValueError("Checkpoint journal checksum mismatch")
            yield record["data"]


def recover(path):
    """Recover into a child archive, leaving the interrupted job and source files alone."""
    events = _events(path)
    first = next(events, None)
    if not first or first[0] != "start":
        raise ValueError("Missing checkpoint journal header")
    _, search, state = first
    visits = {}
    screened = 0
    for kind, *values in events:
        if kind == "visit":
            rank, gse, status, record = values
            visits[rank] = (gse, status)
            if record is not None:
                key = "metadata" if status == "candidate" else "rejected_metadata"
                search[key][gse] = record
        elif kind == "selection":
            search.update(values[0])
            visits.clear()
        elif kind == "metadata":
            gse, record = values
            search["metadata"][gse] = record
        elif kind == "sra":
            metadata, lookup = values
            search["metadata"].update(metadata)
            search["sra_lookup"].update(lookup)
        elif kind == "screen":
            gse, record, row, retained, event, models, changed = values
            screened += 1
            if record:
                search["metadata"][gse] = record
            state["rows"][gse] = row
            state.setdefault("manual_decisions", {}).pop(gse, None)
            state["metadata"].pop(gse, None)
            if retained:
                state["metadata"][gse] = retained
            state.setdefault("history", []).append(event)
            state.setdefault("models", []).extend(models)
            state.setdefault("attempts", {})[gse] = event["attempt"]
            if changed:
                state.setdefault("changed_studies", []).append(gse)
        else:
            raise ValueError("Unknown checkpoint journal entry")
    if state.get("batches") and "completed" not in state["batches"][-1]:
        batch = state["batches"][-1]
        batch.update(completed=screened, interrupted=screened < len(batch["selected"]))
    if visits:
        ordered = [visits[i] for i in sorted(visits)]
        search.update(
            visited=ordered,
            candidates=[g for g, s in ordered if s == "candidate"],
            excluded=[g for g, s in ordered if s == "saved"],
            library_skipped=Counter(s for _, s in ordered if s not in ("saved", "candidate")),
        )
    search["metadata"] = {g: search["metadata"][g] for g in search["candidates"] if g in search["metadata"]}
    if screened:
        workflow.plan_overlap(search, state)
    old = search["run"]
    runs.begin(
        search, config=old["config"], original=old["original"], widgets=old["widgets"], parent=old["run_id"]
    )
    return runs.save(search, state)
