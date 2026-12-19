"""Cache verified sources and confirmed absence for the web and CLI screening paths."""

from contextlib import suppress
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import time

from . import runs, screening
from .execution import session_cache
from .policy import CountEvidence

COUNT_CACHE_MAX_AGE = 24 * 60 * 60


def read_entry(path):
    """A session never falls through to files on a cache miss."""
    memory = session_cache.get()
    if memory is not None:
        return memory.get(path)
    return path.read_bytes() if path.is_file() else None


def write_entry(path, data):
    """Use immutable serialized entries for independent validation on each read."""
    memory = session_cache.get()
    if memory is not None:
        memory[path] = data
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False, suffix=".tmp") as stream:
        temp = Path(stream.name)
    try:
        temp.write_bytes(data)
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)


def cacheable(row):
    proof = row["count_verification"]
    if proof["status"] == "absent":
        return proof.get("absence_reason") is not None
    return proof["status"] == "present" and bool(row["count_evidence"])


class CacheRepository:
    def __init__(self, checker, relevance, *, clock=time):
        self.checker = checker
        self.relevance = relevance
        self.clock = clock

    def fingerprint(self, gse, series, records, model):
        return runs.fingerprint(
            [
                screening.RAW_COUNT_RESULT_VERSION,
                gse,
                runs.source_id({"series": series, "records": records}),
                model,
                getattr(self.relevance, "COUNT_PREVIEW_INSTRUCTIONS", ""),
                getattr(self.relevance, "COUNT_PREVIEW_SCHEMA", {}),
            ]
        )

    def read(self, path, key):
        try:
            data = read_entry(path)
            if data is None:
                return None
            saved = json.loads(data)
            age = self.clock() - saved["verified_at"]
            if saved["fingerprint"] == key and 0 <= age < COUNT_CACHE_MAX_AGE:
                counts = saved["counts"]
                evidence = CountEvidence.model_validate(counts["count_verification"])
                row = evidence.as_row()
                if evidence.gse == path.stem and cacheable(row) and row == counts:
                    return row
        except (OSError, ValueError, TypeError, KeyError):
            pass
        return None

    def save(self, path, key, counts):
        with suppress(OSError):
            data = runs.encode({"fingerprint": key, "verified_at": self.clock(), "counts": counts})
            write_entry(path, data)

    def verify(self, gse, pace, *, series=None, records=None, review_preview=None):
        path = None
        if series is not None and records is not None and self.checker.geo.GSE.fullmatch(gse):
            path = self.checker.COUNT_CACHE_DIR / f"{gse}.json"
            model = getattr(getattr(review_preview, "__self__", None), "model", None)
            key = self.fingerprint(gse, series, records, model if isinstance(model, str) else None)
            if cached := self.read(path, key):
                return cached
        result = screening.verify_counts(
            self.checker, gse, pace, series=series, records=records, review_preview=review_preview
        )
        if path and cacheable(result):
            self.save(path, key, result)
        return result
