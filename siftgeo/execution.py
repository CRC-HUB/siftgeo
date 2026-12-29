"""Process-wide limits for shared providers and session-owned background work."""

from concurrent.futures import CancelledError, Future
from contextlib import contextmanager
from contextvars import ContextVar, copy_context
from copy import deepcopy
from threading import BoundedSemaphore, Event, Lock, Thread
import os
import time


class SingleFlight:
    """Join concurrent reads. Never retain failures, or share mutable records between runs."""

    def __init__(self):
        self._pending = {}
        self._lock = Lock()

    def read(self, key, fetch):
        with self._lock:
            flight = self._pending.get(key)
            if flight is None:
                self._pending[key] = flight = Future()
                owner = True
            else:
                owner = False
        if owner:
            try:
                flight.set_result(fetch())
            except BaseException as exc:
                flight.set_exception(exc)
            finally:
                with self._lock:
                    self._pending.pop(key)
        return deepcopy(flight.result())


class Pacer:
    def __init__(self, interval):
        self.interval = interval
        self.lock = Lock()
        self.next_start = 0.0

    def __call__(self):
        with self.lock:
            time.sleep(max(0, self.next_start - time.monotonic()))
            self.next_start = time.monotonic() + self.interval


metadata_reads = SingleFlight()
ncbi_pace = Pacer(0.4)
network_slots = BoundedSemaphore(6)


def _limit(value, default):
    if isinstance(value, str) and value.isascii() and value.isdecimal() and len(value) <= 2:
        limit = int(value)
        if 1 <= limit <= 12:
            return limit
    return default


def model_limit(value):
    """The API ceiling is shared by every screening and annotation pool."""
    return _limit(value, 12)


MODEL_LIMIT = model_limit(os.getenv("SIFTGEO_MODEL_CONCURRENCY"))
STUDY_WORKERS = _limit(os.getenv("SIFTGEO_STUDY_WORKERS"), 8)
model_slots = BoundedSemaphore(MODEL_LIMIT)
_model_metrics = ContextVar("screening_model_metrics", default=None)


@contextmanager
def track_model_calls(timings):
    """Bind counters to one worker's study, including count previews, never the shared classifier."""
    token = _model_metrics.set(timings)
    try:
        yield
    finally:
        _model_metrics.reset(token)
        if timings.get("model_calls"):
            for key in ("model_corrections", "transport_retries", "rate_limits"):
                timings.setdefault(key, 0)


def add_metric(key, value=1):
    metrics = _model_metrics.get()
    if metrics is not None:
        metrics[key] = metrics.get(key, 0) + value


_cancel = ContextVar("provider_cancel", default=None)
# None selects CLI storage. An empty dictionary is a new, isolated Streamlit session.
session_cache = ContextVar("siftgeo_session_cache", default=None)


@contextmanager
def session_storage(cache):
    """Carry only a session-owned cache through the workflow, outside the exported run."""
    token = session_cache.set(cache)
    try:
        yield
    finally:
        session_cache.reset(token)


def process_study(stop, process, item):
    """Carry the job stop flag into a pooled worker, including nested model requests."""
    token = _cancel.set(stop)
    try:
        return process(item)
    finally:
        _cancel.reset(token)


def check_cancelled():
    event = _cancel.get()
    if event is not None and event.is_set():
        raise CancelledError()


class Job:
    """A single background operation. Only the caller interacts with Streamlit."""

    def __init__(self, operation, *, cancel=None):
        self.started = time.perf_counter()
        self.cancel = cancel or Event()
        self.future = Future()
        self.lock = Lock()
        self.progress = ("Starting", ())
        self.warnings = []

        def run():
            try:
                self.future.set_result(operation(self))
            except BaseException as exc:
                self.future.set_exception(exc)

        Thread(target=copy_context().run, args=(run,), name="siftgeo-job", daemon=True).start()

    def update(self, message, candidates=None, warning=None):
        with self.lock:
            self.progress = (message, tuple(candidates) if candidates is not None else self.progress[1])
            if warning:
                self.warnings.append(warning)

    def snapshot(self):
        with self.lock:
            return self.progress
