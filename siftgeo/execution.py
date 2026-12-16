"""Process-wide limits for shared providers and session-owned background work."""

from concurrent.futures import CancelledError, Future
from contextvars import ContextVar
from copy import deepcopy
from threading import BoundedSemaphore, Event, Lock, Thread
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
model_slots = BoundedSemaphore(3)


_cancel = ContextVar("provider_cancel", default=None)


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

    def __init__(self, operation):
        self.cancel = Event()
        self.future = Future()
        self.lock = Lock()
        self.progress = ("Starting", ())
        self.warnings = []

        def run():
            try:
                self.future.set_result(operation(self))
            except BaseException as exc:
                self.future.set_exception(exc)

        Thread(target=run, name="siftgeo-job", daemon=True).start()

    def update(self, message, candidates=None, warning=None):
        with self.lock:
            self.progress = (message, tuple(candidates) if candidates is not None else self.progress[1])
            if warning:
                self.warnings.append(warning)

    def snapshot(self):
        with self.lock:
            return self.progress
