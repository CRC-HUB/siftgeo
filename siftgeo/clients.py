"""Narrow adapters for external I/O. All callers can inject test transports."""

from contextlib import contextmanager
from contextvars import ContextVar
from functools import lru_cache
from http.client import HTTPException
from io import BytesIO
import os
from threading import Lock, Thread
from time import perf_counter
from urllib.error import HTTPError
from urllib.parse import urlparse
from urllib.request import HTTPRedirectHandler, build_opener

import httpx
from tenacity import Retrying, retry_if_exception, stop_after_attempt, wait_exponential

from .execution import add_metric, check_cancelled, model_slots, ncbi_pace, network_slots, session_cache


def transient(exc):
    if isinstance(exc, HTTPError):
        return exc.code in (429, 500, 502, 503, 504)
    return isinstance(exc, (OSError, HTTPException, httpx.TransportError))


class GEOClient:
    """Keep streamed file handles, range reads, and the restricted GEO redirect policy."""

    def __init__(self, validate):
        self.validate = validate

        class Redirect(HTTPRedirectHandler):
            def redirect_request(handler, req, fp, code, msg, headers, newurl):
                self.check(newurl)
                return super().redirect_request(req, fp, code, msg, headers, newurl)

        self.opener = build_opener(Redirect())

    def check(self, url):
        if urlparse(url).scheme.lower() != "https":
            raise ValueError("Non-HTTPS GEO metadata request or redirect")
        self.validate(url)

    def open(self, request, *, timeout):
        self.check(request.full_url)
        return self._stream(request, timeout)

    @contextmanager
    def _stream(self, request, timeout):
        with network_slots, self.opener.open(request, timeout=timeout) as response:
            yield response


class EntrezClient:
    """Pool E-utilities connections. Preserve the response reader used by GEO and SRA."""

    def __init__(self, client=None):
        self.client = client or httpx.Client(
            timeout=30, follow_redirects=False, limits=httpx.Limits(max_connections=8)
        )
        self._bio_lock = Lock()

    def request(self, endpoint, params, read, *, before_request=None, post=False):
        before_request = before_request or ncbi_pace
        if endpoint not in ("esearch", "efetch", "esummary"):
            raise ValueError("Unsupported Entrez endpoint")
        if os.getenv("SIFTGEO_ENTREZ_BACKEND", "httpx") == "biopython":
            # Bio.Entrez owns retries on this path. It also chooses POST for long queries.
            from Bio import Entrez

            with self._bio_lock, network_slots:
                before_request()
                options = dict(params)
                if email := os.getenv("NCBI_EMAIL"):
                    options["email"] = email
                if key := os.getenv("NCBI_API_KEY"):
                    options["api_key"] = key
                with getattr(Entrez, endpoint)(**options) as handle:
                    content = handle.read()
                return read(BytesIO(content.encode() if isinstance(content, str) else content))

        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{endpoint}.fcgi"

        def attempt():
            with network_slots:
                before_request()
                response = self.client.post(url, data=params) if post else self.client.get(url, params=params)
            if not response.is_success:
                raise HTTPError(url, response.status_code, response.reason_phrase, response.headers, None)
            return read(BytesIO(response.content))

        try:
            return Retrying(
                retry=retry_if_exception(transient),
                stop=stop_after_attempt(3),
                wait=wait_exponential(min=1, max=4),
                reraise=True,
            )(attempt)
        except httpx.HTTPError as exc:
            raise OSError("Entrez transport failed") from exc


@lru_cache(maxsize=1)
def entrez_client():
    return EntrezClient()


_attempts = ContextVar("openai_http_attempts", default=0)


def _count_attempt(request):
    # HTTPX runs this hook for each send, including SDK-managed transport retries.
    if _attempts.get():
        add_metric("transport_retries")
    _attempts.set(_attempts.get() + 1)


def _count_rate_limit(response):
    if response.status_code == 429:
        add_metric("rate_limits")


class OpenAIClient:
    """Pool connections within one Streamlit session. CLI clients remain independent."""

    def __init__(self, key):
        self._key = key
        self._client = None
        self._lock = Lock()
        self._warming = False

    @classmethod
    def for_session(cls, key):
        memory = session_cache.get()
        if memory is None or not key:
            return cls(key)
        client = memory.get("_openai_client")
        if not isinstance(client, cls) or client._key != key:
            client = memory["_openai_client"] = cls(key)
        return client

    def warm_up(self):
        """Overlap SDK initialization with discovery. Never send a request here."""
        if self._client is not None or self._warming:
            return

        def prepare():
            try:
                self._initialize()
            except Exception:
                # Discovery works without OpenAI. Retry synchronously on first actual use.
                pass
            finally:
                self._warming = False

        self._warming = True
        Thread(target=prepare, name="siftgeo-sdk-init", daemon=True).start()

    def _initialize(self):
        from openai import OpenAI

        with self._lock:
            if self._client is None:
                client = OpenAI(
                    api_key=self._key,
                    base_url="https://api.openai.com/v1",
                    http_client=httpx.Client(
                        follow_redirects=False,
                        timeout=180,
                        event_hooks={"request": [_count_attempt], "response": [_count_rate_limit]},
                    ),
                    max_retries=2,
                    timeout=180,
                )
                # The SDK lazily loads the Responses resource on first access.
                _ = client.responses
                self._client = client

    def request(self, body, max_attempts=3):
        setup = perf_counter()
        from openai import APIError, APIStatusError

        self._initialize()
        try:
            queued = perf_counter()
            add_metric("model_setup", queued - setup)
            with model_slots:
                add_metric("model_wait", perf_counter() - queued)
                check_cancelled()
                token = _attempts.set(0)
                add_metric("model_calls")
                started = perf_counter()
                try:
                    response = self._client.with_options(max_retries=max_attempts - 1).responses.create(
                        **body
                    )
                finally:
                    add_metric("model_response", perf_counter() - started)
                    _attempts.reset(token)
            data = response.model_dump(mode="json", exclude_none=True)
            usage = data.get("usage") or {}
            for key in ("input_tokens", "output_tokens"):
                if isinstance(usage.get(key), int):
                    add_metric(key, usage[key])
            return data
        except APIStatusError as error:
            raise OSError(f"OpenAI API returned HTTP {error.status_code}.") from None
        except APIError:
            raise OSError(
                "OpenAI API request failed. Check network access and model configuration."
            ) from None


class AtlasRepository:
    """Keep discovery and overlap reads injectable and independent of Streamlit."""

    def __init__(self, catalog):
        self.catalog = catalog

    def saved(self):
        return self.catalog.saved_studies()

    def overlap(self):
        return self.catalog.read_overlap_catalog(compact=True)

    def preview(self, included, samples):
        return self.catalog.preview_inputs(included, samples)


class SRAClient:
    def __init__(self, overlap):
        self.overlap = overlap

    def enrich(self, metadata, pace, lookup):
        return self.overlap.enrich_candidate_records(metadata, pace, lookup)

    def compare(self, metadata, catalog):
        return self.overlap.compare_candidates(metadata, catalog)
