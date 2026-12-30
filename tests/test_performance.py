"""Offline P2 contracts. All network, database and model calls use fixtures."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import nullcontext
from csv import DictReader
from gzip import compress
from io import BytesIO, StringIO
from pathlib import Path
from threading import Event, Lock
from unittest.mock import Mock, patch

import pytest
from streamlit.testing.v1 import AppTest

from app import main as ui
from siftgeo import cli, execution, progress, runs, screening, validation, workflow
from siftgeo.clients import AtlasRepository, OpenAIClient
from siftgeo.policy import CountEvidence
import sra_overlap as sra

geo = ui.geo
catalog = ui.supabase_catalog
cache = ui.metadata_cache
checker = ui.supp_file_checker


@pytest.fixture(autouse=True)
def private_workspace(tmp_path, monkeypatch):
    monkeypatch.setattr(runs, "RUNS", tmp_path / "runs")
    monkeypatch.setattr(checker, "COUNT_CACHE_DIR", tmp_path / "counts")
    monkeypatch.setattr(catalog, "saved_studies", lambda: set())
    monkeypatch.setattr(ui.landing, "hosted_counts", lambda: {"studies": 3, "samples": 4})
    monkeypatch.delenv("SIFTGEO_RESUME", raising=False)


def records(gse, pace):
    n = gse[3:]
    return "^SERIES = " + gse, {
        "GSM" + n: {"library_source": ["TRANSCRIPTOMIC"], "relation": ["SRA: SRX" + n]}
    }


def runinfo(links, pace):
    return {link: {"reason": "", "runs": [{"Run": "SRR" + link[3:], "ReadHash": "same"}]} for link in links}


def finish(search, state=None, **kwargs):
    return workflow.finish_retrieval(
        search,
        state or {},
        geo=geo,
        atlas=AtlasRepository(catalog),
        read_records=records,
        cache=cache,
        **kwargs,
    )


def test_candidates_first_deferred_overlap_then_exact_offline_replay(tmp_path):
    order = []

    def fetched(gse, pace):
        order.append(gse)
        return records(gse, pace)

    with (
        patch.object(geo, "search_accessions", return_value=iter(["GSE1", "GSE2"])),
        patch.object(ui, "discovery_geo_records", side_effect=fetched) as read,
        patch.object(sra, "lookup_runinfo", side_effect=runinfo) as lookup,
        patch.object(catalog, "read_overlap_catalog", return_value={}) as atlas,
    ):
        search = ui.discover_candidates(
            "q", defer_overlap=True, run_options={}, on_candidates=lambda ids: order.append(ids)
        )
        assert order[0] == ("GSE1", "GSE2")
        assert read.call_count == 2
        lookup.assert_not_called()
        atlas.assert_not_called()
        state = {"rows": {g: {"gse": g, "decision": "exclude"} for g in order[0]}}
        status, files = runs.results(search, state)
        assert status == "partial"
        assert files["results/coverage.csv"].count(b"Pending") == 4
        path = runs.save(search, state)
        restored, state = runs.replay(path)
        assert restored["overlap_status"] == "pending"
        lookup.assert_not_called()
        found = finish(restored, state)
        assert found["overlap_status"] == "ready"
        assert len(found["read_overlap"]["pairs"]) == 1
        assert runs.results(found, state)[0] == "complete"
        assert read.call_count == 2
        assert atlas.call_count == lookup.call_count == 1


def test_refill_rejected_slot_before_slow_first_hit_preserves_rank(monkeypatch):
    third = Event()

    def fetch(gse, pace):
        if gse == "GSE1":
            assert third.wait(4)
        if gse == "GSE2":
            return "", {"GSM2": {"library_source": ["GENOMIC"]}}
        if gse == "GSE3":
            third.set()
        return records(gse, pace)

    monkeypatch.setattr(ui, "RELEVANCE_WORKERS", 2)
    with (
        patch.object(geo, "search_accessions", return_value=iter(["GSE1", "GSE2", "GSE3", "GSE4"])),
        patch.object(ui, "discovery_geo_records", side_effect=fetch) as read,
    ):
        result = ui.discover_candidates("q", limit=2, library_sources=("TRANSCRIPTOMIC",), defer_overlap=True)
    assert list(result["metadata"]) == result["candidates"] == ["GSE1", "GSE3"]
    assert read.call_count == 3
    assert result["visited"] == [("GSE1", "candidate"), ("GSE2", "mismatch"), ("GSE3", "candidate")]


def test_simultaneous_geo_requests_share_one_read_but_no_mutable_data():
    started, joined = Event(), Event()

    def fetch(gse, pace):
        started.set()
        assert joined.wait(4)
        return records(gse, pace)

    original = execution.Future.result

    def waiting(self, *args, **kwargs):
        if not self.done():
            joined.set()
        return original(self, *args, **kwargs)

    assert geo.sample_request_pacer() is geo.sample_request_pacer()
    with (
        patch.object(geo, "_read_series_and_samples", side_effect=fetch) as load,
        patch.object(execution.Future, "result", waiting),
        ThreadPoolExecutor(max_workers=2) as pool,
    ):
        first = pool.submit(geo.fetch_series_and_samples, "GSE1", Mock())
        assert started.wait(4)
        second = pool.submit(geo.fetch_series_and_samples, "GSE1", Mock())
        a, b = original(first, 4), original(second, 4)
        a[1]["GSM1"]["sra"] = {}
        assert "sra" not in b[1]["GSM1"]
        assert load.call_count == 1
    with patch.object(
        geo, "_read_series_and_samples", side_effect=[OSError("offline"), records("GSE1", None)]
    ):
        with pytest.raises(OSError):
            geo.fetch_series_and_samples("GSE1", Mock())
        assert geo.fetch_series_and_samples("GSE1", Mock()) == records("GSE1", None)


def test_separate_network_and_model_limits():
    assert execution.model_limit(None) == execution.model_limit("100") == 12
    assert execution.model_limit("2") == 2
    assert [execution.model_limit(str(n)) for n in range(1, 13)] == list(range(1, 13))
    assert all(execution._limit(v, 8) == 8 for v in (None, "", "-1", "0", "13", "4.5"))
    assert [execution._limit(str(n), 8) for n in (4, 8, 12)] == [4, 8, 12]
    # Load the SDK before timing worker coordination on a cold Python installation.
    import openai  # noqa: F401

    active = 0
    peak = 0
    lock = Lock()
    at_limit, release = Event(), Event()

    def request(**kwargs):
        nonlocal active, peak
        with lock:
            active += 1
            peak = max(active, peak)
            if active == execution.MODEL_LIMIT:
                at_limit.set()
        assert release.wait(5)
        with lock:
            active -= 1
        return Mock(model_dump=Mock(return_value={"id": "fixture"}))

    clients = [OpenAIClient("unused") for _ in range(execution.MODEL_LIMIT + 2)]
    for client in clients:
        client._client = Mock()
        client._client.with_options.return_value.responses.create.side_effect = request
    with ThreadPoolExecutor(max_workers=len(clients)) as pool:
        tasks = [pool.submit(c.request, {}) for c in clients]
        try:
            assert at_limit.wait(5)
            assert execution.network_slots.acquire(blocking=False)
            execution.network_slots.release()
        finally:
            release.set()
        assert all(t.result()["id"] == "fixture" for t in tasks)
    assert peak == execution.MODEL_LIMIT


def test_warmup_is_local_and_reuses_only_the_session_client(monkeypatch):
    import openai

    ready = Event()
    sdk = Mock()

    def construct(**kwargs):
        ready.set()
        return sdk

    factory = Mock(side_effect=construct)
    monkeypatch.setattr(openai, "OpenAI", factory)
    monkeypatch.setattr(
        ui.relevance.OpenAICRCRelevanceClassifier, "credentials", lambda: ("offline", "model")
    )
    with execution.session_storage({}):
        ui.warm_screening_client({"assay": "other"})
        factory.assert_not_called()
        ui.warm_screening_client({"assay": "Expression profiling by high throughput sequencing"})
        assert ready.wait(5)
        first = ui.relevance.OpenAICRCRelevanceClassifier.from_env()
        second = ui.relevance.OpenAICRCRelevanceClassifier.from_env()
        first.client._initialize()
        assert first.client is second.client
        assert first.provenance is not second.provenance
        assert OpenAIClient.for_session("rotated") is not first.client
        factory.assert_called_once()
        sdk.responses.create.assert_not_called()
        sdk.with_options.assert_not_called()
    with execution.session_storage({}):
        assert OpenAIClient.for_session("offline") is not first.client


def test_optional_client_setup_does_not_require_readable_credentials(monkeypatch):
    monkeypatch.setattr(ui.relevance.OpenAICRCRelevanceClassifier, "credentials", Mock(side_effect=OSError))
    with patch.object(OpenAIClient, "warm_up") as warm_up:
        ui.warm_screening_client({"assay": "Expression profiling by high throughput sequencing"})
        warm_up.assert_not_called()


def test_openai_retry_measurements_are_per_request_and_per_study():
    import httpx
    from siftgeo import clients

    calls = []

    def respond(request):
        calls.append(request.url.path)
        if len(calls) == 1:
            return httpx.Response(429, headers={"retry-after-ms": "1"}, json={"error": {"message": "slow"}})
        return httpx.Response(
            200,
            json={
                "id": "resp_test",
                "status": "completed",
                "object": "response",
                "output": [],
                "usage": {"input_tokens": 45, "output_tokens": 6, "total_tokens": 51},
            },
        )

    client = OpenAIClient("offline")

    class Offline(httpx.Client):
        def __init__(self, **kwargs):
            super().__init__(transport=httpx.MockTransport(respond), **kwargs)

    # Use the installed SDK with a local HTTP transport, including its real retry loop.
    with patch.object(clients.httpx, "Client", Offline):
        first, second = {}, {}
        for metrics in (first, second):
            with execution.track_model_calls(metrics):
                client.request({"model": "offline", "input": "test"})
    assert len(calls) == 3
    assert first["transport_retries"] == first["rate_limits"] == 1
    assert second["transport_retries"] == second["rate_limits"] == 0
    for metrics in (first, second):
        assert metrics["model_calls"] == 1 and metrics["model_corrections"] == 0
        assert metrics["input_tokens"] == 45 and metrics["output_tokens"] == 6
        assert metrics["model_response"] > 0 and metrics["model_wait"] >= 0 and metrics["model_setup"] >= 0


def test_fast_count_path_requires_valid_preview_preserves_inventory():
    raw = b"GeneID\tGSM1\n1\t15\n"
    missing = checker.CountChecks.shared(False, "missing")
    with (
        patch.object(checker, "submitter_counts", return_value=missing),
        patch.object(
            checker, "ncbi_counts", return_value=checker.Check(True, "probe", "https://example.invalid")
        ),
        patch.object(
            checker,
            "open_download",
            side_effect=[BytesIO(compress(v)) for v in (raw, raw, raw.replace(b"GSM1", b"GSM2"))],
        ),
        patch.object(checker, "supplementary_counts", return_value=missing) as supplements,
    ):

        def check(inventory):
            return checker.check_rna_seq(
                "GSE1", Mock(), sample_records={"GSM1": {}}, infer_sample_counts=True, inventory=inventory
            )

        fast = check(None)
        supplements.assert_called_once()
        assert supplements.call_args.kwargs["inventory"] is False
        assert fast["rsem_status"] == "skipped"
        exhaustive = check(True)
        assert supplements.call_count == 2
        assert supplements.call_args.kwargs["inventory"] is True
        for row in fast, exhaustive:
            evidence = CountEvidence.from_checks("GSE1", row)
            assert evidence.preview_sha256 == runs.digest(raw)
            assert evidence.unit == "integer" and evidence.level == "preview" and not evidence.sha256
        invalid = check(None)
        assert supplements.call_count == 3
        assert CountEvidence.from_checks("GSE1", invalid).status == "inconclusive"


def test_versioned_compact_atlas_preserves_partial_matches_and_scopes(monkeypatch):
    monkeypatch.setenv("SUPABASE_DATABASE_URL", "mock-scope-a")
    monkeypatch.setattr(catalog, "_index_cache", {})
    studies = [{"gse": "GSE8", "sample_count": "2"}, {"gse": "GSE9", "sample_count": 1}]
    samples = [
        {
            "gsm": "GSM8",
            "gse_ids": ["GSE8", "GSE9"],
            "status": "verified",
            "runs": [{"Run": "SRR8", "ReadHash": "same"}],
        },
        {"gsm": "GSM9", "gse_ids": ["GSE8"], "status": None, "runs": []},
    ]
    revision = "a"

    def execute(sql):
        if "to_regclass" in sql:
            return Mock(fetchone=Mock(return_value={"available": True}))
        if "current_user" in sql:
            return Mock(fetchone=Mock(return_value={"role": "reader", "samples": revision}))
        if "SELECT gse," in sql:
            return Mock(fetchall=Mock(return_value=studies))
        return samples

    db = Mock()
    db.execute.side_effect = execute
    with patch.object(catalog, "reader", return_value=nullcontext(db)):
        repo = AtlasRepository(catalog)
        index = repo.overlap()
        assert repo.overlap() is index and db.execute.call_count == 6
        revision = "b"
        index2 = repo.overlap()
        assert index2.revision != index.revision
        monkeypatch.setenv("SUPABASE_DATABASE_URL", "mock-scope-b")
        assert repo.overlap() is not index2
        data = {"GSE1": {"records": records("GSE1", None)[1]}}
        search = {"metadata": data, "sra_lookup": runinfo(["SRX1"], None)}
        cache.refresh_overlap(search, Mock())
        assert "cohort_metadata" not in search and search["atlas_index_sha256"] == index2.revision
    result = search["read_overlap"]
    assert result["cohort_studies"] == 2 and result["cohort_verified"] == 1
    assert [(p["matching_gse"], p["status"]) for p in result["pairs"]] == [
        ("GSE8", "Unverified"),
        ("GSE9", "Complete overlap"),
    ]
    assert not result["summaries"][-1]["coverage_verified"]


def test_retry_unavailable_index_and_transient_sra_failure():
    data = {"GSE1": {"records": records("GSE1", None)[1]}}
    search = {"metadata": data, "sra_lookup": {}}
    with (
        patch.object(catalog, "read_overlap_catalog", side_effect=[OSError("timeout"), None, {}]),
        patch.object(
            sra,
            "lookup_runinfo",
            side_effect=[{"SRX1": {"reason": "failed", "runs": []}}, runinfo(["SRX1"], None)],
        ) as lookup,
    ):
        cache.refresh_overlap(search, Mock())
        assert search["overlap_status"] == "failed"
        cache.refresh_overlap(search, Mock(), retry=True)
        assert search["overlap_status"] == "unavailable"
        assert search["read_overlap"]["candidate_verified"] == 1
        cache.refresh_overlap(search, Mock(), retry=True)
        assert search["overlap_status"] == "ready" and lookup.call_count == 2


def test_cancel_filter_resume_reuses_completed_records_in_rank_order(monkeypatch):
    cancel = Event()

    def read(gse, pace):
        cancel.set()
        return records(gse, pace)

    monkeypatch.setattr(ui, "RELEVANCE_WORKERS", 1)
    with (
        patch.object(geo, "search_accessions", side_effect=lambda query: iter(["GSE1", "GSE2"])),
        patch.object(ui, "discovery_geo_records", side_effect=read),
    ):
        first = ui.discover_candidates(
            "q", library_sources=("TRANSCRIPTOMIC",), cancel=cancel, run_options={}, defer_overlap=True
        )
        assert first["pending_stage"] == "selection"
        assert first["candidates"] == ["GSE1"]
        path = runs.save(first, {})
        search, state = runs.replay(path)
        fetch = Mock(side_effect=records)
        result = workflow.finish_retrieval(
            search, state, geo=geo, atlas=AtlasRepository(catalog), cache=cache, read_records=fetch
        )
        assert result["candidates"] == ["GSE1", "GSE2"]
        assert [call.args[0] for call in fetch.call_args_list] == ["GSE2"]
        assert result["overlap_status"] == "pending"
        assert result["run"]["parent_id"] == first["run"]["run_id"]


def test_interrupted_metadata_recovers_only_completed_records_offline(monkeypatch):
    monkeypatch.setattr(ui, "RELEVANCE_WORKERS", 1)
    with (
        patch.object(geo, "search_accessions", return_value=iter(["GSE1", "GSE2"])),
        patch.object(
            ui, "discovery_geo_records", side_effect=[records("GSE1", None), RuntimeError("shutdown")]
        ),
        pytest.raises(RuntimeError),
    ):
        ui.discover_candidates("q", run_options={}, defer_overlap=True)
    (journal,) = runs.RUNS.glob("*/progress.jsonl")
    with journal.open("ab") as stream:
        stream.write(b"interrupted last write")
    recovered = progress.recover(journal)
    search, state = runs.replay(recovered)
    assert search["pending_stage"] == "metadata"
    assert list(search["metadata"]) == ["GSE1"]
    with patch.object(geo, "fetch_series_and_samples", side_effect=records) as fetch:
        cli.continue_command(recovered)
    assert [call.args[0] for call in fetch.call_args_list] == ["GSE2"]
    assert recovered.is_file() and journal.is_file()
    journal.write_bytes(journal.read_bytes().replace(b"GSE1", b"GSE3"))
    with pytest.raises(ValueError, match="checksum"):
        progress.recover(journal)


@pytest.mark.parametrize(
    "record,field,quote,role",
    [
        (
            {"characteristics_ch1": ["cell type: Chronic myelogenous leukemia", "treatment: No treatment"]},
            "characteristics",
            "cell type: Chronic myelogenous leukemia",
            "other_cancer",
        ),
        (
            {"characteristics_ch1": ["cell type: AML"], "source_name_ch1": ["primary AML"]},
            "characteristics",
            "cell type: AML",
            "other_cancer",
        ),
        (
            {
                "title": ["Primary gastric tumor, early-stage (stage I-II), EGC-1"],
                "source_name_ch1": ["stomach"],
            },
            "title",
            "Primary gastric tumor, early-stage (stage I-II), EGC-1",
            "other_cancer",
        ),
        (
            {"characteristics_ch1": ["disease: Crohn's disease"]},
            "characteristics",
            "disease: Crohn's disease",
            "other_disease",
        ),
        ({"source_name_ch1": ["breast cancer"]}, "source_name", "breast cancer", "other_cancer"),
    ],
)
def test_model_decides_on_disqualifying_sample(record, field, quote, role):
    cohort = {"GSM1": {"title": ["CRC"]}, "GSM2": record, "GSM3": {"title": ["Other"]}}
    search = {
        "metadata": {"GSE1": {"series": "^SERIES = GSE1", "records": cohort}},
        "candidates": ["GSE1"],
        "frozen": True,
    }
    state = {"rows": {}, "metadata": {}, "check_raw_counts": False}
    model = Mock(provenance=[])
    model.classify_relevance.return_value = {
        "decision": "exclude",
        "reason": "Other cohort",
        f"{role}_cohorts_present": "present",
        "evidence": [{"gsm": "GSM2", "field": field, "quote": quote, "role": role}],
    }
    counts = Mock(side_effect=AssertionError("count check after disease exclusion"))
    with patch.object(ui.relevance, "candidate_study_and_samples") as prepare:
        prepare.return_value = ({"gse": "GSE1"}, list(cohort.values()))
        screening.screen(
            search["candidates"],
            model,
            state,
            geo=geo,
            relevance=ui.relevance,
            discovery=search,
            discovery_geo_records=None,
            screen_raw_counts=counts,
            completed_studies=workflow.completed_studies,
            report=Mock(),
            refresh=Mock(),
            library_strategies=("RNA-Seq",),
        )
    prepare.assert_called_once()
    counts.assert_not_called()
    model.classify_relevance.assert_called_once()
    row = state["rows"]["GSE1"]
    assert row["decision"] == "exclude"
    assert row["raw_counts"] == "Not checked" and "count_verification" not in row
    assert row[f"{role}_cohorts_present"] == "present"
    assert row["evidence"] == [{"gsm": "GSM2", "field": field, "quote": quote, "role": role}]
    assert state["history"][0]["reason_code"] == "classification_exclude"
    assert set(state["history"][0]["timing"]) == {"metadata", "relevance", "elapsed"}
    assert not validation.audit({**search, "run": {"run_id": "test"}}, state)["flags"]


@pytest.mark.parametrize(
    "record",
    [
        {"title": ["Breast cancer comparison"], "source_name_ch1": ["liver"]},
        {"characteristics_ch1": ["history: breast cancer", "diagnosis: CRC"]},
        {"characteristics_ch1": ["disease: no evidence of melanoma"]},
        {"characteristics_ch1": ["treatment: colitis", "cell line: RKO"]},
        {"characteristics_ch1": ["disease: ulcerative colitis-associated CRC"]},
        {"characteristics_ch1": ["disease: ulcerative colitis", "tissue: colorectal tumor"]},
        {"characteristics_ch1": ["disease: colitis", "diagnosis: FAP"]},
        {"title": ["Normal adjacent tissue"], "characteristics_ch1": ["diagnosis: breast cancer"]},
        {"characteristics_ch1": ["cell line: HCT116", "disease: gastric cancer"]},
        {"title": ["Liver metastasis"], "characteristics_ch1": ["primary cancer: colon"]},
        {"source_name_ch1": ["liver cancer"], "description": ["Metastasis from colon cancer"]},
        {"title": ["Primary gastric tumor"], "description": ["Possible CRC origin"]},
    ],
)
def test_context_or_conflict_never_causes_early_exclusion(record):
    study, samples = ui.relevance.candidate_study_and_samples(
        "GSE1", "^SERIES = GSE1\n!Series_sample_id = GSM1", {"GSM1": record}, check_raw_counts=False
    )
    model = Mock()
    model.classify_relevance.return_value = {"decision": "uncertain", "reason": "Conflicting metadata"}
    row = screening.classify_candidate(model, study, samples, (), check_raw_counts=False)
    model.classify_relevance.assert_called_once_with(study, samples, check_raw_counts=False)
    assert row["decision"] == "uncertain"


def test_recover_screening_after_abrupt_stop_preserves_attempt_and_evidence(monkeypatch):
    with (
        patch.object(geo, "search_accessions", return_value=iter(["GSE1", "GSE2"])),
        patch.object(ui, "discovery_geo_records", side_effect=records),
    ):
        search = ui.discover_candidates("q", run_options={}, defer_overlap=True)
    state = {"rows": {}, "metadata": {}}
    classifier = Mock(model="fixture", provenance=[])
    classifier.classify_relevance.return_value = {"decision": "include", "reason": "CRC"}
    counts = CountEvidence(gse="GSE1", status="present", unit="integer", source="ncbi_generated").as_row()
    monkeypatch.setattr(ui, "RELEVANCE_WORKERS", 1)
    with (
        patch.object(ui.relevance, "candidate_study_and_samples", return_value=({"gse": "GSE1"}, [])),
        pytest.raises(RuntimeError),
    ):
        screening.screen(
            search["candidates"],
            classifier,
            state,
            geo=geo,
            relevance=ui.relevance,
            discovery=search,
            discovery_geo_records=records,
            screen_raw_counts=Mock(return_value=counts),
            completed_studies=ui.completed_studies,
            report=Mock(side_effect=RuntimeError("shutdown")),
            refresh=Mock(),
        )
    (journal,) = runs.RUNS.glob("*/progress.jsonl")
    record, restored = runs.replay(progress.recover(journal))
    assert list(restored["rows"]) == ["GSE1"]
    assert restored["history"][0]["source_sha256"] == runs.source_id(record["metadata"]["GSE1"])
    assert restored["attempts"] == {"GSE1": 1}
    assert restored["rows"]["GSE1"]["count_verification"]["status"] == "present"


def test_cli_deferred_discovery_and_continuation(tmp_path, capsys):
    with (
        patch.object(geo, "search_accessions", return_value=iter(["GSE1"])),
        patch.object(geo, "fetch_series_and_samples", side_effect=records),
        patch.object(sra, "lookup_runinfo", side_effect=runinfo) as lookup,
        patch.object(catalog, "read_overlap_catalog", return_value={}),
    ):
        assert cli.main(["discover", str(geo.DEFAULT_SEARCH_CONFIG), "--defer-overlap"]) == 0
        path = Path(capsys.readouterr().out.strip().splitlines()[-1])
        assert runs.replay(path)[0]["overlap_status"] == "pending"
        lookup.assert_not_called()
        assert cli.main(["continue", str(path)]) == 0
        child = Path(capsys.readouterr().out.strip().splitlines()[-1])
        search, _ = runs.replay(child)
        assert search["overlap_status"] == "ready"
        assert search["run"]["parent_id"] == path.parent.name
        assert cli.main(["replay", str(child), "--output", str(tmp_path / "tables")]) == 0
        lookup.assert_called_once()
        assert cli.main(["screen", str(child), "--limit", "0"]) == 2


def test_stop_during_sra_does_not_start_later_requests():
    cancel = Event()

    def stop_after_request(links, pace):
        cancel.set()
        pace()
        raise AssertionError("cancelled lookup started a request")

    data = {"GSE1": {"records": records("GSE1", None)[1]}}
    search = {"metadata": data, "sra_lookup": {}}
    with (
        patch.object(catalog, "read_overlap_catalog", return_value={}) as atlas,
        patch.object(sra, "lookup_runinfo", side_effect=stop_after_request),
    ):
        cache.refresh_overlap(search, Mock(), cancel=cancel)
        assert search["overlap_status"] == "pending"
        assert "read_overlap" not in search
        atlas.assert_not_called()
    with (
        patch.object(catalog, "read_overlap_catalog", return_value={}),
        patch.object(sra, "lookup_runinfo", side_effect=runinfo),
    ):
        finish(search)
        assert search["overlap_status"] == "ready"


def test_inventory_bounds_the_queue_without_skipping_accessions():
    requested = []

    def ids():
        for i in range(20):
            requested.append(f"GSE{i}")
            yield requested[-1]

    with patch.object(checker, "check_rna_seq", side_effect=lambda gse, pace, **kwargs: gse):
        results = checker.check_accessions(ids(), Mock(), 2, exclusions={}, include_normalized=False)
        first = next(results)
        assert len(requested) == 2
        assert {first, *results} == set(requested) and len(requested) == 20


def test_cancel_before_model_slot_prevents_a_new_charge():
    cancel = Event()
    client = OpenAIClient("unused")
    client._client = Mock()

    def cancelled(gse):
        cancel.set()
        return client.request({})

    assert list(workflow.completed_studies(["GSE1", "GSE2"], cancelled, cancel, workers=1)) == []
    client._client.with_options.assert_not_called()


def test_cache_only_reuses_confirmed_absence_until_expiry_or_input_or_policy_change():
    from siftgeo.cache import CacheRepository, COUNT_CACHE_MAX_AGE

    now = 100
    repository = CacheRepository(checker, ui.relevance, clock=lambda: now)
    series, samples = records("GSE1", None)
    absent = dict(has_rna_seq_counts=False, has_rsem_expected_counts=False, detail="checked both sources")
    normalized = dict(absent, normalized_supplements_only=True)

    def verify():
        return repository.verify("GSE1", Mock(), series=series, records=samples)

    with patch.object(
        checker,
        "check_rna_seq",
        side_effect=[
            TimeoutError("offline"),
            dict(absent, rsem_status="unverified"),
            normalized,
            absent,
            absent,
            dict(has_rna_seq_counts=True, source="submitter_supplementary"),
        ],
    ) as lookup:
        assert verify()["count_status"] == "lookup_failed"
        assert verify()["count_status"] == "unverified"
        first = verify()
        assert first["count_evidence"] == "Normalized expression only"
        assert verify() == first and lookup.call_count == 3
        now += COUNT_CACHE_MAX_AGE
        second = verify()
        assert second["count_evidence"] == "" and verify() == second and lookup.call_count == 4
        samples["GSM1"]["supplementary_file"] = ["https://example.invalid/new.tsv"]
        assert verify() == second and lookup.call_count == 5
        with patch.object(screening, "RAW_COUNT_RESULT_VERSION", 1000):
            assert verify()["raw_counts"] == "Available" and lookup.call_count == 6


def test_overlap_tracks_each_screening_batch_and_manual_changes_without_fetching_exclusions():
    ids = ["GSE1", "GSE2", "GSE3", "GSE4"]
    state = {"rows": {}, "metadata": {}}
    classifier = Mock(model="test", provenance=[])
    decisions = {"GSE1": "include", "GSE2": "exclude", "GSE3": "uncertain", "GSE4": "include"}
    classifier.classify_relevance.side_effect = lambda study, samples, **kw: {
        "decision": decisions[study["gse"]],
        "reason": "fixture",
    }

    def batch(selected):
        screening.screen(
            selected,
            classifier,
            state,
            geo=geo,
            relevance=ui.relevance,
            discovery=search,
            discovery_geo_records=None,
            completed_studies=workflow.completed_studies,
            screen_raw_counts=lambda *a, **kw: CountEvidence(
                gse=a[0], unit="integer", status="present", source="submitter_supplementary"
            ).as_row(),
            report=Mock(),
            refresh=cache.refresh_overlap,
        )

    with (
        patch.object(geo, "search_accessions", return_value=iter(ids)),
        patch.object(ui, "discovery_geo_records", side_effect=records),
        patch.object(
            ui.relevance, "candidate_study_and_samples", side_effect=lambda g, s, r: ({"gse": g}, [])
        ),
        patch.object(sra, "lookup_runinfo", side_effect=runinfo) as lookup,
        patch.object(catalog, "read_overlap_catalog", return_value={}) as atlas,
    ):
        search = ui.discover_candidates("q", limit=4, run_options={})
        search["frozen"] = True  # The CLI also screens a retained discovery checkpoint.
        batch(["GSE2", "GSE3"])
        assert not lookup.called and not atlas.called
        batch(["GSE1"])
        assert search["overlap_candidates"] == ["GSE1"]
        batch(["GSE4"])
        assert search["read_overlap"]["candidate_verified"] == 2
        assert len(search["read_overlap"]["pairs"]) == 1
        state["manual_decisions"]["GSE3"] = "include"
        assert workflow.plan_overlap(search, state) and runs.overlap_pending(search)
        assert "read_overlap" not in search
        cache.refresh_overlap(search, Mock())
        assert search["read_overlap"]["candidate_verified"] == 3
        del state["manual_decisions"]["GSE3"]
        assert workflow.plan_overlap(search, state)
        cache.refresh_overlap(search, Mock())
        assert search["overlap_candidates"] == ["GSE1", "GSE4"]
        assert [set(c.args[0]) for c in lookup.call_args_list] == [{"SRX1"}, {"SRX4"}, {"SRX3"}]
        assert "sra" not in search["metadata"]["GSE2"]["records"]["GSM2"]
        restored, _ = runs.replay(runs.save(search, state))
        assert restored["read_overlap"]["candidate_verified"] == 2


def test_deferred_overlap_tracks_only_inclusions_and_invalidates_on_change():
    state = {"rows": {"GSE1": {"decision": "include"}, "GSE2": {"decision": "exclude"}}}
    with (
        patch.object(geo, "search_accessions", return_value=iter(["GSE1", "GSE2"])),
        patch.object(ui, "discovery_geo_records", side_effect=records),
        patch.object(sra, "lookup_runinfo", side_effect=runinfo) as lookup,
        patch.object(catalog, "read_overlap_catalog", return_value={}),
    ):
        search = ui.discover_candidates("q", limit=2, defer_overlap=True)
        assert not workflow.plan_overlap(search, state)
        assert runs.overlap_pending(search)
        assert search["overlap_candidates"] == ["GSE1"]
        lookup.assert_not_called()
        finish(search, state)
        assert not runs.overlap_pending(search)
        assert [set(c.args[0]) for c in lookup.call_args_list] == [{"SRX1"}]
        state["rows"]["GSE2"]["decision"] = "include"
        assert not workflow.plan_overlap(search, state)
        assert runs.overlap_pending(search) and "read_overlap" not in search
        finish(search, state)
        assert [set(c.args[0]) for c in lookup.call_args_list] == [{"SRX1"}, {"SRX2"}]
        state["rows"]["GSE1"]["decision"] = state["rows"]["GSE2"]["decision"] = "exclude"
        assert not workflow.plan_overlap(search, state)
        assert search["overlap_status"] == "not_required"
        assert not runs.overlap_pending(search)


def test_cache_identity_includes_model_and_retained_input_but_ignores_sra():
    class Reviewer:
        model = "v1"

        def review(self):
            pass

    reviewer = Reviewer()
    series, samples = records("GSE1", None)

    def verify():
        return ui.screen_raw_counts(
            "GSE1", Mock(), series=series, records=samples, review_preview=reviewer.review
        )

    with patch.object(
        checker, "check_rna_seq", return_value={"has_rna_seq_counts": True, "source": "ncbi_generated"}
    ) as lookup:
        first = verify()
        samples["GSM1"]["sra"] = {"status": "unverified"}
        assert verify() == first and lookup.call_count == 1
        reviewer.model = "v2"
        verify()
        assert lookup.call_count == 2
        samples["GSM1"]["characteristics_ch1"] = ["new evidence"]
        verify()
        assert lookup.call_count == 3


def test_session_count_cache_ignores_disk_and_cannot_write_even_on_an_empty_cache():
    series, samples = records("GSE1", None)

    def verify():
        return ui.screen_raw_counts("GSE1", Mock(), series=series, records=samples)

    with patch.object(
        checker, "check_rna_seq", return_value={"has_rna_seq_counts": True, "source": "ncbi_generated"}
    ) as lookup:
        with execution.session_storage({}):
            first = verify()
            assert verify() == first and lookup.call_count == 1
            assert not checker.COUNT_CACHE_DIR.exists()
        assert verify() == first and lookup.call_count == 2
        path = checker.COUNT_CACHE_DIR / "GSE1.json"
        timestamp = path.stat().st_mtime_ns
        with execution.session_storage({}):
            assert verify() == first and lookup.call_count == 3
        assert path.stat().st_mtime_ns == timestamp


@pytest.mark.parametrize("background", [False, True])
def test_screen_wait_includes_overlap_and_chart_and_freezes_on_rerun(background, monkeypatch):
    now = 100.0
    sequence = []
    classifier = Mock(model="offline", provenance=[])
    chart, download = ui.st.altair_chart, runs.download_bytes

    def factory():
        nonlocal now
        now += 0.4
        return classifier

    def classify(*args, **kwargs):
        nonlocal now
        execution.add_metric("model_calls")
        execution.add_metric("model_wait", 0.75)
        execution.add_metric("model_response", 32.15)
        execution.add_metric("input_tokens", 512)
        execution.add_metric("output_tokens", 8)
        now += 32.9
        return {"decision": "include", "reason": "CRC"}

    def overlap(links, pace):
        nonlocal now
        now += 8.0
        sequence.append("overlap")
        return runinfo(links, pace)

    def enqueue(*args, **kwargs):
        nonlocal now
        now += 0.2
        sequence.append("chart")
        return chart(*args, **kwargs)

    def archive(*args):
        if args[1].get("rows"):
            sequence.append("checkpoint")
        return download(*args)

    classifier.classify_relevance.side_effect = classify
    monkeypatch.setattr(screening, "perf_counter", lambda: now)
    monkeypatch.setattr(ui, "perf_counter", lambda: now)
    monkeypatch.setattr(geo, "search_accessions", lambda q: iter(["GSE1"]))
    monkeypatch.setattr(ui, "discovery_geo_records", records)
    monkeypatch.setattr(ui.relevance.OpenAICRCRelevanceClassifier, "from_env", factory)
    monkeypatch.setattr(ui.relevance, "candidate_study_and_samples", lambda *a, **kw: ({"gse": "GSE1"}, []))
    monkeypatch.setattr(sra, "lookup_runinfo", overlap)
    monkeypatch.setattr(catalog, "read_overlap_catalog", lambda **kw: {})
    monkeypatch.setattr(ui.st, "altair_chart", enqueue)
    annotation = Mock(
        provenance=[], **{"classify_with_samples.side_effect": ValueError("No annotation fixture")}
    )
    monkeypatch.setattr(geo, "make_condition_classifier", lambda mode: annotation)
    monkeypatch.setattr(catalog, "preview_inputs", lambda *args: (set(), {}))
    downloads = Mock(wraps=ui.st.download_button)
    monkeypatch.setattr(ui.st, "download_button", downloads)
    monkeypatch.setattr(runs, "download_bytes", archive)
    test = AppTest.from_file(str(runs.ROOT / "app.py"), default_timeout=15).run()
    test.checkbox(key="search_defer_overlap").uncheck()
    test.button(key="run_search").click().run()
    test.checkbox(key=ui.CHECK_COUNTS_KEY).uncheck().run()
    test.checkbox(key="search_background").set_value(background).run()
    test.button(key="check_crc_relevance").click().run()
    test.switch_page("app/screening_results.py")
    while ui.jobs.JOB in test.session_state:
        test.session_state[ui.jobs.JOB].future.result(timeout=6)
        test.run()
    assert not test.exception and not test.error
    assert sequence[:3] == ["overlap", "chart", "checkpoint"]
    _, saved = runs.replay(test.session_state["checkpoint_bytes"])
    assert "_outcomes_requested_at" not in saved
    timing = saved["screen_timing"]
    assert timing["eligibility_elapsed"] == pytest.approx(32.9)
    assert timing["overlap_elapsed"] == pytest.approx(8)
    assert timing["elapsed"] == pytest.approx(40.9)
    assert timing["outcomes_elapsed"] == pytest.approx(41.5)
    assert timing["stages"]["model_calls"] == 1
    assert not any("API (s)" in df.value.columns for df in test.dataframe)
    test.session_state["screen_time_details"] = True
    test.run()
    assert any("Waiting for a slot 0.75 s" in c.value and "512 input tokens" in c.value for c in test.caption)
    usage = next(df.value for df in test.dataframe if "API (s)" in df.value.columns)
    assert usage.loc["GSE1", "API (s)"] == 32.15
    assert usage.loc["GSE1", "Retries"] == 0
    review = next(
        call.kwargs["data"]
        for call in downloads.call_args_list
        if call.kwargs.get("file_name") == "geo_crc_relevance_review.csv"
    )
    row = next(DictReader(StringIO(review)))
    assert row["counts_seconds"] == "" and row["check_raw_counts"] == "False"
    assert row["model_wait_seconds"] == "0.75" and row["model_response_seconds"] == "32.15"
    assert row["input_tokens"] == "512" and row["transport_retries"] == "0"
    assert any("**Screening time** · 41.5 s" in m.value for m in test.markdown)
    assert any("Read overlap 8.0 s" in c.value for c in test.caption)
    now += 100
    selection = {"selection": {ui.SELECTION_NAME: [{"outcome": "Accepted"}]}}
    with patch.object(ui.st, "altair_chart", return_value=selection):
        test.toggle(key="show_crc_screening_rationale").set_value(True).run()
        assert test.button(key="clear_screening_outcome").label == "Show all studies"
    assert any("**Screening time** · 41.5 s" in m.value for m in test.markdown)
    assert sequence.count("checkpoint") == 2  # Screening and annotation, once each.
    annotation.classify_with_samples.assert_called_once()
    classifier.classify_relevance.assert_called_once()


@pytest.mark.parametrize("check_counts", [True, False])
def test_streamlit_background_screen_and_draft_wait_for_overlap(check_counts):
    classifier = Mock(model="fixture", provenance=[])
    classifier.classify_relevance.return_value = {"decision": "include", "reason": "CRC"}
    annotation = Mock(provenance=[])
    from tests import mock_assignments

    annotation.classify_with_samples.return_value = (
        {
            **mock_assignments("GSM1"),
            "condition_status": "resolved",
            "n_of_conditions": 1,
            "conditions": '["Tumor"]',
        },
        {"GSM1": "Tumor"},
    )
    data = ({"gse": "GSE1", "sample_count": 1, "contain_cell_lines": False}, [{"gsm": "GSM1"}])
    with (
        patch.object(geo, "search_accessions", return_value=iter(["GSE1"])),
        patch.object(ui, "discovery_geo_records", side_effect=records),
        patch.object(ui.relevance, "candidate_study_and_samples", return_value=data),
        patch.object(ui.relevance.OpenAICRCRelevanceClassifier, "from_env", return_value=classifier),
        patch.object(
            checker, "check_rna_seq", return_value={"has_rna_seq_counts": True, "source": "ncbi_generated"}
        ),
        patch.object(geo, "make_condition_classifier", return_value=annotation),
        patch.object(catalog, "preview_inputs", return_value=(set(), {})),
        patch.object(sra, "lookup_runinfo", side_effect=runinfo),
        patch.object(catalog, "read_overlap_catalog", return_value={}),
    ):
        test = AppTest.from_file(str(runs.ROOT / "app.py"), default_timeout=15).run()
        assert test.checkbox(key="search_defer_overlap").value
        test.button(key="run_search").click().run()
        test.checkbox(key=ui.CHECK_COUNTS_KEY).set_value(check_counts).run()
        test.checkbox(key="search_background").check().run()
        for key in ("check_crc_relevance", "finish_retrieval"):
            test.button(key=key).click().run()
            assert not test.exception
            test.switch_page("app/screening_results.py")
            while ui.jobs.JOB in test.session_state:
                test.session_state[ui.jobs.JOB].future.result(timeout=6)
                test.run()
            assert not test.exception and not test.error
            assert not runs.RUNS.exists() and not checker.COUNT_CACHE_DIR.exists()
            search, state = runs.replay(test.session_state["checkpoint_bytes"])
            assert state["check_raw_counts"] is check_counts
            assert "overlap_elapsed" not in state["screen_timing"]
            assert state["screen_timing"]["outcomes_elapsed"] >= state["screen_timing"]["elapsed"]
            assert test.session_state["saved_workspace_inputs"][ui.CHECK_COUNTS_KEY] is check_counts
            status, files = runs.results(search, state)
            assert state["rows"]["GSE1"]["decision"] == "include"
            if key == "check_crc_relevance":
                assert status == "partial"
                assert search["overlap_scope"] == "eligible"
                assert search["overlap_candidates"] == ["GSE1"]
                assert search["overlap_status"] == "pending"
                assert "read_overlap" not in search
                assert len(state["review_attempts"]) == 1
                assert state["review_attempts"][0]["status"] == "Complete"
                assert len(state["catalog_preview"]["studies"]) == 1
                assert b"GSE1" not in files["results/studies.csv"]
        assert status == "complete"
        assert b"GSE1" in files["results/studies.csv"]
        assert len(state["review_attempts"]) == 1
        classifier.classify_relevance.assert_called_once()
        annotation.classify_with_samples.assert_called_once()


@pytest.mark.parametrize("background", [False, True])
def test_auto_review_overlaps_screening_without_duplicate_calls(background, monkeypatch):
    from tests import mock_assignments

    first_annotation = Event()
    model = Mock(model="fixture", provenance=[])
    review = Mock(model="fixture", provenance=[])

    def classify(study, samples, **options):
        if study["gse"] == "GSE1":
            assert first_annotation.wait(5), "Screening blocked the review pool"
        choice = {"GSE3": "exclude", "GSE4": "uncertain"}.get(study["gse"], "include")
        return {"decision": choice, "reason": "fixture"}

    def annotate(study, samples):
        assert execution.session_cache.get() is not None
        gsm = samples[0]["gsm"]
        review.provenance.append({"gse": study["gse"], "cache": False})
        if study["gse"] == "GSE2":
            first_annotation.set()
        return {
            **mock_assignments(gsm),
            "condition_status": "resolved",
            "n_of_conditions": 1,
            "conditions": '["Tumor"]',
        }, {gsm: "Tumor"}

    model.classify_relevance.side_effect = classify
    review.classify_with_samples.side_effect = annotate
    monkeypatch.setattr(geo, "fetch_series_and_samples", records)
    monkeypatch.setattr(
        ui.relevance,
        "candidate_study_and_samples",
        lambda gse, *args, **kw: ({"gse": gse, "sample_count": 1}, []),
    )
    monkeypatch.setattr(ui.relevance.OpenAICRCRelevanceClassifier, "from_env", lambda: model)
    monkeypatch.setattr(geo, "make_condition_classifier", lambda mode: review)
    test = AppTest.from_file(str(runs.ROOT / "app.py"), default_timeout=15).run()
    test.radio(key="study_source").set_value("list").run()
    test.text_area(key="audit_gse_input").set_value("GSE1 GSE2 GSE3 GSE4").run()
    test.checkbox(key="search_background").set_value(background).run()
    test.button(key="load_audit").click().run()
    test.checkbox(key=ui.AUTO_REVIEW_KEY).check().run()
    option = next(c for c in test.checkbox if c.label == "Parallel Luna design check")
    assert not option.value
    if background:
        option.check().run()
    test.button(key="check_crc_relevance").click().run()
    test.switch_page("app/screening_results.py")
    while ui.jobs.JOB in test.session_state:
        test.session_state[ui.jobs.JOB].future.result(timeout=8)
        test.run()
    assert not test.exception and not test.error
    _, state = runs.replay(test.session_state["checkpoint_bytes"])
    assert "_pending_review" not in state
    assert [r["gse"] for r in state["catalog_preview"]["studies"]] == ["GSE1", "GSE2"]
    assert state["review_attempts"][0]["calls"] == 2
    assert state["review_attempts"][0]["workers"] == ui.RELEVANCE_WORKERS
    assert state["review_attempts"][0]["model_limit"] == execution.MODEL_LIMIT
    assert state["catalog_preview"]["timings"]["early_start"] > 0
    assert state["catalog_preview"]["parallel_design"] is background
    elapsed = state["catalog_preview"]["timings"]["screen_to_tables"]
    assert elapsed >= state["screen_timing"]["outcomes_elapsed"]
    assert elapsed >= state["catalog_preview"]["timings"]["elapsed"]
    assert any(f"Screening and review · {elapsed:.1f} s total" in c.value for c in test.caption)
    assert [c.args[0]["gse"] for c in review.classify_with_samples.call_args_list] == ["GSE2", "GSE1"]
    test.run()
    assert review.classify_with_samples.call_count == 2


def test_cancel_stops_queued_annotations_and_retains_already_billed_calls(monkeypatch):
    cancel, started, release = Event(), Event(), Event()
    review = Mock(model="fixture", provenance=[])

    def annotate(study, samples):
        review.provenance.append({"gse": study["gse"], "cache": False})
        started.set()
        assert release.wait(5)
        raise ValueError("Fixture error")

    review.classify_with_samples.side_effect = annotate
    monkeypatch.setattr(geo, "make_condition_classifier", lambda mode: review)
    state = {"batches": [{"interrupted": False}]}
    with screening.automatic_review(
        state, enabled=True, geo=geo, catalog=catalog, cancel=cancel, workers=1, requested_at=0
    ) as submit:
        for gse in ["GSE1", "GSE2"]:
            submit(gse, {"study": {"gse": gse}, "records": {}})
        assert started.wait(5)
        cancel.set()
        release.set()
    assert "_pending_review" not in state
    assert state["models"] == [{"gse": "GSE1", "cache": False}]
    review.classify_with_samples.assert_called_once()


def test_cancelled_screen_does_not_start_review_even_if_last_request_completes():
    waiting, release = Event(), Event()

    def classify(*args, **kwargs):
        waiting.set()
        assert release.wait(10)
        return {"decision": "include", "reason": "CRC"}

    model = Mock(model="offline", provenance=[])
    model.classify_relevance.side_effect = classify
    with (
        patch.object(geo, "search_accessions", return_value=iter(["GSE1"])),
        patch.object(ui, "discovery_geo_records", side_effect=records),
        patch.object(ui.relevance, "candidate_study_and_samples", return_value=({"gse": "GSE1"}, [])),
        patch.object(ui.relevance.OpenAICRCRelevanceClassifier, "from_env", return_value=model),
        patch.object(geo, "make_condition_classifier") as review,
    ):
        test = AppTest.from_file(str(runs.ROOT / "app.py"), default_timeout=15).run()
        test.button(key="run_search").click().run()
        test.checkbox(key=ui.CHECK_COUNTS_KEY).uncheck().run()
        test.checkbox(key="search_background").check().run()
        try:
            test.button(key="check_crc_relevance").click().run()
            job = test.session_state[ui.jobs.JOB]
            assert waiting.wait(5)
            test.switch_page("app/screening_results.py")
            test.button(key="cancel_job").click().run()
            assert job.cancel.is_set()
        finally:
            release.set()
        job.future.result(timeout=5)
        test.run()
        assert not test.exception
        review.assert_not_called()
        _, saved = runs.replay(test.session_state["checkpoint_bytes"])
        assert saved["rows"]["GSE1"]["decision"] == "include"
        assert saved["batches"][-1]["interrupted"]
        assert not test.button(key="prepare_catalog_preview").disabled


def test_explicit_list_validation_and_preservation():
    assert workflow.study_accessions(
        "gse11, GSE1;\nGSE11 https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2"
    ) == ["GSE11", "GSE1", "GSE2"]
    for value in ("", "GSE1 GSM2", "GSE0", "GSE3, https://example.org/?acc=GSE1", "GSE2 OR GSE3"):
        with pytest.raises(ValueError):
            workflow.study_accessions(value)
    with (
        patch.object(geo, "fetch_series_and_samples") as fetch,
        patch.object(ui.relevance.OpenAICRCRelevanceClassifier, "from_env") as create,
    ):
        test = AppTest.from_file(str(runs.ROOT / "app.py"), default_timeout=20).run()
        test.radio(key="study_source").set_value("list").run()
        test.text_area(key="audit_gse_input").set_value("GSE3, GSE4 GSE3").run()
        test.button(key="load_audit").click().run()
        assert not test.exception
        assert test.session_state[ui.DISCOVERY_RESULT_KEY]["candidates"] == ["GSE3", "GSE4"]
        test.text_area(key="audit_gse_input").set_value("GSE4, GSM9").run()
        assert "check_crc_relevance" not in [b.key for b in test.button]
        test.button(key="load_audit").click().run()
        assert "Item 2" in test.error[0].value
        assert test.session_state[ui.DISCOVERY_RESULT_KEY]["candidates"] == ["GSE3", "GSE4"]
        fetch.assert_not_called()
        create.assert_not_called()


@pytest.mark.parametrize("source", ["atlas", "list"])
@pytest.mark.parametrize("counts,auto", [(False, False), (True, False), (False, True), (True, True)])
def test_read_only_audit_modes(source, counts, auto):
    from tests import mock_assignments

    def fetch(gse, pace):
        return (
            f"^SERIES = {gse}\n!Series_sample_id = GSM1\n"
            "!Series_type = Expression profiling by high throughput sequencing",
            {"GSM1": {"title": ["Tumor"]}},
        )

    classifier = Mock(model="offline", provenance=[])
    classifier.classify_relevance.return_value = {"decision": "include", "reason": "CRC"}
    annotation = Mock(provenance=[])
    annotation.classify_with_samples.return_value = (
        {
            **mock_assignments("GSM1"),
            "condition_status": "resolved",
            "n_of_conditions": 1,
            "conditions": '["Tumor"]',
        },
        {"GSM1": "Tumor"},
    )
    with (
        patch.object(catalog, "saved_studies", return_value={"GSE20", "GSE1"}) as saved,
        patch.object(
            catalog, "preview_inputs", side_effect=AssertionError("Audit must not merge Atlas rows")
        ),
        patch.object(geo, "search_accessions", side_effect=AssertionError("Unexpected keyword search")),
        patch.object(geo, "fetch_series_and_samples", side_effect=fetch) as metadata,
        patch.object(ui.relevance.OpenAICRCRelevanceClassifier, "from_env", return_value=classifier),
        patch.object(geo, "make_condition_classifier", return_value=annotation) as create,
        patch.object(
            checker, "check_rna_seq", return_value={"has_rna_seq_counts": True, "source": "ncbi_generated"}
        ) as check,
        patch.object(cache, "refresh_overlap", side_effect=AssertionError("Unexpected self-comparison")),
    ):
        test = AppTest.from_file(str(runs.ROOT / "app.py"), default_timeout=20).run()
        test.radio(key="study_source").set_value(source).run()
        if source == "list":
            test.text_area(key="audit_gse_input").set_value("GSE1, gse1 GSE20").run()
        test.button(key="load_audit").click().run()
        assert not test.exception and not test.error
        assert saved.call_count == int(source == "atlas")
        assert test.number_input(key=ui.RELEVANCE_LIMIT_KEY).value == 2
        assert not {"Read overlap", "Run record and reviewer"} & {e.label for e in test.expander}
        assert "reviewer" not in [field.key for field in test.text_input]
        assert "Download private checkpoint" not in [b.label for b in test.get("download_button")]
        assert not test.checkbox(key=ui.CHECK_COUNTS_KEY).value
        assert not test.checkbox(key=ui.AUTO_REVIEW_KEY).value
        test.number_input(key=ui.RELEVANCE_LIMIT_KEY).set_value(1)
        test.checkbox(key=ui.CHECK_COUNTS_KEY).set_value(counts)
        test.checkbox(key=ui.AUTO_REVIEW_KEY).set_value(auto).run()
        metadata.assert_not_called()
        create.assert_not_called()
        assert test.button(key="check_crc_relevance").label == (
            "Screen & prepare review tables" if auto else "Screen studies"
        )
        test.button(key="check_crc_relevance").click().run()
        assert not test.exception and not test.error
        test.switch_page("app/screening_results.py").run()
        assert "Run record and reviewer" in [e.label for e in test.expander]
        assert test.text_input(key="reviewer").label == "Reviewer ID (optional)"
        assert "Download private checkpoint" in [b.label for b in test.get("download_button")]
        assert create.call_count == int(auto)
        assert check.call_count == int(counts)
        assert metadata.call_count == 1
        assert classifier.classify_relevance.call_args.kwargs == {"check_raw_counts": counts}
        search, state = runs.replay(test.session_state["checkpoint_bytes"])
        assert search["audit_source"] == source and search["candidates"] == ["GSE1", "GSE20"]
        assert list(state["rows"]) == ["GSE1"] and state["rows"]["GSE1"]["decision"] == "include"
        assert state["batches"][-1]["auto_review"] == auto
        assert ("catalog_preview" in state) == auto
        if not auto:
            test.button(key="prepare_catalog_preview").click().run()
        assert not test.exception and not test.error
        assert test.session_state[ui.RELEVANCE_RESULT_KEY]["catalog_preview"]["samples"][0]["gsm"] == "GSM1"
        test.switch_page("app.py").run()
        assert test.radio(key="study_source").value == source
        assert test.checkbox(key=ui.AUTO_REVIEW_KEY).value == auto
        assert test.checkbox(key=ui.CHECK_COUNTS_KEY).value == counts
        assert not test.button(key="check_crc_relevance").disabled
        test.switch_page("app/screening_results.py").run()
        assert not test.exception and not test.error
        assert "Review tables" in [tab.label for tab in test.tabs]
        retained = test.session_state[ui.RELEVANCE_RESULT_KEY]
        assert list(retained["rows"]) == ["GSE1"]
        assert retained["catalog_preview"]["samples"][0]["gsm"] == "GSM1"
        classifier.classify_relevance.assert_called_once()
        annotation.classify_with_samples.assert_called_once()


def test_screen_only_background_retry_never_triggers_review():
    classifier = Mock(model="fixture", provenance=[])
    classifier.classify_relevance.return_value = {"decision": "include", "reason": "CRC"}
    series = "^SERIES = GSE1\n!Series_sample_id = GSM1\n!Series_type = Expression profiling by array"
    samples = {"GSM1": {"title": ["Tumor"]}}
    with (
        patch.object(geo, "fetch_series_and_samples", side_effect=[(series, {}), (series, samples)]),
        patch.object(ui.relevance.OpenAICRCRelevanceClassifier, "from_env", return_value=classifier),
        patch.object(geo, "make_condition_classifier") as annotate,
        patch.object(checker, "check_rna_seq") as check,
    ):
        test = AppTest.from_file(str(runs.ROOT / "app.py"), default_timeout=20).run()
        test.radio(key="study_source").set_value("list").run()
        test.text_area(key="audit_gse_input").set_value("GSE1").run()
        test.checkbox(key="search_background").check().run()
        test.button(key="load_audit").click().run()
        for action, expected in (("check_crc_relevance", "unverified"), ("retry_unverified", "include")):
            test.button(key=action).click().run()
            test.switch_page("app/screening_results.py")
            while ui.jobs.JOB in test.session_state:
                test.session_state[ui.jobs.JOB].future.result(timeout=6)
                test.run()
            assert not test.exception and not test.error
            search, state = runs.replay(test.session_state["checkpoint_bytes"])
            assert state["rows"]["GSE1"]["decision"] == expected
            assert not state["batches"][-1]["auto_review"]
        assert runs.results(search, state)[0] == "complete"
        test.switch_page("app.py").run()
        test.checkbox(key=ui.CHECK_COUNTS_KEY).check().run()
        test.button(key="check_crc_relevance").click().run()
        test.switch_page("app/screening_results.py")
        while ui.jobs.JOB in test.session_state:
            test.session_state[ui.jobs.JOB].future.result(timeout=6)
            test.run()
        assert not test.exception and not test.error
        row = test.session_state[ui.RELEVANCE_RESULT_KEY]["rows"]["GSE1"]
        assert row["decision"] == "unverified" and "expression assay" in row["reason"]
        classifier.classify_relevance.assert_called_once()
        annotate.assert_not_called()
        check.assert_not_called()


def test_streamlit_background_discovery_cancel_and_continue(monkeypatch):
    waiting, release = Event(), Event()

    def fetch(gse, pace):
        waiting.set()
        assert release.wait(10)
        return records(gse, pace)

    monkeypatch.setattr(ui, "RELEVANCE_WORKERS", 1)
    with (
        patch.object(geo, "search_accessions", side_effect=lambda q: iter(["GSE1", "GSE2"])),
        patch.object(ui, "discovery_geo_records", side_effect=fetch),
        patch.object(sra, "lookup_runinfo", side_effect=runinfo) as lookup,
        patch.object(catalog, "read_overlap_catalog", return_value={}),
    ):
        test = AppTest.from_file(str(runs.ROOT / "app.py"), default_timeout=15).run()
        test.checkbox(key="search_background").check()
        test.checkbox(key="search_defer_overlap").check()
        test.number_input(key="search_limit").set_value(2)
        try:
            test.button(key="run_search").click().run()
            assert not test.exception
            job = test.session_state[ui.jobs.JOB]
            assert waiting.wait(4)
            test.button(key="cancel_job").click().run()
            assert job.cancel.is_set()
        finally:
            release.set()
        job.future.result(timeout=5)
        test.run()
        assert not test.exception
        assert test.session_state[ui.DISCOVERY_RESULT_KEY]["pending_stage"] == "metadata"
        assert test.button(key="finish_retrieval").label == "Continue discovery"
        assert not {"Read overlap", "Run record and reviewer"} & {e.label for e in test.expander}
        assert test.number_input(key="search_limit").value == 2
        test.checkbox(key="search_background").uncheck().run()
        test.button(key="finish_retrieval").click().run()
        assert not test.exception
        assert test.session_state[ui.DISCOVERY_RESULT_KEY]["overlap_status"] == "pending"
        lookup.assert_not_called()
        assert "finish_retrieval" not in [b.key for b in test.button]
        test.switch_page("app/screening_results.py").run()
        test.button(key="finish_retrieval").click().run()
        assert not test.exception
        assert test.session_state[ui.DISCOVERY_RESULT_KEY]["overlap_status"] == "ready"
        assert (
            runs.replay(test.session_state["checkpoint_bytes"])[0]["read_overlap"]["candidate_verified"] == 2
        )
        assert not runs.RUNS.exists()
