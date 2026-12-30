"""Synthetic, deterministic contract checks. Never contact a hosted service."""

import csv
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock, patch
import zipfile

import httpx
from app import main as app
from tests import mock_assignments
from scripts import import_atlas_catalog as importer
from siftgeo import catalog, cli, consistency, matrix, runs, screening, validation, workflow
from siftgeo.clients import EntrezClient, OpenAIClient
from siftgeo.policy import CountEvidence

geo = app.geo


class RunContracts(unittest.TestCase):
    def setUp(self):
        self.folder = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.enterContext(patch.object(runs, "RUNS", self.folder))
        self.enterContext(patch.object(app.supp_file_checker, "COUNT_CACHE_DIR", self.folder / "counts"))
        self.enterContext(patch.object(app, "st", Mock(session_state={})))
        self.enterContext(patch.object(app.supabase_catalog, "preview_inputs", return_value=(set(), {})))
        self.records = {g: {"GSM20": {"title": ["Public specimen"]}} for g in ("GSE1", "GSE2", "GSE3")}
        self.metadata = {
            g: {
                "series": g,
                "records": r,
                "study": {"gse": g, "sample_count": 1, "contain_cell_lines": False},
            }
            for g, r in self.records.items()
        }
        self.discovery = {
            "query": "test",
            "candidates": list(self.records),
            "metadata": self.metadata,
            "visited": [(g, "candidate") for g in self.records],
            "library_strategies": (),
            "library_sources": (),
            "limit": 3,
            "saved": [],
        }
        runs.begin(self.discovery)
        self.classifier = Mock()

        def annotation(study, samples):
            if study["gse"] == "GSE1":
                return {
                    **mock_assignments("GSM20"),
                    "condition_status": "review",
                    "conditions": "",
                    "n_of_conditions": None,
                }, {}
            return {
                **mock_assignments("GSM20"),
                "condition_status": "resolved",
                "conditions": '["Control"]',
                "n_of_conditions": 1,
            }, {"GSM20": "Control"}

        self.classifier.classify_with_samples.side_effect = annotation

    def _annotation_archive(
        self,
        category="Genetics",
        labels=("MOCK", "KO"),
        intervention=None,
        swap_specimens=False,
        limitation="",
    ):
        gse = "GSE2"
        self.records[gse]["GSM21"] = {"title": ["Another specimen"]}
        self.metadata[gse]["study"]["sample_count"] = 2
        state = {
            "rows": {
                g: dict(gse=g, decision="include" if g == gse else "exclude", reason="Screened")
                for g in self.records
            },
            "metadata": self.metadata,
        }
        mapping = dict(zip(self.records[gse], labels))
        answers = mock_assignments(*mapping)
        profiles = answers["specimens_by_gsm"]
        profiles["GSM20"].update(
            specimen_type="Tissue", anatomical_site="Colon", experimental_model="Direct specimen"
        )
        profiles["GSM21"].update(
            specimen_type="Liquid biopsy", anatomical_site="Blood", experimental_model="Direct specimen"
        )
        if swap_specimens:
            profiles["GSM20"], profiles["GSM21"] = profiles["GSM21"], profiles["GSM20"]
        if intervention:
            gsm, kind, method, target = intervention
            answers["interventions_by_gsm"][gsm].update(
                intervention_type=kind, intervention_method=method, intervention_target=target
            )
        classifier = Mock()
        classifier.classify_with_samples.return_value = (
            {
                "study_category": category,
                "annotation_evidence": [
                    {
                        "annotation": "study_category",
                        "value": {"label": category},
                        "assigned_gsms": [],
                        "citations": [
                            {
                                "source": "GEO sample",
                                "gsm": "GSM21",
                                "field": "title",
                                "quote": "Another specimen",
                            }
                        ],
                    }
                ],
                "condition_limitation": limitation,
                "factor_plan": [
                    dict(
                        name="Model",
                        experiment="Culture",
                        kind="model",
                        role="primary",
                        reason="Model comparison",
                        evidence=[],
                    )
                ],
                "technical_replicates": "",
                "biological_replicates": "",
                "replicate_details": {
                    "technical_replicates": None,
                    "biological_replicates": {
                        "present": "probable",
                        "evidence": [{"gsm": "GSM21", "field": "title", "quote": "Another specimen"}],
                    },
                },
                **answers,
                "condition_status": "resolved",
                "conditions": json.dumps(list(dict.fromkeys(labels))),
                "n_of_conditions": len(set(labels)),
            },
            mapping,
        )
        state["catalog_preview"] = app.prepare_catalog_preview((gse,), self.metadata, classifier)
        runs.begin(self.discovery)
        return runs.save(self.discovery, state)

    def test_review_uses_model_labels_and_never_falls_back_to_local_interventions(self):
        with patch.object(
            app.interventions, "sample_fields", side_effect=AssertionError("Local classification")
        ):
            path = self._annotation_archive(labels=("GENE1 KO", "Control"))
            _, replayed = runs.replay(path)
        preview = replayed["catalog_preview"]
        self.assertEqual(preview["studies"][0]["intervention_type"], "Unknown")
        self.assertNotIn("interventions_by_gsm", preview["studies"][0])
        self.classifier.classify_with_samples.side_effect = None
        self.classifier.classify_with_samples.return_value = (
            {"conditions": '["Control"]'},
            {"GSM20": "Control"},
        )
        draft = app.prepare_catalog_preview(("GSE3",), self.metadata, self.classifier)
        self.assertIn("GSE3", draft["annotation_errors"])
        self.assertFalse(draft["studies"])

    def test_review_interventions_replay_and_previous_catalog_export(self):
        path = self._annotation_archive(
            labels=("GENE1 KO", "Control"),
            intervention=("GSM20", "Gene perturbation", "Knockout", "GENE1"),
        )
        with zipfile.ZipFile(path) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["catalog_version"], 8)
        search, state = runs.replay(path, self.folder / "v3")
        with (self.folder / "v3/replicates.csv").open() as stream:
            flags = next(csv.DictReader(stream))
        self.assertEqual(flags["biological_replicates"], "Unknown")
        self.assertEqual(flags["technical_replicates"], "Unknown")
        self.assertEqual(json.loads(flags["evidence"])["biological_replicates"][0]["gsm"], "GSM21")
        with (self.folder / "v3/pooling.csv").open() as stream:
            evidence = next(csv.DictReader(stream))
        self.assertEqual(evidence["gse"], "GSE2")
        self.assertEqual(evidence["biological_pooling"], "Not reported")
        self.assertNotIn("biological_replicates", evidence)
        with (self.folder / "v3/studies.csv").open() as stream:
            study = next(csv.DictReader(stream))
        self.assertNotIn("pooling_details", study)
        self.assertNotIn("factor_plan", study)
        with (self.folder / "v3/factors.csv").open() as stream:
            plan = next(csv.DictReader(stream))
            self.assertEqual(plan["experiment"], "Culture")
            self.assertEqual((plan["gse"], plan["name"], plan["role"]), ("GSE2", "Model", "primary"))
        self.assertTrue(catalog.REPLICATE_FIELDS.issubset(study))
        self.assertEqual(study["biological_replicates"], "")
        self.assertNotIn("replicate_details", study)
        self.assertNotIn("annotation_evidence", study)
        self.assertNotIn("replicate_sources", state["catalog_preview"])
        evidence = json.loads((self.folder / "v3/annotation_evidence.json").read_bytes())
        self.assertEqual(
            evidence["GSE2"], state["catalog_preview"]["annotations"]["GSE2"]["annotation_evidence"]
        )
        self.assertEqual(evidence["GSE2"][0]["citations"][0]["quote"], "Another specimen")
        self.assertEqual(json.loads(study["samples_per_group"]), [1, 1])
        self.assertEqual(study["intervention_type"], "Gene perturbation")
        self.assertEqual(study["intervention_method"], "Knockout")
        self.assertEqual(study["treatment_status"], "not_reported")
        with (self.folder / "v3/studies_samples.csv").open() as stream:
            samples = {r["gsm"]: r for r in csv.DictReader(stream)}
        self.assertEqual(samples["GSM20"]["intervention_type"], "Gene perturbation")
        self.assertEqual(samples["GSM20"]["intervention_target"], "GENE1")
        self.assertEqual(samples["GSM21"]["intervention_target"], "")
        imported, _ = importer.load_catalog(self.folder / "v3/studies.csv")
        self.assertEqual(study["n_of_factors"], "1")
        self.assertEqual(json.loads(imported[0][importer.STUDY_FIELDS.index("samples_per_group")]), [1, 1])
        self.assertEqual(imported[0][importer.STUDY_FIELDS.index("n_of_factors")], "1")
        self.assertEqual(imported[0][importer.STUDY_FIELDS.index("intervention_target")], "GENE1")
        self.assertEqual(study["specimen_types"], "Tissue; Liquid biopsy")
        self.assertEqual(study["n_specimen_types"], "2")
        self.assertEqual(study["multiple_specimen_types"], "True")
        self.assertNotIn("specimens_by_gsm", study)
        self.assertEqual(samples["GSM21"]["anatomical_site"], "Blood")
        self.assertEqual(samples["GSM20"]["specimen_type"], "Tissue")
        preview = state["catalog_preview"]
        preview["annotations"]["GSE2"].pop("annotation_evidence")
        preview["annotations"]["GSE2"].pop("factor_plan")
        preview["catalog_version"] = 7
        preview.pop("replicate_version")
        for key in (*catalog.REPLICATE_FIELDS, "replicate_details"):
            preview["annotations"]["GSE2"].pop(key)
        v7 = runs.download_bytes(search, state)
        with zipfile.ZipFile(io.BytesIO(v7)) as archive:
            self.assertNotIn("results/annotation_evidence.json", archive.namelist())
            self.assertNotIn("results/factors.csv", archive.namelist())
            self.assertNotIn("results/replicates.csv", archive.namelist())
            self.assertNotIn(b"biological_replicates", archive.read("results/studies.csv"))
            self.assertIn(b"samples_per_group", archive.read("results/studies.csv"))
        runs.replay(v7, self.folder / "v7")
        importer.load_catalog(self.folder / "v7/studies.csv")
        preview.pop("catalog_version")
        preview["replicate_version"] = 2
        preview["replicate_sources"] = {"GSE2": {"excerpt": "Saved publication evidence"}}
        annotation = preview["annotations"]["GSE2"]
        annotation.pop("samples_per_group")
        annotation.pop("pooling_details")
        annotation.update(technical_replicates="", biological_replicates="T", replicate_details={})
        legacy = runs.download_bytes(search, state)
        with zipfile.ZipFile(io.BytesIO(legacy)) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["catalog_version"], 6)
            self.assertIn("results/replicates.csv", archive.namelist())
            self.assertNotIn(b"samples_per_group", archive.read("results/studies.csv"))
        _, old = runs.replay(legacy, self.folder / "v6")
        self.assertEqual(old["catalog_preview"]["replicate_sources"], preview["replicate_sources"])
        with (self.folder / "v6/replicates.csv").open() as stream:
            self.assertEqual(next(csv.DictReader(stream))["biological_replicates"], "Confirmed")
        self.assertEqual(old["catalog_preview"]["studies"][0]["biological_replicates"], "T")
        importer.load_catalog(self.folder / "v6/studies.csv")
        annotation.pop("n_of_factors")
        prior = runs.download_bytes(search, state)
        with zipfile.ZipFile(io.BytesIO(prior)) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["catalog_version"], 5)
        _, old = runs.replay(prior, self.folder / "v5")
        self.assertNotIn("n_of_factors", old["catalog_preview"]["studies"][0])
        importer.load_catalog(self.folder / "v5/studies.csv")
        state["catalog_preview"].pop("specimen_version")
        prior = runs.download_bytes(search, state)
        with zipfile.ZipFile(io.BytesIO(prior)) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["catalog_version"], 3)
        _, old = runs.replay(prior, self.folder / "previous")
        self.assertNotIn("specimen_type", old["catalog_preview"]["samples"][0])
        importer.load_catalog(self.folder / "previous/studies.csv")
        state["catalog_preview"].pop("intervention_version")
        older = runs.download_bytes(search, state)
        with zipfile.ZipFile(io.BytesIO(older)) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["catalog_version"], 2)
        _, previous = runs.replay(older, self.folder / "v2")
        self.assertNotIn("intervention_target", previous["catalog_preview"]["studies"][0])
        importer.load_catalog(self.folder / "v2/studies.csv")

    def test_previous_model_draft_replays_with_its_original_intervention_label(self):
        path = self._annotation_archive(labels=("Control", "GENE1 knockdown"))
        search, state = runs.replay(path)
        draft = state["catalog_preview"]
        draft["intervention_version"] = "llm-v1"
        draft["annotations"]["GSE2"]["interventions_by_gsm"]["GSM21"].update(
            intervention_type="Gene expression perturbation",
            intervention_method="Knockdown",
            intervention_target="GENE1",
        )
        draft.update(app.condition_review_tables(draft, state["metadata"], {}))
        _, restored = runs.replay(runs.download_bytes(search, state))
        self.assertEqual(
            restored["catalog_preview"]["studies"][0]["intervention_type"], "Gene expression perturbation"
        )

    def test_sorting_export_and_previous_intervention_policy_replay(self):
        path = self._annotation_archive(
            labels=("Unsorted control", "FACS-sorted for GFP"),
            intervention=("GSM21", "Cell sorting", "FACS", "GFP"),
        )
        search, state = runs.replay(path, self.folder / "sorted")
        draft = state["catalog_preview"]
        self.assertEqual(draft["studies"][0]["intervention_method"], "FACS")
        with (self.folder / "sorted/studies_samples.csv").open() as stream:
            targets = {r["gsm"]: r["intervention_target"] for r in csv.DictReader(stream)}
        self.assertEqual(targets, {"GSM20": "", "GSM21": "GFP"})
        draft["intervention_version"] = 1
        legacy = runs.download_bytes(search, state)
        _, previous = runs.replay(legacy, self.folder / "legacy")
        self.assertEqual(previous["catalog_preview"]["studies"][0]["intervention_type"], "Unknown")

    def test_annotation_timings_distinguish_cache_and_repairs_in_the_current_batch(self):
        self.classifier.provenance = [{"gse": "GSE2", "cache": False}]
        annotate = self.classifier.classify_with_samples.side_effect

        def record(study, samples):
            if study["gse"] == "GSE2":
                self.classifier.provenance.append({"cache": True, "input": {"gse": "GSE2"}})
            else:
                self.classifier.provenance.extend(
                    {"gse": "GSE3", "attempt": i, "cache": False} for i in (1, 2)
                )
            return annotate(study, samples)

        self.classifier.classify_with_samples.side_effect = record
        history = []
        draft = app.prepare_catalog_preview(("GSE2", "GSE3"), self.metadata, self.classifier, history=history)
        self.assertEqual(history[0]["source"], "Mixed")
        self.assertEqual(history[0]["elapsed"], draft["timings"]["elapsed"])
        self.assertEqual([history[0][k] for k in ("cached", "fresh", "calls", "repairs")], [1, 1, 2, 1])
        details = draft["timings"]["studies"]
        self.assertEqual(
            [(d["gse"], d["cached"], d["requests"]) for d in details], [("GSE2", True, 0), ("GSE3", False, 2)]
        )
        self.assertTrue(all(0 <= d["elapsed"] <= draft["timings"]["annotation"] for d in details))
        state = {
            "rows": {g: dict(gse=g, decision="exclude" if g == "GSE1" else "include") for g in self.records},
            "metadata": self.metadata,
            "catalog_preview": draft,
            "review_attempts": history,
        }
        _, restored = runs.replay(runs.save(self.discovery, state))
        self.assertEqual(restored["catalog_preview"]["timings"], draft["timings"])
        self.assertEqual(restored["review_attempts"], history)
        with (self.folder / "review_timings.csv").open(encoding="utf-8", newline="") as stream:
            self.assertEqual(len(list(csv.DictReader(stream))), 1)

    def test_failed_and_cancelled_preparations_keep_wall_time_without_replacing_the_last_draft(self):
        from threading import Event

        history = []
        self.classifier.provenance = []
        with patch.object(app.supabase_catalog, "preview_inputs", side_effect=OSError("Unavailable")):
            with self.assertRaisesRegex(OSError, "Unavailable"):
                app.prepare_catalog_preview(("GSE2",), self.metadata, self.classifier, history=history)
        self.assertEqual(history[0]["status"], "Failed")
        self.assertIsNotNone(history[0]["catalog"])
        self.assertIsNone(history[0]["annotation"])
        stop = Event()
        stop.set()
        result = screening.prepare_catalog_preview(
            ("GSE2",),
            self.metadata,
            self.classifier,
            geo=geo,
            catalog=app.supabase_catalog,
            atlas=app.AtlasRepository(app.supabase_catalog),
            report=lambda n: None,
            history=history,
            cancel=stop,
        )
        self.assertIsNone(result)
        self.assertEqual([item["status"] for item in history], ["Failed", "Cancelled"])
        self.assertTrue(all(item["elapsed"] >= 0 and item["calls"] == 0 for item in history))
        self.classifier.classify_with_samples.assert_not_called()

    def test_swapped_specimens_are_visible_even_when_study_summaries_match(self):
        report = consistency.compare_annotations(
            [self._annotation_archive(), self._annotation_archive(swap_specimens=True)]
        )
        self.assertEqual(report["runs"][0]["specimen_version"], 2)
        self.assertTrue(report["matching_tables"]["studies"])
        self.assertFalse(report["matching_tables"]["studies_samples"])
        changes = report["differences"][0]["specimen_changes"]
        self.assertEqual(changes["GSM20"]["specimen_type"], ["Tissue", "Liquid biopsy"])
        self.assertEqual(changes["GSM21"]["anatomical_site"], ["Blood", "Colon"])

    def test_previous_four_field_review_still_replays_and_imports(self):
        search, state = runs.replay(self._annotation_archive())
        preview = state["catalog_preview"]
        self.assertNotIn("cell_compartment", preview["samples"][0])
        self.assertNotIn("cell_compartments", preview["studies"][0])
        preview.pop("catalog_version")
        preview["specimen_version"] = 1
        preview["annotations"]["GSE2"].pop("n_of_factors")
        for sample in preview["annotations"]["GSE2"]["specimens_by_gsm"].values():
            sample["cell_compartment"] = "Bulk"
        old = runs.download_bytes(search, state)
        with zipfile.ZipFile(io.BytesIO(old)) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["catalog_version"], 4)
        _, restored = runs.replay(old, self.folder / "v4")
        self.assertEqual(restored["catalog_preview"]["studies"][0]["cell_compartments"], "Bulk")
        self.assertEqual(restored["catalog_preview"]["samples"][0]["cell_compartment"], "Bulk")
        importer.load_catalog(self.folder / "v4/studies.csv")

    def test_offline_comparison_reports_study_drift_separately_from_sample_assignments(self):
        baseline = self._annotation_archive()
        repeat = self._annotation_archive()
        drift = self._annotation_archive(category="Genetics and treatment")
        renamed = self._annotation_archive(labels=("MOCK", "Drug"))
        collapsed = self._annotation_archive(labels=("MOCK", "MOCK"))
        with patch("socket.socket.connect", side_effect=AssertionError("Network access")):
            identical = consistency.compare_annotations([baseline, repeat])
            self.assertTrue(all(identical["matching_tables"].values()))
            self.assertFalse(identical["differences"])
            self.assertTrue(identical["same_catalog_snapshot"])
            self.assertEqual(identical["runs"][0]["status"], "complete")
            _, files = runs.results(*runs.replay(baseline))
            self.assertNotIn(b"reported_label", files["results/conditions.csv"])
            note = "MOCK procedure unspecified in GEO."
            limited = self._annotation_archive(limitation=note)
            _, limited_files = runs.results(*runs.replay(limited))
            self.assertIn(b"reported_label", limited_files["results/conditions.csv"])
            self.assertIn(note.encode(), limited_files["results/conditions.csv"])
            report = consistency.compare_annotations([baseline, drift, renamed, collapsed])
        study, labels, groups = report["differences"]
        self.assertEqual(
            study["study_value_changes"], {"study_category": ["Genetics", "Genetics and treatment"]}
        )
        self.assertFalse(study["changed_sample_labels"])
        self.assertEqual(labels["sample_label_changes"], {"GSM21": ["KO", "Drug"]})
        self.assertFalse(labels["group_membership_changed"])
        self.assertTrue(groups["group_membership_changed"])

    def test_comparison_rejects_duplicate_checkpoints_and_changed_inputs(self):
        baseline = self._annotation_archive()
        with self.assertRaisesRegex(ValueError, "at least two"):
            consistency.compare_annotations([baseline])
        with self.assertRaisesRegex(ValueError, "distinct run ID"):
            consistency.compare_annotations([baseline, baseline])
        self.records["GSE2"]["GSM20"]["title"] = ["New sample data"]
        with self.assertRaisesRegex(ValueError, "Different studies or GEO metadata"):
            consistency.compare_annotations([baseline, self._annotation_archive()])

    def test_clarification_survives_other_decisions_restart_and_replay(self):
        state = {
            "rows": {g: dict(gse=g, decision="include", reason="Verified") for g in self.records},
            "metadata": self.metadata,
        }
        first = app.prepare_catalog_preview(("GSE1", "GSE2"), self.metadata, self.classifier)
        clarification = dict(status="clarified", source="Figure 2", conditions_by_gsm={"GSM20": "Tumor"})
        first.update(app.condition_review_tables(first, self.metadata, {"GSE1": clarification}))
        runs.record(state, "conditions", "GSE1", None, clarification, reviewer="reviewer01")
        state["rows"]["GSE2"].update(decision="uncertain", raw_counts="Available")
        state["manual_decisions"] = {"GSE2": "exclude"}
        runs.record(state, "eligibility", "GSE2", "uncertain", "exclude", reason="Ineligible design")
        second = app.prepare_catalog_preview(("GSE1", "GSE3"), self.metadata, self.classifier, previous=first)
        state["catalog_preview"] = second
        self.discovery["cohort_metadata"] = {"restricted_index": {"private_marker": True}}
        path = runs.save(self.discovery, state)
        with (
            patch("socket.socket.connect", side_effect=AssertionError("Replay attempted network I/O")),
            patch.object(app.supabase_catalog, "preview_inputs", side_effect=AssertionError("live query")),
        ):
            frozen, resumed = runs.replay(path, self.folder / "out")
            app.restore_workspace(path)
            self.assertEqual(
                app.st.session_state[app.DISCOVERY_RESULT_KEY]["run"]["parent_id"], frozen["run"]["run_id"]
            )
        self.assertEqual(resumed["catalog_preview"]["condition_decisions"]["GSE1"], clarification)
        self.assertEqual(resumed["history"][0]["reviewer"], "reviewer01")
        with (self.folder / "out/memberships.csv").open() as f:
            mapping = [(r["gse"], r["gsm"], r["condition"]) for r in csv.DictReader(f)]
        self.assertEqual(mapping, [("GSE1", "GSM20", "Tumor"), ("GSE3", "GSM20", "Control")])
        with zipfile.ZipFile(path) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["status"], "complete")
            for k in archive.namelist():
                self.assertNotIn(b"private_marker", archive.read(k))
            for table in (self.folder / "out").iterdir():
                self.assertEqual(table.read_bytes(), archive.read("results/" + table.name))
        studies, samples = importer.load_catalog(self.folder / "out/studies.csv")
        self.assertEqual((len(studies), len(samples)), (2, 1))
        self.records["GSE1"]["GSM20"]["title"] = ["Different record"]
        changed = app.prepare_catalog_preview(
            ("GSE1", "GSE3"), self.metadata, self.classifier, previous=second
        )
        self.assertEqual(changed["unresolved"], ["GSE1"])
        self.assertEqual(changed["condition_decisions"], {})

    def test_annotation_failure_does_not_block_other_rows_or_become_a_condition_override(self):
        included = tuple(self.records)
        state = {
            "rows": {g: dict(gse=g, decision="include", reason="Verified") for g in included},
            "metadata": self.metadata,
        }
        annotate = self.classifier.classify_with_samples.side_effect

        def fail_one(study, samples):
            if study["gse"] == "GSE2":
                raise ValueError("GSE2: Invalid evidence")
            return annotate(study, samples)

        self.classifier.classify_with_samples.side_effect = fail_one
        preview = app.prepare_catalog_preview(included, self.metadata, self.classifier)
        self.assertEqual(preview["annotation_errors"], {"GSE2": "Invalid evidence"})
        self.assertNotIn("GSE2", preview["annotations"])
        self.assertEqual(preview["unresolved"], ["GSE1"])
        self.assertEqual([row["gse"] for row in preview["studies"]], ["GSE3"])
        state["catalog_preview"] = preview
        path = runs.save(self.discovery, state)
        _, resumed = runs.replay(path, self.folder / "partial")
        self.assertEqual(resumed["catalog_preview"]["annotation_errors"], preview["annotation_errors"])
        with zipfile.ZipFile(path) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["status"], "review")
            self.assertIn(b"annotation_failed", archive.read("decisions.jsonl"))
        with (self.folder / "partial/conditions.csv").open() as stream:
            statuses = {r["GEO accession"]: r["Status"] for r in csv.DictReader(stream)}
            self.assertEqual(statuses, {"GSE1": "review", "GSE2": "annotation_failed"})
        with (self.folder / "partial/memberships.csv").open() as stream:
            self.assertEqual([r["gse"] for r in csv.DictReader(stream)], ["GSE3"])
        self.classifier.classify_with_samples.side_effect = annotate
        retried = app.prepare_catalog_preview(included, self.metadata, self.classifier, previous=preview)
        self.assertFalse(retried["annotation_errors"])
        self.assertEqual([row["gse"] for row in retried["studies"]], ["GSE2", "GSE3"])

    def test_all_annotations_failed_is_review_not_an_empty_complete_run(self):
        self.classifier.classify_with_samples.side_effect = OSError("Unavailable")
        draft = app.prepare_catalog_preview(tuple(self.records), self.metadata, self.classifier)
        self.assertEqual(set(draft["annotation_errors"]), set(self.records))
        self.assertFalse(draft["studies"] or draft["samples"] or draft["condition_reviews"])
        state = {
            "rows": {g: dict(gse=g, decision="include", reason="Verified") for g in self.records},
            "metadata": self.metadata,
            "catalog_preview": draft,
        }
        path = runs.save(self.discovery, state)
        with zipfile.ZipFile(path) as archive:
            self.assertEqual(json.loads(archive.read("manifest.json"))["status"], "review")
        self.assertFalse(runs.replay(path)[1]["catalog_preview"]["studies"])

    def test_tamper_missing_files_and_unsafe_output(self):
        archive = runs.save(self.discovery, {})
        with self.assertRaisesRegex(ValueError, "empty"):
            runs.replay(archive, self.folder)
        for action in ("tamper", "missing"):
            altered = self.folder / (action + ".zip")
            with zipfile.ZipFile(archive) as src, zipfile.ZipFile(altered, "w") as dest:
                for name in src.namelist():
                    if name == "inputs/records.json":
                        if action == "tamper":
                            dest.writestr(name, b"{}")
                    else:
                        dest.writestr(name, src.read(name))
            with self.assertRaises(ValueError):
                runs.replay(altered)

    def test_paired_cli_round_trip_and_bad_vocabulary(self):
        studies = [
            dict(
                gse=g,
                sample_count=1,
                conditions=json.dumps([label]),
                n_of_conditions=1,
                conditions_by_gsm={"GSM20": label},
            )
            for g, label in (("GSE1", "Tumor"), ("GSE2", "Normal"))
        ]
        path = self.folder / "example.csv"
        geo.save_accepted_results(
            path,
            self.folder / "example_samples.csv",
            studies,
            {s["gse"]: self.records[s["gse"]] for s in studies},
            merge=False,
        )
        imported, samples = importer.load_catalog(path)
        self.assertEqual((len(imported), len(samples)), (2, 1))
        with (self.folder / "example_samples.csv").open(encoding="utf-8-sig") as stream:
            rows = list(csv.DictReader(stream))
        studies[0]["conditions"] = '["Other"]'
        with self.assertRaisesRegex(ValueError, "vocabulary"):
            catalog.validate_frames(studies, rows)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            catalog.validate_frames(studies, rows + rows)

    def test_discovery_cli_parity_refresh_and_retry(self):
        config = geo.validate_search_config(
            {
                "species": "Homo sapiens",
                "assay": "Expression profiling by high throughput sequencing",
                "search_terms": ["colon"],
                "limit": 2,
                "library_strategy": ["RNA-Seq"],
            }
        )

        def fetch(g, pace):
            samples = {"GSM1": {"library_strategy": ["RNA-Seq"]}}
            if g == "GSE3":
                samples["GSM2"] = {"library_strategy": ["ATAC-seq"]}
            if g == "GSE4":
                samples["GSM2"] = {}
            return "", samples

        with (
            patch.object(app.supabase_catalog, "saved_studies", return_value={"GSE2"}),
            patch.object(
                geo,
                "search_accessions",
                side_effect=lambda q: iter(["GSE2", "GSE3", "GSE4", "GSE1", "GSE1", "GSE5"]),
            ),
            patch.object(geo, "fetch_series_and_samples", side_effect=fetch),
            patch.object(app.metadata_cache, "refresh_overlap"),
        ):
            ui = app.discover_candidates(
                geo.build_search_query(config), limit=2, library_strategies=("RNA-Seq",)
            )
            path = cli.discover(config)
            frozen, _ = runs.replay(path)
            refreshed = cli.discover(config, previous=frozen, parent=frozen["run"]["run_id"])
        refreshed, _ = runs.replay(refreshed)
        self.assertEqual(refreshed["changes"]["added"], [])
        self.assertEqual(frozen["candidates"], ["GSE1", "GSE5"])
        self.assertEqual(frozen["candidates"], ui["candidates"])
        self.assertEqual(frozen["visited"], [list(item) for item in ui["visited"]])
        self.assertEqual(frozen["library_skipped"], {"mismatch": 1, "unverified": 1})
        classifier = Mock(model="test-model")
        classifier.classify_relevance.return_value = {"decision": "include", "reason": "Evidence in study"}
        good = {"has_rna_seq_counts": True, "source": "ncbi_generated"}
        with (
            patch.object(app.supabase_catalog, "read_overlap_catalog", return_value={}),
            patch.object(app.relevance.OpenAICRCRelevanceClassifier, "from_env", return_value=classifier),
            patch.object(
                app.relevance, "candidate_study_and_samples", side_effect=lambda g, s, r: ({"gse": g}, [])
            ),
            patch.object(
                app.supp_file_checker, "check_rna_seq", side_effect=[TimeoutError("offline"), good, good]
            ),
        ):
            failed = cli.screen(path, 1)
            _, first = runs.replay(failed)
            self.assertEqual(first["rows"]["GSE1"]["decision"], "unverified")
            recovered = cli.screen(failed, 1, retry=True)
            _, final = runs.replay(recovered)
            direct = {"rows": {}, "metadata": {}}
            app.screen_relevance_candidates(
                ["GSE1"], classifier, direct, library_strategies=("RNA-Seq",), discovery=ui
            )
        self.assertEqual(final["rows"], direct["rows"])
        self.assertEqual(final["screen_timing"]["completed"], 1)
        self.assertEqual(len(final["batches"]), 2)
        for batch, event in zip(final["batches"], final["history"]):
            timing = event["timing"]
            self.assertGreaterEqual(timing["elapsed"], timing["counts"] + timing["metadata"])
            self.assertGreaterEqual(batch["timing"]["elapsed"], timing["elapsed"])
        self.assertNotIn("relevance", final["history"][0]["timing"])
        self.assertIn("relevance", final["history"][1]["timing"])
        self.assertEqual(final["rows"]["GSE1"]["decision"], "include")
        self.assertEqual([e["after"]["decision"] for e in final["history"]], ["unverified", "include"])
        self.assertEqual(
            classifier.classify_relevance.call_args.kwargs,
            {"check_raw_counts": True, "library_strategies": ("RNA-Seq",)},
        )

    def test_switching_count_modes_keeps_overlap_and_manual_reviews_separate(self):
        search = self.discovery
        app.st.session_state[app.DISCOVERY_RESULT_KEY] = search
        search.update(overlap_scope="eligible", overlap_status="awaiting_screening")
        checked = app.screening_workspace(search, (), True)
        checked["rows"]["GSE1"] = {"decision": "uncertain", "raw_counts": "Available"}
        checked["metadata"]["GSE1"] = self.metadata["GSE1"]
        checked["manual_decisions"]["GSE1"] = "include"
        search.update(overlap_candidates=["GSE1"], read_overlap={"pairs": []}, overlap_status="ready")
        draft = app.screening_workspace(search, (), False, draft=True)
        self.assertEqual(draft["rows"], {})
        self.assertIs(app.st.session_state[app.RELEVANCE_RESULT_KEY], checked)
        self.assertEqual(checked["manual_decisions"], {"GSE1": "include"})
        self.assertTrue(search["check_raw_counts"])
        self.assertEqual(search["read_overlap"], {"pairs": []})
        unchecked = app.screening_workspace(search, (), False)
        self.assertIs(unchecked, draft)
        self.assertEqual(unchecked["rows"], {})
        self.assertNotIn("read_overlap", search)
        self.assertEqual(search["overlap_status"], "awaiting_screening")
        unchecked["rows"]["GSE1"] = {"decision": "exclude"}
        search.update(overlap_candidates=[], overlap_status="pending")
        self.assertIs(app.screening_workspace(search, (), True), checked)
        self.assertEqual(search["overlap_candidates"], ["GSE1"])
        self.assertEqual(search["overlap_status"], "ready")
        self.assertEqual(search["read_overlap"], {"pairs": []})
        self.assertIs(app.screening_workspace(search, (), False), unchecked)
        self.assertEqual(unchecked["manual_decisions"], {})
        self.assertEqual(search["overlap_status"], "pending")

    def test_counts_off_survives_retry_manual_review_and_checkpoint_replay(self):
        self.discovery["library_strategies"] = ("RNA-Seq",)
        path = runs.save(self.discovery, {})
        classifier = Mock(model="fixture", provenance=[])
        classifier.classify_relevance.side_effect = [
            app.relevance.CRCRelevanceValidationError("invalid evidence"),
            {"decision": "uncertain", "reason": "Unclear origin"},
            {
                "decision": "include",
                "reason": "Eligible",
                "evidence": [{"field": "title", "gsm": "GSM20", "quote": "Public specimen"}],
            },
        ]
        with (
            patch.object(app.relevance.OpenAICRCRelevanceClassifier, "from_env", return_value=classifier),
            patch.object(app.supp_file_checker, "check_rna_seq", side_effect=AssertionError("count lookup")),
            patch.object(
                app.supp_file_checker, "reported_raw_count_files", side_effect=AssertionError("count reports")
            ),
        ):
            first = cli.screen(path, 1, check_raw_counts=False)
            retried = cli.screen(first, 1, retry=True)
            final = cli.screen(retried, 1)
            with self.assertRaisesRegex(ValueError, "Changing count verification"):
                cli.screen(final, 1, check_raw_counts=True)
        self.assertEqual(classifier.classify_relevance.call_count, 3)
        for request in classifier.classify_relevance.call_args_list:
            self.assertEqual(request.kwargs, {"check_raw_counts": False, "library_strategies": ("RNA-Seq",)})
        found, state = runs.replay(final)
        self.assertNotEqual(validation.identity(found, "GSE1"), validation.identity(self.discovery, "GSE1"))
        self.assertFalse(state["check_raw_counts"])
        self.assertTrue(all(not batch["check_raw_counts"] for batch in state["batches"]))
        self.assertTrue(all("counts" not in event["timing"] for event in state["history"]))
        self.assertEqual(state["rows"]["GSE2"]["raw_counts"], "Not checked")
        self.assertNotIn("missing_count_verification", validation.audit(found, state)["flags"])
        self.assertIn("unsupported_method", validation.audit(found, state)["flags"])
        state["manual_decisions"] = {"GSE1": "include"}
        self.assertEqual(workflow.effective_screening_row(state, "GSE1")["decision"], "include")
        self.assertEqual(
            workflow.effective_screening_row({**state, "check_raw_counts": True}, "GSE1")["decision"],
            "uncertain",
        )
        _, files = runs.results(found, state)
        self.assertEqual(len(files["results/counts.csv"].splitlines()), 1)
        self.assertFalse(json.loads(files["results/reconciliation.json"])["check_raw_counts"])

    def test_matrix_coverage_integer_validation_and_truncation(self):
        ids = [f"GSM{i}" for i in range(42)]
        data = ("GeneID\t" + "\t".join(ids[:39]) + "\n1" + "\t2" * 39 + "\n").encode()
        file = self.folder / "raw.gz"
        file.write_bytes(gzip.compress(data))
        result = matrix.verify_file(file, "GSE1", ids)
        self.assertEqual(result.feature_level, "gene")
        self.assertEqual(result.missing_samples, ids[39:])
        self.assertEqual(result.observed_samples, 39)
        self.assertEqual(result.sha256, runs.digest(file.read_bytes()))
        for invalid in (
            gzip.compress(data)[:-4],
            gzip.compress(data.replace(b"\t2", b"\t0.1")),
            gzip.compress(data.replace(b"GSM2\t", b"GSM1\t")),
            b"\x1f\x8b",
        ):
            with self.assertRaises((EOFError, ValueError, OSError)):
                matrix.inspect_matrix(io.BytesIO(invalid), ids)
        checker = app.supp_file_checker
        absent = checker.CountChecks.shared(False, "absent")
        with (
            patch.object(checker, "submitter_counts", return_value=absent),
            patch.object(
                checker,
                "ncbi_counts",
                return_value=checker.Check(True, "responded", "https://ftp.ncbi.nlm.nih.gov/file"),
            ),
            patch.object(checker, "open_download", return_value=io.BytesIO(b"\x1f\x8b")),
            patch.object(checker, "supplementary_counts", return_value=absent),
        ):
            result = checker.check_rna_seq("GSE1", Mock(), sample_records={g: {} for g in ids})
        self.assertEqual(CountEvidence.from_checks("GSE1", result).status, "inconclusive")

    def test_rsem_only_does_not_become_raw(self):
        checker = Mock()
        checker.check_rna_seq.return_value = {
            "has_rna_seq_counts": False,
            "has_rsem_expected_counts": True,
            "rsem_source": "submitter_supplementary",
        }
        out = screening.verify_counts(checker, "GSE1", Mock(), series="", records={}, review_preview=None)
        self.assertEqual((out["count_terms"], out["count_status"]), ("RSEM", "estimated_count_candidate"))

    def test_injected_entrez_and_model_clients(self):
        def handle(request):
            self.assertEqual(request.url.path, "/entrez/eutils/esearch.fcgi")
            self.assertEqual(request.method, "POST")
            return httpx.Response(200, content=b'{"ok":1}')

        with (
            patch.dict("os.environ", SIFTGEO_ENTREZ_BACKEND="httpx"),
            httpx.Client(transport=httpx.MockTransport(handle)) as client,
        ):
            pace = Mock()
            self.assertEqual(
                EntrezClient(client).request(
                    "esearch", {"term": "test"}, json.load, before_request=pace, post=True
                ),
                {"ok": 1},
            )
            pace.assert_called_once_with()
        with (
            patch.dict("os.environ", SIFTGEO_ENTREZ_BACKEND="biopython"),
            patch("Bio.Entrez.esearch", return_value=io.BytesIO(b'{"ok":2}')),
        ):
            self.assertEqual(EntrezClient(client).request("esearch", {"term": "test"}, json.load), {"ok": 2})
        sdk = Mock()
        model = OpenAIClient("fake-key")
        model._client = sdk
        sdk.with_options.return_value.responses.create.return_value.model_dump.return_value = {"id": "1"}
        self.assertEqual(model.request({"input": "test"}, max_attempts=1), {"id": "1"})
        sdk.with_options.assert_called_once_with(max_retries=0)

    def test_exported_yaml_runs_in_the_legacy_cli_without_model_calls(self):
        config = self.folder / "geo_search.yaml"
        output = self.folder / "hits.csv"
        draft, _ = app.draft_configuration(app.widget_defaults())
        config.write_text(app.configuration_yaml(draft, 1), encoding="utf8")
        argv = ["fetch_geo_data.py", "search", "--config", str(config), "--output", str(output)]
        with (
            patch("sys.argv", argv),
            patch.object(app.supabase_catalog, "saved_studies", return_value={"GSE1"}),
            patch.object(geo, "search_accessions", return_value=iter(["GSE1", "GSE2", "GSE3"])),
            patch.object(geo, "fetch_series_and_samples", return_value=("", self.records["GSE2"])),
            patch.object(app.metadata_cache, "refresh_overlap"),
            patch.object(geo, "make_condition_classifier") as model,
        ):
            self.assertEqual(geo.main(), 0)
            model.assert_not_called()
        self.assertEqual(output.read_text().splitlines(), ["gse", "GSE2"])
        (archive,) = self.folder.glob("*/run.zip")
        frozen, _ = runs.replay(archive)
        self.assertEqual(frozen["run"]["config"]["limit"], 1)
        self.assertEqual(frozen["stop_reason"], "limit")
        self.assertEqual(frozen["excluded"], ["GSE1"])

    def test_retry_does_not_rebill_verified_counts_after_classifier_error(self):
        classifier = Mock(model="fixture")
        classifier.classify_relevance.side_effect = [
            ValueError("service error"),
            {"decision": "include", "reason": "verified"},
        ]
        state = {"rows": {}, "metadata": {}}
        with (
            patch.object(app.relevance, "candidate_study_and_samples", return_value=({"gse": "GSE1"}, [])),
            patch.object(
                app.supp_file_checker,
                "check_rna_seq",
                return_value={
                    "has_rna_seq_counts": True,
                    "source": "ncbi_generated",
                    "download_url": "https://www.ncbi.nlm.nih.gov/geo/download/?file=GSE1.tsv.gz",
                },
            ) as check,
        ):
            for _ in range(2):
                app.screen_relevance_candidates(["GSE1"], classifier, state, discovery=self.discovery)
        check.assert_called_once()
        self.assertEqual(state["attempts"]["GSE1"], 2)
        self.assertEqual(state["rows"]["GSE1"]["decision"], "include")
        self.assertEqual(state["rows"]["GSE1"]["count_verification"]["filename"], "GSE1.tsv.gz")
