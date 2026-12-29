"""Validate identifiers and project the model's literal assignments into review rows."""

from collections import Counter, defaultdict
from dataclasses import dataclass

from . import factors


def without_design(result):
    """Temporary validation input only. Never present an invalid proposal as a draft."""
    clean = {
        **result,
        "factor_plan": [],
        "axes": [],
        "condition_axes": [],
        "condition_evidence": [],
        "uniform_condition": "",
        "uniform_interpretation": None,
        "same_condition": "unclear",
        "unclear_condition_reason": "Awaiting design reconstruction.",
    }
    clean.pop("condition_limitation", None)
    clean.pop("interpretation_only", None)
    return clean


def retain_interpretation_note(result, dispute):
    """Keep the model's explicit distinction between an arm code and its meaning."""
    if dispute != "interpretation_only" or result["same_condition"] != "mixed":
        return
    notes = [result.get("condition_limitation", "")]
    for axis in result["axes"]:
        if axis["axis"] not in result["condition_axes"] or axis["basis"] != "observed":
            continue
        for group in axis["groups"]:
            meaning = group["interpretation"]
            if not meaning["interpretable"]:
                notes.append(f"{axis['axis']} / {group['label']}: {meaning['reason'].strip()}")
    if len(notes) > 1:
        result["interpretation_only"] = True
        result["condition_limitation"] = " ".join(dict.fromkeys(filter(None, notes)))


def normalize_design(result):
    """Collapse only identical definitions and redundant empty axis placeholders."""
    for field in ("factor_plan", "axes"):
        distinct = []
        for item in result[field]:
            if item not in distinct:
                distinct.append(item)
        result[field] = distinct
    populated = {a["axis"] for a in result["axes"] if a["groups"]}
    result["axes"] = [
        a for a in result["axes"] if a["groups"] or a["contrasts"] or a["axis"] not in populated
    ]
    result["condition_axes"] = factors.primary_names(result["factor_plan"])


def design_problem(result, payload, pending):
    """Find invalid assignment structures, never choose a biological interpretation."""
    names = [" ".join(f["name"].casefold().split()) for f in result["factor_plan"]]
    axes = [a["axis"].strip().casefold() for a in result["axes"]]
    if len(names) != len(set(names)) or len(axes) != len(set(axes)):
        return "Conflicting definitions of a factor or axis."
    primary = result["condition_axes"]
    if result["same_condition"] == "same" and (primary or axes):
        return "Uniform study also declares a comparison."
    if any(not a["groups"] for a in result["axes"]) or not set(primary) <= {
        a["axis"] for a in result["axes"] if a["groups"]
    }:
        return "Each mapped primary factor needs one populated axis of the same name."
    if result["same_condition"] != "mixed" or not primary:
        return ""
    if any(f["assessment"] == "conflict" for f in result["factor_plan"]):
        return ""
    roster = {s["gsm"] for s in payload["samples"]}
    if len(roster) != payload["expected_sample_count"]:
        return ""
    slots = [p for p in pending if p.path.startswith("axes[")]
    if slots:
        # A pattern of missing levels may reflect a subset-specific variable.
        missing = Counter(p.field for p in slots if p.reason == "Missing sample assignment")
        if any(n > 1 for n in missing.values()) or (missing and len(primary) > 1):
            return "Incomplete factor coverage. Check each factor's scope before assigning levels."
        return ""
    return factors.experiment_blocks(result, roster)[1]


def merge_repeated_specimens(groups):
    """Collapse repeated memberships only for identical, individually cited profiles."""
    unique = {}
    kept = []
    for group in groups:
        members = set(group["gsms"])
        cited = {e["gsm"] for e in group["evidence"] if e["gsm"]}
        if not cited or not cited <= members or len(members) != len(group["gsms"]):
            kept.append(group)
            continue
        profile = (group["specimen_type"], group["experimental_model"], group["anatomical_site"])
        previous = unique.setdefault(profile, group)
        if previous is group:
            kept.append(group)
        else:
            previous["gsms"] = list(dict.fromkeys(previous["gsms"] + group["gsms"]))
            previous["evidence"].extend(e for e in group["evidence"] if e not in previous["evidence"])
    groups[:] = kept


@dataclass
class Membership:
    path: str
    gsm: str
    field: str
    groups: list
    reason: str

    def request(self):
        return {
            "gsm": self.gsm,
            "field": self.field,
            "reason": self.reason,
            "choices": [
                {"index": index, **{k: v for k, v in group.items() if k != "evidence"}}
                for index, group in enumerate(self.groups)
            ],
        }

    def apply(self, index):
        # Only this GSM in this field can change. Group names and unaffected
        # memberships are never taken from a correction response.
        for group in self.groups:
            group["gsms"] = [g for g in group["gsms"] if g != self.gsm]
        self.groups[index]["gsms"].append(self.gsm)


def membership_issues(result, payload):
    """Request missing or repeated IDs only when the candidate scope is known."""
    roster = {s["gsm"] for s in payload["samples"]}
    if len(roster) != payload["expected_sample_count"]:
        return []
    issues = []

    def inspect(path, field, groups, expected):
        assigned = Counter(g for group in groups for g in group["gsms"])
        if not groups or assigned.keys() - roster:
            return
        for gsm in sorted(expected):
            if assigned[gsm] != 1:
                issue = "Repeated sample assignment" if assigned[gsm] else "Missing sample assignment"
                issues.append(Membership(f"{path}[{gsm}]", gsm, field, groups, issue))

    for key in ("specimen_groups", "intervention_groups"):
        inspect(key, key, result[key], roster)
    if result["same_condition"] != "mixed" or any(
        f.get("assessment") == "conflict" for f in result["factor_plan"]
    ):
        return issues
    experiments = {f["name"]: f["experiment"] for f in result["factor_plan"] if factors.usable(f)}
    members = defaultdict(set)
    for axis in result["axes"]:
        if axis["axis"] in experiments:
            members[experiments[axis["axis"]]].update(g for group in axis["groups"] for g in group["gsms"])
    for i, axis in enumerate(result["axes"]):
        name = axis["axis"]
        if name not in experiments or axis["basis"] == "design_only":
            continue
        expected = roster if len(set(experiments.values())) == 1 else members[experiments[name]]
        inspect(f"axes[{i}].groups", name, axis["groups"], expected)
    return issues


def model_labels(result, payload):
    """Serialize the model's choice. Never infer a missing label from GEO text."""
    samples = [s["gsm"] for s in payload["samples"]]
    if not samples or len(samples) != payload["expected_sample_count"]:
        return None, "Incomplete GSM roster."
    if result["same_condition"] == "unclear":
        return None, result["unclear_condition_reason"]
    plan = result["factor_plan"]
    conflicts = [f for f in plan if f.get("assessment") == "conflict"]
    if conflicts:
        return None, " ".join(factors.limitations(conflicts))
    if result["same_condition"] == "same":
        if any(f["role"] == "primary" for f in plan):
            return None, " ".join(factors.limitations(plan)) or "Uniform study with unresolved factors."
        meaning = result["uniform_interpretation"]
        if not meaning["interpretable"]:
            return None, meaning["reason"]
        return dict.fromkeys(samples, result["uniform_condition"]), ""
    if not result["condition_axes"]:
        return None, " ".join(factors.limitations(plan)) or "No complete condition assignments."
    blocks, problem = factors.experiment_blocks(result, set(samples))
    if problem:
        return None, problem
    axes = {axis["axis"]: axis for axis in result["axes"]}
    reported = {f["name"] for f in plan if f.get("assessment") == "reported_only"}
    labels = {}
    seen = {}
    for experiment, (members, names) in blocks.items():
        levels = {}
        for name in names:
            groups = axes[name]["groups"]
            literal = result.get("interpretation_only") and axes[name]["basis"] == "observed"
            for group in groups:
                meaning = group["interpretation"]
                if not meaning["interpretable"] and name not in reported and not literal:
                    return None, meaning["reason"]
            levels[name] = {gsm: group["label"] for group in groups for gsm in group["gsms"]}
        for gsm in members:
            values = tuple(levels[name][gsm] for name in names)
            label = (
                values[0]
                if len(names) == 1
                else " + ".join(f"{name}: {value}" for name, value in zip(names, values))
            )
            if len(blocks) > 1:
                label = f"{experiment} — {label}"
            identity = (experiment, values)
            if seen.setdefault(label, identity) != identity:
                return None, "Distinct model assignments have colliding labels."
            labels[gsm] = label
    return {gsm: labels[gsm] for gsm in samples}, ""
