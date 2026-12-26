"""Validate identifiers and project the model's literal assignments into review rows."""

from collections import Counter, defaultdict
from dataclasses import dataclass

from . import factors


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
            for group in groups:
                meaning = group["interpretation"]
                if not meaning["interpretable"] and name not in reported:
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
