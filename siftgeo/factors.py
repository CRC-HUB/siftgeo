"""Review policy for choosing experimental factors before constructing conditions."""

from collections import defaultdict
import re

VERSION = "factor-roles-v6"
ASSESSMENTS = ("mapped", "reported_only", "missing", "conflict", "context")
ROLES = ("primary", "secondary", "blocking", "technical")
KINDS = (
    "perturbation",
    "reagent",
    "clone",
    "cell_line",
    "species",
    "model",
    "tissue",
    "disease",
    "resistance",
    "response",
    "treatment",
    "control_set",
    "dose",
    "time",
    "fraction",
    "assay",
    "donor",
    "batch",
    "technical_id",
    "other",
)

INSTRUCTIONS = """
First inventory documented variables relevant to this experiment in factor_plan. Give each
a unique name, kind, role, brief reason and supporting passage IDs. Use GSM fields for the
observed levels and Series design, title or summary for the purpose of a comparison.
Primary defines a biological comparison or a required separation of incompatible samples.
Secondary describes context. Blocking identifies a documented matched unit or batch.
Technical describes measurement details. Record each variable once, not one entry per value.
Omit incidental identifiers. A replicate number alone does not establish matching.
Assess EACH factor independently. Give each factor an assessment:
- mapped: a primary factor with complete, consistent membership in its experiment.
- reported_only: a primary factor with complete literal arm labels but uncertain meaning.
  Use the exact codes as observed groups, interpretation "clear", and explain the limit
  in the factor reason. Preserve repeated arm prefixes even without a treatment key.
- missing: a documented comparison without a complete GSM key. Keep it in factor_plan
  with evidence and a reason naming the missing information. Omit its axis. Never fill
  gaps from order, identifiers, totals or assumed code meanings.
- conflict: contradictory biological assignments. Cite the conflict and hold the study.
- context: secondary, blocking or technical details that do not define conditions.
Only mapped or reported_only primary factors define conditions. Use the exact factor
name for each axis. A primary comparison may be missing while others remain usable.
Retain independent, observed sample distinctions such as biopsy timing, clinical status,
source material or exposure when a different outcome or subtype key is missing.
Preserve one literal combined perturbation label when single-target arms cannot be
separated. Do not claim joint treatment from an ambiguous combined code.
Never promote donor, lane, assay enzyme, batch, arbitrary identifiers, a common tissue
or cell line just to obtain a grouping. If the only comparison is missing, hold.
Never encode a secondary, blocking or technical variable inside an arm label. Keep a
constant treatment, dose, time or background as metadata only. When a structured GSM
field defines an axis, use its field name and exact reported levels. Check every member
including rare levels. Do not extrapolate the majority response to other samples.
Cell lines are secondary by default, even with separate files or partially crossed arms.
Use the same label for the same intervention in different backgrounds. Preserve distinct
controls for different interventions. Only a direct between-line comparison documented
in overall_design makes cell line primary. Include its explicit contrast on its own axis.
Set experiment="" by default, including all non-primary factors. For one experiment,
assign every GSM once per usable primary axis. Keep crossed factors separate. For nested arms
within one experiment use one arm axis if there is no common set of factors.
When the series documents independent experiments on disjoint samples with different
comparisons, give each primary factor its short experiment name. Use separate axes.
For example, compare normal versus tumor within patient tissue and vector versus
overexpression within cultured cells. Use source_name for tissue state when tissue
characteristics give only the shared disease. Do not collapse these experiments into
one arm axis or add N/A groups. Name every primary factor uniquely across the study.
Each GSM belongs to exactly one experiment and must be assigned once on EVERY usable primary
axis of that experiment only. Cite a member GSM for each group. Never invent experiments
to handle missing labels, different backgrounds, batches or incomplete assignments.
Include uniform experiments too. In a mixed series with a baseline cell panel and a
separate tissue comparison, use one named experiment with ONE observed group for the
whole baseline panel and a different named experiment for the tissue groups. The sole
axis of a uniform experiment describes its sample class. No contrasts. Never omit
baseline GSMs or split by sequencing platform. Check coverage of every GSM before returning.
Respect explicitly pooled design arms over finer subdivisions. Preserve observed combinations only. Do not split arms solely to describe background variables.
Contextual and unmapped factors need evidence but no per-sample axes. Mapped factors can use evidence=[]
when their groups already cite member passages. Keep factor reasons under 20 words.
If genuinely uniform, use no primary factors and no axes. If assignments are ambiguous,
retain the evidence and mark unclear. Do not invent a level or discard a difficult sample.

Apply these rules across assays, organisms and study designs:
- Group perturbations by biological target, direction and mechanism. Separate isoforms,
  rescue, overexpression, depletion, mock and non-targeting controls. Treat siRNA, shRNA,
  guide, vector and clone identity as secondary when they implement the same perturbation.
  When the design explicitly compares reagents, clones or cell lines, a primary identity
  factor requires an explicit contrast with design evidence. Retain background models.
- Distinguish disease state, tissue source, exposure, resistance and clinical response
  when they define the question. Keep treatment timing and response as separate factors
  when both matter. Baseline covariates and patient stage are secondary unless compared.
- Preserve distinct arms, drug combinations, control sets matched to separate experiments,
  including unmodified and empty-vector controls even if they share the same genotype.
  Keep reciprocal co-cultures separate by profiled population. Preserve intentional
  dose, time, fraction and diet schedules. Concentrations used to establish
  resistant lines are secondary unless the doses themselves are compared. Check numeric
  thresholds against every GSM. Distinguish paired subjects from biological conditions.
- Preserve species as a primary axis across organisms. Never merge species or incompatible
  measured fractions into one condition. Lanes and library IDs are technical. Distinguish
  assay-specific biological fractions from routine processing and sequencing batches.
"""


def primary_names(plan):
    return [f["name"] for f in plan if usable(f)]


def usable(item):
    return item["role"] == "primary" and item.get("assessment", "mapped") in ("mapped", "reported_only")


def limitations(plan):
    """Keep unsupported comparisons visible without treating them as measured levels."""
    prefixes = {"missing": "Unmapped", "reported_only": "Reported labels only", "conflict": "Conflict"}
    return [
        f"{prefixes[f['assessment']]} ({f['name']}): {f['reason']}"
        for f in plan
        if f.get("assessment") in prefixes
    ]


def experiment_blocks(result, roster):
    """Require identical rosters within an experiment and disjoint rosters between them."""
    axes = {axis["axis"]: axis for axis in result["axes"]}
    blocks = {}
    owners = {}
    for item in result["factor_plan"]:
        experiment = item["experiment"].strip()
        if not usable(item):
            if item["role"] == "primary":
                continue
            if experiment:
                return {}, "Only primary factors can define experiment membership."
            continue
        name = item["name"]
        if name not in axes:
            return {}, f"No sample assignments for {name}."
        members = {gsm for group in axes[name]["groups"] for gsm in group["gsms"]}
        if not members:
            return {}, f"No sample assignments for {name}."
        if experiment in blocks and blocks[experiment][0] != members:
            return {}, f"Factors within {experiment or 'the study'} have different sample rosters."
        for gsm in members:
            if owners.setdefault(gsm, experiment) != experiment:
                return {}, f"{gsm} belongs to overlapping experiments."
        blocks.setdefault(experiment, (members, []))[1].append(name)
    if len(blocks) > 1 and ("" in blocks or len({_key(k) for k in blocks}) != len(blocks)):
        return {}, "Each independent experiment needs a distinct name."
    for experiment, (_, names) in blocks.items():
        for name in names:
            axis = axes[name]
            if len(axis["groups"]) == 1 and (
                not experiment
                or len(blocks) < 2
                or len(names) != 1
                or axis["basis"] != "observed"
                or axis["contrasts"]
            ):
                return {}, "A uniform arm must be a separate observed experiment."
    if owners.keys() != roster:
        return {}, "Experimental conditions could not be established for all samples."
    return blocks, ""


def factor_count(result):
    """A uniform arm is not a varying factor. Distinct uniform cohorts vary by experiment."""
    selected = set(result["condition_axes"])
    varying = sum(a["axis"] in selected and len(a["groups"]) > 1 for a in result["axes"])
    return max(varying, int(bool(selected)))


def documented_plan(result):
    """Reuse validated group citations when the model omitted duplicate references."""
    axes = {a["axis"]: a for a in result["axes"]}
    return [
        dict(
            item,
            evidence=item["evidence"]
            or [
                group["evidence"][0]
                for group in axes.get(item["name"], {}).get("groups", [])
                if group["evidence"]
            ],
        )
        for item in result["factor_plan"]
    ]


def _key(value):
    return " ".join(value.casefold().replace("_", " ").split())


def varying_resistance(samples):
    """Distinguish a reported phenotype from a constant selection marker."""
    states = defaultdict(set)
    for sample in samples:
        for key, values in _fields(sample).items():
            if key.endswith("resistance"):
                states[key].update(values)
    return any(len(values) > 1 for values in states.values())


def _fields(sample):
    fields = defaultdict(set)
    for line in re.split(r"\n|[,;](?=\s*[\w ./_-]+:)", sample.get("characteristics") or ""):
        key, sep, value = line.partition(":")
        if sep and value.strip():
            fields[_key(key)].add(value.strip())
    return fields
