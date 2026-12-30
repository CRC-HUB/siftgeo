"""Aggregate model assignments for review and replay older rule-based drafts."""

from collections import defaultdict
import json
import re

from .conditions import VEHICLE_GUIDE

VERSION = 3
PREVIOUS_VERSIONS = (1, 2)
NO_INTERVENTION = "No intervention"
STATUSES = {"present", "absent", "not_reported", "unclear"}
STUDY_FIELDS = ("intervention_type", "intervention_method", "intervention_target", "treatment_status")
SAMPLE_FIELDS = (*STUDY_FIELDS, "treatment_type")
GENE_PERTURBATION = "Gene perturbation"
GENE_CONTROLS = (
    "Control siRNA",
    "Control shRNA",
    "Control sgRNA",
    "Control guide RNA",
    "Control miRNA",
    "Control RNA",
    "Empty vector",
    "Control vector",
    "Control construct",
)
OBSERVATIONAL_DESIGN = """
Evaluate each experiment and sample group separately. A comparison of patient
specimens by naturally occurring genotype, disease state or tissue origin is
observational when the design and sample records document those groups without
an assigned manipulation. Preserve supported groups. Unreported clinical history
alone is not a missing factor, claim conflict or reason for review. Still flag
conflicting exposures or missing assignments essential to a treatment comparison.
"""

INTERVENTION_GUIDE = (
    OBSERVATIONAL_DESIGN
    + """
Separate study intervention from clinical treatment history:
- For documented observational groups use No intervention for every such arm.
  This means no experimental manipulation in that comparison. It says nothing
  about prior care. Cite a member GSM identifying the specimen and the applicable
  design when available. A natural mutation is not a gene perturbation.
- If clinical treatment is unreported, pair that label with treatments=not_reported.
  Never infer untreated or absent from silence. Preserve documented treatment,
  timing and cohort-only evidence independently. Use absent only for explicit absence.
- A tissue label alone or a missing protocol cannot establish the design. Use
  Unknown for an undetermined intervention. Preserve actual assigned exposures,
  engineered genotypes and experimental controls, including in mixed studies.
"""
)

CONTROL_GUIDE = (
    VEHICLE_GUIDE
    + """
For a documented vehicle arm use intervention type Vehicle control with method
Vehicle exposure. Leave target blank. Cite a member GSM identifying the arm,
plus the protocol when it explains the control. This combination alone is
neither a claim conflict nor a reason for review. Vehicle alone is not
drug_treatment. Use absent only when all qualifying treatment is explicitly
excluded, otherwise not_reported if no other treatment is documented.
Keep genuine conflicts about active exposure for review.

For a documented genetic negative control return an item {"control": "<canonical method>"}.
Use Control siRNA for non-targeting or scrambled siRNA, Control shRNA for shNC or
control hairpins, Control sgRNA for a non-targeting sgRNA, Empty vector for an
explicit empty vector. Use Control vector when its contents are unspecified.
Choose only the documented modality. These controls belong to Gene perturbation
with no target. Never copy the active arm's target or call a control a knockdown.
Use ordinary type/method/target items for active perturbations, positive controls
with a real target, and any concurrent drug. Keep separate intervention profiles
for treated and untreated controls. A bare Control, WT, NC or MOCK without evidence
of the procedure does not establish a genetic control. Use Unknown for an unknown
procedure, No intervention for documented unmanipulated samples.
Gene perturbation and its control alone are not qualifying treatments, even in a
GSM field called treatment. Use not_reported unless a separate treatment or its
explicit absence is documented. A blank target is correct for a negative control.
"""
)
# Retain the original pair of labels for deterministic replay of rule-based drafts.
GENETIC = "Genetic perturbation"
EXPRESSION = "Gene expression perturbation"
PHARMA = "Pharmacological treatment"
BIOLOGICAL = "Biological treatment"
SORTING = "Cell sorting"
REPORTER = "Reporter assay"
DIFFERENTIATION = "Cell differentiation"
COCULTURE = "Co-culture"
ENVIRONMENT = "Environmental exposure"
MODEL_VERSION = "llm-v4"
MODEL_VERSIONS = ("llm-v1", "llm-v2", "llm-v3", MODEL_VERSION)
MODEL_TYPES = (
    GENE_PERTURBATION,
    "Vehicle control",
    PHARMA,
    BIOLOGICAL,
    SORTING,
    REPORTER,
    DIFFERENTIATION,
    COCULTURE,
    ENVIRONMENT,
    "Microbial exposure",
    "Physical intervention",
    NO_INTERVENTION,
    "Unknown",
)


def model_assignments(groups):
    """Flatten validated model labels without interpreting condition or sample text."""
    assignments = {}
    for group in groups:
        items = group["interventions"]
        fields = {
            "intervention_type": _joined(i["type"] for i in items),
            "intervention_method": _joined(i["method"].strip() for i in items),
            "intervention_target": _joined(i["target"].strip() for i in items),
            "treatment_status": group["treatment_status"],
            "treatment_type": _joined(group["treatment_type"]),
        }
        for gsm in group["gsms"]:
            assignments[gsm] = fields.copy()
    return assignments


def _model_summary(study, samples):
    def distinct(key):
        return {part for info in samples for part in info[key].split("; ") if part}

    kinds = distinct("intervention_type")
    known = kinds - {"Unknown", NO_INTERVENTION}
    fallback = NO_INTERVENTION if kinds == {NO_INTERVENTION} else "Unknown"
    status = "not_reported"
    if study["contain_treatment"] is True:
        status = "present"
    elif study["contain_treatment"] == "":
        status = "unclear"
    elif "unclear" in distinct("treatment_status"):
        status = "unclear"
    elif distinct("treatment_status") == {"absent"}:
        status = "absent"
    return {
        "intervention_type": _joined(known) or fallback,
        "intervention_method": _joined(distinct("intervention_method")),
        "intervention_target": _joined(distinct("intervention_target")),
        "treatment_status": status,
        "contain_treatment": {"present": True, "absent": False}.get(status, ""),
    }


PROCEDURE_KEYS = {
    "sorting",
    "sorting method",
    "cell sorting",
    "sorted",
    "sorted for",
    "isolation method",
    "selection",
    "reporter",
    "reporter assay",
    "assay",
    "differentiation",
    "differentiation protocol",
    "culture",
    "culture conditions",
    "culture condition",
    "culture system",
    "culture method",
    "co-culture",
    "coculture",
    "co culture",
    "oxygen",
    "oxygen level",
    "oxygen concentration",
    "environment",
    "stress",
    "medium",
    "media",
    "procedure",
    "sample description",
}
SORT_METHODS = {
    "FACS": re.compile(r"\b(?:FACS|fluorescence[- ]activated cell sorting)\b", re.I),
    "MACS": re.compile(r"\b(?:MACS|magnetic[- ]activated cell sorting|magnetic cell sorting)\b", re.I),
}
MARKER = re.compile(r"\b(?:e?GFP|RFP|YFP|mCherry|CD\d+[a-z]?|EpCAM)\b", re.I)
STRESSORS = {
    "Hypoxia": r"hypoxia|hypoxic|low oxygen",
    "Hyperoxia": r"hyperoxia|hyperoxic",
    "Anoxia": r"anoxia|anoxic",
    "Nutrient deprivation": r"(?:nutrient|serum|glucose|glutamine|amino acid)[- ](?:depriv\w+|starv\w+|withdrawal)|starvation",
    "Heat shock": r"heat[- ]shock",
    "Oxidative stress": r"oxidative stress",
    "Osmotic stress": r"(?:hyper)?osmotic stress",
}
EXPOSURE_KEYS = {
    "treatment",
    "treatment group",
    "drug",
    "drug name",
    "agent",
    "therapy",
    "treatment type",
    "neoadjuvant therapy",
    "drug treatment",
    "treatment status",
    "chemotherapy",
    "immunotherapy",
    "radiotherapy",
}
GROUP_KEYS = {
    "genotype",
    "perturbation",
    "genetic perturbation",
    "condition",
    "group",
    "intervention",
    "transfection",
    "exposure",
    "infection",
    "experimental group",
    "modification",
    "construct",
    "cell line",
    "title",
    "sample group",
}
MISSING = re.compile(
    r"(?:n/?a|unknown|not (?:reported|available|provided|applicable)|missing|unspecified)", re.I
)
CONTROL = re.compile(
    r"(?:mock|parental|wild[- ]?type|wt|control|(?:dmso )?vehicle|dmso|"
    r"(?:non[- ]?targeting|scrambl\w*)(?: [a-z]+)?|(?:si|sh)[- ]?(?:nc|ctrl|control))"
    r"(?: control)?(?:,? \d+ ?h)?",
    re.I,
)
NEGATIVE = re.compile(
    r"(?:untreated(?: control)?|no (?:drug )?treatment|no therapy|treatment[- ]naive)", re.I
)
NO_STUDY_TREATMENT = re.compile(
    r"\b(?:all (?:samples|cells|patients) (?:were|remained) untreated|"
    r"no (?:samples|cells|patients) (?:were treated|received treatment)|"
    r"no treatment was (?:administered|given) to any (?:sample|patient|group))\b",
    re.I,
)
UNCERTAIN = re.compile(
    r"\b(?:possible|potential|maybe|uncertain|unclear|resistan\w*|sensitive|prior to|"
    r"before|without|no|not|untreated|absence of|negative for|versus|vs)\b",
    re.I,
)
GENE = r"[A-Z][A-Z0-9.]{1,18}(?:-[A-Z0-9]+)?"
METHOD = r"(?i:knock[- ]?out|knock[- ]?down|over[- ]?express(?:ed|ion)|KO|KD|OE)"
GENE_FIRST = re.compile(rf"\b({GENE})[ -]+({METHOD})(?=\b|#|\d)")
METHOD_FIRST = re.compile(rf"\b({METHOD})(?: of)?[ -]+({GENE})\b")
RNAI = re.compile(rf"\b(?:si|sh)(?:RNA(?: targeting| against)?[- ]+|[- ]?)({GENE})\b")
NON_TARGETS = {
    "NC",
    "CTRL",
    "CONTROL",
    "RNA",
    "DNA",
    "WT",
    "KO",
    "KD",
    "OE",
    "CRISPR",
    "CAS9",
    "GFP-CONTROL",
    "DMSO",
    "MOCK",
    "NT",
    "NTC",
    "SCR",
    "YES",
    "NO",
    "CELLS",
}
METHODS = {
    "ko": "Knockout",
    "knockout": "Knockout",
    "kd": "Knockdown",
    "knockdown": "Knockdown",
    "oe": "Overexpression",
    "overexpression": "Overexpression",
    "overexpressed": "Overexpression",
}
AGENT = re.compile(
    r"\b(?:dtag[v]?[- ]?\d+|5[- ]?fu|5[- ]?fluorouracil|fluorouracil|oxaliplatin|irinotecan|"
    r"cisplatin|doxorubicin|sorafenib|trametinib|erastin|pioglitazone|rapamycin)\b",
    re.I,
)
MOLECULE = re.compile(
    r"\b(?:cytokine|antibody|growth factor|TNF[- ]?(?:alpha|α)|IL[- ]?\d+|"
    r"TGF[- ]?(?:beta|β)\d?|IFN[- ]?(?:gamma|γ))\b",
    re.I,
)
MODALITIES = {
    "chemotherapy": "Chemotherapy",
    "immunotherapy": "Immunotherapy",
    "radiotherapy": "Radiotherapy",
    "molecular_treatment": "Molecular treatment",
    "drug_treatment": "Drug exposure",
}


def _sorting(key, value, design):
    """A method in the design can refine a sort only for a sample with matching evidence."""
    if re.search(r"\b(?:un[- ]?sorted|non[- ]?sorted|pre[- ]?sort|sorting control)\b", value, re.I):
        return
    explicit = key in {"sorting", "cell sorting", "sorting method", "sorted", "sorted for"} or (
        key in {"procedure", "isolation method", "condition", "group"} and value.upper() in SORT_METHODS
    )
    if not explicit and not re.search(r"\b(?:sorted|cell sorting|FACS sorting|MACS sorting)\b", value, re.I):
        return
    if re.search(r"\b(?:reads?|alignments?|BAM|files?|barcodes?)\b", value, re.I):
        return
    methods = [name for name, pattern in SORT_METHODS.items() if pattern.search(value)]
    marker = MARKER.search(value)
    if not methods and marker:
        # Require the same marker close to the method. Never assign a study-wide sort to controls.
        for name, pattern in SORT_METHODS.items():
            for match in pattern.finditer(design):
                if re.search(r"\b(?:no|without|not|before)\s+$", design[: match.start()], re.I):
                    continue
                if re.match(
                    rf"[- ]*(?:sort(?:ed|ing) )?(?:for |of |by )?{re.escape(marker[0])}\b",
                    design[match.end() :],
                    re.I,
                ):
                    methods.append(name)
                    break
    method = methods[0] if len(methods) == 1 else SORTING
    yield SORTING, method, marker[0] if marker else ""


def _procedures(key, value, design):
    """Recognize sample procedures independently of drug and genetic interventions."""
    if value.lower() in {"none", "no", "false", "negative", "untreated", "absent"} or re.search(
        r"\b(?:without|not|no|before|possible|unclear|versus|vs|prior to|absence of|non[- ]treated|"
        r"negative for|resistant to|control for)\b",
        value,
        re.I,
    ):
        return
    yield from _sorting(key, value, design)
    if (
        key in {"reporter", "reporter assay"}
        or re.search(
            r"\b(?:reporter (?:gene )?assay|(?:dual[- ])?luciferase (?:assay|reporter)|"
            r"(?:e?GFP|RFP|YFP|mCherry|fluorescent) reporter)\b",
            value,
            re.I,
        )
    ) and not re.search(r"\b(?:reporter[- ]free|non[- ]reporter|reporter negative)\b", value, re.I):
        marker = MARKER.search(value)
        if "luciferase" in value.lower():
            yield REPORTER, "Luciferase assay", "Luciferase"
        elif marker or "fluorescent" in value.lower():
            yield REPORTER, "Fluorescent reporter", marker[0] if marker else ""
        else:
            yield REPORTER, REPORTER, ""
    if key in {"co-culture", "co culture", "coculture"} or re.search(
        r"\bco[- ]?cultur(?:e|ed|ing)\b", value, re.I
    ):
        if not re.search(
            r"\b(?:mono[- ]?culture|non[- ]?co[- ]?culture|co[- ]?culture control)\b", value, re.I
        ):
            method = "Transwell co-culture" if "transwell" in value.lower() else COCULTURE
            yield COCULTURE, method, ""
    if (
        re.search(
            r"\b(?:induced differentiation|differentiation (?:induced|medium|media|protocol)|"
            r"induced to differentiate|differentiated (?:into|from)|directed differentiation)\b",
            value,
            re.I,
        )
        or value.casefold() in {"cell differentiation", "differentiation"}
        or (
            key in {"differentiation", "differentiation protocol"}
            and re.fullmatch(r"yes|induced|day [1-9]\d*|differentiated", value, re.I)
        )
    ):
        yield DIFFERENTIATION, "Induced differentiation", ""
    for method, pattern in STRESSORS.items():
        if re.search(
            rf"(?<!non-)(?<!non )\b(?:{pattern})\b"
            r"(?![- ](?:response|signature|marker|pathway|inducible|resistan|protein|control|gene|assay))",
            value,
            re.I,
        ):
            yield ENVIRONMENT, method, ""
    if re.search(r"\bsquelched\b", value, re.I) and re.search(r"\bsquelched\b", design, re.I):
        yield EXPRESSION, "Transcriptional squelching", ""
    if match := re.search(r"\b([A-Z][A-Z0-9]+-\d+)[ -]infected\b", value):
        yield "Microbial exposure", "Infection", match[1]
    if organism := re.search(r"\b((?:F\.|Fusobacterium) nucleatum)\b", value):
        if re.search(rf"\b{re.escape(organism[1])} (?:treatment|exposure)\b", design):
            yield "Microbial exposure", "Bacterial exposure", organism[1]


def _genetics(value, cell_lines, *, version, key):
    """Return only explicitly identified manipulations, never infer editing from a mutation."""
    if re.search(r"\b(?:non[- ]?targeting|scrambl\w*|negative control)\b", value, re.I):
        return
    if version >= 2 and re.search(
        r"\b(?:empty (?:knockdown )?vec?tor|si[- ]?CTL|sh[- ]?Ctrl)\b", value, re.I
    ):
        return
    matches = [(method, gene) for gene, method in GENE_FIRST.findall(value)]
    matches.extend(METHOD_FIRST.findall(value))
    if version >= 2:
        if key == "genotype" and (m := re.fullmatch(r"([A-Z][A-Z0-9]*\d+)KO", value)):
            matches.append(("KO", m[1]))
        if m := re.search(r"\b(Linc\d+) (knockdown|knockout|overexpression)\b", value, re.I):
            matches.append((m[2], m[1]))
        # Compact library titles can join a manipulation code and a drug abbreviation.
        if key == "title" and re.match(r"^(KO|OE|KD)-[A-Z]+ \d+$", value):
            matches.clear()
    for gene in RNAI.findall(value):
        target = re.sub(r"-\d+$", "", gene)
        if version >= 2 and matches and re.fullmatch(r"[A-Z]\d+", target):
            continue
        if target not in NON_TARGETS:
            matches.append(("KD", target))
    if not matches and (m := re.search(rf"\b({METHOD})\b", value)):
        matches.append((m[1], ""))
    for label, target in matches:
        method = METHODS[re.sub(r"[ -]", "", label.lower())]
        yield (
            GENETIC if method == "Knockout" else EXPRESSION,
            method,
            "" if target in NON_TARGETS or target.replace("-", "") in cell_lines else target,
        )
    if not matches:
        if m := re.search(
            rf"\b({GENE})[ -]+(?i:knock[- ]?in|gene editing|genomic editing|engineered mutation)\b", value
        ):
            yield GENETIC, "Knock-in" if "knock" in m[0].lower() else "Gene editing", m[1]
        elif re.search(r"\b(?:crispr(?:[- ]cas9)?|gene editing|genome editing)\b", value, re.I):
            yield GENETIC, "Gene editing", ""


def _entries(sample, condition, version):
    for line in re.split(r"\n|[,;](?=\s*[\w /_-]+:)", sample.get("characteristics", "")):
        key, sep, value = line.partition(":")
        if sep:
            yield key.strip().replace("_", " ").casefold(), value.strip()
    for field in ("title", "description"):
        value = sample.get(field) or ""
        if field == "title" or (
            len(value) < 150 and re.search(r"\b(?:treated with|exposed to|received)\b", value, re.I)
        ):
            yield field, value
        elif version >= 2 and len(value) < 150 and not value.startswith("Library name:"):
            yield "sample description", value
    for part in condition.split(" + "):
        key, sep, value = part.partition(": ")
        yield (key.casefold(), value) if sep else ("condition", part)


def _joined(values):
    return "; ".join(sorted(set(filter(None, values))))


def _squelched_construct(entries, design):
    """Match whole construct or library aliases in explicitly named experimental arms."""

    def normalize(text):
        return re.sub(r"[-_\s]+", "", text.casefold())

    if not re.search(r"\bsquelched\s*\(", design, re.I) or re.search(
        r"\b(?:not|non|never)[ -]+squelched\b", design, re.I
    ):
        return False
    arms = {"squelched": set(), "control": set()}
    for group, names in re.findall(r"\b(squelched|control)\s*\(([^()]+)\)", design, re.I):
        for name in re.split(r"[,;/]|\band\b", names, flags=re.I):
            if len(code := normalize(name)) >= 3:
                arms[group.lower()].add(code)
    labels = set()
    for key, value in entries:
        if key in {"genotype", "construct", "condition", "group", "title"}:
            if re.search(r"\b(?:control|unsquelched|wild[- ]?type|WT)\b", value, re.I):
                return False
            labels.add(normalize(re.sub(r",?\s+rep(?:licate)?\s*\d+$", "", value, flags=re.I)))
    return bool(labels & arms["squelched"]) and not labels & arms["control"]


def _tissue_comparison(study, specimens):
    """Require concordant specimen groups and a design describing a tissue-origin comparison."""
    design = study.get("geo_overall_design") or ""
    if (
        not re.search(r"\b(?:tumou?r|cancer|adenoma|carcinoma)\b", design, re.I)
        or not re.search(r"\b(?:normal|healthy|non[- ]?tumou?r)\b", design, re.I)
        or not re.search(
            r"\btissue (?:origin|source)\b|\b(?:samples|tissues|organoids|biopsies|specimens)\b", design, re.I
        )
    ):
        return False
    # Do not infer absence from a tumor/normal contrast embedded in an intervention experiment.
    groups = set()
    for sample, condition in specimens:
        fields = sample["characteristics"]
        material = " ".join(
            [
                sample.get("source_name", ""),
                *re.findall(r"^(?:tissue|sample type|tissue type):\s*(.+)$", fields, re.I | re.M),
            ]
        )
        if re.search(r"\b(?:healthy|normal|non[- ]?tumou?r)\b", material, re.I):
            groups.add("reference")
        elif re.search(r"\b(?:tumou?r|cancer|carcinoma|adenoma(?:tissue)?)\b", material, re.I):
            groups.add("lesion")
        else:
            return False
        if re.search(
            r"^(?:genotype|construct|intervention|exposure|perturbation|transfection):", fields, re.I | re.M
        ):
            return False
        if EXPERIMENT.search(" ".join([condition, sample["title"], sample["description"], material, fields])):
            return False
    return len(groups) == 2 and not EXPERIMENT.search(f"{study.get('title', '')} {design}")


EXPERIMENT = re.compile(
    r"\b(?:treat\w*|therap\w*|drugs?|doses?|intervention\w*|vehicle|dmso|expos\w*|"
    r"infect\w*|transduc\w*|transfect\w*|perturb\w*|knock[- ]?(?:out|down)|ko|kd|"
    r"overexpress\w*|squelch\w*|sorted|sorting|co[- ]?culture\w*|irradiat\w*|stimulat\w*|"
    r"inhibitor\w*|chemotherap\w*|radiotherap\w*|hypoxi\w*|starvation|crispr|sirna|shrna|"
    r"before|after|post|pre|time[- ]?points?)\b",
    re.I,
)


def sample_fields(sample, condition="", *, design="", version=VERSION):
    interventions = set()
    types = set()
    positive = negative = ambiguous = False

    def add(kind, method, target="", modality=""):
        nonlocal positive
        interventions.add((kind, method, target))
        if modality:
            types.add(modality)
            positive = True

    entries = list(_entries(sample, condition, version))
    no_intervention = False
    if version >= 3:
        if _squelched_construct(entries, design):
            add(EXPRESSION, "Transcriptional squelching")
        no_intervention = any(
            (key == "intervention" and value.lower() in {"none", "no", "absent"})
            or (
                key in {"condition", "group", "intervention", "title"}
                and re.fullmatch(r"(?:no intervention|non[- ]?interventional)(?: control)?", value, re.I)
            )
            for key, value in entries
        )
    cell_lines = {
        value.split()[0].upper().replace("-", "")
        for key, value in entries
        if key in {"cell line", "cellline", "cell line name"} and value.strip()
    }
    for key, raw in entries:
        value = " ".join(raw.replace("_", " ").split())
        exposure = key in EXPOSURE_KEYS
        if not value or MISSING.fullmatch(value) or CONTROL.fullmatch(value):
            continue
        procedures = set()
        if version >= 2 and (exposure or key in GROUP_KEYS | PROCEDURE_KEYS | {"description"}):
            procedures = set(_procedures(key, value, design))
            interventions.update(procedures)
        if key in {"knockout", "knockdown", "overexpression", "ko", "kd", "oe"}:
            if value.casefold() in {"no", "none", "false", "negative"}:
                continue
            value = f"{key} {value}"
        elif not exposure and key not in GROUP_KEYS | {"description"}:
            continue
        if NEGATIVE.fullmatch(value) or (exposure and value.lower() in {"none", "no", "false"}):
            # No chemotherapy does not rule out other modalities.
            if key in {"neoadjuvant therapy", "chemotherapy", "radiotherapy", "immunotherapy"}:
                continue
            negative = True
            continue
        if UNCERTAIN.search(value):
            ambiguous |= exposure
            continue
        genetic = set(_genetics(value, cell_lines, version=version, key=key))
        interventions.update(genetic)
        if key in {"cell line", "genotype", "construct", "genetic perturbation"} or (
            genetic
            and not re.search(
                r"\+|\b(?:plus|treated with|combined with|exposed to|and|co[- ]?treatment)\b", value, re.I
            )
        ):
            continue
        if version == 1 and re.search(
            r"\b(?:hypoxia|hypoxic|nutrient deprivation|starvation)\b", value, re.I
        ):
            add("Environmental exposure", "Hypoxia" if "hypox" in value.lower() else "Nutrient deprivation")
            continue
        if key == "infection" or re.search(
            r"\b(?:bacterial exposure|infected with|infection with)\b", value, re.I
        ):
            add(
                "Microbial exposure",
                "Infection" if "infect" in value.lower() or key == "infection" else "Bacterial exposure",
                re.sub(r"^(?:infected with|infection with|bacterial exposure to) ", "", value, flags=re.I),
            )
            continue
        if re.search(r"\b(?:mechanical stress|irradiation|irradiated)\b", value, re.I):
            add(
                "Physical intervention",
                "Mechanical stress" if "mechanical" in value.lower() else "Irradiation",
            )
            continue
        if key in {"title", "description"} and not re.search(
            r"\b(?:treated with|exposed to|received)\b", value, re.I
        ):
            continue
        if key in {"chemotherapy", "radiotherapy", "immunotherapy"} or re.search(
            r"\b(?:chemotherapy|radiotherapy|immunotherapy)\b", value, re.I
        ):
            for modality in ("chemotherapy", "immunotherapy", "radiotherapy"):
                if key == modality or modality in value.lower():
                    kind = {
                        "chemotherapy": PHARMA,
                        "immunotherapy": BIOLOGICAL,
                        "radiotherapy": "Physical intervention",
                    }[modality]
                    add(kind, MODALITIES[modality], modality=modality)
            continue
        agents = AGENT.findall(value)
        if version >= 2:
            agents.extend(re.findall(r"\b(?:afatinib|doxycycline)\b", value, re.I))
        if agents:
            for agent in agents:
                degrader = agent.lower().startswith("dtag")
                target = agent
                if degrader and (protein := re.search(rf"\b({GENE}) (?:depletion|degradation)\b", value)):
                    target += " / " + protein[1]
                add(
                    PHARMA,
                    "Induced protein degradation" if degrader else "Drug exposure",
                    target,
                    "drug_treatment",
                )
        elif molecule := MOLECULE.search(value):
            add(BIOLOGICAL, "Molecular treatment", molecule[0], "molecular_treatment")
        elif re.search(
            r"\b(?:drug treatment|drug exposure|small[- ]molecule inhibitor|pharmacological inhibitor)\b",
            value,
            re.I,
        ):
            add(PHARMA, "Drug exposure", modality="drug_treatment")
        elif (exposure and value.lower() in {"yes", "true", "treated", "present"}) or (
            key in {"condition", "group"} and value.casefold() == "treated"
        ):
            positive = True
        elif not genetic and key in {"drug", "drug name"} and re.fullmatch(r"[a-zA-Z][\w.-]{1,50}", value):
            add(PHARMA, "Drug exposure", value, "drug_treatment")
        elif (
            exposure
            and not procedures
            and not genetic
            and not re.search(r"\b(?:sirna|shrna|transfected|editing|non[- ]?targeting)\b", value, re.I)
        ):
            ambiguous = True

    # The title and curated condition can describe the same method at different resolutions.
    for kind in (SORTING, COCULTURE, REPORTER):
        methods = {m for k, m, _ in interventions if k == kind and m != kind}
        if len(methods) == 1:
            specific = next(iter(methods))
            interventions = {(k, specific if k == kind and m == kind else m, t) for k, m, t in interventions}
    if negative and positive:
        status = "unclear"
    elif positive:
        status = "present"
    elif ambiguous:
        status = "unclear"
    else:
        status = "absent" if negative else "not_reported"
    if any(method == "Knockout" for _, method, _ in interventions):
        # A second field can describe the editing procedure for the same knockout.
        knockout_targets = {t for _, m, t in interventions if m == "Knockout"}
        interventions = {
            (k, m, t) for k, m, t in interventions if m != "Gene editing" or (t and t not in knockout_targets)
        }
    fallback = "None" if status == "absent" else "Unknown"
    if version >= 3 and (status == "absent" or (no_intervention and status == "not_reported")):
        fallback = NO_INTERVENTION
    return {
        "intervention_type": _joined(k for k, _, _ in interventions) or fallback,
        "intervention_method": _joined(m for _, m, _ in interventions),
        "intervention_target": _joined(t for _, _, t in interventions),
        "treatment_status": status,
        "treatment_type": _joined(types) if status == "present" and types else "not_reported",
    }


def study_fields(study, samples, *, version=VERSION):
    """Summarize documented exposures. A single untreated control cannot rule out treatment elsewhere."""

    def union(key):
        return {v for row in samples for v in row[key].split("; ") if v}

    states = union("treatment_status")
    documented = study.get("contain_treatment")
    all_negative = states == {"absent"} or NO_STUDY_TREATMENT.search(study.get("geo_overall_design") or "")
    if (all_negative and ("present" in states or documented is True)) or (
        "present" not in states
        and any(
            s["treatment_status"] == "unclear"
            and any(k in s["intervention_type"] for k in (PHARMA, BIOLOGICAL))
            for s in samples
        )
    ):
        status = "unclear"
    elif "present" in states or documented is True:
        status = "present"
    elif "unclear" in states or documented == "":
        status = "unclear"
    elif all_negative:
        status = "absent"
    else:
        status = "not_reported"
    observed = union("intervention_type")
    kinds = observed - {"None", "Unknown", NO_INTERVENTION}
    methods = union("intervention_method")
    types = union("treatment_type") - {"not_reported"}
    if status == "present":
        types.update(t for t in str(study.get("treatment_type") or "").split("; ") if t in MODALITIES)
        for t in types:
            kinds.add(
                {
                    "radiotherapy": "Physical intervention",
                    "immunotherapy": BIOLOGICAL,
                    "molecular_treatment": BIOLOGICAL,
                }.get(t, PHARMA)
            )
            if t != "drug_treatment" or "Induced protein degradation" not in methods:
                methods.add(MODALITIES[t])
    fallback = "None" if status == "absent" else "Unknown"
    if version >= 3 and status in {"absent", "not_reported"}:
        if (
            status == "absent"
            or observed == {NO_INTERVENTION}
            or re.search(
                r"\bno (?:experimental )?interventions? (?:was|were) (?:performed|applied|given|administered)\b",
                study.get("geo_overall_design") or "",
                re.I,
            )
        ):
            fallback = NO_INTERVENTION
    return {
        "intervention_type": _joined(kinds) or fallback,
        "intervention_method": _joined(methods),
        "intervention_target": _joined(union("intervention_target")),
        "treatment_status": status,
        "treatment_type": _joined(types) if status == "present" and types else "not_reported",
        "contain_treatment": {"present": True, "absent": False}.get(status, ""),
    }


def enrich(studies, samples, accepted, records, existing, geo, *, version=VERSION):
    """Use original GSM metadata, before merging with curated Atlas titles. Preserve shared memberships."""
    by_sample = defaultdict(dict)
    for row, annotated in zip(studies, accepted, strict=True):
        gse = row["gse"]
        if version in MODEL_VERSIONS:
            assignments = annotated["interventions_by_gsm"]
            if assignments.keys() != records[gse].keys():
                raise ValueError(f"{gse}: intervention assignments must cover the complete sample roster.")
            for gsm, info in assignments.items():
                by_sample[gsm][gse] = info
            row.update(_model_summary(row, assignments.values()))
            continue
        fields = []
        specimens = []
        for gsm, record in records[gse].items():
            original = {
                key: geo.field_values(record, geo.EXPORT_FIELDS[key])
                for key in ("title", "characteristics", "description", "source_name")
                if key in geo.EXPORT_FIELDS
            }
            specimens.append((original, annotated["conditions_by_gsm"][gsm]))
            info = sample_fields(
                original,
                annotated["conditions_by_gsm"][gsm],
                design=row.get("geo_overall_design") or "",
                version=version,
            )
            by_sample[gsm][gse] = info
            fields.append(info)
        row.update(study_fields(row, fields, version=version))
        if (
            version >= 3
            and row["intervention_type"] == "Unknown"
            and row["treatment_status"] == "not_reported"
            and _tissue_comparison(row, specimens)
        ):
            row["intervention_type"] = NO_INTERVENTION
            for info in fields:
                info["intervention_type"] = NO_INTERVENTION
    for row in samples:
        gsm = row["gsm"]
        saved = existing.get(gsm, {})
        prior = json.loads(saved.get("gse_ids") or "[]")
        shared = len(json.loads(row["gse_ids"])) > 1
        for key in SAMPLE_FIELDS:
            previous = saved.get(key)
            mapping = {}
            if previous and prior:
                mapping = {prior[0]: previous} if len(prior) == 1 else json.loads(previous)
            mapping.update({g: values[key] for g, values in by_sample[gsm].items()})
            row[key] = (
                next(iter(mapping.values()))
                if not shared
                else json.dumps(mapping, sort_keys=True, ensure_ascii=False)
            )
