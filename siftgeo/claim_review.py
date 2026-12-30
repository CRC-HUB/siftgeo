"""Route higher-risk claims to the same second opinion as disputed designs."""

from . import interventions, llm_contracts, replicates

GUIDE = """
For every item in claim_requests, inspect the corresponding field and zero-based
group index in proposal. Read its original citations in geo and check against the
other records for the assigned members. A real quote can still describe another
method, sample, or experiment. Distinguish knockdown from knockout, primary culture
from established lines and replicate numbering from documented replication.
For either replicate type, absence requires an explicit GEO statement. Missing
information alone does not support absence.
For intervention checks, read the design together with the member citations.
Mark No intervention with not_reported as supported when the design establishes
an observational comparison and the GSM identifies a matching specimen. Do not
require a treatment-naive statement for this pair. An explicit claim of absent
treatment still requires evidence. Reject unsupported or contradicted claims.
Return one claim_checks entry per claim_id, with a brief reason and decisive passage
IDs. For a group cite at least one of its own members, never a different group's
sample. Use supported only if the citation and record substantiate the whole claim.
Use contradicted for opposing evidence and insufficient for gaps. Either requires
needs_review, even if the design itself is correct. Do not rewrite locked fields.
"""


def targets(result, dispute, *, assessing=False, repaired=()):
    """Select claims by model-supplied categories only. Python never infers biology."""
    flagged = dispute == "claim_conflict"
    # Reuse an existing design review. A routine gene method alone does not
    # warrant a second call. Repair paths refer to pre-merge group indices.
    check_genes = assessing or any(path.startswith("intervention_groups") for path in repaired)
    for field in ("intervention_groups", "specimen_groups"):
        for index, group in enumerate(result.get(field, [])):
            gene = check_genes and any(
                item["type"] == interventions.GENE_PERTURBATION for item in group.get("interventions", [])
            )
            if (
                gene
                or group.get("experimental_model") == "Primary culture"
                or (flagged and group["evidence"])
            ):
                yield field, index, group
    if flagged:
        for field in (*replicates.FIELDS, "biological_pooling", "cohort_only"):
            if result.get(field):
                yield field, None, result[field]


def requests_for(claims, passages):
    lookup = {(p["gsm"], p["field"], p["quote"]): key for key, p in passages.items()}
    requests = []
    for number, (field, index, group) in enumerate(claims, 1):
        refs = [lookup.get((p["gsm"], p["field"], p["quote"])) for p in group["evidence"]]
        item = {
            "claim_id": number,
            "field": field,
            "index": index,
            "citations": [ref for ref in refs if ref is not None],
        }
        # Repaired excerpts may be narrower than the original indexed passage.
        if None in refs:
            item["excerpts"] = [p for ref, p in zip(refs, group["evidence"]) if ref is None]
        requests.append(item)
    return requests


def checks_schema(count):
    item = llm_contracts.ClaimCheck.schema_for_request()
    item["properties"]["claim_id"].update(minimum=1, maximum=count)
    return {"type": "array", "minItems": count, "maxItems": count, "items": item}


def verify(checks, claims, passages):
    """Validate coverage and ownership, returning only model-reported concerns."""
    if len(checks) != len(claims) or {c["claim_id"] for c in checks} != set(range(1, len(claims) + 1)):
        raise ValueError("Claim review requires exactly one check per claim.")
    concerns = []
    for check in checks:
        field, index, group = claims[check["claim_id"] - 1]
        refs = check["evidence"]
        if not check["reason"].strip() or not set(refs) <= passages.keys():
            raise ValueError("Claim review requires a reason and valid GEO passage IDs.")
        if index is not None:
            cited = {passages[i]["gsm"] for i in refs} - {""}
            if not cited or not cited <= set(group["gsms"]):
                raise ValueError("Claim review must cite the assigned sample group.")
        if check["support"] != "supported":
            name = field if index is None else f"{field}[{index}]"
            concerns.append(f"{name} ({check['support']}): {check['reason'].strip()}")
    return concerns
