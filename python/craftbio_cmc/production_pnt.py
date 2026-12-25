"""WP-08 `ProductionPNT` / `OrderSpecification` Builder & Draft 2020-12 v1.1.0 Validator.

Invariants:
- // SCOPE-GUARD: Every `ProductionPNT` runs `run_compliance_and_sequence_screen` (WP-01 allowlist +
  WP-06 vector/somatic guards + GeneCraft ComplianceGate) AND `assert_non_transactional_descriptor`.
- `order_specification.status == "draft_requires_human_approval"` and `purchasing_enabled == False`,
  `shipping_enabled == False`, `wet_execution_enabled == False` are strictly enforced by BOTH JSON
  Schema (`schemas/pnt/v1.1/production_pnt.schema.json`) and Python/Rust semantic validators.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from craftbio_cmc.guardrails import (
    SOMATIC_ONLY_MODALITIES,
    assert_non_transactional_descriptor,
    probe_genecraft_lab_advisor,
    run_compliance_and_sequence_screen,
)
from craftbio_cmc.qc_coa import NON_BINDING_DISCLAIMER
from craftbio_cmc.suppliers_budget import select_supplier_category_for_route
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.schemas import load_allowlist

try:
    from jsonschema import Draft202012Validator
except ImportError:  # pragma: no cover
    Draft202012Validator = None

PRODUCTION_PNT_SCHEMA_VERSION = "craftbio-pnt/1.1"


def default_production_pnt_schema_path() -> Path:
    return Path(__file__).resolve().parents[2] / "schemas" / "pnt" / "v1.1" / "production_pnt.schema.json"


def load_production_pnt_schema() -> dict[str, Any]:
    return json.loads(default_production_pnt_schema_path().read_text(encoding="utf-8"))


def validate_production_pnt(
    doc: dict[str, Any],
    *,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Validate a `ProductionPNT`/`OrderSpecification` against v1.1.0 schema + allowlist + guards."""
    schema = load_production_pnt_schema()
    al = load_allowlist(allowlist_path)
    errors: list[str] = []

    if Draft202012Validator is not None:
        v = Draft202012Validator(schema)
        for err in sorted(v.iter_errors(doc), key=lambda e: list(e.absolute_path)):
            p = ".".join(str(x) for x in err.absolute_path) or "<root>"
            errors.append(f"[SCHEMA] {p}: {err.message}")
    else:
        for req in schema["required"]:
            if req not in doc:
                errors.append(f"[SCHEMA] missing required field '{req}'")
        extra = set(doc.keys()) - set(schema["properties"].keys())
        if extra:
            errors.append(f"[SCHEMA] unknown fields: {sorted(extra)}")

    # Semantic SCOPE-GUARD & non-transactional checks
    ind = str(doc.get("indication") or "")
    tgt = str(doc.get("human_target") or "")
    if not al.is_allowed(tgt, ind):
        errors.append(f"[TARGET_OUT_OF_SCOPE] ({tgt}, {ind}) not in WP-01 human target allowlist")

    ospec = doc.get("order_specification") or {}
    if ospec.get("status") != "draft_requires_human_approval":
        errors.append("[PURCHASE_GUARD] order_specification.status must be 'draft_requires_human_approval'")
    for flag in ("purchasing_enabled", "shipping_enabled", "wet_execution_enabled"):
        if ospec.get(flag) is not False:
            errors.append(f"[PURCHASE_GUARD] order_specification.{flag} must be false")
    if ospec.get("transactional_fields_absent") is not True:
        errors.append("[PURCHASE_GUARD] order_specification.transactional_fields_absent must be true")

    try:
        assert_non_transactional_descriptor(doc)
    except Exception as exc:
        errors.append(f"[PURCHASE_GUARD] {exc}")

    mod = str(doc.get("modality") or "")
    sf = doc.get("scope_flags") or {}
    if mod in SOMATIC_ONLY_MODALITIES and sf.get("somatic_only") is not True:
        errors.append(f"[SOMATIC_ONLY_REQUIRED] modality '{mod}' requires scope_flags.somatic_only=true")
    if (doc.get("compliance_gate") or {}).get("allowed") is not True:
        errors.append("[COMPLIANCE_GATE_BLOCKED] compliance_gate.allowed must be true")

    return {
        "valid": len(errors) == 0,
        "schema": "ProductionPNT",
        "schema_version": PRODUCTION_PNT_SCHEMA_VERSION,
        "canonical_sha256": canonical_sha256_hex(doc) if not errors else None,
        "errors": errors,
    }


def build_production_pnt(
    *,
    candidate: dict[str, Any],
    route_comparison: dict[str, Any],
    qc_spec: dict[str, Any],
    coa_template: dict[str, Any],
    stability_plan: dict[str, Any],
    tech_transfer: dict[str, Any],
    wp07_handoff: dict[str, Any] | None = None,
    target_tissue: str = "liver",
    probe_genecraft_lab: bool = False,
    allowlist_path: Any = None,
    author: str = "CraftBio WP-08 CMC & Production PNT Pipeline",
    date: str = "2026-12-25T15:00:00Z",
) -> dict[str, Any]:
    """Construct and validate an exportable in silico `ProductionPNT` / `OrderSpecification`."""
    cid = str(candidate["id"])
    indication = str(candidate["indication"])
    target = str(candidate["human_target"])
    modality = str(candidate["modality"])
    seq = str(candidate["sequence_or_structure"])
    somatic = modality in SOMATIC_ONLY_MODALITIES

    # // SCOPE-GUARD: Run ComplianceGate + sequence screen before building ProductionPNT
    cg = run_compliance_and_sequence_screen(
        project_id=f"WP08-CMC-{target}-{indication.upper()}",
        purpose=f"In silico therapeutic CMC descriptor for human {target} ({indication})",
        human_target=target,
        indication=indication,
        modality=modality,
        sequence_or_structure=seq,
        host="chemical_synthesis" if (modality.startswith("peptide_") or modality in ("sirna_galnac", "sirna", "aso_gapmer", "aso_splice_switching", "aptamer")) else "in_vitro",
        somatic_only=True,
        target_tissue=target_tissue,
        allowlist_path=allowlist_path,
        date=date,
    )

    selected = next(
        (r for r in route_comparison["routes_compared"] if r["route_id"] == route_comparison["selected_route_id"]),
        route_comparison["routes_compared"][0],
    )
    mb = selected["computed_mass_balance"]
    ce = selected["cost_estimate_descriptor"]
    sup = select_supplier_category_for_route(selected["route_id"], modality)

    lab_ref = probe_genecraft_lab_advisor(name=cid, modality=modality) if probe_genecraft_lab else None

    pnt: dict[str, Any] = {
        "schema_version": PRODUCTION_PNT_SCHEMA_VERSION,
        "id": f"PNT-PROD-{cid}",
        "version": "1.1.0",
        "candidate_id": cid,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "sequence_or_structure": seq,
        "modifications_chemistry": dict(candidate.get("modifications_chemistry") or {"summary": "unspecified"}),
        "selected_process": {
            "route_id": selected["route_id"],
            "route_name": selected["route_name"],
            "unit_steps": selected["unit_steps"],
            "overall_yield_fraction": mb["overall_yield_fraction"],
            "yield_evidence_type": "assumption",
            "cost_usd_range_estimate": [ce["min_usd"], ce["high_usd"]],
            "cost_evidence_type": "assumption",
            "critical_impurities": selected["critical_impurities"],
            "disclaimer": ce["disclaimer"],
        },
        "cqas": tech_transfer["cqas"],
        "cpps": tech_transfer["cpps"],
        "qc_and_coa": {
            "qc_spec_sha256": qc_spec["qc_spec_sha256"],
            "coa_template_sha256": coa_template["coa_template_sha256"],
            "coa_status": "pending_measurement",
            "non_binding_disclaimer": NON_BINDING_DISCLAIMER,
        },
        "stability_plan": {
            "storage_condition": stability_plan["storage_condition"],
            "conditions": stability_plan["conditions"],
            "sensitive_cqas": stability_plan["sensitive_cqas"],
        },
        "annual_api_demand": {
            "per_patient_mg_year": float((wp07_handoff or {}).get("projected_annual_api_mg_per_patient") or route_comparison["annual_api_mg_per_patient"]),
            "cohort_100_patients_net_g_year": mb["net_api_g_year_cohort_100"],
            "gross_starting_api_g_year": mb["gross_starting_api_equiv_g_year_cohort_100"],
            "lipid_total_g_year_cohort_100": mb["lipid_total_g_year_cohort_100"],
            "wp07_handoff_sha256": (wp07_handoff or {}).get("handoff_sha256"),
            "evidence_type": "computed",
        },
        "supplier_category": {
            "category_id": sup["category_id"],
            "capability": sup["capability"],
            "transactional_data_absent": True,
        },
        "risks": sorted(set(list(selected["risks"]) + list(selected["bottlenecks"]))),
        "evidence": [
            {
                "source": "wp08_route_comparison",
                "sha256": route_comparison["comparison_sha256"],
                "evidence_type": "computed_mass_balance_with_yield_assumptions",
            },
            {
                "source": "wp08_qc_spec",
                "sha256": qc_spec["qc_spec_sha256"],
                "evidence_type": "literature_and_pending_wp09",
            },
            {
                "source": "wp07_cmc_handoff",
                "sha256": (wp07_handoff or {}).get("handoff_sha256"),
                "evidence_type": "uncalibrated_pending_wp02",
            },
        ],
        "uncertainty": {
            "calibration_status": "uncalibrated_pending_wp02_and_pending_wp09",
            "summary": (
                "Mass balance and lipid stoichiometry are computed; step yields, impurity levels, "
                "order-of-magnitude USD cost bands, WP-07 API demand, and regulatory release limits "
                "are uncalibrated assumptions / pending_wp09."
            ),
            "missing_data": [
                "Lab-scale feasibility synthesis/IVT yield and impurity analytical data (G7)",
                "CoA analytical measurements (currently all pending_measurement)",
                "Real-time stability kinetics and GMP CDMO engineering-run quotes",
                "WP-09 regulatory agency alignment and FTO review",
            ],
        },
        "next_action": {
            "action": "Human CMC & QA review of draft specification, experimental G7 feasibility batch, and handoff to WP-09 regulatory/IP.",
            "target_gate": "G8",
            "human_approval_required": True,
        },
        "order_specification": {
            "status": "draft_requires_human_approval",
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "transactional_fields_absent": True,
            "descriptor_only_notice": (
                "DESCRIPTOR ONLY: No synthesis order, purchase, payment, reservation, or shipment has been placed. "
                "Any future procurement requires explicit human authorization outside this pipeline."
            ),
            "genecraft_lab_advisor_ref": lab_ref,
            "seqcraft_vendor_order_note": (
                "seqcraft-cli vendor-order (v1.1.0) is restricted to primer-pair JSON descriptors and places zero orders."
            ),
        },
        "compliance_gate": cg,
        "scope_flags": {
            "in_silico_only": True,
            "descriptor_only": True,
            "human_target_confirmed": True,
            "human_approval_required": True,
            "somatic_only": somatic,
            "privacy_tier": "synthetic",
            "compliance_gate_status": "allowed",
        },
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp08_production_pnt:{target}:{indication}:{cid}",
            "sha256": "0" * 64,
            "tool": "craftbio-cmc",
            "tool_version": "1.0.0",
        },
        "gate_ref": "G8",
        "synthetic_pilot": True,
    }
    pnt["provenance"]["sha256"] = canonical_sha256_hex(
        {k: v for k, v in pnt.items() if k != "provenance"}
    )

    # Validate before returning
    assert_non_transactional_descriptor(pnt)
    vrep = validate_production_pnt(pnt, allowlist_path=allowlist_path)
    if not vrep["valid"]:
        raise ValueError(f"built invalid ProductionPNT '{cid}': {vrep['errors']}")
    return pnt
