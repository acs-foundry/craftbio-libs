"""WP-11 Unified CraftBio Contract v1 Validator & Non-Destructive Round-Trip Mappers (Python/Rust Parity).

// SCOPE-GUARD:
// - Validates `craftbio-contract/1.0` envelopes with bit-for-bit identical canonical SHA-256
//   (`content_sha256`) matching Rust `craftbio_kb::pnt::PntEntityKind::ContractEnvelope`.
// - Denies by default on missing scope/indication/human_target, out-of-allowlist targets,
//   invalid `evidence_type`, activated purchasing/shipping/wet/submission flags, PII, or hash tampering.
// - Non-destructive mappers preserve `original_schema_version`, `original_sha256`, and the exact
//   original payload so zero historical WP-01..WP-10 artifacts are altered.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from craftbio_discover.scope import ScopeGuardError, enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    PrivacyGuardViolationError,
    ProhibitedActionError,
    RegulatoryDisclaimerViolationError,
    assert_no_pii_or_clinical_identifiers,
    assert_no_prohibited_legal_certainty,
    assert_wp09_invariants,
)

CONTRACT_SCHEMA_VERSION = "craftbio-contract/1.0"
ALLOWED_EVIDENCE_TYPES = frozenset({"computed", "predicted", "literature", "assumption", "measured"})
ALLOWED_KINDS = frozenset(
    {
        "evidence",
        "handoff",
        "model_card",
        "gate_decision",
        "candidate",
        "production_pnt",
        "campaign_state",
        "protocol_pnt",
        "assay_result",
    }
)


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def contract_schema_path() -> Path:
    return _repo_root() / "schemas" / "contract" / "v1" / "contract_envelope.schema.json"


def compute_envelope_content_sha256(envelope: dict[str, Any]) -> str:
    """Compute canonical SHA-256 of the envelope excluding `content_sha256` (exact Python/Rust parity)."""
    body = {k: v for k, v in envelope.items() if k != "content_sha256"}
    return canonical_sha256_hex(body)


def validate_contract_envelope(
    doc: dict[str, Any],
    *,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Validate a `craftbio-contract/1.0` envelope against JSON Schema, allowlist, guardrails, PII & SHA-256."""
    errors: list[str] = []
    if not isinstance(doc, dict):
        return {"valid": False, "errors": ["ContractEnvelope must be a JSON object"], "schema_version": CONTRACT_SCHEMA_VERSION}

    schema = json.loads(contract_schema_path().read_text(encoding="utf-8"))
    try:
        import jsonschema  # type: ignore

        validator = jsonschema.Draft202012Validator(schema)
        for err in sorted(validator.iter_errors(doc), key=lambda e: list(e.absolute_path)):
            path = ".".join(str(p) for p in err.absolute_path) or "$"
            errors.append(f"[SCHEMA_ERROR] ({path}): {err.message}")
    except ImportError:
        for req in schema.get("required", []):
            if req not in doc:
                errors.append(f"[MISSING_REQUIRED] missing '{req}'")

    # // SCOPE-GUARD: Strict version, kind, evidence_type, allowlist, guardrails, PII, and content_sha256 checks
    if doc.get("schema_version") != CONTRACT_SCHEMA_VERSION:
        errors.append(f"[VERSION_MISMATCH] expected '{CONTRACT_SCHEMA_VERSION}'")
    if doc.get("kind") not in ALLOWED_KINDS:
        errors.append(f"[INVALID_KIND] kind='{doc.get('kind')}' not in {sorted(ALLOWED_KINDS)}")
    if doc.get("evidence_type") not in ALLOWED_EVIDENCE_TYPES:
        errors.append(f"[INVALID_EVIDENCE_TYPE] evidence_type='{doc.get('evidence_type')}' not allowed")

    scope = doc.get("scope") if isinstance(doc.get("scope"), dict) else {}
    inds = scope.get("indications") or []
    targs = scope.get("human_targets") or []
    if not inds or not targs:
        errors.append("[MISSING_SCOPE] scope.indications and scope.human_targets must be non-empty")
    else:
        for t in targs:
            # Target must be authorized for at least one declared indication in the envelope scope
            ok_any = False
            last_err = ""
            for ind in inds:
                try:
                    enforce_scope(str(t), str(ind), allowlist_path=allowlist_path)
                    ok_any = True
                    break
                except ScopeGuardError as exc:
                    last_err = str(exc)
            if not ok_any:
                errors.append(f"[SCOPE_GUARD] target '{t}' not authorized for indications {inds}: {last_err}")

    g = doc.get("guardrails") if isinstance(doc.get("guardrails"), dict) else {}
    for flag in ("purchasing_enabled", "shipping_enabled", "wet_execution_enabled", "regulatory_submission_enabled"):
        if g.get(flag) is not False:
            errors.append(f"[PURCHASE_GUARD_VIOLATION] guardrails.{flag} MUST be false")
    for flag in ("in_silico_only", "descriptor_only", "somatic_only", "compliance_gate_verified"):
        if g.get(flag) is not True:
            errors.append(f"[GUARDRAIL_VIOLATION] guardrails.{flag} MUST be true")

    try:
        assert_no_pii_or_clinical_identifiers(doc)
        assert_no_prohibited_legal_certainty(doc)
        assert_wp09_invariants(
            doc,
            purchasing_enabled=bool(g.get("purchasing_enabled", False)),
            shipping_enabled=bool(g.get("shipping_enabled", False)),
            wet_execution_enabled=bool(g.get("wet_execution_enabled", False)),
            regulatory_submission_enabled=bool(g.get("regulatory_submission_enabled", False)),
            require_disclaimer=False,
        )
    except (ProhibitedActionError, RegulatoryDisclaimerViolationError, PrivacyGuardViolationError) as exc:
        errors.append(f"[INVARIANT_VIOLATION] {exc}")

    # Verify tamper-evident content_sha256
    declared_sha = str(doc.get("content_sha256") or "")
    expected_sha = compute_envelope_content_sha256(doc)
    if declared_sha != expected_sha:
        errors.append(f"[HASH_MISMATCH] content_sha256={declared_sha!r} != computed={expected_sha!r}")

    return {
        "valid": len(errors) == 0,
        "errors": errors,
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "computed_content_sha256": expected_sha,
    }


def _infer_scope_and_metadata(source_doc: dict[str, Any], default_component: str) -> dict[str, Any]:
    """Infer kind, scope, evidence_type, calibration_status & source component from WP-01..WP-10 documents."""
    sv = str(source_doc.get("schema_version") or "")

    # Default fallbacks (always verified against allowlist during validation!)
    kind = "handoff"
    component = default_component
    ev_type = "assumption"
    cal_status = "uncalibrated_pending_wp02"
    inds: list[str] = []
    targets: list[str] = []
    modalities: list[str] = []

    if sv == "craftbio-pnt/1.0":
        if "gate" in source_doc and "decision" in source_doc:
            kind = "gate_decision"
            ev_type = "computed"
        elif "engine" in source_doc and "calibration_coverage" in source_doc:
            kind = "model_card"
            ev_type = "computed"
            cc = source_doc.get("calibration_coverage") or {}
            cal_status = "conditional_wp02" if cc.get("calibrated") else "uncalibrated_pending_wp02"
            ad = source_doc.get("applicability_domain") or {}
            inds = list(ad.get("indications") or [])
            targets = list(ad.get("human_targets") or ["GLP1R"])
            modalities = list(ad.get("modalities") or ["peptide_linear"])
        elif "sequence_or_structure" in source_doc and "delivery" in source_doc:
            kind = "candidate"
            ev_type = "predicted"
        elif "sample" in source_doc and "metric" in source_doc:
            kind = "assay_result"
            ev_type = "measured"
        elif "steps" in source_doc and "success_criteria" in source_doc:
            kind = "protocol_pnt"
            ev_type = "assumption"
        else:
            kind = "evidence"
            ev_type = str(source_doc.get("type") or "predicted")
            if ev_type not in ALLOWED_EVIDENCE_TYPES:
                ev_type = "predicted"
    elif sv == "craftbio-pnt/1.1":
        kind = "production_pnt"
        component = "craftbio_cmc"
        ev_type = "assumption"
    elif sv == "craftbio-pnt/1.2":
        kind = "campaign_state"
        component = "craftbio_orchestrator"
        ev_type = "computed"
        inds = list(source_doc.get("indications") or [])
        targets = list(source_doc.get("human_targets") or [])
        modalities = list(source_doc.get("modalities") or [])
    elif "wp06" in sv or "wp07-wp08" in sv or "wp06-handoff" in sv:
        kind = "handoff"
        component = "craftbio_delivery"
        ev_type = "predicted"
    elif "wp07" in sv or "wp08-cmc" in sv:
        kind = "handoff"
        component = "craftbio_pkpd"
        ev_type = "predicted"
    elif "wp08" in sv:
        kind = "handoff"
        component = "craftbio_cmc"
        ev_type = "assumption"
    elif "wp09" in sv:
        kind = "handoff"
        component = "craftbio_regulatory"
        ev_type = "literature"
    elif "wp10" in sv:
        kind = "handoff"
        component = "craftbio_orchestrator"
        ev_type = "computed"

    # Collect indications / targets / modalities from top-level or nested handoffs/pilots
    if not inds:
        if source_doc.get("indication"):
            inds.append(str(source_doc["indication"]))
        for k in ("indications",):
            if isinstance(source_doc.get(k), list):
                inds.extend(str(x) for x in source_doc[k])
    if not targets:
        if source_doc.get("human_target"):
            targets.append(str(source_doc["human_target"]))
        for k in ("human_targets",):
            if isinstance(source_doc.get(k), list):
                targets.extend(str(x) for x in source_doc[k])
    if not modalities:
        if source_doc.get("modality"):
            modalities.append(str(source_doc["modality"]))
        for k in ("modalities",):
            if isinstance(source_doc.get(k), list):
                modalities.extend(str(x) for x in source_doc[k])

    for list_key in ("handoffs", "pilots"):
        items = source_doc.get(list_key)
        if isinstance(items, list):
            for it in items:
                if isinstance(it, dict):
                    if it.get("indication"):
                        inds.append(str(it["indication"]))
                    if it.get("human_target"):
                        targets.append(str(it["human_target"]))
                    mod = it.get("modality") or it.get("lead_modality")
                    if mod:
                        modalities.append(str(mod))

    # Multi-pilot handoff summaries covering the 5 canonical CraftBio pilots (e.g. handoff_wp09_regulatory.json)
    if not targets and isinstance(source_doc.get("pilots_covered"), list):
        inds = ["MASLD", "diabetes"]
        targets = ["FGF21", "GLP1R", "PNPLA3", "VEGFA"]
        modalities = ["aptamer", "mrna_linear", "peptide_cyclic", "sirna_galnac", "somatic_crispr_cas9"]

    return {
        "kind": kind,
        "component": component,
        "evidence_type": ev_type,
        "calibration_status": cal_status,
        "indications": sorted(set(inds)),
        "human_targets": sorted(set(targets)),
        "modalities": sorted(set(modalities)) or ["multi_modality_descriptor"],
    }


def migrate_to_contract_envelope(
    source_doc: dict[str, Any],
    *,
    source_path_or_uri: str = "in_memory",
    envelope_id: str | None = None,
    component: str = "craftbio_interop",
    component_version: str = "1.0.0",
    layer: str = "package",
    kind: str | None = None,
    evidence_type: str | None = None,
    calibration_status: str | None = None,
    indications: list[str] | None = None,
    human_targets: list[str] | None = None,
    modalities: list[str] | None = None,
    uncertainty_summary: str | None = None,
    created_at: str = "2026-12-25T18:00:00Z",
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Non-destructively wrap any WP-01..WP-10 entity or handoff into a verified `craftbio-contract/1.0` envelope."""
    meta = _infer_scope_and_metadata(source_doc, component)
    orig_sha = canonical_sha256_hex(source_doc)
    orig_sv = str(source_doc.get("schema_version") or "unknown")

    final_kind = kind or meta["kind"]
    final_ev = evidence_type or meta["evidence_type"]
    final_cal = calibration_status or meta["calibration_status"]
    final_inds = indications if indications is not None else meta["indications"]
    final_targs = human_targets if human_targets is not None else meta["human_targets"]
    final_mods = modalities if modalities is not None else meta["modalities"]
    eid = envelope_id or f"ENV-{final_kind.upper()}-{orig_sha[:12]}"

    disclaimers = [MANDATORY_NON_ADVICE_DISCLAIMER]
    if isinstance(source_doc.get("disclaimer"), str) and source_doc["disclaimer"] not in disclaimers:
        disclaimers.append(source_doc["disclaimer"])

    env: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": final_kind,
        "envelope_id": eid,
        "created_at": created_at,
        "source": {
            "component": meta["component"] if component == "craftbio_interop" else component,
            "version": component_version,
            "layer": layer,
        },
        "scope": {
            "indications": final_inds,
            "human_targets": final_targs,
            "modalities": final_mods,
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": f"non_destructive_migration:{orig_sv}",
            "url_or_path": source_path_or_uri,
            "version": "1.0.0",
            "sha256": orig_sha,
            "date": created_at,
            "original_schema_version": orig_sv,
            "original_sha256": orig_sha,
        },
        "evidence_type": final_ev,
        "payload": source_doc,
        "uncertainty": {
            "level": "high" if final_cal in ("uncalibrated_pending_wp02", "not_evaluated") else "moderate",
            "summary": uncertainty_summary
            or f"Migrated non-destructively from '{orig_sv}'; calibration_status='{final_cal}'; Gate G7 wet validation pending.",
            "applicability_domain_status": "in_domain" if final_cal == "conditional_wp02" else "unknown",
        },
        "calibration_status": final_cal,
        "disclaimers": disclaimers,
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": bool(source_doc.get("synthetic_pilot", True)),
    }
    env["content_sha256"] = compute_envelope_content_sha256(env)

    vrep = validate_contract_envelope(env, allowlist_path=allowlist_path)
    if not vrep["valid"]:
        raise ValueError(f"Migrated ContractEnvelope invalid: {vrep['errors']}")
    return env


def unwrap_original_payload(envelope: dict[str, Any]) -> tuple[dict[str, Any], bool]:
    """Losslessly extract the original payload from a ContractEnvelope and verify `original_sha256`."""
    payload = envelope["payload"]
    orig_sha = (envelope.get("provenance") or {}).get("original_sha256")
    computed = canonical_sha256_hex(payload)
    return payload, (orig_sha == computed)
