"""WP-10 Additive `CampaignState` v1.2.0 Schema Loader & Validator (Compatible with v1.0.0 & v1.1.0)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from craftbio_discover.scope import ScopeGuardError, enforce_scope
from craftbio_regulatory.guardrails import (
    PrivacyGuardViolationError,
    ProhibitedActionError,
    RegulatoryDisclaimerViolationError,
    assert_wp09_invariants,
)

CAMPAIGN_STATE_SCHEMA_VERSION = "craftbio-pnt/1.2"


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def campaign_state_schema_path() -> Path:
    return _repo_root() / "schemas" / "pnt" / "v1.2" / "campaign_state.schema.json"


def validate_campaign_state(
    doc: dict[str, Any],
    *,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Validate a WP-10 `CampaignState` v1.2.0 document against JSON Schema + scope/guardrail invariants."""
    errors: list[str] = []
    if not isinstance(doc, dict):
        return {"valid": False, "errors": ["CampaignState must be a JSON object"]}

    # JSON Schema Draft 2020-12 validation when jsonschema is available
    schema = json.loads(campaign_state_schema_path().read_text(encoding="utf-8"))
    try:
        import jsonschema  # type: ignore

        validator = jsonschema.Draft202012Validator(schema)
        for err in sorted(validator.iter_errors(doc), key=lambda e: list(e.absolute_path)):
            path = ".".join(str(p) for p in err.absolute_path) or "$"
            errors.append(f"[SCHEMA_ERROR] ({path}): {err.message}")
    except ImportError:
        # Pure-stdlib required-key fallback
        for req in schema.get("required", []):
            if req not in doc:
                errors.append(f"[MISSING_REQUIRED] missing '{req}'")

    # // SCOPE-GUARD: Verify schema_version, guardrails, privacy, anti-certainty & allowlist on every pilot
    if doc.get("schema_version") != CAMPAIGN_STATE_SCHEMA_VERSION:
        errors.append(f"[VERSION_MISMATCH] expected '{CAMPAIGN_STATE_SCHEMA_VERSION}'")

    g = doc.get("guardrails") if isinstance(doc.get("guardrails"), dict) else {}
    for flag in ("purchasing_enabled", "shipping_enabled", "wet_execution_enabled", "regulatory_submission_enabled"):
        if g.get(flag) is not False:
            errors.append(f"[GUARDRAIL_VIOLATION] guardrails.{flag} MUST be false")
    for flag in ("in_silico_only", "descriptor_only", "somatic_only", "compliance_gate_verified", "not_legal_regulatory_or_investment_advice"):
        if g.get(flag) is not True:
            errors.append(f"[GUARDRAIL_VIOLATION] guardrails.{flag} MUST be true")

    try:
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

    for p in doc.get("pilots") or []:
        if isinstance(p, dict):
            try:
                enforce_scope(
                    str(p.get("human_target") or ""),
                    str(p.get("indication") or ""),
                    allowlist_path=allowlist_path,
                )
            except ScopeGuardError as exc:
                errors.append(f"[SCOPE_GUARD] pilot '{p.get('pilot_slug')}': {exc}")

    return {"valid": len(errors) == 0, "errors": errors, "schema_version": CAMPAIGN_STATE_SCHEMA_VERSION}
