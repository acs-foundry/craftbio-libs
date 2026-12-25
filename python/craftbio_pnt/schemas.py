"""Versioned JSON Schema loader, human target allowlist, and Draft 2020-12 validator."""

from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

try:
    import jsonschema
    from jsonschema import Draft202012Validator
except ImportError:  # pragma: no cover - fallback when jsonschema is absent in bare system python
    jsonschema = None
    Draft202012Validator = None

PNT_SCHEMA_VERSION = "craftbio-pnt/1.0"
LEDGER_SCHEMA_VERSION = "craftbio-pnt-ledger/1.0"
PNT_SCHEMA_SEMVER = "1.0.0"

# SCOPE-GUARD: Authorized therapeutic indications only.
ALLOWED_INDICATIONS: tuple[str, ...] = ("diabetes", "MASLD", "cancer")
ALLOWED_GATES: tuple[str, ...] = (
    "G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10"
)

SCHEMA_FILENAMES: dict[str, str] = {
    "ProtocolPNT": "protocol_pnt.schema.json",
    "TherapeuticCandidate": "therapeutic_candidate.schema.json",
    "Campaign": "campaign.schema.json",
    "AssayResult": "assay_result.schema.json",
    "EvidenceItem": "evidence_item.schema.json",
    "ModelCard": "model_card.schema.json",
    "GateDecision": "gate_decision.schema.json",
    "LedgerEntry": "ledger_entry.schema.json",
}

SCHEMA_ALIASES: dict[str, str] = {
    "protocolpnt": "ProtocolPNT",
    "protocol_pnt": "ProtocolPNT",
    "protocol-pnt": "ProtocolPNT",
    "therapeuticcandidate": "TherapeuticCandidate",
    "therapeutic_candidate": "TherapeuticCandidate",
    "therapeutic-candidate": "TherapeuticCandidate",
    "campaign": "Campaign",
    "assayresult": "AssayResult",
    "assay_result": "AssayResult",
    "assay-result": "AssayResult",
    "evidenceitem": "EvidenceItem",
    "evidence_item": "EvidenceItem",
    "evidence-item": "EvidenceItem",
    "modelcard": "ModelCard",
    "model_card": "ModelCard",
    "model-card": "ModelCard",
    "gatedecision": "GateDecision",
    "gate_decision": "GateDecision",
    "gate-decision": "GateDecision",
    "ledgerentry": "LedgerEntry",
    "ledger_entry": "LedgerEntry",
    "ledger-entry": "LedgerEntry",
}


def default_schemas_dir() -> Path:
    """Return path to `schemas/pnt/v1/` in the `craftbio-libs` repository."""
    return Path(__file__).resolve().parents[2] / "schemas" / "pnt" / "v1"


def normalize_schema_name(raw: str) -> str:
    key = raw.strip()
    if key in SCHEMA_FILENAMES:
        return key
    alias = SCHEMA_ALIASES.get(key.lower())
    if alias:
        return alias
    valid = ", ".join(SCHEMA_FILENAMES.keys())
    raise ValueError(f"unknown schema type '{raw}' (expected one of: {valid})")


def load_schema(schema_name: str, schemas_dir: Path | None = None) -> dict[str, Any]:
    canonical = normalize_schema_name(schema_name)
    base = schemas_dir or default_schemas_dir()
    path = base / SCHEMA_FILENAMES[canonical]
    return json.loads(path.read_text(encoding="utf-8"))


@dataclass(frozen=True)
class HumanTargetAllowlist:
    schema_version: str
    version: str
    species: str
    allowed_indications: tuple[str, ...]
    policy: str
    target_indications: dict[str, frozenset[str]]

    @classmethod
    def from_dict(cls, raw: dict[str, Any]) -> HumanTargetAllowlist:
        # SCOPE-GUARD: Allowlist must be strictly Homo sapiens and in-scope indications only.
        species = str(raw.get("species") or "").strip()
        if species != "Homo sapiens":
            raise ValueError(f"allowlist species must be 'Homo sapiens' (got '{species}')")
        allowed_inds = tuple(str(i) for i in raw.get("allowed_indications") or [])
        for ind in allowed_inds:
            if ind not in ALLOWED_INDICATIONS:
                raise ValueError(f"allowlist contains out-of-scope indication '{ind}'")
        mapping: dict[str, frozenset[str]] = {}
        for item in raw.get("targets") or []:
            sym = str(item.get("symbol") or "").strip()
            if not sym:
                raise ValueError("allowlist target has empty symbol")
            inds = [str(i) for i in item.get("indications") or []]
            for ind in inds:
                if ind not in ALLOWED_INDICATIONS:
                    raise ValueError(
                        f"allowlist target '{sym}' lists out-of-scope indication '{ind}'"
                    )
            mapping[sym] = frozenset(inds)
        return cls(
            schema_version=str(raw.get("schema_version") or ""),
            version=str(raw.get("version") or ""),
            species=species,
            allowed_indications=allowed_inds,
            policy=str(raw.get("policy") or ""),
            target_indications=mapping,
        )

    def is_allowed(self, symbol: str, indication: str) -> bool:
        # SCOPE-GUARD: Exact uppercase HGNC symbol bound to therapeutic indication.
        inds = self.target_indications.get(symbol)
        return inds is not None and indication in inds

    def contains_symbol(self, symbol: str) -> bool:
        return symbol in self.target_indications


def load_allowlist(path: Path | None = None) -> HumanTargetAllowlist:
    target_path = path or (default_schemas_dir() / "human_target_allowlist.json")
    raw = json.loads(target_path.read_text(encoding="utf-8"))
    return HumanTargetAllowlist.from_dict(raw)


def _resolve_local_ref(root_schema: dict[str, Any], ref: str) -> dict[str, Any]:
    if not ref.startswith("#/"):
        raise ValueError(f"only local JSON pointer refs are supported offline (got '{ref}')")
    node: Any = root_schema
    for part in ref[2:].split("/"):
        node = node[part]
    return node


def _is_json_type(value: Any, expected: str) -> bool:
    if expected == "object":
        return isinstance(value, dict)
    if expected == "array":
        return isinstance(value, list)
    if expected == "string":
        return isinstance(value, str)
    if expected == "boolean":
        return isinstance(value, bool)
    if expected == "null":
        return value is None
    if expected == "integer":
        return isinstance(value, int) and not isinstance(value, bool)
    if expected == "number":
        return isinstance(value, (int, float)) and not isinstance(value, bool)
    return True


def _fallback_validate(
    instance: Any,
    schema: dict[str, Any],
    root_schema: dict[str, Any],
    path: str = "",
) -> list[tuple[str, str]]:
    """Stdlib fallback validator for the Draft 2020-12 subset used in WP-01 schemas."""
    if "$ref" in schema:
        schema = _resolve_local_ref(root_schema, schema["$ref"])

    errs: list[tuple[str, str]] = []
    if "const" in schema:
        expected = schema["const"]
        if type(instance) is not type(expected) or instance != expected:
            errs.append((path, f"expected constant value {expected!r}, got {instance!r}"))
            return errs
    if "enum" in schema:
        if not any(type(instance) is type(opt) and instance == opt for opt in schema["enum"]):
            errs.append((path, f"value {instance!r} is not one of {schema['enum']!r}"))
            return errs
    if "oneOf" in schema:
        matches = sum(
            1
            for sub in schema["oneOf"]
            if len(_fallback_validate(instance, sub, root_schema, path)) == 0
        )
        if matches != 1:
            errs.append((path, f"value {instance!r} failed oneOf constraint"))
            return errs
    if "type" in schema and not _is_json_type(instance, schema["type"]):
        errs.append((path, f"expected type '{schema['type']}', got {type(instance).__name__}"))
        return errs

    if isinstance(instance, str):
        if "minLength" in schema and len(instance) < int(schema["minLength"]):
            errs.append((path, f"string shorter than minLength {schema['minLength']}"))
        if "pattern" in schema and re.search(schema["pattern"], instance) is None:
            errs.append((path, f"string '{instance}' does not match pattern '{schema['pattern']}'"))
    elif isinstance(instance, (int, float)) and not isinstance(instance, bool):
        if "minimum" in schema and instance < schema["minimum"]:
            errs.append((path, f"value {instance} is less than minimum {schema['minimum']}"))
        if "maximum" in schema and instance > schema["maximum"]:
            errs.append((path, f"value {instance} exceeds maximum {schema['maximum']}"))
    elif isinstance(instance, list):
        if "minItems" in schema and len(instance) < int(schema["minItems"]):
            errs.append((path, f"array shorter than minItems {schema['minItems']}"))
        if schema.get("uniqueItems"):
            seen = [json.dumps(x, sort_keys=True) for x in instance]
            if len(seen) != len(set(seen)):
                errs.append((path, "array items must be unique"))
        if "items" in schema:
            for idx, item in enumerate(instance):
                errs.extend(_fallback_validate(item, schema["items"], root_schema, f"{path}[{idx}]"))
    elif isinstance(instance, dict):
        if "minProperties" in schema and len(instance) < int(schema["minProperties"]):
            errs.append((path, f"object has fewer than minProperties {schema['minProperties']}"))
        for req in schema.get("required") or []:
            if req not in instance:
                child = f"{path}.{req}" if path else req
                errs.append((child, f"'{req}' is a required property"))
        props = schema.get("properties") or {}
        addl = schema.get("additionalProperties", True)
        for key, val in instance.items():
            child = f"{path}.{key}" if path else key
            if key in props:
                errs.extend(_fallback_validate(val, props[key], root_schema, child))
            elif addl is False:
                errs.append((child, f"Additional properties are not allowed ('{key}' was unexpected)"))
            elif isinstance(addl, dict):
                errs.extend(_fallback_validate(val, addl, root_schema, child))

    for sub in schema.get("allOf") or []:
        if "if" in sub:
            if len(_fallback_validate(instance, sub["if"], root_schema, path)) == 0 and "then" in sub:
                errs.extend(_fallback_validate(instance, sub["then"], root_schema, path))
        else:
            errs.extend(_fallback_validate(instance, sub, root_schema, path))

    return errs


def validate_against_json_schema(
    data: Any,
    schema_name: str,
    schemas_dir: Path | None = None,
) -> list[tuple[str, str]]:
    """Validate `data` against the versioned Draft 2020-12 JSON Schema file."""
    schema = load_schema(schema_name, schemas_dir=schemas_dir)
    if Draft202012Validator is not None:
        validator = Draft202012Validator(schema)
        out: list[tuple[str, str]] = []
        for err in sorted(validator.iter_errors(data), key=lambda e: list(e.absolute_path)):
            path = ".".join(str(p) for p in err.absolute_path)
            out.append((path, err.message))
        return out
    return _fallback_validate(data, schema, schema, "")
