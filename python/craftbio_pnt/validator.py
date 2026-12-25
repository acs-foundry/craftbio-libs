"""WP-01 schema, semantic, SCOPE-GUARD, privacy, and sandboxed file validator."""

from __future__ import annotations

import json
import os
import re
import stat
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex, sha256_hex_bytes
from craftbio_pnt.schemas import (
    ALLOWED_GATES,
    ALLOWED_INDICATIONS,
    LEDGER_SCHEMA_VERSION,
    PNT_SCHEMA_VERSION,
    HumanTargetAllowlist,
    load_allowlist,
    normalize_schema_name,
    validate_against_json_schema,
)

MAX_PNT_FILE_BYTES = 16 * 1024 * 1024

# SCOPE-GUARD: Modalities requiring explicit somatic_only=true confirmation.
SOMATIC_GUARDED_MODALITIES: frozenset[str] = frozenset(
    {
        "somatic_crispr_cas9",
        "somatic_base_editing",
        "somatic_prime_editing",
        "somatic_cas12_cas13",
        "somatic_adar",
        "plasmid_dna_vector",
        "viral_vector_aav",
    }
)

# SCOPE-GUARD: Forbidden clinical PII keys aligned with craftbio-curator/curator/lint.py & Rust.
FORBIDDEN_PII_KEYS: frozenset[str] = frozenset(
    {
        "patient_name",
        "nombre_paciente",
        "apellidos",
        "dni",
        "nie",
        "nhc",
        "mrn",
        "fecha_nacimiento",
        "date_of_birth",
        "dob",
        "telefono",
        "email",
        "direccion",
    }
)

_HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
_EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
_DNI_NIE_RE = re.compile(r"\b[XYZ]?\d{7,8}[A-HJ-NP-TV-Z]\b")


@dataclass(frozen=True)
class ValidationErrorDetail:
    code: str
    message: str
    retryable: bool = False
    valid_values: tuple[str, ...] = ()
    field: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "code": self.code,
            "message": self.message,
            "retryable": self.retryable,
            "valid_values": list(self.valid_values),
            "field": self.field,
        }


@dataclass(frozen=True)
class ValidationReport:
    valid: bool
    schema: str
    schema_version: str
    canonical_sha256: str | None
    errors: tuple[ValidationErrorDetail, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "valid": self.valid,
            "schema": self.schema,
            "schema_version": self.schema_version,
            "canonical_sha256": self.canonical_sha256,
            "errors": [e.to_dict() for e in self.errors],
        }


def resolve_sandbox_root(explicit_root: Path | None = None) -> Path | None:
    if explicit_root is not None:
        return explicit_root.resolve(strict=True)
    for key in ("CRAFTBIO_PNT_READ_ROOT", "CRAFTBIO_PNT_SANDBOX_ROOT"):
        env_val = os.environ.get(key, "").strip()
        if env_val:
            return Path(env_val).resolve(strict=True)
    return None


def resolve_write_sandbox_root(explicit_root: Path | None = None) -> Path | None:
    if explicit_root is not None:
        return explicit_root.resolve(strict=True)
    for key in ("CRAFTBIO_PNT_WRITE_ROOT", "CRAFTBIO_PNT_SANDBOX_ROOT"):
        env_val = os.environ.get(key, "").strip()
        if env_val:
            return Path(env_val).resolve(strict=True)
    return None


def assert_path_within_sandbox(path: Path, sandbox_root: Path) -> Path:
    """Enforce no traversal (`..`), no symlinks, and strict confinement inside `sandbox_root`."""
    raw_str = str(path)
    if "\x00" in raw_str:
        raise ValueError("NUL byte rejected in path")
    root = sandbox_root.resolve(strict=True)
    candidate = path if path.is_absolute() else (root / path)
    if ".." in candidate.parts:
        raise ValueError(f"path traversal '..' rejected in '{path}'")
    try:
        rel = candidate.relative_to(root)
    except ValueError as exc:
        raise ValueError(f"path '{path}' escapes sandbox root '{root}'") from exc
    cur = root
    for part in rel.parts:
        cur = cur / part
        if cur.is_symlink():
            raise ValueError(f"symbolic link forbidden inside sandbox: '{cur}'")
    return candidate


def read_text_bounded(path: Path, sandbox_root: Path | None = None) -> str:
    """Read UTF-8 text from a regular, non-symlink file within `MAX_PNT_FILE_BYTES`."""
    target = assert_path_within_sandbox(path, sandbox_root) if sandbox_root is not None else path
    try:
        st = os.lstat(target)
    except OSError as exc:
        raise ValueError(f"cannot inspect '{target}': {exc}") from exc
    if stat.S_ISLNK(st.st_mode):
        raise ValueError(f"symbolic link input rejected: '{target}'")
    if not stat.S_ISREG(st.st_mode):
        raise ValueError(f"refusing non-regular file '{target}'")
    if st.st_size > MAX_PNT_FILE_BYTES:
        raise ValueError(
            f"file '{target}' exceeds {MAX_PNT_FILE_BYTES} byte cap ({st.st_size} bytes)"
        )
    data = target.read_bytes()
    if len(data) > MAX_PNT_FILE_BYTES:
        raise ValueError(f"file '{target}' exceeded byte cap while reading")
    return data.decode("utf-8")


# SCOPE-GUARD: Recursive PII & clinical_identifiable detector.
def _scan_privacy(obj: Any, path: str, errors: list[ValidationErrorDetail]) -> None:
    if isinstance(obj, dict):
        for k, v in obj.items():
            cur = f"{path}.{k}" if path else str(k)
            kl = str(k).strip().lower()
            if kl in FORBIDDEN_PII_KEYS:
                errors.append(
                    ValidationErrorDetail(
                        code="PII_DETECTED",
                        message=f"forbidden clinical PII key '{k}' detected at '{cur}'",
                        field=cur,
                    )
                )
            if kl in {"data_tier", "privacy_tier"} and v == "clinical_identifiable":
                errors.append(
                    ValidationErrorDetail(
                        code="PRIVACY_IDENTIFIABLE_BLOCKED",
                        message=f"clinical_identifiable data tier is strictly prohibited at '{cur}'",
                        valid_values=("public_only", "synthetic", "clinical_anon_local"),
                        field=cur,
                    )
                )
            _scan_privacy(v, cur, errors)
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            _scan_privacy(item, f"{path}[{idx}]", errors)
    elif isinstance(obj, str):
        if _EMAIL_RE.search(obj):
            errors.append(
                ValidationErrorDetail(
                    code="PII_DETECTED",
                    message=f"potential direct email PII detected at '{path}'",
                    field=path or None,
                )
            )
        if _DNI_NIE_RE.search(obj):
            errors.append(
                ValidationErrorDetail(
                    code="PII_DETECTED",
                    message=f"potential DNI/NIE personal identifier detected at '{path}'",
                    field=path or None,
                )
            )


def _classify_schema_error(path: str, message: str) -> ValidationErrorDetail:
    lower = message.lower()
    if "additional properties are not allowed" in lower:
        code = "UNKNOWN_FIELD"
    elif "'indication' is a required property" in lower:
        code = "MISSING_INDICATION"
    elif path.endswith("indication") and ("is not one of" in lower or "expected" in lower):
        code = "INVALID_INDICATION"
    elif (
        "'provenance' is a required property" in lower
        or "'source' is a required property" in lower
        or "'tool' is a required property" in lower
        or "'tool_version' is a required property" in lower
        or "'raw_data_refs' is a required property" in lower
    ):
        code = "MISSING_PROVENANCE"
    elif (
        "'gate_ref' is a required property" in lower
        or "'gate' is a required property" in lower
        or "'decisions' is a required property" in lower
    ):
        code = "MISSING_GATE"
    elif path.endswith(("gate_ref", "gate", "target_gate")):
        code = "INVALID_GATE"
    elif path.endswith(
        (
            "sha256",
            "protocol_sha256",
            "source_sha256",
            "payload_sha256",
            "prev_chain_sha256",
            "entry_sha256",
            "chain_sha256",
        )
    ):
        code = "INVALID_SHA256"
    elif "is not of type" in lower or "expected type" in lower:
        code = "TYPE_MISMATCH"
    elif "model_card_ref" in path:
        code = "PREDICTION_MISSING_MODEL_CARD"
    elif "somatic_only" in path:
        code = "SOMATIC_ONLY_REQUIRED"
    elif "in_silico_only" in path:
        code = "OUT_OF_SCOPE_EXECUTION"
    elif "descriptor_only" in path:
        code = "OUT_OF_SCOPE_NON_DESCRIPTOR"
    elif "human_approval_required" in path:
        code = "APPROVAL_REQUIRED_FLAG_MISSING"
    else:
        code = "SCHEMA_VALIDATION_ERROR"
    return ValidationErrorDetail(code=code, message=message, field=path or None)


def _check_target_allowlist(
    target: Any,
    indication: Any,
    field: str,
    allowlist: HumanTargetAllowlist,
    errors: list[ValidationErrorDetail],
) -> None:
    # SCOPE-GUARD: Target must be an allowlisted human gene authorized for the declared indication.
    if not isinstance(target, str) or not isinstance(indication, str):
        return
    if indication not in ALLOWED_INDICATIONS:
        return
    if not allowlist.is_allowed(target, indication):
        if allowlist.contains_symbol(target):
            msg = (
                f"human_target '{target}' is not authorized for indication '{indication}' "
                "in the scope allowlist"
            )
        else:
            msg = (
                f"human_target '{target}' is outside the authorized human target allowlist "
                "(requires human review)"
            )
        errors.append(
            ValidationErrorDetail(code="TARGET_OUT_OF_SCOPE", message=msg, field=field)
        )


def _check_scope_flags(
    flags: Any,
    modality: Any,
    prefix: str,
    errors: list[ValidationErrorDetail],
) -> None:
    # SCOPE-GUARD: ComplianceGate, somatic-only, descriptor-only invariants.
    if not isinstance(flags, dict):
        return
    if flags.get("compliance_gate_status") == "blocked":
        errors.append(
            ValidationErrorDetail(
                code="COMPLIANCE_GATE_BLOCKED",
                message=f"{prefix}.compliance_gate_status is 'blocked'; cannot pass validation",
                valid_values=("pending", "allowed"),
                field=f"{prefix}.compliance_gate_status",
            )
        )
    if isinstance(modality, str) and modality in SOMATIC_GUARDED_MODALITIES:
        if flags.get("somatic_only") is not True:
            errors.append(
                ValidationErrorDetail(
                    code="SOMATIC_ONLY_REQUIRED",
                    message=(
                        f"modality '{modality}' requires {prefix}.somatic_only=true "
                        "(non-somatic editing/vectors are out of scope)"
                    ),
                    valid_values=("true",),
                    field=f"{prefix}.somatic_only",
                )
            )


def _check_semantic_rules(
    data: dict[str, Any],
    schema_name: str,
    allowlist: HumanTargetAllowlist,
    errors: list[ValidationErrorDetail],
    prefix: str = "",
) -> None:
    def fpath(name: str) -> str:
        return f"{prefix}.{name}" if prefix else name

    if schema_name in {
        "ProtocolPNT",
        "TherapeuticCandidate",
        "Campaign",
        "AssayResult",
        "EvidenceItem",
        "GateDecision",
        "LedgerEntry",
    }:
        _check_target_allowlist(
            data.get("human_target"),
            data.get("indication"),
            fpath("human_target"),
            allowlist,
            errors,
        )

    if schema_name == "EvidenceItem":
        if data.get("type") == "predicted":
            mc = data.get("model_card_ref")
            if not isinstance(mc, str) or not mc.strip():
                errors.append(
                    ValidationErrorDetail(
                        code="PREDICTION_MISSING_MODEL_CARD",
                        message=f"{fpath('model_card_ref')} is required when type is 'predicted'",
                        field=fpath("model_card_ref"),
                    )
                )

    elif schema_name == "ProtocolPNT":
        _check_scope_flags(data.get("scope_flags"), data.get("modality"), fpath("scope_flags"), errors)

    elif schema_name == "AssayResult":
        sample = data.get("sample")
        if isinstance(sample, dict):
            if sample.get("data_tier") == "clinical_anon_local" and sample.get("anonymized_local") is not True:
                errors.append(
                    ValidationErrorDetail(
                        code="PRIVACY_LOCAL_ANON_REQUIRED",
                        message="clinical_anon_local samples must set sample.anonymized_local=true",
                        valid_values=("true",),
                        field=fpath("sample.anonymized_local"),
                    )
                )

    elif schema_name == "ModelCard":
        ad = data.get("applicability_domain")
        if isinstance(ad, dict):
            inds = [i for i in (ad.get("indications") or []) if isinstance(i, str)]
            targets = ad.get("human_targets")
            if isinstance(targets, list):
                for idx, tgt in enumerate(targets):
                    if isinstance(tgt, str) and inds and not any(allowlist.is_allowed(tgt, ind) for ind in inds):
                        errors.append(
                            ValidationErrorDetail(
                                code="TARGET_OUT_OF_SCOPE",
                                message=(
                                    f"applicability_domain.human_targets[{idx}] ('{tgt}') "
                                    "is not in the allowlist for the declared indications"
                                ),
                                field=fpath(f"applicability_domain.human_targets[{idx}]"),
                            )
                        )

    elif schema_name == "TherapeuticCandidate":
        _check_scope_flags(data.get("scope_flags"), data.get("modality"), fpath("scope_flags"), errors)
        tpp = data.get("TPP")
        ind = data.get("indication")
        if isinstance(tpp, dict) and isinstance(ind, str) and ind in ALLOWED_INDICATIONS:
            tpp_ind = tpp.get("target_indication")
            if isinstance(tpp_ind, str) and tpp_ind != ind:
                errors.append(
                    ValidationErrorDetail(
                        code="INDICATION_MISMATCH",
                        message=(
                            f"{fpath('TPP.target_indication')} ('{tpp_ind}') "
                            f"does not match entity indication ('{ind}')"
                        ),
                        valid_values=(ind,),
                        field=fpath("TPP.target_indication"),
                    )
                )
        for idx, ev in enumerate(data.get("evidence") or []):
            if isinstance(ev, dict):
                _check_semantic_rules(ev, "EvidenceItem", allowlist, errors, prefix=fpath(f"evidence[{idx}]"))

    elif schema_name == "Campaign":
        _check_scope_flags(data.get("scope_flags"), data.get("modality"), fpath("scope_flags"), errors)
        tpp = data.get("TPP")
        ind = data.get("indication")
        if isinstance(tpp, dict) and isinstance(ind, str) and ind in ALLOWED_INDICATIONS:
            tpp_ind = tpp.get("target_indication")
            if isinstance(tpp_ind, str) and tpp_ind != ind:
                errors.append(
                    ValidationErrorDetail(
                        code="INDICATION_MISMATCH",
                        message=(
                            f"{fpath('TPP.target_indication')} ('{tpp_ind}') "
                            f"does not match campaign indication ('{ind}')"
                        ),
                        valid_values=(ind,),
                        field=fpath("TPP.target_indication"),
                    )
                )
        for idx, cand in enumerate(data.get("candidates") or []):
            if isinstance(cand, dict):
                _check_semantic_rules(
                    cand, "TherapeuticCandidate", allowlist, errors, prefix=fpath(f"candidates[{idx}]")
                )
        approved_gates: set[str] = set()
        for idx, gd in enumerate(data.get("decisions") or []):
            if isinstance(gd, dict):
                _check_semantic_rules(
                    gd, "GateDecision", allowlist, errors, prefix=fpath(f"decisions[{idx}]")
                )
                if gd.get("decision") in {"pass", "conditional_pass"} and isinstance(gd.get("gate"), str):
                    approved_gates.add(gd["gate"])
        for g in data.get("gates_passed") or []:
            if isinstance(g, str) and g in ALLOWED_GATES and g not in approved_gates:
                errors.append(
                    ValidationErrorDetail(
                        code="UNSUPPORTED_GATE_PASS",
                        message=(
                            f"gates_passed claims '{g}' passed without a corresponding "
                            "pass/conditional_pass GateDecision"
                        ),
                        field=fpath("gates_passed"),
                    )
                )

    elif schema_name == "LedgerEntry":
        etype = data.get("entity_type")
        payload = data.get("payload")
        if isinstance(etype, str) and etype != "LedgerEntry" and isinstance(payload, dict):
            try:
                sub = validate_entity(payload, etype, allowlist=allowlist)
                if not sub.valid:
                    for se in sub.errors:
                        errors.append(
                            ValidationErrorDetail(
                                code=se.code,
                                message=f"payload: {se.message}",
                                retryable=se.retryable,
                                valid_values=se.valid_values,
                                field=fpath(f"payload.{se.field}") if se.field else fpath("payload"),
                            )
                        )
            except ValueError as exc:
                errors.append(
                    ValidationErrorDetail(
                        code="INVALID_ENTITY_TYPE",
                        message=str(exc),
                        field=fpath("entity_type"),
                    )
                )
        if isinstance(payload, dict) and isinstance(data.get("payload_sha256"), str):
            actual_p = canonical_sha256_hex(payload)
            if actual_p != data["payload_sha256"]:
                errors.append(
                    ValidationErrorDetail(
                        code="HASH_MISMATCH",
                        message=(
                            f"payload_sha256 mismatch: declared {data['payload_sha256']}, "
                            f"actual {actual_p}"
                        ),
                        field=fpath("payload_sha256"),
                    )
                )
        if isinstance(data.get("entry_sha256"), str):
            stripped = {k: v for k, v in data.items() if k not in {"entry_sha256", "chain_sha256"}}
            actual_e = canonical_sha256_hex(stripped)
            if actual_e != data["entry_sha256"]:
                errors.append(
                    ValidationErrorDetail(
                        code="HASH_MISMATCH",
                        message=(
                            f"entry_sha256 mismatch: declared {data['entry_sha256']}, "
                            f"actual {actual_e}"
                        ),
                        field=fpath("entry_sha256"),
                    )
                )
        if (
            isinstance(data.get("prev_chain_sha256"), str)
            and isinstance(data.get("seq"), int)
            and isinstance(data.get("entry_sha256"), str)
            and isinstance(data.get("chain_sha256"), str)
        ):
            material = (
                f"{LEDGER_SCHEMA_VERSION}|{data['prev_chain_sha256']}|"
                f"{data['seq']}|{data['entry_sha256']}"
            ).encode("utf-8")
            expected_c = sha256_hex_bytes(material)
            if expected_c != data["chain_sha256"]:
                errors.append(
                    ValidationErrorDetail(
                        code="CHAIN_HASH_MISMATCH",
                        message=(
                            f"chain_sha256 mismatch: declared {data['chain_sha256']}, "
                            f"expected {expected_c}"
                        ),
                        field=fpath("chain_sha256"),
                    )
                )


def _dedupe_errors(errors: list[ValidationErrorDetail]) -> tuple[ValidationErrorDetail, ...]:
    seen: set[tuple[str, str | None, str]] = set()
    out: list[ValidationErrorDetail] = []
    for e in errors:
        key = (e.code, e.field, e.message)
        if key not in seen:
            seen.add(key)
            out.append(e)
    return tuple(out)


def validate_entity(
    data: Any,
    schema_name: str,
    *,
    allowlist: HumanTargetAllowlist | None = None,
    schemas_dir: Path | None = None,
) -> ValidationReport:
    """Validate an in-memory Python object against a WP-01 JSON Schema + semantic/scope rules."""
    canonical = normalize_schema_name(schema_name)
    al = allowlist or load_allowlist()
    expected_ver = LEDGER_SCHEMA_VERSION if canonical == "LedgerEntry" else PNT_SCHEMA_VERSION
    errors: list[ValidationErrorDetail] = []

    if not isinstance(data, dict):
        errors.append(
            ValidationErrorDetail(
                code="TYPE_MISMATCH",
                message="JSON root document must be an object",
            )
        )
        return ValidationReport(
            valid=False,
            schema=canonical,
            schema_version=expected_ver,
            canonical_sha256=None,
            errors=tuple(errors),
        )

    # SCOPE-GUARD: Always scan for PII / clinical_identifiable first.
    _scan_privacy(data, "", errors)

    for path, msg in validate_against_json_schema(data, canonical, schemas_dir=schemas_dir):
        errors.append(_classify_schema_error(path, msg))

    _check_semantic_rules(data, canonical, al, errors)

    deduped = _dedupe_errors(errors)
    if deduped:
        return ValidationReport(
            valid=False,
            schema=canonical,
            schema_version=expected_ver,
            canonical_sha256=None,
            errors=deduped,
        )

    return ValidationReport(
        valid=True,
        schema=canonical,
        schema_version=expected_ver,
        canonical_sha256=canonical_sha256_hex(data),
        errors=(),
    )


def validate_file(
    path: Path,
    schema_name: str,
    *,
    allowlist: HumanTargetAllowlist | None = None,
    sandbox_root: Path | None = None,
    schemas_dir: Path | None = None,
) -> ValidationReport:
    """Read and validate a JSON file on disk against a WP-01 schema."""
    canonical = normalize_schema_name(schema_name)
    expected_ver = LEDGER_SCHEMA_VERSION if canonical == "LedgerEntry" else PNT_SCHEMA_VERSION
    try:
        text = read_text_bounded(path, sandbox_root=sandbox_root)
    except ValueError as exc:
        lower_exc = str(exc).lower()
        is_sbx = any(
            tok in lower_exc
            for tok in ("sandbox", "symlink", "symbolic link", "traversal", "escapes", "nul byte")
        )
        code = "SANDBOX_ERROR" if is_sbx else "IO_ERROR"
        return ValidationReport(
            valid=False,
            schema=canonical,
            schema_version=expected_ver,
            canonical_sha256=None,
            errors=(ValidationErrorDetail(code=code, message=str(exc)),),
        )
    try:
        parsed = json.loads(text)
    except json.JSONDecodeError as exc:
        return ValidationReport(
            valid=False,
            schema=canonical,
            schema_version=expected_ver,
            canonical_sha256=None,
            errors=(
                ValidationErrorDetail(
                    code="INVALID_JSON",
                    message=f"JSON parse error in '{path}': {exc}",
                ),
            ),
        )
    return validate_entity(parsed, canonical, allowlist=allowlist, schemas_dir=schemas_dir)
