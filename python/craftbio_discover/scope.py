"""Single-source-of-truth SCOPE-GUARD over WP-01 `human_target_allowlist.json`.

Invariants:
- Reads exclusively from `schemas/pnt/v1/human_target_allowlist.json` (never duplicates targets).
- Default-deny policy: missing allowlist, missing indication, out-of-scope indication, unknown
  target, or target-indication mismatch are all rejected explicitly.
- Strictly in silico Homo sapiens targets for diabetes, MASLD, and cancer.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from craftbio_pnt.schemas import ALLOWED_INDICATIONS, HumanTargetAllowlist, default_schemas_dir


class ScopeGuardError(ValueError):
    """Raised whenever a target/indication/allowlist violates WP-01/WP-03 SCOPE-GUARD."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code
        self.message = message


@dataclass(frozen=True)
class ScopeCheckResult:
    allowed: bool
    code: str
    reason: str
    target: str
    indication: str
    allowlist_path: str
    allowlist_version: str | None
    allowlist_sha256: str | None
    target_metadata: dict[str, Any] | None

    def to_dict(self) -> dict[str, Any]:
        return {
            "allowed": self.allowed,
            "code": self.code,
            "reason": self.reason,
            "target": self.target,
            "indication": self.indication,
            "allowlist_path": self.allowlist_path,
            "allowlist_version": self.allowlist_version,
            "allowlist_sha256": self.allowlist_sha256,
            "target_metadata": self.target_metadata,
        }


def default_allowlist_path() -> Path:
    """Return canonical WP-01 allowlist path (single source of truth)."""
    return default_schemas_dir() / "human_target_allowlist.json"


def load_allowlist_with_metadata(
    allowlist_path: Path | None = None,
) -> tuple[HumanTargetAllowlist, dict[str, dict[str, Any]], str, str]:
    """// SCOPE-GUARD: Load WP-01 allowlist strictly; missing or corrupt allowlist denies everything."""
    path = allowlist_path or default_allowlist_path()
    if not path.is_file():
        raise ScopeGuardError(
            "ALLOWLIST_MISSING",
            f"SCOPE-GUARD default-deny: allowlist file not found at '{path}'",
        )
    try:
        raw_bytes = path.read_bytes()
        sha256 = hashlib.sha256(raw_bytes).hexdigest()
        raw = json.loads(raw_bytes.decode("utf-8"))
        al = HumanTargetAllowlist.from_dict(raw)
    except ScopeGuardError:
        raise
    except Exception as exc:
        raise ScopeGuardError(
            "ALLOWLIST_INVALID",
            f"SCOPE-GUARD default-deny: failed to parse WP-01 allowlist '{path}': {exc}",
        ) from exc

    if not al.target_indications:
        raise ScopeGuardError(
            "ALLOWLIST_EMPTY",
            f"SCOPE-GUARD default-deny: allowlist '{path}' declares zero targets",
        )

    metadata_by_symbol: dict[str, dict[str, Any]] = {}
    for item in raw.get("targets") or []:
        sym = str(item.get("symbol") or "").strip()
        if sym:
            metadata_by_symbol[sym] = {
                "symbol": sym,
                "hgnc_id": item.get("hgnc_id"),
                "uniprot": item.get("uniprot"),
                "name": item.get("name"),
                "indications": list(item.get("indications") or []),
                "modalities_hint": list(item.get("modalities_hint") or []),
            }

    return al, metadata_by_symbol, sha256, str(path)


def check_scope(
    target: str | None,
    indication: str | None,
    *,
    allowlist_path: Path | None = None,
) -> ScopeCheckResult:
    """// SCOPE-GUARD: Validate `(target, indication)` against WP-01 allowlist with default-deny."""
    path = allowlist_path or default_allowlist_path()
    norm_target = (target or "").strip()
    norm_indication = (indication or "").strip()

    try:
        al, meta_map, sha256, resolved_path = load_allowlist_with_metadata(path)
    except ScopeGuardError as exc:
        return ScopeCheckResult(
            allowed=False,
            code=exc.code,
            reason=exc.message,
            target=norm_target,
            indication=norm_indication,
            allowlist_path=str(path),
            allowlist_version=None,
            allowlist_sha256=None,
            target_metadata=None,
        )

    if not norm_indication:
        return ScopeCheckResult(
            allowed=False,
            code="INDICATION_REQUIRED",
            reason="SCOPE-GUARD default-deny: indication is mandatory (allowed: diabetes, MASLD, cancer).",
            target=norm_target,
            indication=norm_indication,
            allowlist_path=resolved_path,
            allowlist_version=al.version,
            allowlist_sha256=sha256,
            target_metadata=None,
        )

    if norm_indication not in ALLOWED_INDICATIONS:
        return ScopeCheckResult(
            allowed=False,
            code="INDICATION_OUT_OF_SCOPE",
            reason=(
                f"SCOPE-GUARD default-deny: indication '{norm_indication}' is outside allowed scope "
                f"{list(ALLOWED_INDICATIONS)}."
            ),
            target=norm_target,
            indication=norm_indication,
            allowlist_path=resolved_path,
            allowlist_version=al.version,
            allowlist_sha256=sha256,
            target_metadata=None,
        )

    if not norm_target:
        return ScopeCheckResult(
            allowed=False,
            code="TARGET_REQUIRED",
            reason="SCOPE-GUARD default-deny: human target HGNC symbol is mandatory.",
            target=norm_target,
            indication=norm_indication,
            allowlist_path=resolved_path,
            allowlist_version=al.version,
            allowlist_sha256=sha256,
            target_metadata=None,
        )

    if not al.contains_symbol(norm_target):
        return ScopeCheckResult(
            allowed=False,
            code="TARGET_OUT_OF_SCOPE",
            reason=(
                f"SCOPE-GUARD default-deny: target '{norm_target}' is not present in WP-01 "
                f"Homo sapiens allowlist v{al.version} ({len(al.target_indications)} targets)."
            ),
            target=norm_target,
            indication=norm_indication,
            allowlist_path=resolved_path,
            allowlist_version=al.version,
            allowlist_sha256=sha256,
            target_metadata=None,
        )

    if not al.is_allowed(norm_target, norm_indication):
        permitted = sorted(al.target_indications[norm_target])
        return ScopeCheckResult(
            allowed=False,
            code="TARGET_INDICATION_MISMATCH",
            reason=(
                f"SCOPE-GUARD default-deny: human target '{norm_target}' is allowlisted for "
                f"{permitted}, not '{norm_indication}'."
            ),
            target=norm_target,
            indication=norm_indication,
            allowlist_path=resolved_path,
            allowlist_version=al.version,
            allowlist_sha256=sha256,
            target_metadata=meta_map.get(norm_target),
        )

    return ScopeCheckResult(
        allowed=True,
        code="SCOPE_ALLOWED",
        reason=(
            f"Authorized Homo sapiens target '{norm_target}' for indication '{norm_indication}' "
            f"(WP-01 allowlist v{al.version})."
        ),
        target=norm_target,
        indication=norm_indication,
        allowlist_path=resolved_path,
        allowlist_version=al.version,
        allowlist_sha256=sha256,
        target_metadata=meta_map.get(norm_target),
    )


def enforce_scope(
    target: str | None,
    indication: str | None,
    *,
    allowlist_path: Path | None = None,
) -> ScopeCheckResult:
    """// SCOPE-GUARD: Enforce `(target, indication)` against WP-01 allowlist or raise ScopeGuardError."""
    res = check_scope(target, indication, allowlist_path=allowlist_path)
    if not res.allowed:
        raise ScopeGuardError(res.code, res.reason)
    return res
