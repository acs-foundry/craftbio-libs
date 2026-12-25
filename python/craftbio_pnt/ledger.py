"""Append-only hash-chained JSONL evidence and gate-decision ledger.

Cryptographic hash formulas are identical 1:1 with Rust `craftbio_kb::pnt`:
- `payload_sha256 = sha256(canonical_json_bytes(entry["payload"]))`
- `entry_sha256   = sha256(canonical_json_bytes(entry without entry_sha256/chain_sha256))`
- `chain_sha256   = sha256(f"craftbio-pnt-ledger/1.0|{prev_chain_sha256}|{seq}|{entry_sha256}")`
"""

from __future__ import annotations

import datetime as dt
import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex, sha256_hex_bytes
from craftbio_pnt.schemas import (
    LEDGER_SCHEMA_VERSION,
    HumanTargetAllowlist,
    load_allowlist,
    normalize_schema_name,
)
from craftbio_pnt.validator import (
    ValidationErrorDetail,
    assert_path_within_sandbox,
    read_text_bounded,
    validate_entity,
)

LEDGER_GENESIS_SHA256 = "0" * 64


def utc_now_iso8601() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def compute_ledger_chain_sha256(prev_chain_sha256: str, seq: int, entry_sha256: str) -> str:
    material = f"{LEDGER_SCHEMA_VERSION}|{prev_chain_sha256}|{seq}|{entry_sha256}".encode("utf-8")
    return sha256_hex_bytes(material)


def compute_ledger_entry_sha256(entry: dict[str, Any]) -> str:
    stripped = {k: v for k, v in entry.items() if k not in {"entry_sha256", "chain_sha256"}}
    return canonical_sha256_hex(stripped)


@dataclass(frozen=True)
class LedgerVerifyReport:
    valid: bool
    ledger_path: str
    entries_checked: int
    negative_results_preserved: int
    gate_decisions_preserved: int
    final_chain_sha256: str | None
    errors: tuple[ValidationErrorDetail, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "valid": self.valid,
            "ledger_path": self.ledger_path,
            "entries_checked": self.entries_checked,
            "negative_results_preserved": self.negative_results_preserved,
            "gate_decisions_preserved": self.gate_decisions_preserved,
            "final_chain_sha256": self.final_chain_sha256,
            "errors": [e.to_dict() for e in self.errors],
        }


def verify_ledger_file(
    path: Path,
    *,
    allowlist: HumanTargetAllowlist | None = None,
    sandbox_root: Path | None = None,
    schemas_dir: Path | None = None,
) -> LedgerVerifyReport:
    """Verify every line, hash link, sequence number, and embedded entity in a JSONL ledger."""
    al = allowlist or load_allowlist()
    ledger_str = str(path)
    try:
        text = read_text_bounded(path, sandbox_root=sandbox_root)
    except ValueError as exc:
        lower_exc = str(exc).lower()
        is_sbx = any(
            tok in lower_exc
            for tok in ("sandbox", "symlink", "symbolic link", "traversal", "escapes", "nul byte")
        )
        code = "SANDBOX_ERROR" if is_sbx else "IO_ERROR"
        return LedgerVerifyReport(
            valid=False,
            ledger_path=ledger_str,
            entries_checked=0,
            negative_results_preserved=0,
            gate_decisions_preserved=0,
            final_chain_sha256=None,
            errors=(ValidationErrorDetail(code=code, message=str(exc)),),
        )

    errors: list[ValidationErrorDetail] = []
    expected_seq = 1
    prev_chain = LEDGER_GENESIS_SHA256
    seen_ids: set[str] = set()
    entries_checked = 0
    negative_count = 0
    gate_decision_count = 0

    for lineno, raw_line in enumerate(text.splitlines(), start=1):
        if not raw_line.strip():
            errors.append(
                ValidationErrorDetail(
                    code="CORRUPT_LEDGER_LINE",
                    message=f"line {lineno}: blank lines are forbidden in append-only JSONL ledger",
                    field=f"line:{lineno}",
                )
            )
            continue
        try:
            entry = json.loads(raw_line)
        except json.JSONDecodeError as exc:
            errors.append(
                ValidationErrorDetail(
                    code="INVALID_JSON",
                    message=f"line {lineno}: invalid JSON: {exc}",
                    field=f"line:{lineno}",
                )
            )
            continue

        entries_checked += 1
        line_errs: list[ValidationErrorDetail] = []

        # Validate LedgerEntry schema + PII
        entry_rep = validate_entity(entry, "LedgerEntry", allowlist=al, schemas_dir=schemas_dir)
        if not entry_rep.valid:
            line_errs.extend(entry_rep.errors)

        if isinstance(entry, dict):
            seq = entry.get("seq")
            if seq != expected_seq:
                line_errs.append(
                    ValidationErrorDetail(
                        code="SEQUENCE_GAP_OR_REORDER",
                        message=(
                            f"expected seq {expected_seq}, got {seq!r} "
                            "(possible deletion or reordering)"
                        ),
                        field="seq",
                    )
                )
            if entry.get("prev_chain_sha256") != prev_chain:
                line_errs.append(
                    ValidationErrorDetail(
                        code="CHAIN_LINK_BROKEN",
                        message=(
                            f"prev_chain_sha256 '{entry.get('prev_chain_sha256')}' "
                            f"does not match expected '{prev_chain}'"
                        ),
                        field="prev_chain_sha256",
                    )
                )
            eid = entry.get("entry_id")
            if isinstance(eid, str):
                if eid in seen_ids:
                    line_errs.append(
                        ValidationErrorDetail(
                            code="DUPLICATE_ENTRY_ID",
                            message=f"duplicate entry_id '{eid}' (retroactive overwrite forbidden)",
                            field="entry_id",
                        )
                    )
                else:
                    seen_ids.add(eid)
            sup = entry.get("supersedes_entry_id")
            if isinstance(sup, str) and sup not in seen_ids:
                line_errs.append(
                    ValidationErrorDetail(
                        code="UNKNOWN_SUPERSEDE_TARGET",
                        message=f"supersedes_entry_id '{sup}' does not reference a prior entry",
                        field="supersedes_entry_id",
                    )
                )

            # Scope-guard indication + human_target on ledger header
            ind = entry.get("indication")
            tgt = entry.get("human_target")
            if isinstance(ind, str) and isinstance(tgt, str) and not al.is_allowed(tgt, ind):
                line_errs.append(
                    ValidationErrorDetail(
                        code="TARGET_OUT_OF_SCOPE",
                        message=f"ledger entry human_target '{tgt}' is not authorized for indication '{ind}'",
                        field="human_target",
                    )
                )

            # Validate embedded payload against declared entity_type
            etype = entry.get("entity_type")
            payload = entry.get("payload")
            if isinstance(etype, str) and etype != "LedgerEntry":
                try:
                    sub_rep = validate_entity(payload, etype, allowlist=al, schemas_dir=schemas_dir)
                    if not sub_rep.valid:
                        for se in sub_rep.errors:
                            line_errs.append(
                                ValidationErrorDetail(
                                    code=se.code,
                                    message=f"payload: {se.message}",
                                    retryable=se.retryable,
                                    valid_values=se.valid_values,
                                    field=f"payload.{se.field}" if se.field else "payload",
                                )
                            )
                except ValueError as exc:
                    line_errs.append(
                        ValidationErrorDetail(
                            code="INVALID_ENTITY_TYPE",
                            message=str(exc),
                            field="entity_type",
                        )
                    )

            # Verify payload_sha256, entry_sha256, chain_sha256
            if isinstance(payload, dict):
                actual_payload_sha = canonical_sha256_hex(payload)
                if actual_payload_sha != entry.get("payload_sha256"):
                    line_errs.append(
                        ValidationErrorDetail(
                            code="HASH_MISMATCH",
                            message=(
                                f"payload_sha256 mismatch: declared {entry.get('payload_sha256')}, "
                                f"actual {actual_payload_sha}"
                            ),
                            field="payload_sha256",
                        )
                    )
            actual_entry_sha = compute_ledger_entry_sha256(entry)
            if actual_entry_sha != entry.get("entry_sha256"):
                line_errs.append(
                    ValidationErrorDetail(
                        code="HASH_MISMATCH",
                        message=(
                            f"entry_sha256 mismatch: declared {entry.get('entry_sha256')}, "
                            f"actual {actual_entry_sha}"
                        ),
                        field="entry_sha256",
                    )
                )
            if isinstance(entry.get("prev_chain_sha256"), str) and isinstance(seq, int) and isinstance(entry.get("entry_sha256"), str):
                expected_chain = compute_ledger_chain_sha256(
                    entry["prev_chain_sha256"], seq, entry["entry_sha256"]
                )
                if expected_chain != entry.get("chain_sha256"):
                    line_errs.append(
                        ValidationErrorDetail(
                            code="CHAIN_HASH_MISMATCH",
                            message=(
                                f"chain_sha256 mismatch: declared {entry.get('chain_sha256')}, "
                                f"expected {expected_chain}"
                            ),
                            field="chain_sha256",
                        )
                    )

            # Negative result & gate decision preservation audit
            payload_neg = isinstance(payload, dict) and payload.get("is_negative_result") is True
            gate_fail = (
                etype == "GateDecision"
                and isinstance(payload, dict)
                and payload.get("decision") in {"fail", "blocked_scope"}
            )
            if payload_neg and entry.get("is_negative_result") is not True:
                line_errs.append(
                    ValidationErrorDetail(
                        code="NEGATIVE_RESULT_CONCEALED",
                        message="payload marks is_negative_result=true but ledger entry has is_negative_result=false",
                        valid_values=("true",),
                        field="is_negative_result",
                    )
                )
            if entry.get("is_negative_result") is True or payload_neg or gate_fail:
                negative_count += 1
            if etype == "GateDecision" or entry.get("event_type") == "gate_decision":
                gate_decision_count += 1

            prev_chain = str(entry.get("chain_sha256") or "")

        for err in line_errs:
            errors.append(
                ValidationErrorDetail(
                    code=err.code,
                    message=f"line {lineno}: {err.message}",
                    retryable=err.retryable,
                    valid_values=err.valid_values,
                    field=f"line:{lineno}.{err.field}" if err.field else f"line:{lineno}",
                )
            )
        expected_seq += 1

    if entries_checked == 0 and not errors:
        errors.append(
            ValidationErrorDetail(code="EMPTY_LEDGER", message="ledger file contains zero entries")
        )

    valid = len(errors) == 0
    return LedgerVerifyReport(
        valid=valid,
        ledger_path=ledger_str,
        entries_checked=entries_checked,
        negative_results_preserved=negative_count,
        gate_decisions_preserved=gate_decision_count,
        final_chain_sha256=prev_chain if valid else None,
        errors=tuple(errors),
    )


def append_ledger_entry(
    ledger_path: Path,
    payload: dict[str, Any],
    *,
    entity_type: str,
    entry_id: str,
    author: str,
    source: str,
    event_type: str | None = None,
    tool: str = "craftbio-pnt-py",
    tool_version: str = "1.0.0",
    version: str = "1.0.0",
    date: str | None = None,
    indication: str | None = None,
    human_target: str | None = None,
    gate_ref: str | None = None,
    is_negative_result: bool | None = None,
    supersedes_entry_id: str | None = None,
    notes: str | None = None,
    allowlist: HumanTargetAllowlist | None = None,
    sandbox_root: Path | None = None,
    schemas_dir: Path | None = None,
) -> dict[str, Any]:
    """Validate `payload`, verify any existing ledger, and append a hash-chained JSONL entry."""
    canonical = normalize_schema_name(entity_type)
    if canonical == "LedgerEntry":
        raise ValueError("cannot nest LedgerEntry inside LedgerEntry")
    al = allowlist or load_allowlist()

    rep = validate_entity(payload, canonical, allowlist=al, schemas_dir=schemas_dir)
    if not rep.valid:
        msgs = "; ".join(f"[{e.code}] {e.message}" for e in rep.errors)
        raise ValueError(f"refusing to append invalid {canonical}: {msgs}")

    target = (
        assert_path_within_sandbox(ledger_path, sandbox_root)
        if sandbox_root is not None
        else ledger_path
    )
    if target.is_symlink():
        raise ValueError(f"refusing symlink ledger target '{target}'")

    prior_ids: set[str] = set()
    if target.exists():
        vrep = verify_ledger_file(
            target, allowlist=al, sandbox_root=sandbox_root, schemas_dir=schemas_dir
        )
        if not vrep.valid:
            msgs = "; ".join(f"[{e.code}] {e.message}" for e in vrep.errors)
            raise ValueError(f"refusing to append to corrupted ledger '{target}': {msgs}")
        for raw_line in read_text_bounded(target, sandbox_root=sandbox_root).splitlines():
            obj = json.loads(raw_line)
            if isinstance(obj, dict) and isinstance(obj.get("entry_id"), str):
                prior_ids.add(obj["entry_id"])
        seq = vrep.entries_checked + 1
        prev_chain = vrep.final_chain_sha256 or LEDGER_GENESIS_SHA256
    else:
        seq = 1
        prev_chain = LEDGER_GENESIS_SHA256

    if entry_id in prior_ids:
        raise ValueError(
            f"entry_id '{entry_id}' already exists in ledger (retroactive overwrite forbidden)"
        )
    if supersedes_entry_id is not None and supersedes_entry_id not in prior_ids:
        raise ValueError(
            f"supersedes_entry_id '{supersedes_entry_id}' does not exist in ledger"
        )

    inferred_ind = indication or payload.get("indication")
    if not inferred_ind and isinstance(payload.get("applicability_domain"), dict):
        inds = payload["applicability_domain"].get("indications") or []
        inferred_ind = inds[0] if inds else ""
    inferred_tgt = human_target or payload.get("human_target")
    if not inferred_tgt and isinstance(payload.get("applicability_domain"), dict):
        tgts = payload["applicability_domain"].get("human_targets") or []
        inferred_tgt = tgts[0] if tgts else ""
    inferred_gate = gate_ref or payload.get("gate_ref") or payload.get("gate")
    if not inferred_gate and isinstance(payload.get("decisions"), list) and payload["decisions"]:
        inferred_gate = payload["decisions"][-1].get("gate")

    inferred_neg = bool(payload.get("is_negative_result") is True) or (
        canonical == "GateDecision" and payload.get("decision") in {"fail", "blocked_scope"}
    )
    neg_flag = bool(is_negative_result) or inferred_neg

    if event_type is None:
        if canonical == "GateDecision":
            event_type = "gate_decision"
        elif neg_flag:
            event_type = "negative_result"
        elif supersedes_entry_id:
            event_type = "supersede"
        else:
            event_type = "record"

    entry: dict[str, Any] = {
        "schema_version": LEDGER_SCHEMA_VERSION,
        "seq": seq,
        "entry_id": entry_id,
        "entity_type": canonical,
        "entity_id": str(payload.get("id") or ""),
        "event_type": event_type,
        "indication": str(inferred_ind or ""),
        "human_target": str(inferred_tgt or ""),
        "gate_ref": str(inferred_gate or ""),
        "is_negative_result": neg_flag,
        "author": author,
        "date": date or utc_now_iso8601(),
        "version": version,
        "provenance": {
            "source": source,
            "tool": tool,
            "tool_version": tool_version,
        },
        "payload": payload,
        "payload_sha256": canonical_sha256_hex(payload),
        "prev_chain_sha256": prev_chain,
    }
    if supersedes_entry_id is not None:
        entry["supersedes_entry_id"] = supersedes_entry_id
    if notes is not None:
        entry["notes"] = notes

    entry["entry_sha256"] = compute_ledger_entry_sha256(entry)
    entry["chain_sha256"] = compute_ledger_chain_sha256(
        entry["prev_chain_sha256"], seq, entry["entry_sha256"]
    )

    check = validate_entity(entry, "LedgerEntry", allowlist=al, schemas_dir=schemas_dir)
    if not check.valid:
        msgs = "; ".join(f"[{e.code}] {e.message}" for e in check.errors)
        raise ValueError(f"constructed ledger entry failed validation: {msgs}")
    if not al.is_allowed(entry["human_target"], entry["indication"]):
        raise ValueError(
            f"ledger entry human_target '{entry['human_target']}' is not authorized for indication '{entry['indication']}'"
        )

    target.parent.mkdir(parents=True, exist_ok=True)
    line = (json.dumps(entry, ensure_ascii=False, separators=(",", ":")) + "\n").encode("utf-8")
    flags = os.O_WRONLY | os.O_CREAT | os.O_APPEND
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    fd = os.open(target, flags, 0o644)
    try:
        os.write(fd, line)
        os.fsync(fd)
    finally:
        os.close(fd)
    return entry
