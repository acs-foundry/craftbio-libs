"""Tests for the append-only SHA-256 hash-chained JSONL evidence ledger."""

from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

import pytest

from craftbio_pnt.cli import main as cli_main
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file


def test_ledger_append_verify_preserves_negative_results_and_gate_decisions(
    tmp_path: Path,
    valid_protocol_pnt: dict[str, Any],
    valid_assay_result: dict[str, Any],
    valid_gate_decision: dict[str, Any],
) -> None:
    ledger = tmp_path / "evidence.jsonl"

    e1 = append_ledger_entry(
        ledger,
        valid_protocol_pnt,
        entity_type="ProtocolPNT",
        entry_id="LED-001",
        author="Reviewer A",
        source="synthetic_pilot:glp1r",
        date="2026-12-25T10:00:00Z",
    )
    assert e1["seq"] == 1

    # Negative AssayResult must be preserved with is_negative_result=True
    e2 = append_ledger_entry(
        ledger,
        valid_assay_result,
        entity_type="AssayResult",
        entry_id="LED-002",
        author="Reviewer A",
        source="synthetic_pilot:pnpla3_negative",
        date="2026-12-25T10:05:00Z",
    )
    assert e2["seq"] == 2
    assert e2["is_negative_result"] is True
    assert e2["prev_chain_sha256"] == e1["chain_sha256"]

    # Failed GateDecision in cancer/KRAS must also be preserved as both negative & gate decision
    failed_gd = copy.deepcopy(valid_gate_decision)
    failed_gd["id"] = "GD-CANCER-KRAS-G4-FAIL-001"
    failed_gd["indication"] = "cancer"
    failed_gd["human_target"] = "KRAS"
    failed_gd["decision"] = "fail"
    failed_gd["rationale"] = "Synthetic candidate failed proteolytic stability threshold; retained as negative gate verdict."
    e3 = append_ledger_entry(
        ledger,
        failed_gd,
        entity_type="GateDecision",
        entry_id="LED-003",
        author="Reviewer B",
        source="synthetic_gate:kras_fail",
        date="2026-12-25T10:10:00Z",
    )
    assert e3["seq"] == 3
    assert e3["is_negative_result"] is True
    assert e3["event_type"] == "gate_decision"

    # Superseding an earlier entry appends a new line without mutating entry 1
    pnt_v2 = copy.deepcopy(valid_protocol_pnt)
    pnt_v2["version"] = "1.1.0"
    e4 = append_ledger_entry(
        ledger,
        pnt_v2,
        entity_type="ProtocolPNT",
        entry_id="LED-004",
        author="Reviewer A",
        source="synthetic_pilot:glp1r_v1_1",
        version="1.1.0",
        date="2026-12-25T10:15:00Z",
        supersedes_entry_id="LED-001",
    )
    assert e4["seq"] == 4
    assert e4["event_type"] == "supersede"

    rep = verify_ledger_file(ledger)
    assert rep.valid, rep.errors
    assert rep.entries_checked == 4
    assert rep.negative_results_preserved == 2
    assert rep.gate_decisions_preserved == 1
    assert rep.final_chain_sha256 == e4["chain_sha256"]

    # CLI verify exits 0
    assert cli_main(["ledger", "verify", str(ledger)]) == 0


def test_ledger_detects_retroactive_payload_edit_metadata_edit_and_line_deletion(
    tmp_path: Path,
    valid_protocol_pnt: dict[str, Any],
    valid_assay_result: dict[str, Any],
    valid_gate_decision: dict[str, Any],
) -> None:
    ledger = tmp_path / "tamper.jsonl"
    append_ledger_entry(
        ledger,
        valid_protocol_pnt,
        entity_type="ProtocolPNT",
        entry_id="LED-T1",
        author="Author 1",
        source="src:1",
        date="2026-12-25T10:00:00Z",
    )
    append_ledger_entry(
        ledger,
        valid_assay_result,
        entity_type="AssayResult",
        entry_id="LED-T2",
        author="Author 1",
        source="src:2",
        date="2026-12-25T10:05:00Z",
    )
    append_ledger_entry(
        ledger,
        valid_gate_decision,
        entity_type="GateDecision",
        entry_id="LED-T3",
        author="Author 1",
        source="src:3",
        date="2026-12-25T10:10:00Z",
    )
    original_lines = ledger.read_text(encoding="utf-8").splitlines()

    # 1. Retroactively flip negative result to positive in payload -> HASH_MISMATCH
    tampered_payload = tmp_path / "tamper_payload.jsonl"
    obj2 = json.loads(original_lines[1])
    obj2["payload"]["is_negative_result"] = False
    tampered_payload.write_text(
        "\n".join([original_lines[0], json.dumps(obj2), original_lines[2]]) + "\n",
        encoding="utf-8",
    )
    rep1 = verify_ledger_file(tampered_payload)
    assert not rep1.valid
    assert any(e.code == "HASH_MISMATCH" for e in rep1.errors)
    assert cli_main(["ledger", "verify", str(tampered_payload)]) == 1

    # 2. Retroactively edit author metadata -> HASH_MISMATCH
    tampered_meta = tmp_path / "tamper_meta.jsonl"
    obj1 = json.loads(original_lines[0])
    obj1["author"] = "Altered Author"
    tampered_meta.write_text(
        "\n".join([json.dumps(obj1), original_lines[1], original_lines[2]]) + "\n",
        encoding="utf-8",
    )
    rep2 = verify_ledger_file(tampered_meta)
    assert not rep2.valid
    assert any(e.code == "HASH_MISMATCH" for e in rep2.errors)

    # 3. Delete negative-result line 2 -> SEQUENCE_GAP_OR_REORDER + CHAIN_LINK_BROKEN
    deleted_line = tmp_path / "deleted_line.jsonl"
    deleted_line.write_text(
        "\n".join([original_lines[0], original_lines[2]]) + "\n",
        encoding="utf-8",
    )
    rep3 = verify_ledger_file(deleted_line)
    assert not rep3.valid
    codes3 = {e.code for e in rep3.errors}
    assert "SEQUENCE_GAP_OR_REORDER" in codes3
    assert "CHAIN_LINK_BROKEN" in codes3

    # 4. Cannot append onto a tampered ledger
    with pytest.raises(ValueError, match="corrupted ledger"):
        append_ledger_entry(
            tampered_payload,
            valid_protocol_pnt,
            entity_type="ProtocolPNT",
            entry_id="LED-T4",
            author="Author 1",
            source="src:4",
        )


def test_ledger_rejects_duplicate_entry_id_invalid_entity_and_empty_ledger(
    tmp_path: Path, valid_protocol_pnt: dict[str, Any]
) -> None:
    ledger = tmp_path / "dup.jsonl"
    append_ledger_entry(
        ledger,
        valid_protocol_pnt,
        entity_type="ProtocolPNT",
        entry_id="LED-DUP-001",
        author="Author 1",
        source="src:1",
        date="2026-12-25T10:00:00Z",
    )
    with pytest.raises(ValueError, match="already exists"):
        append_ledger_entry(
            ledger,
            valid_protocol_pnt,
            entity_type="ProtocolPNT",
            entry_id="LED-DUP-001",
            author="Author 1",
            source="src:2",
        )
    # Ledger remains intact after rejected duplicate append
    assert verify_ledger_file(ledger).valid

    # Invalid entity (out-of-scope target) is refused before write
    bad = copy.deepcopy(valid_protocol_pnt)
    bad["human_target"] = "DISALLOWED_TARGET"
    with pytest.raises(ValueError, match="TARGET_OUT_OF_SCOPE"):
        append_ledger_entry(
            ledger,
            bad,
            entity_type="ProtocolPNT",
            entry_id="LED-DUP-002",
            author="Author 1",
            source="src:bad",
        )
    assert verify_ledger_file(ledger).entries_checked == 1

    # Unknown supersede target rejected
    with pytest.raises(ValueError, match="does not exist"):
        append_ledger_entry(
            ledger,
            valid_protocol_pnt,
            entity_type="ProtocolPNT",
            entry_id="LED-DUP-003",
            author="Author 1",
            source="src:3",
            supersedes_entry_id="LED-MISSING",
        )

    # Empty ledger file fails verification
    empty = tmp_path / "empty.jsonl"
    empty.write_text("", encoding="utf-8")
    rep_empty = verify_ledger_file(empty)
    assert not rep_empty.valid
    assert any(e.code == "EMPTY_LEDGER" for e in rep_empty.errors)
