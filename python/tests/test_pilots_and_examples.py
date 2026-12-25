"""Tests validating the 2 migrated pilot PNTs, all 7 entity examples, and example ledger."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from craftbio_pnt.ledger import verify_ledger_file
from craftbio_pnt.validator import validate_file


def test_two_pilot_pnts_are_valid_marked_synthetic_and_in_scope(pilots_dir: Path) -> None:
    peptide_path = pilots_dir / "pnt_peptide_incretin_glp1r_diabetes.json"
    nucleic_path = pilots_dir / "pnt_nucleic_acid_galnac_sirna_pnpla3_masld.json"

    for p, expected_ind, expected_tgt in (
        (peptide_path, "diabetes", "GLP1R"),
        (nucleic_path, "MASLD", "PNPLA3"),
    ):
        assert p.is_file(), f"missing pilot PNT {p}"
        rep = validate_file(p, "ProtocolPNT")
        assert rep.valid, f"pilot {p.name} failed validation: {rep.errors}"

        data = json.loads(p.read_text(encoding="utf-8"))
        assert data["synthetic_pilot"] is True
        assert data["indication"] == expected_ind
        assert data["human_target"] == expected_tgt
        assert data["scope_flags"]["in_silico_only"] is True
        assert data["scope_flags"]["descriptor_only"] is True
        assert data["scope_flags"]["human_approval_required"] is True


@pytest.mark.parametrize(
    ("filename", "schema_name"),
    [
        ("protocol_pnt.example.json", "ProtocolPNT"),
        ("therapeutic_candidate.example.json", "TherapeuticCandidate"),
        ("campaign.example.json", "Campaign"),
        ("assay_result.example.json", "AssayResult"),
        ("evidence_item.example.json", "EvidenceItem"),
        ("model_card.example.json", "ModelCard"),
        ("gate_decision.example.json", "GateDecision"),
    ],
)
def test_every_entity_example_validates_cleanly(
    examples_dir: Path, filename: str, schema_name: str
) -> None:
    path = examples_dir / filename
    assert path.is_file(), f"missing example file {path}"
    rep = validate_file(path, schema_name)
    assert rep.valid, f"{filename} failed {schema_name} validation: {rep.errors}"


def test_example_evidence_ledger_verifies_with_negatives_and_gates_preserved(
    examples_dir: Path,
) -> None:
    ledger = examples_dir / "evidence_ledger.example.jsonl"
    assert ledger.is_file()
    rep = verify_ledger_file(ledger)
    assert rep.valid, f"example ledger failed verification: {rep.errors}"
    assert rep.entries_checked == 7
    assert rep.negative_results_preserved >= 1
    assert rep.gate_decisions_preserved >= 1
    assert rep.final_chain_sha256 is not None and len(rep.final_chain_sha256) == 64
