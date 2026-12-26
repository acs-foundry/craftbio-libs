"""Tests for Track 1: Real Ensembl GRCh38 KRAS G12D/G12V Allele-Specific Oncology Program."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

from craftbio_interop.contract import validate_contract_envelope
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_rna.kras_g12dv_program import (
    build_kras_g12dv_pre_g7_program,
    default_kras_program_dir,
)


def test_kras_g12dv_program_dossier_biology_ledger_and_determinism(tmp_path: Path) -> None:
    pdir = default_kras_program_dir()
    dossier_p = pdir / "kras_g12dv_pre_g7_dossier.json"
    env = json.loads(dossier_p.read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(env)
    assert vrep["valid"], f"KRAS G12D/G12V ContractEnvelope invalid: {vrep['errors']}"
    assert env["synthetic_pilot"] is False
    assert env["scope"]["human_targets"] == ["KRAS"]
    assert env["scope"]["indications"] == ["cancer"]

    p = env["payload"]
    iso = p["isoform_summary"]
    assert iso["mane_select_kras4b_transcript"].startswith("ENST00000311936")
    assert iso["kras4a_transcript"].startswith("ENST00000256078")
    assert iso["codon12_wt"] == "GGT (Gly12)"
    assert "c.35G>A" in iso["codon12_g12d"]
    assert "c.35G>T" in iso["codon12_g12v"]

    sm = p["summary"]
    assert sm["full_grch38_verified"] is True
    assert sm["grch38_records_scanned"] >= 400_000
    assert sm["n_proposals_screened"] >= 40
    assert sm["n_leads_selected"] >= 4
    assert sm["n_g12d_leads"] >= 2
    assert sm["n_g12v_leads"] >= 2
    assert sm["n_unconditional_pass"] == 0
    assert sm["all_compliance_gates_passed"] is True
    assert sm["all_pbpk_mass_balance_verified"] is True

    # Every selected lead MUST have 0 full-GRCh38 off-targets <=2mm and 0 HRAS/NRAS/KRASP1 hits
    for lead in p["selected_leads"]:
        assert lead["grch38_full_465k_offtargets_le2mm"] == 0
        assert lead["grch38_paralog_or_pseudogene_hits"] == []
        assert lead["g4_decision"] != "pass"
        assert lead["g6_decision"] != "pass"
        assert lead["unconditional_pass_issued"] is False

    # Honest FTO disclosure
    fto = p["competitive_and_fto_landscape"]
    assert fto["preliminary_fto_risk"] == "HIGH"
    assert "unclear" in fto["preliminary_fto_status"]
    assert fto["n_clinical_trials_captured"] >= 10

    # Verify WP-01 SHA-256 ledger (EvidenceItem + GateDecision ONLY; ZERO ModelCard!)
    ledger_p = pdir / "kras_g12dv_pre_g7_ledger.jsonl"
    lrep = verify_ledger_file(ledger_p)
    assert lrep.valid, f"KRAS ledger invalid: {lrep}"
    assert lrep.entries_checked >= 12
    assert lrep.gate_decisions_preserved == sm["n_leads_selected"]
    assert lrep.negative_results_preserved >= 1
    for ln in ledger_p.read_text(encoding="utf-8").splitlines():
        assert json.loads(ln)["entity_type"] in ("EvidenceItem", "GateDecision")

    # Bit-for-bit deterministic offline reproduction using snapshots (no 465k rescreen needed in CI)
    shutil.copytree(pdir / "snapshots", tmp_path / "snapshots")
    repro = build_kras_g12dv_pre_g7_program(program_dir=tmp_path, rescreen_grch38=False)
    assert repro["content_sha256"] == env["content_sha256"]
