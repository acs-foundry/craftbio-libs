"""Tests for clean-room Schrödinger-parity physics & commercial CADD read-only ingestion modules."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_develop.chameleonic_permeability import (
    build_head_to_tail_cyclic_smiles,
    compute_chameleonic_macrocycle_physics,
)
from craftbio_interop.commercial_ingest import (
    SUPPORTED_COMMERCIAL_ENGINES,
    ingest_commercial_cadd_export,
)
from craftbio_interop.contract import validate_contract_envelope
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_struct.cofold_bundles import default_cofold_g5_dir


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def test_committed_modified_chemistry_and_300k_md_mmgbsa_dossiers_and_ledgers() -> None:
    ing_dir = default_cofold_g5_dir() / "ingested"

    # 1. Explicit 3D modified-chemistry OpenMM dossier (2'-F, 2'-OMe, chiral Rp/Sp PS, Aib2)
    mc_p = ing_dir / "g5_modified_chemistry_openmm_dossier.json"
    mc_ledger = ing_dir / "g5_modified_chemistry_openmm_ledger.jsonl"
    assert mc_p.is_file() and mc_ledger.is_file()
    mc_env = json.loads(mc_p.read_text(encoding="utf-8"))
    assert validate_contract_envelope(mc_env)["valid"]
    assert mc_env["synthetic_pilot"] is False
    assert mc_env["evidence_type"] == "predicted"
    assert mc_env["calibration_status"] == "uncalibrated_pending_wp02"
    mc_sm = mc_env["payload"]["summary"]
    assert mc_sm["n_modified_complexes_evaluated"] == 5
    assert mc_sm["total_chemical_modifications_modeled_3d"] == 101
    assert mc_sm["n_zero_non_metal_clashes"] == 5
    assert mc_sm["max_charge_drift_e"] == 0.0
    assert mc_sm["unconditional_pass_issued"] is False
    mc_lrep = verify_ledger_file(mc_ledger)
    assert mc_lrep.valid and mc_lrep.entries_checked == 5
    for ln in mc_ledger.read_text(encoding="utf-8").splitlines():
        assert json.loads(ln)["entity_type"] == "EvidenceItem"

    # 2. 300 K GPU MD + Multi-Frame MM/GBSA allele selectivity dossier
    md_p = ing_dir / "g5_md_mmgbsa_allele_selectivity_dossier.json"
    md_ledger = ing_dir / "g5_md_mmgbsa_allele_selectivity_ledger.jsonl"
    assert md_p.is_file() and md_ledger.is_file()
    md_env = json.loads(md_p.read_text(encoding="utf-8"))
    assert validate_contract_envelope(md_env)["valid"]
    assert md_env["synthetic_pilot"] is False
    assert md_env["evidence_type"] == "predicted"
    assert md_env["calibration_status"] == "uncalibrated_pending_wp02"
    md_sm = md_env["payload"]["summary"]
    assert md_sm["n_allele_pairs_evaluated"] == 4
    assert md_sm["n_md_trajectories_run"] == 8
    assert md_sm["unconditional_pass_issued"] is False

    by_pair = {p["pair_id"]: p for p in md_env["payload"]["allele_pairs"]}
    # PNPLA3 pos-12 & engineered KRAS G12V central pos-11 both show strong mutant selectivity + Mg2+ WT expulsion
    assert by_pair["PNPLA3-POS12-I148M-VS-WT"]["ddg_wt_minus_mut_300k_kcal_mol"] > 20.0
    assert by_pair["PNPLA3-POS12-I148M-VS-WT"]["wt_control_md"]["min_mg_target_p_300k_mean_a"] > 7.5
    assert by_pair["KRAS-G12V-CENTRAL-P11-VS-WT"]["ddg_wt_minus_mut_300k_kcal_mol"] > 30.0
    assert by_pair["KRAS-G12V-CENTRAL-P11-VS-WT"]["wt_control_md"]["min_mg_target_p_300k_mean_a"] > 6.5
    # Central pos-11 decisively outperforms supplementary pos-16
    assert (
        by_pair["KRAS-G12V-CENTRAL-P11-VS-WT"]["ddg_wt_minus_mut_300k_kcal_mol"]
        > by_pair["KRAS-G12V-SUPPL-P16-VS-WT"]["ddg_wt_minus_mut_300k_kcal_mol"] + 25.0
    )
    md_lrep = verify_ledger_file(md_ledger)
    assert md_lrep.valid and md_lrep.entries_checked == 4 and md_lrep.negative_results_preserved == 1
    for ln in md_ledger.read_text(encoding="utf-8").splitlines():
        assert json.loads(ln)["entity_type"] == "EvidenceItem"


def test_chameleonic_macrocycle_physics_and_committed_b1_benchmark() -> None:
    # Pure unit test: N-methylation reduces free backbone NH and water->membrane desolvation penalty
    unmethylated = {
        "aa_sequence": "['L', 'L', 'L', 'L', 'P', 'Y']",
        "molecule_shape": "Circle",
        "mw": 712.9,
        "logp": 2.55,
        "tpsa": 186.0,
        "hbd": 6,
        "hba": 7,
        "rotatable_bonds": 19,
    }
    n_methylated = {
        "aa_sequence": "['meL', 'dL', 'meL', 'dL', 'P', 'F']",
        "molecule_shape": "Circle",
        "mw": 725.0,
        "logp": 3.40,
        "tpsa": 148.0,
        "hbd": 3,
        "hba": 6,
        "rotatable_bonds": 18,
    }
    p_un = compute_chameleonic_macrocycle_physics(unmethylated)
    p_nm = compute_chameleonic_macrocycle_physics(n_methylated)
    assert p_nm["free_bb_nh"] < p_un["free_bb_nh"]
    assert p_nm["unshielded_hbd_membrane"] < p_un["unshielded_hbd_membrane"]
    assert p_nm["dg_transfer_membrane_kcal_mol"] < p_un["dg_transfer_membrane_kcal_mol"]

    smi_l = build_head_to_tail_cyclic_smiles(["L", "L", "L", "L", "P", "Y"])
    smi_d = build_head_to_tail_cyclic_smiles(["dL", "dL", "L", "dL", "P", "Y"])
    assert smi_l is not None and smi_d is not None and smi_l != smi_d

    # Committed CycPeptMPDB B1 benchmark artifact
    b1_dir = _repo_root() / "benchmarks" / "chameleonic_b1"
    b1_p = b1_dir / "chameleonic_b1_results.json"
    b1_ledger = b1_dir / "chameleonic_b1_ledger.jsonl"
    assert b1_p.is_file() and b1_ledger.is_file()
    b1_env = json.loads(b1_p.read_text(encoding="utf-8"))
    assert validate_contract_envelope(b1_env)["valid"]
    assert b1_env["synthetic_pilot"] is False
    sp = b1_env["payload"]["zero_leakage_split_parity"]
    assert sp["zero_leakage_verified"] is True
    assert sp["matches_option_b_split_exact"] is True
    assert sp["n_calibration"] == 315 and sp["n_held_out_test"] == 485
    assert len(b1_env["payload"]["rdkit_3d_etkdgv3_mmff94s_ensemble_panel"]) >= 10
    b1_lrep = verify_ledger_file(b1_ledger)
    assert b1_lrep.valid and b1_lrep.entries_checked == 1


def test_commercial_cadd_read_only_ingestor_and_epistemic_guards(tmp_path: Path) -> None:
    assert "schrodinger_fep_plus" in SUPPORTED_COMMERCIAL_ENGINES
    assert "schrodinger_bioluminate_aggscore" in SUPPORTED_COMMERCIAL_ENGINES
    assert "certara_simcyp" in SUPPORTED_COMMERCIAL_ENGINES

    csv_p = tmp_path / "collab_fep_export.csv"
    csv_p.write_text(
        "candidate_id,human_target,indication,modality,value,uncertainty,unit,is_negative_result,notes\n"
        "PNPLA3-I148M-POS12-5U,PNPLA3,MASLD,sirna_galnac,-2.85,0.45,kcal_mol_ddg_bind,false,FEP+ cycle closure 0.3 kcal/mol\n"
        "KRAS-G12D-P15-WT,KRAS,cancer,sirna,+0.12,0.52,kcal_mol_ddg_bind,true,Weak WT discrimination\n",
        encoding="utf-8",
    )
    out_env = tmp_path / "ingested_fep_envelope.json"
    out_led = tmp_path / "ingested_fep_ledger.jsonl"
    env = ingest_commercial_cadd_export(
        csv_p,
        engine_key="schrodinger_fep_plus",
        tool_version="2026-1",
        out_envelope_path=out_env,
        out_ledger_path=out_led,
    )
    assert validate_contract_envelope(env)["valid"]
    assert env["evidence_type"] == "predicted"
    assert env["calibration_status"] == "uncalibrated_pending_wp02"
    assert env["payload"]["unconditional_pass_issued"] is False
    assert env["payload"]["n_records_ingested"] == 2
    assert env["payload"]["n_negative_records_preserved"] == 1

    lrep = verify_ledger_file(out_led)
    assert lrep.valid and lrep.entries_checked == 2 and lrep.negative_results_preserved == 1

    # Rust parity verification when binary built
    rust_pnt = _repo_root() / "target" / "debug" / "craftbio-pnt"
    if rust_pnt.is_file():
        r1 = subprocess.run([str(rust_pnt), "validate", str(out_env), "--schema", "ContractEnvelope"], capture_output=True, text=True)
        assert r1.returncode == 0, r1.stderr
        r2 = subprocess.run([str(rust_pnt), "ledger", "verify", str(out_led)], capture_output=True, text=True)
        assert r2.returncode == 0, r2.stderr

    # Guardrail 1: MUST reject claiming `evidence_type="measured"` on an in silico commercial export
    bad_meas = tmp_path / "bad_measured.json"
    bad_meas.write_text(
        json.dumps([{"candidate_id": "X1", "human_target": "GLP1R", "indication": "diabetes", "modality": "peptide_linear", "value": -9.2, "evidence_type": "measured"}]),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="EPISTEMIC_GUARD_VIOLATION"):
        ingest_commercial_cadd_export(bad_meas, engine_key="schrodinger_glide", tool_version="2026-1")

    # Guardrail 2: MUST reject claiming unconditional Gate `pass`
    bad_pass = tmp_path / "bad_pass.json"
    bad_pass.write_text(
        json.dumps([{"candidate_id": "X2", "human_target": "GLP1R", "indication": "diabetes", "modality": "peptide_linear", "value": -9.2, "gate_decision": "pass"}]),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="EPISTEMIC_GUARD_VIOLATION"):
        ingest_commercial_cadd_export(bad_pass, engine_key="schrodinger_fep_plus", tool_version="2026-1")

    # Guardrail 3: MUST reject out-of-scope target via WP-01 allowlist
    bad_scope = tmp_path / "bad_scope.json"
    bad_scope.write_text(
        json.dumps([{"candidate_id": "X3", "human_target": "OUT_OF_SCOPE_GENE", "indication": "diabetes", "modality": "peptide_linear", "value": -5.0}]),
        encoding="utf-8",
    )
    with pytest.raises(ValueError):
        ingest_commercial_cadd_export(bad_scope, engine_key="ccg_moe", tool_version="2025.10")
