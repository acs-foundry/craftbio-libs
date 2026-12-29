"""Tests for Real Program #3 (GLP1R/GCGR De-Immunized Dual-Agonist Lipopeptide + Dual-Receptor Gate G5)
and Real Executive Pre-G7 Portfolio DBTL Orchestrator (PNPLA3 + KRAS + GLP1R/GCGR).
"""

from __future__ import annotations

import json
from pathlib import Path

from craftbio_interop.contract import validate_contract_envelope
from craftbio_pnt.ledger import verify_ledger_file

REPO = Path(__file__).resolve().parents[2]
GLP_DIR = REPO / "programs" / "glp1r_gcgr_diabetes_masld"
PORT_DIR = REPO / "programs" / "executive_pre_g7_portfolio"


def test_glp1r_gcgr_pre_g7_dossier_and_ledger_integrity() -> None:
    dossier_p = GLP_DIR / "glp1r_gcgr_pre_g7_dossier.json"
    ledger_p = GLP_DIR / "glp1r_gcgr_pre_g7_ledger.jsonl"
    assert dossier_p.is_file() and ledger_p.is_file()

    env = json.loads(dossier_p.read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(env)
    assert vrep["valid"], vrep["errors"]
    assert env["synthetic_pilot"] is False
    assert env["guardrails"]["purchasing_enabled"] is False
    assert env["guardrails"]["wet_execution_enabled"] is False

    pl = env["payload"]
    assert pl["summary"]["n_designed_variants_screened"] == 30
    assert pl["summary"]["n_leads_selected"] == 4
    assert pl["summary"]["n_unconditional_pass"] == 0
    assert pl["summary"]["all_compliance_gates_passed"] is True
    assert pl["summary"]["all_pbpk_mass_balance_verified"] is True
    assert pl["summary"]["clinicaltrials_live_studies"] >= 50
    assert pl["summary"]["europepmc_live_hits"] >= 500

    # De-immunized leads must beat Tirzepatide clinical benchmark on Track 2A HLA-DRB1 & have 0 chemical liabilities
    tirz = next(b for b in pl["clinical_and_native_benchmarks"] if b["candidate_id"] == "BENCH-TIRZEPATIDE-CLASS")
    assert tirz["track2a_hla_drb1_verdict"] == "flag"
    for lead in pl["selected_leads"]:
        assert lead["chemical_liabilities"]["total_chemical_liabilities"] == 0
        assert lead["track2a_hla_drb1_low_immuno_prob"] > tirz["track2a_hla_drb1_low_immuno_prob"]
        assert lead["g4_decision"] == "conditional_pass"
        assert lead["g6_decision"] == "conditional_pass"
        assert lead["unconditional_pass_issued"] is False

    lrep = verify_ledger_file(ledger_p)
    assert lrep.valid is True
    assert lrep.negative_results_preserved >= 1
    # Must NOT pollute WP-10's frozen 48 ModelCards
    raw_lines = [json.loads(x) for x in ledger_p.read_text(encoding="utf-8").splitlines() if x.strip()]
    assert all(row["entity_type"] != "ModelCard" for row in raw_lines)


def test_glp1r_gcgr_dual_receptor_g5_boltz2_and_openmm_aib2() -> None:
    dossier_p = GLP_DIR / "glp1r_gcgr_dual_receptor_g5_dossier.json"
    ledger_p = GLP_DIR / "glp1r_gcgr_dual_receptor_g5_ledger.jsonl"
    assert dossier_p.is_file() and ledger_p.is_file()

    env = json.loads(dossier_p.read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(env)
    assert vrep["valid"], vrep["errors"]
    assert env["synthetic_pilot"] is False
    assert env["evidence_type"] == "predicted"
    assert env["calibration_status"] == "uncalibrated_pending_wp02"

    pl = env["payload"]
    assert pl["summary"]["n_real_dual_receptor_runs"] == 4
    assert pl["summary"]["n_leads_dual_cofolded"] == 2
    assert pl["summary"]["n_zero_clashes_after_openmm_aib2"] == 4
    assert pl["summary"]["unconditional_pass_issued"] is False

    for c in pl["complexes"]:
        assert c["human_target"] in {"GLP1R", "GCGR"}
        assert len(c["raw_cif_sha256"]) == 64
        assert c["openmm_aib2_relaxation"]["aib2_sites_applied"] == 1
        assert c["openmm_aib2_relaxation"]["non_metal_clashes_after_lt_2a"] == 0
        assert float(c["openmm_aib2_relaxation"]["charge_drift_e"]) == 0.0
        assert c["g5_decision"] in {"conditional_pass", "fail"}
        assert c["unconditional_pass_issued"] is False

    lrep = verify_ledger_file(ledger_p)
    assert lrep.valid is True
    raw_lines = [json.loads(x) for x in ledger_p.read_text(encoding="utf-8").splitlines() if x.strip()]
    assert all(row["entity_type"] != "ModelCard" for row in raw_lines)


def test_executive_pre_g7_portfolio_unifies_all_three_real_programs() -> None:
    dossier_p = PORT_DIR / "executive_pre_g7_portfolio_dossier.json"
    ledger_p = PORT_DIR / "executive_pre_g7_portfolio_ledger.jsonl"
    assert dossier_p.is_file() and ledger_p.is_file()

    env = json.loads(dossier_p.read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(env)
    assert vrep["valid"], vrep["errors"]
    assert env["synthetic_pilot"] is False
    assert env["guardrails"]["purchasing_enabled"] is False
    assert env["guardrails"]["wet_execution_enabled"] is False

    pl = env["payload"]
    summary = pl["portfolio_summary"]
    assert summary["n_real_therapeutic_programs"] == 3
    assert set(summary["indications_covered"]) == {"MASLD", "cancer", "diabetes"}
    assert set(summary["human_targets_covered"]) == {"GCGR", "GLP1R", "KRAS", "PNPLA3"}
    assert summary["n_ranked_pre_g7_leads"] == 5
    assert summary["n_real_boltz2_gpu_runs_integrated"] == 17
    assert summary["n_openmm_amber14_relaxed_complexes"] == 16
    assert summary["n_md_300k_trajectories_integrated"] == 8
    assert summary["n_preserved_dbtl_negatives"] == 4
    assert summary["n_unconditional_pass"] == 0
    assert summary["wp10_frozen_model_cards_untouched"] is True

    # VOI scores must be strictly descending and every lead strictly conditional_pass / pending G7
    leads = pl["ranked_pre_g7_leads"]
    vois = [x["voi_scoring"]["net_voi_utility"] for x in leads]
    assert vois == sorted(vois, reverse=True)
    for idx, lead in enumerate(leads, start=1):
        assert lead["portfolio_rank"] == idx
        assert lead["unconditional_pass_issued"] is False
        assert lead["gate_statuses"]["G7"] == "pending_experimental"
        assert "conditional_pass" in lead["gate_statuses"]["G4"]

    # Budget scenarios must respect budget caps strictly
    for sc in pl["budget_allocation_scenarios"]:
        assert sc["allocated_usd"] <= sc["budget_cap_usd"]
        assert sc["n_leads_funded"] == len(sc["funded_leads"])

    lrep = verify_ledger_file(ledger_p)
    assert lrep.valid is True
    assert lrep.negative_results_preserved == 4
    raw_lines = [json.loads(x) for x in ledger_p.read_text(encoding="utf-8").splitlines() if x.strip()]
    assert all(row["entity_type"] != "ModelCard" for row in raw_lines)
