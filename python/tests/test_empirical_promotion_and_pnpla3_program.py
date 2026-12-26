"""Tests for Option B Empirical Scorer Promotion (B0/B2/B3/B4) & Real PNPLA3 I148M Pre-G7 Program."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from craftbio_develop.empirical_scorers import (
    build_option_b_empirical_model_cards,
    load_promoted_option_b_models,
    score_peptide_hemolysis_happenn_empirical,
    score_peptide_mhci_iedb_empirical,
    score_sirna_efficacy_huesken_empirical,
    score_spcas9_activity_doench_empirical,
)
from craftbio_develop.triage import assess_candidates
from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_pnt.schemas import load_allowlist
from craftbio_pnt.validator import validate_entity
from craftbio_rna.pnpla3_i148m_program import (
    default_program_dir,
    run_pnpla3_i148m_pre_g7_program,
)


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def test_promoted_option_b_models_exact_weight_parity_and_valid_model_cards() -> None:
    models = load_promoted_option_b_models()
    # B1 (CycPeptMPDB weak signal) and B5 (LNPDB weak signal) MUST NOT be promoted!
    assert "B1_cycpeptmpdb_pampa" not in models
    assert "B5_lnpdb_hepg2" not in models

    for key, track_id in (
        ("B2_happenn_hemolysis", "B2_happenn_peptide_hemolysis"),
        ("B3_huesken_sirna", "B3_huesken_human_sirna_efficacy"),
        ("B4_doench_spcas9", "B4_doench_human_spcas9_activity"),
    ):
        assert models[key]["weights"] == models["tracks_meta"][track_id]["fitted_logistic_params"]["weights"]
        assert models[key]["bias"] == models["tracks_meta"][track_id]["fitted_logistic_params"]["bias"]

    cards = build_option_b_empirical_model_cards()
    assert [c["id"] for c in cards] == [
        "MC-OPTB-B0-IEDB-MHCI",
        "MC-OPTB-B2-HAPPENN-HEMOLYSIS",
        "MC-OPTB-B3-HUESKEN-SIRNA",
        "MC-OPTB-B4-DOENCH-SPCAS9",
    ]
    al = load_allowlist()
    for card in cards:
        assert card["synthetic_pilot"] is False
        assert card["calibration_coverage"]["calibrated"] is True
        rep = validate_entity(card, "ModelCard", allowlist=al)
        assert rep.valid, f"Invalid ModelCard {card['id']}: {rep.errors}"

    # Behavioral sanity checks
    r_sema_hem = score_peptide_hemolysis_happenn_empirical("HAEGTFTSDVSSYLEGQAAKEFIAWLVRGRG", target="GLP1R", indication="diabetes")
    r_mel_hem = score_peptide_hemolysis_happenn_empirical("GIGAVLKVLTTGLPALISWIKRKRQQ", target="MDM2", indication="cancer")
    assert float(r_sema_hem.value) > float(r_mel_hem.value)
    assert r_sema_hem.calibration_status == "conditional_wp02"

    r_mhci_short = score_peptide_mhci_iedb_empirical("HAEGT", target="GLP1R", indication="diabetes")
    assert r_mhci_short.abstain is True and r_mhci_short.verdict == "abstain"

    r_inc = score_sirna_efficacy_huesken_empirical("AAGAUCUGGACAAAACGAAAACA", target="PCSK9", indication="MASLD")
    assert float(r_inc.value) >= 0.55 and r_inc.verdict == "pass"

    r_cas9 = score_spcas9_activity_doench_empirical("GTCGTGGATGCCTTGGTATGTTCCTGCTTC", target="PNPLA3", indication="MASLD")
    assert r_cas9.ad_status == "in_domain" and r_cas9.calibration_status == "conditional_wp02"


def test_triage_opt_in_empirical_option_b_wiring_preserves_default_behavior() -> None:
    pdir = default_program_dir()
    panel = json.loads((pdir / "pnpla3_i148m_pre_g7_candidates_wp01.json").read_text(encoding="utf-8"))
    lead0 = panel["candidates"][0]

    default_res = assess_candidates([lead0], evaluate_delivery=True)
    emp_res = assess_candidates([lead0], evaluate_delivery=True, use_empirical_option_b_models=True)

    def_ids = {ep["endpoint_id"] for ep in default_res["candidates"][0]["endpoint_results"]}
    emp_ids = {ep["endpoint_id"] for ep in emp_res["candidates"][0]["endpoint_results"]}
    assert "nuc_sirna_efficacy_huesken_empirical" not in def_ids
    assert "nuc_sirna_efficacy_huesken_empirical" in emp_ids
    # Even with empirical B3 passing, unconditional G4 pass remains strictly blocked pending G7 / uncalibrated delivery!
    assert emp_res["candidates"][0]["g4_decision"] == "conditional_pass"


def test_pnpla3_i148m_pre_g7_program_deterministic_rust_parity_and_honesty(tmp_path: Path) -> None:
    pdir = default_program_dir()
    dossier_p = pdir / "pnpla3_i148m_pre_g7_dossier.json"
    panel_p = pdir / "pnpla3_i148m_pre_g7_candidates_wp01.json"
    ledger_p = pdir / "pnpla3_i148m_pre_g7_ledger.jsonl"
    assert dossier_p.is_file() and panel_p.is_file() and ledger_p.is_file()

    committed = json.loads(dossier_p.read_text(encoding="utf-8"))
    assert committed["schema_version"] == CONTRACT_SCHEMA_VERSION
    assert committed["synthetic_pilot"] is False
    assert committed["content_sha256"] == compute_envelope_content_sha256(committed)
    assert validate_contract_envelope(committed)["valid"] is True

    p = committed["payload"]
    bio = p["human_target_biology"]
    assert bio["mane_select_transcript"].startswith("ENST00000216180")
    assert "ATC" in bio["rs738409_codon148_wt"] and "ATG" in bio["rs738409_codon148_i148m"]

    fn = p["screening_funnel"]
    assert fn["full_grch38_verified"] is True
    assert fn["grch38_records_scanned"] >= 460_000
    assert fn["n_shortlisted_pre_g7"] == 5
    assert fn["n_allele_specific_shortlisted"] == 3
    assert fn["n_pan_comparators_shortlisted"] == 2
    assert fn["n_rejected_preserved"] == 25
    assert fn["n_unconditional_pass"] == 0
    assert fn["all_shortlist_g4_conditional_pass"] is True
    assert fn["all_shortlist_g6_conditional_pass"] is True
    assert fn["all_shortlist_compliance_allowed"] is True
    assert fn["all_shortlist_pbpk_mass_conserved"] is True

    # Every shortlisted lead MUST have 0 off-targets <=2mm across 465k Ensembl GRCh38 transcripts
    for ld in p["shortlisted_leads"]:
        assert ld["grch38_465k_audit"]["non_target_hits_le2mm"] == 0
        if ld["family"] == "allele_specific_i148m":
            assert ld["turner2004_extended_esc_plus"]["allele_discrimination_ddg_wt_minus_i148m_kcal"] > 5.0

    # Live ClinicalTrials.gov + EuropePMC FTO honesty checks
    fto = p["live_competitive_and_preliminary_fto"]
    assert len(fto["active_clinical_competitors"]) >= 5
    assert fto["europepmc_total_literature_hits"] >= 100
    assert fto["preliminary_fto_assessment"]["fto_clearance_status"] == "unclear_requires_patent_counsel_sequence_search"
    assert fto["preliminary_fto_assessment"]["fto_risk_level"] == "HIGH"

    # Offline bit-for-bit deterministic reproduction into tmp_path
    rerun = run_pnpla3_i148m_pre_g7_program(output_dir=tmp_path)
    assert rerun["content_sha256"] == committed["content_sha256"]
    assert rerun["envelope_id"] == committed["envelope_id"]

    # Ledger verification in Python & Rust (`EvidenceItem` + `GateDecision` ONLY -> WP-10 frozen 48 ModelCards untouched!)
    py_ver = verify_ledger_file(ledger_p)
    assert py_ver.valid, py_ver.errors
    assert py_ver.entries_checked == 35
    entries = [json.loads(ln) for ln in ledger_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert {e["entity_type"] for e in entries} == {"EvidenceItem", "GateDecision"}
    assert "ModelCard" not in {e["entity_type"] for e in entries}

    rust_bin = _repo_root() / "target" / "debug" / "craftbio-pnt"
    if rust_bin.is_file():
        p1 = subprocess.run([str(rust_bin), "ledger", "verify", str(ledger_p)], capture_output=True, text=True, check=False)
        assert p1.returncode == 0, p1.stderr + p1.stdout
        p2 = subprocess.run(
            [str(rust_bin), "validate", str(dossier_p), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert p2.returncode == 0, p2.stderr + p2.stdout
