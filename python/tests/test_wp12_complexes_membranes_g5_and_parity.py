"""WP-12 Tests: Complexes, Co-Fold Stub, Membranes, Honest Gate G5, Orchestrator, Contract v1 & Rust Parity."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_delivery.registry import VectorGovernanceError
from craftbio_interop.audit import audit_dependency_direction
from craftbio_interop.contract import validate_contract_envelope
from craftbio_orchestrator.state_machine import CampaignOrchestrator
from craftbio_struct.cli import main as struct_cli_main
from craftbio_struct.complexes import model_structural_complex, run_cofold_stub_adapter
from craftbio_struct.gate_g5 import (
    assert_g5_does_not_promote_other_gates,
    evaluate_candidate_g5,
    verify_g5_honesty_contract,
)
from craftbio_struct.membranes import (
    assess_candidate_membrane_proxy,
    assess_lnp_endosomal_membrane,
    assess_peptide_membrane,
    henderson_hasselbalch_protonated_fraction,
)
from craftbio_struct.pilots import run_all_wp12_pilots
from craftbio_struct.rna_3d import predict_rna_3d_descriptor

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_complexes_explicit_cofold_stub_gnm_dynamics_and_governance_blocks() -> None:
    # Explicit co-fold stub never simulates ipTM, pLDDT, or DeltaG
    stub = run_cofold_stub_adapter(
        construct_id="TEST-COFOLD",
        human_target="PNPLA3",
        indication="MASLD",
        modality="somatic_crispr_cas9",
        partner_receptor="SpCas9_RNP",
        probe_live=False,
    )
    assert stub["is_stub"] is True
    assert stub["status"] == "connector_stub"
    assert stub["predicted_iptm"] is None
    assert stub["predicted_plddt"] is None
    assert stub["predicted_delta_g_kcal_mol"] is None

    # Somatic editing with somatic_only=False MUST be hard-blocked
    s3d = predict_rna_3d_descriptor(
        sequence="CCAGAAGAUCACCUGCUCCA",
        human_target="PNPLA3",
        indication="MASLD",
        modality="somatic_crispr_cas9",
    )
    with pytest.raises(VectorGovernanceError):
        model_structural_complex(
            construct_id="BAD-GERMLINE",
            sequence="CCAGAAGAUCACCUGCUCCA",
            human_target="PNPLA3",
            indication="MASLD",
            modality="somatic_crispr_cas9",
            struct_3d=s3d,
            accessibility={"functional_windows": []},
            somatic_only=False,
        )

    # Attempting to modify viral tropism or replication MUST be hard-blocked
    with pytest.raises(VectorGovernanceError):
        model_structural_complex(
            construct_id="BAD-TROPISM",
            sequence="CCAGAAGAUCACCUGCUCCA",
            human_target="PNPLA3",
            indication="MASLD",
            modality="plasmid_dna_vector",
            struct_3d=s3d,
            accessibility={"functional_windows": []},
            modify_tropism=True,
        )

    # Valid Ago2-siRNA complex proxy reports explicit stub + GNM dynamics (replaces_atomistic_md=False)
    comp = model_structural_complex(
        construct_id="GOOD-SIRNA",
        sequence="UGGAGCAGGUGAUCUUCUGGA",
        human_target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        struct_3d=s3d,
        accessibility={"functional_windows": [], "strand_asymmetry_turner2004": {"favors_guide_strand_loading": True}},
    )
    assert comp["complex_class"] == "ago2_risc_complex_proxy"
    assert comp["cofold_external_adapter"]["is_stub"] is True
    assert comp["dynamics_flexibility_proxy"]["replaces_atomistic_md"] is False


def test_membrane_proxies_henderson_hasselbalch_abstention_eisenberg_and_vector_guards() -> None:
    # Exact Henderson-Hasselbalch physics check: pH == pKa -> exactly 0.5
    assert abs(henderson_hasselbalch_protonated_fraction(6.68, 6.68) - 0.5) < 1e-9

    # SM-102 LNP at pKa 6.68 -> low protonation at pH 7.4, high at pH 5.5, never claims calibrated f_esc
    lnp = assess_lnp_endosomal_membrane(
        construct_id="LNP-SM102",
        human_target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        lnp_composition={
            "ionizable_lipid": "SM-102",
            "helper_lipid": "DSPC",
            "sterol": "cholesterol",
            "peg_lipid": "DMG-PEG2000",
            "molar_ratios_mol_pct": {"ionizable": 50.0, "helper": 10.0, "sterol": 38.5, "peg": 1.5},
            "np_ratio": 6.0,
        },
    )
    assert lnp["abstain"] is False
    hh = lnp["computed_henderson_hasselbalch"]
    assert hh["evidence_type"] == "computed"
    assert hh["f_protonated_pH_7_4"] < 0.20
    assert hh["f_protonated_pH_5_5_late_endosome"] > 0.90
    assert lnp["predicted_endosomal_disruption_proxy"]["claims_calibrated_f_esc"] is False
    assert lnp["calibration_status"] == "uncalibrated_pending_wp02"

    # Missing required parameters MUST abstain honestly
    lnp_miss = assess_lnp_endosomal_membrane(
        construct_id="LNP-MISSING",
        human_target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        lnp_composition={"ionizable_lipid": "UNKNOWN_LIPID"},
    )
    assert lnp_miss["abstain"] is True
    assert lnp_miss["verdict"] == "abstain"
    assert "apparent_pka" in lnp_miss["missing_parameters"]

    # Peptide Eisenberg hydrophobic moment + lipidation detection
    pep_m = assess_peptide_membrane(
        construct_id="PEP-LIPO",
        canonical_aa="HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG",
        human_target="GLP1R",
        indication="diabetes",
        modality="peptide_lipopeptide",
        modifications_summary="C18 diacid lipidation",
    )
    assert pep_m["computed_eisenberg_metrics"]["evidence_type"] == "computed"
    assert pep_m["computed_eisenberg_metrics"]["lipidated_tail_present"] is True
    assert pep_m["computed_eisenberg_metrics"]["alpha_helical_hydrophobic_moment_muH"] > 0.0

    # Governed vector membrane descriptor blocks modify_replication=True
    with pytest.raises(VectorGovernanceError):
        assess_candidate_membrane_proxy(
            construct_id="VEC-BAD",
            human_target="VEGFA",
            indication="diabetes",
            modality="plasmid_dna_vector",
            struct_3d={},
            modify_replication=True,
        )


def test_honest_g5_never_measured_never_promotes_other_gates_and_orchestrator_integration() -> None:
    cand = {
        "id": "SYNTH-APT-OK",
        "indication": "diabetes",
        "human_target": "VEGFA",
        "modality": "aptamer",
        "sequence_or_structure": "GGCGAACCCACCAGUGUGUUCGCC",
        "modifications_chemistry": {"summary": "2'-F/2'-OMe"},
        "uncertainty": {"summary": "Coarse-grained 3D & Turner-2004 predicted only; uncalibrated_pending_wp02"},
    }
    res = evaluate_candidate_g5(candidate=cand)
    env = res["envelope"]
    assert validate_contract_envelope(env)["valid"] is True
    assert verify_g5_honesty_contract(env)["valid"] is True
    assert env["evidence_type"] == "predicted"
    assert res["payload"]["g5_decision"] == "conditional_pass"

    # Spoofing evidence_type="measured" MUST fail both WP-12 honesty auditor and WP-10 Orchestrator G5!
    spoof = json.loads(json.dumps(env))
    spoof["evidence_type"] = "measured"
    assert verify_g5_honesty_contract(spoof)["valid"] is False

    orch = CampaignOrchestrator(campaign_id="CAMP-WP12-TEST", title="G5 Integration Test", dry_run=True)
    g5_ok = orch.evaluate_g5_structural_honesty([cand], wp12_envelopes=[env])
    assert g5_ok["decision"] == "conditional_pass"

    g5_spoof = orch.evaluate_g5_structural_honesty([cand], wp12_envelopes=[spoof])
    assert g5_spoof["decision"] == "fail"

    # G5 NEVER promotes conditional_pass or fail in G4/G6/G8/G9 into pass
    assert assert_g5_does_not_promote_other_gates("conditional_pass", "conditional_pass") == "conditional_pass"
    assert assert_g5_does_not_promote_other_gates("conditional_pass", "fail") == "fail"
    assert assert_g5_does_not_promote_other_gates("conditional_pass", "pass") == "conditional_pass"

    # Unfolded negative aptamer fails Gate G5 honestly
    bad_apt = dict(cand, id="SYNTH-APT-UNFOLDED", sequence_or_structure="ACACACACACACACACACACACAC")
    res_bad = evaluate_candidate_g5(candidate=bad_apt)
    assert res_bad["payload"]["g5_decision"] == "fail"

    # CLI blocked flags exit 2 & out-of-scope exits 2
    assert struct_cli_main(["capabilities", "--offline", "--enable-purchasing"]) == 2
    assert struct_cli_main(["rna-3d", "--sequence", "GGGCUUCGGCCC", "--target", "FAKE_GENE", "--indication", "MASLD"]) == 2


def test_wp12_five_pilots_reproducibility_rust_parity_and_dependency_direction(tmp_path: Path) -> None:
    # 1. Dependency direction audit remains 100% clean (0 private imports across craftbio-libs including craftbio_struct)
    dep = audit_dependency_direction(repo_root=REPO_ROOT)
    assert dep["clean"] is True, dep["violations"]

    # 1b. Opt-in post-WP10 ModelRegistry cleanly discovers all 5 WP-12 structural ModelCards without mutating WP-10 default
    from craftbio_orchestrator.model_registry import build_central_model_registry

    reg_wp10 = build_central_model_registry(repo_root=REPO_ROOT, include_post_wp10=False)
    reg_wp12 = build_central_model_registry(repo_root=REPO_ROOT, include_post_wp10=True)
    wp12_cards = [m for m in reg_wp12["models"] if m["source_wp"] == "WP-12"]
    assert len(wp12_cards) == 5
    assert reg_wp12["n_models"] >= reg_wp10["n_models"] + 5

    # 2. Reproducibility across two fresh tmp runs (identical hashes)
    r1 = run_all_wp12_pilots(out_dir=tmp_path / "run1", probe_live_caps=False, seed=20261225)
    r2 = run_all_wp12_pilots(out_dir=tmp_path / "run2", probe_live_caps=False, seed=20261225)
    assert r1["handoff_wp13_content_sha256"] == r2["handoff_wp13_content_sha256"]
    assert r1["pilots_index_content_sha256"] == r2["pilots_index_content_sha256"]
    assert r1["totals"]["g5_pass"] == 0
    assert r1["total_candidates"] == 47
    assert r1["reference_motifs_all_passed"] is True

    # 3. Verify committed working-tree handoff_wp13.json & all 5 wp12_ledger.jsonl with Rust CLI
    wp12_dir = REPO_ROOT / "structure" / "wp12"
    handoff_p = wp12_dir / "handoff_wp13.json"
    ho_doc = json.loads(handoff_p.read_text(encoding="utf-8"))
    assert validate_contract_envelope(ho_doc)["valid"] is True
    assert verify_g5_honesty_contract(ho_doc)["valid"] is True

    if RUST_BIN.is_file():
        p_ho = subprocess.run(
            [str(RUST_BIN), "validate", str(handoff_p), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert p_ho.returncode == 0, p_ho.stderr
        assert "OK [ContractEnvelope]" in p_ho.stdout

        for slug in (
            "peptide_glp1r_diabetes",
            "nucleic_pnpla3_masld",
            "mrna_fgf21_masld",
            "somatic_editing_pnpla3_masld",
            "aptamer_vegfa_diabetes",
        ):
            lp = wp12_dir / "pilots" / slug / "wp12_ledger.jsonl"
            p_ld = subprocess.run(
                [str(RUST_BIN), "ledger", "verify", str(lp)],
                capture_output=True,
                text=True,
                check=False,
            )
            assert p_ld.returncode == 0, p_ld.stderr
            assert "OK ledger" in p_ld.stdout
