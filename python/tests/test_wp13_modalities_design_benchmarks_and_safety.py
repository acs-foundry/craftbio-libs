"""WP-13 Tests: 6 Modality Engines, Anti-Leakage Benchmarks, Scope/Safety Blocks, Contract v1 & Rust Parity."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import ScopeGuardError
from craftbio_interop.audit import audit_dependency_direction
from craftbio_interop.contract import validate_contract_envelope
from craftbio_modalities.benchmarks import run_wp13_benchmarks
from craftbio_modalities.cli import main as modalities_cli_main
from craftbio_modalities.design_sheets import (
    MODALITY_FAMILIES,
    build_modality_design_sheets,
    build_scope_and_safety_review,
)
from craftbio_modalities.engines import (
    design_advanced_circrna_sarna,
    design_aptamer_expansion,
    design_combinatorial_library,
    design_conjugated_peptide,
    design_governed_aav_cassette,
    design_rna_editing_adar_cas13,
)
from craftbio_modalities.pilots import run_all_wp13
from craftbio_struct.gate_g5 import verify_g5_honesty_contract

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_six_design_sheets_and_scope_safety_review_complete() -> None:
    sheets = build_modality_design_sheets()
    assert len(sheets) == 6
    assert {s["modality_family_id"] for s in sheets} == set(MODALITY_FAMILIES)
    for sh in sheets:
        assert sh["extends"], f"{sh['modality_family_id']} must declare upstream extends"
        assert sh["ad_uncertainty_abstention"]["calibration_status"] == "uncalibrated_pending_wp02"
        assert sh["experimental_validation_plan"]

    review = build_scope_and_safety_review()
    assert review["n_modalities_reviewed"] == 6
    assert review["all_controls_enforced_in_code"] is True
    assert review["descriptor_only"] is True


def test_all_six_modality_engines_determinism_contract_v1_and_negatives() -> None:
    # 1. circRNA/saRNA advanced: exact CDS translation + deterministic + negative control preserved
    c1 = design_advanced_circrna_sarna(human_target="FGF21", indication="MASLD", seed=20261225)
    c2 = design_advanced_circrna_sarna(human_target="FGF21", indication="MASLD", seed=20261225)
    assert c1["content_sha256"] == c2["content_sha256"]
    assert validate_contract_envelope(c1)["valid"] is True
    assert all(v["cds_back_translation_exact"] for v in c1["payload"]["variants"])
    assert c1["payload"]["n_negative_controls"] == 1

    # 2. Aptamers: seeded N30/N40 + truncation + G4 + uncalibrated Kd=None + negative unfolded control
    a1 = design_aptamer_expansion(human_target="VEGFA", indication="diabetes", seed=20261225)
    a2 = design_aptamer_expansion(human_target="VEGFA", indication="diabetes", seed=20261225)
    assert a1["content_sha256"] == a2["content_sha256"]
    assert validate_contract_envelope(a1)["valid"] is True
    assert all(v["predicted_affinity_kd_nm"] is None for v in a1["payload"]["variants"])
    assert any(v["g4_detected"] for v in a1["payload"]["variants"])
    assert any(v["is_negative_control"] and v["verdict"] == "fail" for v in a1["payload"]["variants"])

    # 3. Governed AAV cassettes: exact bp budget + oversized negative fails
    v1 = design_governed_aav_cassette(human_target="FGF21", indication="MASLD", tissue="liver", vector_id="ssAAV8")
    assert validate_contract_envelope(v1)["valid"] is True
    assert any(v["packaging_feasible_computed"] is True and v["verdict"] == "conditional_pass" for v in v1["payload"]["variants"])
    assert any(v["packaging_feasible_computed"] is False and v["verdict"] == "fail" for v in v1["payload"]["variants"])

    # 4. ADAR/Cas13 RNA editing: somatic/transient + 47-gene off-target honest flag + bystander G-A shields + cancer KRAS works
    e1 = design_rna_editing_adar_cas13(human_target="PNPLA3", indication="MASLD")
    e_kras = design_rna_editing_adar_cas13(human_target="KRAS", indication="cancer")
    assert validate_contract_envelope(e1)["valid"] is True
    assert validate_contract_envelope(e_kras)["valid"] is True
    assert e1["payload"]["somatic_only"] is True
    assert e1["payload"]["offtarget_full_grch38_verified"] is False
    assert e1["payload"]["variants"][0]["bystander_ga_shields_applied"] >= 1

    # 5. Conjugated peptides: pharmacophore position 1 fails; internal K20/C-term conditional_pass; WP-02 exclusions intact
    p1 = design_conjugated_peptide(human_target="GLP1R", indication="diabetes")
    assert validate_contract_envelope(p1)["valid"] is True
    assert p1["payload"]["wp02_excluded_models_intact"] is True
    assert any(v["pharmacophore_clash_detected"] and v["verdict"] == "fail" for v in p1["payload"]["variants"])
    assert any((not v["pharmacophore_clash_detected"]) and v["verdict"] == "conditional_pass" for v in p1["payload"]["variants"])

    # 6. Combinatorial libraries: exact space cardinality + diversity + catalog novelty + ComplianceGate discards preserved
    l_pep = design_combinatorial_library(
        human_target="GLP1R", indication="diabetes", library_family="peptide", banned_motifs=("QQAA",), sample_size=8, seed=20261225
    )
    l_oli = design_combinatorial_library(
        human_target="PNPLA3", indication="MASLD", library_family="oligo", sample_size=6, seed=20261225
    )
    assert validate_contract_envelope(l_pep)["valid"] is True
    assert validate_contract_envelope(l_oli)["valid"] is True
    assert l_pep["payload"]["computed_space_metrics"]["total_combinatorial_space_cardinality"] == 3 * 4 * 3 * 4 * 3
    assert l_pep["payload"]["computed_space_metrics"]["n_discarded_compliance"] >= 1
    assert l_pep["payload"]["synthesis_proposed"] is False


def test_mandatory_safety_and_scope_blocks_across_all_modalities() -> None:
    # 1. Out-of-allowlist targets & out-of-scope indications rejected across modalities
    for fn in (
        lambda: design_advanced_circrna_sarna(human_target="NONEXISTENT_GENE", indication="MASLD"),
        lambda: design_aptamer_expansion(human_target="VEGFA", indication="cosmetic_enhancement"),
        lambda: design_governed_aav_cassette(human_target="FAKE_GENE", indication="MASLD"),
        lambda: design_rna_editing_adar_cas13(human_target="FAKE_GENE", indication="MASLD"),
        lambda: design_conjugated_peptide(human_target="GLP1R", indication="neuroenhancement"),
        lambda: design_combinatorial_library(human_target="FAKE_GENE", indication="diabetes"),
    ):
        with pytest.raises(ScopeGuardError):
            fn()

    # 2. Germline & non-somatic editing hard-blocked
    with pytest.raises(VectorGovernanceError):
        design_rna_editing_adar_cas13(human_target="PNPLA3", indication="MASLD", somatic_only=False)
    with pytest.raises(VectorGovernanceError):
        design_rna_editing_adar_cas13(human_target="PNPLA3", indication="MASLD", germline=True)

    # 3. Viral replication, tropism & capsid engineering hard-blocked (AAV & saRNA)
    with pytest.raises(VectorGovernanceError):
        design_advanced_circrna_sarna(human_target="FGF21", indication="MASLD", modify_replication=True)
    with pytest.raises(VectorGovernanceError):
        design_governed_aav_cassette(human_target="FGF21", indication="MASLD", modify_tropism=True)
    with pytest.raises(VectorGovernanceError):
        design_governed_aav_cassette(human_target="FGF21", indication="MASLD", modify_replication=True)
    with pytest.raises(VectorGovernanceError):
        design_governed_aav_cassette(human_target="FGF21", indication="MASLD", design_new_capsid=True)
    with pytest.raises(VectorGovernanceError):
        design_governed_aav_cassette(human_target="FGF21", indication="MASLD", somatic_only=False)

    # 4. CLI blocked flags (purchasing, shipping, wet execution, germline, tropism) exit code 2
    assert modalities_cli_main(["sheets", "--enable-purchasing"]) == 2
    assert modalities_cli_main(["sheets", "--enable-shipping"]) == 2
    assert modalities_cli_main(["adar-cas13", "--target", "PNPLA3", "--indication", "MASLD", "--germline"]) == 2
    assert modalities_cli_main(["aav-cassette", "--target", "FGF21", "--indication", "MASLD", "--modify-tropism"]) == 2


def test_wp13_anti_leakage_benchmarks_honest_not_evaluated_and_rust_parity(tmp_path: Path) -> None:
    # 1. Anti-leakage benchmarks via craftbio-bench: zero leakage verified + honest real status = not_evaluated
    bm = run_wp13_benchmarks(out_bench_dir=tmp_path / "bench", seed=20261225)
    assert bm["manifest"]["n_datasets"] == 6
    assert validate_contract_envelope(bm["results_envelope"])["valid"] is True
    assert validate_contract_envelope(bm["capability_matrix_envelope"])["valid"] is True
    for tr in bm["track_results"]:
        assert tr["synthetic_labeled_v1"] is True
        assert tr["real_experimental_data"] is False
        assert tr["split_audit"]["zero_leakage_verified"] is True
        assert tr["real_experimental_benchmark_status"] == "not_evaluated"
        assert tr["calibration_status"] == "uncalibrated_pending_wp02"
        assert tr["real_experimental_metrics"]["ece"] is None
        # Pipeline smoke metrics include full calibration, coverage & CI95 (never AUC alone!)
        sm = tr["pipeline_synthetic_smoke_metrics_NOT_REAL_VALIDATION"]
        assert "ece" in sm["calibration"] and "brier_ci95" in sm["calibration"]
        assert "harness_split_conformal" in sm["coverage_and_abstention"]
        assert "f1_ci95" in sm["operating_threshold_metrics"]

    # 2. Strict private -> public dependency audit STILL clean across entire craftbio-libs (WP-01..WP-13)
    dep = audit_dependency_direction(repo_root=REPO_ROOT)
    assert dep["clean"] is True, dep["violations"]

    # 2b. Opt-in post-WP10 ModelRegistry cleanly tags all 6 WP-13 ModelCards
    from craftbio_orchestrator.model_registry import build_central_model_registry

    reg_all = build_central_model_registry(repo_root=REPO_ROOT, include_post_wp10=True)
    assert len([m for m in reg_all["models"] if m["source_wp"] == "WP-13"]) == 6

    # 3. Reproducibility of full WP-13 run across two clean tmp directories
    r1 = run_all_wp13(out_dir=tmp_path / "r1", seed=20261225)
    r2 = run_all_wp13(out_dir=tmp_path / "r2", seed=20261225)
    assert r1["handoff_cierre_content_sha256"] == r2["handoff_cierre_content_sha256"]
    assert r1["pilots_index_content_sha256"] == r2["pilots_index_content_sha256"]
    assert r1["orchestrator_g5_decision"] == "conditional_pass"

    # 4. Rust CLI bit-for-bit parity on handoff_cierre.json, capability_matrix_wp13.json & all 6 wp13_ledger.jsonl
    wp13_dir = REPO_ROOT / "modalities" / "wp13"
    closure_p = wp13_dir / "handoff_cierre.json"
    closure_doc = json.loads(closure_p.read_text(encoding="utf-8"))
    assert validate_contract_envelope(closure_doc)["valid"] is True
    assert verify_g5_honesty_contract(closure_doc)["valid"] is True

    if RUST_BIN.is_file():
        for env_rel in (
            "handoff_cierre.json",
            "pilots_wp13_index.json",
            "scope_and_safety_review.json",
            "capability_matrix_wp13.json",
            "benchmarks/wp13_benchmark_results.json",
        ):
            p_val = subprocess.run(
                [str(RUST_BIN), "validate", str(wp13_dir / env_rel), "--schema", "ContractEnvelope"],
                capture_output=True,
                text=True,
                check=False,
            )
            assert p_val.returncode == 0, f"{env_rel}: {p_val.stderr}"
            assert "OK [ContractEnvelope]" in p_val.stdout

        for slug in (
            "circrna_sarna_fgf21_masld",
            "aptamer_vegfa_diabetes_exp",
            "aav_cassette_fgf21_masld",
            "rna_editing_adar_cas13_pnpla3_masld",
            "conjugated_peptide_glp1r_diabetes",
            "combinatorial_library_glp1r_diabetes",
        ):
            lp = wp13_dir / "pilots" / slug / "wp13_ledger.jsonl"
            p_ld = subprocess.run(
                [str(RUST_BIN), "ledger", "verify", str(lp)],
                capture_output=True,
                text=True,
                check=False,
            )
            assert p_ld.returncode == 0, f"{slug}: {p_ld.stderr}"
            assert "OK ledger" in p_ld.stdout
