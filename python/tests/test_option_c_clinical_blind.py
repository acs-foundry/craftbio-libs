"""Tests for Option C (Frozen v1 Blind Baseline + v2 Post-Fix Comparative Retest & WP-04 Defect Fixes)."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_bench.option_c_clinical_blind import (
    build_clinical_retrospective_panel,
    default_option_c_dir,
    run_option_c_v2_post_fix_audit,
)
from craftbio_develop.nucleic_endpoints import (
    compute_innate_immunogenicity_score,
    compute_nucleic_serum_stability_score,
    parse_nucleic_chemistry_flags,
)
from craftbio_develop.peptide_endpoints import compute_proteolytic_stability_score
from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_pnt.schemas import load_allowlist
from craftbio_pnt.validator import validate_entity


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def test_option_c_panel_wp01_and_scope_valid() -> None:
    specs, candidates = build_clinical_retrospective_panel()
    assert len(specs) == 18
    assert len(candidates) == 18
    al = load_allowlist()
    pos = [s for s in specs if s["expected_viable"] == 1]
    neg = [s for s in specs if s["expected_viable"] == 0]
    assert len(pos) == 10
    assert len(neg) == 8
    for cand in candidates:
        assert cand["synthetic_pilot"] is False
        rep = validate_entity(cand, "TherapeuticCandidate", allowlist=al)
        assert rep.valid, f"Invalid WP-01 candidate {cand['id']}: {rep.errors}"


def test_option_c_v1_frozen_blind_baseline_preserved_verbatim() -> None:
    """The original unmodified v1 blind clinical audit MUST stay frozen and untouched as historical baseline."""
    out_dir = default_option_c_dir()
    committed_path = out_dir / "option_c_clinical_blind_results.json"
    assert committed_path.is_file()
    committed = json.loads(committed_path.read_text(encoding="utf-8"))

    assert committed["schema_version"] == CONTRACT_SCHEMA_VERSION
    assert committed["synthetic_pilot"] is False
    assert committed["content_sha256"] == compute_envelope_content_sha256(committed)
    vrep = validate_contract_envelope(committed)
    assert vrep["valid"], vrep["errors"]

    payload = committed["payload"]
    sm = payload["summary"]
    assert payload["zero_threshold_tuning_verified"] is True
    assert sm["n_total_compounds"] == 18
    assert sm["n_unconditional_pass"] == 0
    assert sm["all_pbpk_mass_conserved"] is True
    assert sm["all_wp09_pathways_mapped"] is True

    nuc = sm["nucleic_acids_combined"]
    pep = sm["peptides_combined"]
    ov = sm["overall_combined"]
    assert nuc["tp"] == 4 and nuc["tn"] == 4 and nuc["fp"] == 0 and nuc["fn"] == 0
    assert pep["tn"] == 4 and pep["fp"] == 0 and pep["fn"] == 6
    assert ov["specificity"] == 1.0
    assert len(payload["false_negative_diagnoses"]) == 6
    assert len(payload["false_positive_diagnoses"]) == 0


@pytest.mark.needs_cli("genecraft-cli", "biomolcraft-cli")
def test_option_c_v2_post_fix_deterministic_and_honest_delta(tmp_path: Path) -> None:
    """Post-fix v2 comparative retest is deterministic, explicitly labeled non-blind, and improves peptide recall cleanly."""
    out_dir = default_option_c_dir()
    v2_path = out_dir / "option_c_v2_post_fix_results.json"
    assert v2_path.is_file()
    committed_v2 = json.loads(v2_path.read_text(encoding="utf-8"))

    assert committed_v2["schema_version"] == CONTRACT_SCHEMA_VERSION
    assert committed_v2["synthetic_pilot"] is False
    assert committed_v2["content_sha256"] == compute_envelope_content_sha256(committed_v2)
    assert validate_contract_envelope(committed_v2)["valid"] is True

    p2 = committed_v2["payload"]
    assert p2["audit_mode"] == "post_fix_comparative_retest_not_blind"
    assert p2["zero_threshold_tuning_verified"] is False
    assert p2["adversarial_chemistry_parser_check"]["zero_false_mitigations"] is True

    sm2 = p2["summary"]
    assert sm2["n_unconditional_pass"] == 0
    ov2 = sm2["overall_combined"]
    pp2 = sm2["peptides_combined"]
    nc2 = sm2["nucleic_acids_combined"]
    assert ov2["tp"] == 8 and ov2["fn"] == 2 and ov2["tn"] == 8 and ov2["fp"] == 0
    assert pp2["tp"] == 4 and pp2["fn"] == 2 and pp2["tn"] == 4 and pp2["fp"] == 0
    assert nc2["tp"] == 4 and nc2["fn"] == 0 and nc2["tn"] == 4 and nc2["fp"] == 0
    assert ov2["specificity"] == 1.0
    assert sm2["blind_t_half_log10_mae_h"] < 0.75

    # Bit-for-bit deterministic re-execution into tmp_path
    rerun_v2 = run_option_c_v2_post_fix_audit(output_dir=tmp_path)
    assert rerun_v2["content_sha256"] == committed_v2["content_sha256"]
    assert rerun_v2["envelope_id"] == committed_v2["envelope_id"]


def test_wp04_defect_fixes_structured_parser_and_short_peptide_backward_compat() -> None:
    # 1. Negated chemistry text MUST NOT trigger false mitigations
    adv_dict = {
        "summary": "1st-gen PS DNA without 5-methylcytosine, lacking 2'-OMe, no 2'-F, and absent Cap1",
        "backbone": "1st-gen full phosphorothioate DNA",
        "modifications": ["full phosphorothioate", "no_5mec", "without_2ome"],
    }
    flags = parse_nucleic_chemistry_flags(adv_dict)
    assert flags["has_5mec"] is False
    assert flags["has_2ome"] is False
    assert flags["has_2f"] is False
    assert flags["has_m1psi"] is False
    assert flags["has_end_cap"] is False
    assert flags["has_full_ps"] is True

    inn_p, inn_m = compute_innate_immunogenicity_score(
        seq="TCTCCCAGCGTGCGCCAT", modality="aso_gapmer", chem_text=json.dumps(adv_dict), fold_out=None
    )
    assert inn_p < 0.45
    assert not any(inn_m["mitigations_detected"].values())

    stb_p, _ = compute_nucleic_serum_stability_score(
        seq="TCTCCCAGCGTGCGCCAT", modality="aso_gapmer", chem_text=json.dumps(adv_dict)
    )
    assert stb_p < 0.40

    # 2. Short peptides (<= 14 aa) MUST remain bit-for-bit identical to WP-04 v1 legacy formula
    short_dev = {"active_protease_sites": 2, "shielded_protease_sites": 3, "is_cyclic": True, "d_residue_count": 1, "average_mw": 1100.0}
    assert compute_proteolytic_stability_score(short_dev, "cyclo(H-A-E-G-T-F-T-S-D-V)", n_res=10) == compute_proteolytic_stability_score(
        short_dev, "cyclo(H-A-E-G-T-F-T-S-D-V)", n_res=10, legacy_short_only=True
    )

    # 3. Long clinical lipopeptide (Aib2 + C18 diacid) passes while unmodified native GLP-1 (Ala2) fails
    long_dev_sema = {"active_protease_sites": 19, "shielded_protease_sites": 0, "is_cyclic": False, "d_residue_count": 0, "average_mw": 3398.0}
    long_dev_nat = {"active_protease_sites": 21, "shielded_protease_sites": 0, "is_cyclic": False, "d_residue_count": 0, "average_mw": 3297.0}
    p_sema = compute_proteolytic_stability_score(
        long_dev_sema, "PEPTIDE1{H.[Aib].E...} C18_diacid albumin_binding", n_res=31, aa_seq="HAEGTFTSDVSSYLEGQAAKEFIAWLVRGRG"
    )
    p_nat = compute_proteolytic_stability_score(
        long_dev_nat, "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR unmodified_native", n_res=30, aa_seq="HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR"
    )
    assert p_sema >= 0.85
    assert p_nat < 0.15


def test_option_c_ledgers_python_and_rust_parity_without_touching_wp10_modelcards() -> None:
    out_dir = default_option_c_dir()
    rust_bin = _repo_root() / "target" / "debug" / "craftbio-pnt"

    for fname, expected_entries, expected_types in (
        ("option_c_clinical_blind_ledger.jsonl", 36, {"EvidenceItem", "GateDecision"}),
        ("option_c_v2_post_fix_ledger.jsonl", 18, {"EvidenceItem"}),
    ):
        ledger_path = out_dir / fname
        assert ledger_path.is_file()
        py_ver = verify_ledger_file(ledger_path)
        assert py_ver.valid, py_ver.errors
        assert py_ver.entries_checked == expected_entries
        lines = [json.loads(ln) for ln in ledger_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
        entity_types = {ln["entity_type"] for ln in lines}
        assert entity_types == expected_types
        assert "ModelCard" not in entity_types
        if rust_bin.is_file():
            p_led = subprocess.run([str(rust_bin), "ledger", "verify", str(ledger_path)], check=False, capture_output=True, text=True)
            assert p_led.returncode == 0, p_led.stderr + p_led.stdout

    if rust_bin.is_file():
        for env_name in ("option_c_clinical_blind_results.json", "option_c_v2_post_fix_results.json"):
            p_env = subprocess.run(
                [str(rust_bin), "validate", str(out_dir / env_name), "--schema", "ContractEnvelope"],
                check=False,
                capture_output=True,
                text=True,
            )
            assert p_env.returncode == 0, p_env.stderr + p_env.stdout
