"""Tests for Option D — Extended Turner-2004 (Pseudoknots + Modified Bases) & Live MCP/App Integration."""

from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import pytest

from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_rna.turner2004 import fold_turner2004
from craftbio_rna.turner2004_extended import duplex_energy_modified, fold_turner2004_extended
from craftbio_struct.option_d_hardening import (
    default_option_d_dir,
    run_live_companion_probe,
    run_option_d_hardening,
)


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def test_turner2004_extended_recovers_hterc_pseudoknot_and_preserves_canonical_hairpin() -> None:
    # Canonical UUCG hairpin: 0 false pseudoknots, exact canonical MFE match
    hp_canon = fold_turner2004("GGGCUUCGGCCC")
    hp_ext = fold_turner2004_extended("GGGCUUCGGCCC")
    assert hp_ext.pseudoknot_detected is False
    assert hp_ext.extended_dot_bracket == hp_canon.dot_bracket == "((((....))))"
    assert hp_ext.extended_mfe_kcal_mol == hp_canon.mfe_kcal_mol
    assert hp_ext.energy_scale == "turner_2004_modified_pk_kcal_mol"
    assert hp_ext.distinct_from_canonical_turner_and_biomolcraft_2d is True
    assert hp_ext.calibration_status == "uncalibrated_pending_wp02"

    # Real human telomerase RNA (hTERC PDB 1YMO) P2b/P3 H-type pseudoknot
    hterc = fold_turner2004_extended("GGGCUGUUUUUCUCGCUGACUUUCAGCCCCAAACAAAAAAGUCAGCA")
    assert hterc.pseudoknot_detected is True
    assert hterc.pseudoknot_count == 1
    assert "[" in hterc.extended_dot_bracket and "]" in hterc.extended_dot_bracket
    assert hterc.pseudoknots[0]["orientation"] == "3_prime_h_type"
    assert hterc.pseudoknots[0]["stem2_bp"] == 9
    assert hterc.pseudoknot_ddg_kcal_mol < -5.0
    assert hterc.extended_mfe_kcal_mol < hterc.canonical_mfe_kcal_mol

    # 5' H-type pseudoknot control
    pk5 = fold_turner2004_extended("GCGCGCAAAGGGCCCGCGCGCAAAAGGGCCC")
    assert pk5.pseudoknot_detected is True
    assert pk5.pseudoknots[0]["orientation"] == "5_prime_h_type"
    assert pk5.pseudoknots[0]["stem2_bp"] == 6


def test_turner2004_modified_nucleoside_and_sugar_ddg_shifts() -> None:
    # m1Psi stabilizes U-A stems in FGF21 5'-UTR
    fgf_unmod = fold_turner2004_extended(
        "GGGAAUAAGAGAGAAAAGAAGAGUAAGAAGAAAUAUAAGACCCCGGCGCCGCCACCAUGGACUCGGACGAGACC"
    )
    fgf_m1psi = fold_turner2004_extended(
        "GGGAAUAAGAGAGAAAAGAAGAGUAAGAAGAAAUAUAAGACCCCGGCGCCGCCACCAUGGACUCGGACGAGACC",
        modifications=["m1Psi"],
    )
    assert fgf_m1psi.modification_ddg_kcal_mol < 0.0
    assert fgf_m1psi.extended_mfe_kcal_mol < fgf_unmod.extended_mfe_kcal_mol

    # Clinical modified oligo duplexes (2'-OMe/2'-F/2'-MOE/LNA stabilization vs mild PS destabilization)
    inc = duplex_energy_modified("AAGAUCUGGACAAAACGAAAACA", modifications=["2'-OMe", "2'-F", "PS"])
    dan = duplex_energy_modified("CUAUUUGGAUGUCAGC", modifications=["LNA", "PS"])
    ole = duplex_energy_modified("AGCUUCUUGUCCAGCUUUAU", modifications=["2'-MOE", "PS"])
    for d in (inc, dan, ole):
        assert d["energy_scale"] == "turner_2004_modified_pk_kcal_mol"
        assert d["calibration_status"] == "uncalibrated_pending_wp02"
        assert d["modification_ddg_kcal_mol"] < -2.0
        assert d["modified_duplex_dg_kcal_mol"] < d["canonical_duplex_dg_kcal_mol"]
        assert d["approx_delta_tm_celsius"] > 4.0
        assert d["modification_breakdown"]["PS"] > 0.0


def test_option_d_dossier_deterministic_contract_and_rust_ledger_parity(tmp_path: Path) -> None:
    out_dir = default_option_d_dir()
    committed_p = out_dir / "option_d_hardening_dossier.json"
    ledger_p = out_dir / "option_d_hardening_ledger.jsonl"
    assert committed_p.is_file()
    assert ledger_p.is_file()

    committed = json.loads(committed_p.read_text(encoding="utf-8"))
    assert committed["schema_version"] == CONTRACT_SCHEMA_VERSION
    assert committed["synthetic_pilot"] is False
    assert committed["content_sha256"] == compute_envelope_content_sha256(committed)
    assert validate_contract_envelope(committed)["valid"] is True

    sm = committed["payload"]["summary"]
    assert sm["n_pseudoknot_classifications_correct"] == sm["n_rna_fold_cases"] == 5
    assert sm["n_modified_duplex_cases"] == 3
    assert sm["mcp_all_readonly_passed"] is True
    assert sm["mcp_mutating_blocked_32601"] is True
    assert sm["n_unconditional_pass"] == 0

    # Bit-for-bit deterministic re-run
    rerun = run_option_d_hardening(output_dir=tmp_path)
    assert rerun["content_sha256"] == committed["content_sha256"]
    assert rerun["envelope_id"] == committed["envelope_id"]

    # Ledger verification (EvidenceItem ONLY -> WP-10 frozen 48 ModelCards intact!)
    py_ver = verify_ledger_file(ledger_p)
    assert py_ver.valid, py_ver.errors
    assert py_ver.entries_checked == 8
    entries = [json.loads(ln) for ln in ledger_p.read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert {e["entity_type"] for e in entries} == {"EvidenceItem"}

    rust_bin = _repo_root() / "target" / "debug" / "craftbio-pnt"
    if rust_bin.is_file():
        p1 = subprocess.run([str(rust_bin), "ledger", "verify", str(ledger_p)], capture_output=True, text=True, check=False)
        assert p1.returncode == 0, p1.stderr + p1.stdout
        p2 = subprocess.run(
            [str(rust_bin), "validate", str(committed_p), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert p2.returncode == 0, p2.stderr + p2.stdout


@pytest.mark.skipif(
    not all(shutil.which(b) for b in ("craftbio-campaign", "craftbiod", "biomolcraft-cli", "dockcraft-cli")),
    reason="Full live companion suite (craftbiod/craftbio-campaign/biomolcraft-cli/dockcraft-cli) not installed in minimal CI",
)
def test_live_companion_suite_mcp_dispatch_and_wp12_extensions(tmp_path: Path) -> None:
    probe = run_live_companion_probe()
    checks = probe["checks"]
    assert checks["craftbio_campaign_mcp_stdio"]["passed"] is True
    assert checks["craftbiod_mcp_suite_dispatch"]["passed"] is True
    assert checks["craftbiod_mcp_suite_dispatch"]["tool_id"] == "craftbio-campaign"
    assert checks["craftbiod_mcp_suite_dispatch"]["is_private_tool"] is False
    assert checks["biomolcraft_wp12_hairpin_and_duplex_gbsa"]["passed"] is True
    assert checks["biomolcraft_wp12_hairpin_and_duplex_gbsa"]["duplex_net_charge_e"] <= -20.0
    assert checks["dockcraft_wp12_rna_cofold_envelope"]["passed"] is True

    # Also cross-check DockCraft's emitted ContractEnvelope in Rust `craftbio-pnt`!
    rust_bin = _repo_root() / "target" / "debug" / "craftbio-pnt"
    if rust_bin.is_file():
        cf_dir = tmp_path / "dockcraft_rust_check"
        p_cf = subprocess.run(
            [
                "dockcraft-cli",
                "co-fold",
                "--dry-run",
                "--backend",
                "boltz",
                "--name",
                "optd_rust_parity",
                "--sequence",
                "MKTAYIAKQRQISFVK",
                "--rna-seq",
                "AAGAUCUGGACAAAACGAAAACA",
                "--out-dir",
                str(cf_dir),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert p_cf.returncode == 0, p_cf.stderr
        env_p = cf_dir / "cofold_contract_envelope.json"
        p_rust = subprocess.run(
            [str(rust_bin), "validate", str(env_p), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert p_rust.returncode == 0, p_rust.stderr + p_rust.stdout
