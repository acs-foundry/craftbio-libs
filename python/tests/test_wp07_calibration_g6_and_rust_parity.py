"""WP-07 Tests: craftbio-bench Calibration, WP-06 Handoff Integration, Gate G6 & Rust Ledger Parity."""

from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

from craftbio_delivery.triage_integration import EXISTING_PILOTS_MANIFEST
from craftbio_pnt.ledger import verify_ledger_file

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_wp07_calibration_manifest_metrics_and_rust_ledger_parity() -> None:
    ds_dir = REPO_ROOT / "pkpd" / "wp07" / "datasets"
    manifest = json.loads((ds_dir / "manifest.json").read_text(encoding="utf-8"))
    for entry in manifest["datasets"]:
        fpath = ds_dir / entry["file"]
        assert fpath.is_file()
        assert hashlib.sha256(fpath.read_bytes()).hexdigest() == entry["sha256"]

    cal_dir = REPO_ROOT / "pkpd" / "wp07" / "calibration"
    cal = json.loads((cal_dir / "baseline_pk_calibration.json").read_text(encoding="utf-8"))
    comp = cal["wp02_admetcraft_peptide_baseline_comparison"]
    assert comp["admetcraft_status"] == "HARD_EXCLUDED_ON_PEPTIDES"
    # Mechanistic WP-07 PBPK improves dramatically over WP-02 failed AdmetCraft on peptides
    assert comp["wp07_pbpk_test_mae_log10_h"] < comp["admetcraft_wp02_mae_log10_h"]
    assert comp["wp07_pbpk_test_spearman_rho"] > 0.85
    assert comp["wp07_pbpk_test_ci90_coverage_pct"] >= 75.0

    for tr in cal["tracks_evaluated"]:
        assert tr["split_audit"]["zero_leakage_verified"] is True
        assert tr["held_out_test_metrics"]["mae"] is not None
        assert tr["held_out_test_metrics"]["rmse"] is not None
        assert tr["held_out_test_metrics"]["interval_coverage_pct"] is not None

    # Uncalibrated endpoints explicitly declared
    assert len(cal["uncalibrated_endpoints_declared"]) >= 3
    assert all(u["status"] == "uncalibrated_pending_wp02" for u in cal["uncalibrated_endpoints_declared"])

    # Calibration ledger verified in both Python and Rust
    cal_ledger = cal_dir / "calibration_ledger.jsonl"
    py_ver = verify_ledger_file(cal_ledger)
    assert py_ver.valid
    if RUST_BIN.is_file():
        proc = subprocess.run(
            [str(RUST_BIN), "ledger", "verify", str(cal_ledger)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0
        assert f"entries={py_ver.entries_checked}" in proc.stdout
        assert f"final_chain_sha256={py_ver.final_chain_sha256}" in proc.stdout


def test_five_pilots_wp06_handoff_gate_g6_wp08_handoff_and_rust_parity() -> None:
    pkpd_pilots = REPO_ROOT / "pkpd" / "wp07" / "pilots"
    wp06_pilots = REPO_ROOT / "delivery" / "wp06" / "pilots"
    idx = json.loads((pkpd_pilots / "pilots_g6_index.json").read_text(encoding="utf-8"))
    assert idx["pilots_evaluated"] == 5

    for slug, _, _ in EXISTING_PILOTS_MANIFEST:
        pdir = pkpd_pilots / slug
        summary = json.loads((pdir / "g6_summary.json").read_text(encoding="utf-8"))
        dossiers_doc = json.loads((pdir / "pkpd_dossiers.json").read_text(encoding="utf-8"))
        wp08_doc = json.loads((pdir / "handoff_wp08_cmc.json").read_text(encoding="utf-8"))
        wp06_ho = json.loads((wp06_pilots / slug / "handoff_wp07_wp08.json").read_text(encoding="utf-8"))
        wp06_hashes = {h["candidate_id"]: h["handoff_sha256"] for h in wp06_ho["handoffs"]}

        # Honest Gate G6: uncalibrated WP-06/WP-07 proxies MUST NOT force unconditional G6 pass
        assert summary["counts"]["g6_pass"] == 0
        assert summary["campaign_g6_decision"] == "conditional_pass"
        assert wp08_doc["descriptor_only"] is True
        assert wp08_doc["no_purchasing_or_wet_execution"] is True
        assert wp08_doc["n_candidates"] == summary["counts"]["total"]

        # Verify peptide pilot PBPK screens out rapid-clearance unmodified linear peptides beyond G4
        if slug == "peptide_glp1r_diabetes":
            assert summary["counts"]["g6_fail"] == 7
            assert summary["counts"]["g6_conditional_pass"] == 9

        # Every candidate linked to exact WP-06 handoff hash & mass-conserved PBPK
        for d in dossiers_doc["dossiers"]:
            cid = d["candidate_id"]
            assert d["upstream_wp06_handoff_sha256"] == wp06_hashes[cid]
            assert d["pbpk_simulation"]["mass_balance_audit"]["mass_conserved"] is True
            assert len(d["experimental_validation_plan"]) >= 3
            assert len(d["wp08_cmc_handoff"]["feedback_to_wp04_wp06_falsification_triggers"]) >= 2

        # Exact Python / Rust ledger verification
        ledger_path = pdir / "g6_pkpd_ledger.jsonl"
        py_ver = verify_ledger_file(ledger_path)
        assert py_ver.valid, f"Python verification failed for {slug}: {py_ver.errors}"
        if RUST_BIN.is_file():
            proc = subprocess.run(
                [str(RUST_BIN), "ledger", "verify", str(ledger_path)],
                capture_output=True,
                text=True,
                check=False,
            )
            assert proc.returncode == 0, f"Rust verify failed for {slug}: {proc.stderr} {proc.stdout}"
            assert f"entries={py_ver.entries_checked}" in proc.stdout
            assert f"negative_results={py_ver.negative_results_preserved}" in proc.stdout
            assert f"gate_decisions={py_ver.gate_decisions_preserved}" in proc.stdout
            assert f"final_chain_sha256={py_ver.final_chain_sha256}" in proc.stdout
