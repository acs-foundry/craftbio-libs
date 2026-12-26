"""Tests for Track 2: Real Empirical Calibration of HLA-DRB1 (NIH IEDB MHC-II) & Clinical Human PBPK t1/2."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

from craftbio_bench.track2_calibration import (
    default_track2_dir,
    run_track2_empirical_calibration,
)
from craftbio_interop.contract import validate_contract_envelope
from craftbio_pnt.ledger import verify_ledger_file


def test_track2_empirical_calibration_zero_leakage_ledger_and_determinism(tmp_path: Path) -> None:
    t2dir = default_track2_dir()
    res_p = t2dir / "track2_calibration_results.json"
    env = json.loads(res_p.read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(env)
    assert vrep["valid"], f"Track 2 ContractEnvelope invalid: {vrep['errors']}"
    assert env["synthetic_pilot"] is False

    p = env["payload"]
    assert p["real_experimental_data"] is True
    assert p["synthetic"] is False
    sm = p["summary"]
    assert sm["all_zero_leakage_verified"] is True
    assert sm["n_unconditional_pass"] == 0

    # Track 2A: Real NIH IEDB 8-allele HLA-DRB1 MHC-II (zero 9-mer & zero parent-antigen leakage!)
    t2a = p["track2a_hla_drb1_mhcii"]
    assert t2a["n_total"] == 1200
    assert t2a["n_test"] >= 600
    assert t2a["split_audit"]["zero_leakage_verified"] is True
    assert t2a["split_audit"]["shared_9mers_cal_vs_test"] == 0
    assert t2a["split_audit"]["shared_parent_antigens_cal_vs_test"] == 0
    assert t2a["pocket_calibrated_tepitope_l2"]["roc_auc"] >= 0.68
    assert t2a["pocket_calibrated_tepitope_l2"]["ece"] < t2a["raw_biomolcraft_tepitope_baseline"]["ece"]
    assert t2a["platt_1d_recalibrated_tepitope"]["ece"] < t2a["raw_biomolcraft_tepitope_baseline"]["ece"]
    assert t2a["pocket_calibrated_tepitope_l2"]["conformal_90_empirical_coverage"] >= 0.80
    assert len(t2a["per_allele_held_out_breakdown"]) == 8

    # Track 2B: Real 42 FDA/EMA Human Clinical PK t1/2 (zero drug-family leakage!)
    t2b = p["track2b_clinical_human_pbpk_thalf"]
    assert t2b["n_total_drugs"] == 42
    assert t2b["n_test"] >= 18
    assert t2b["split_audit"]["zero_leakage_verified"] is True
    assert t2b["split_audit"]["shared_drug_families_cal_vs_test"] == 0
    assert t2b["residual_calibrated_pbpk_held_out"]["mae"] < t2b["raw_wp07_pbpk_held_out"]["mae"]
    assert t2b["residual_calibrated_pbpk_held_out"]["spearman_rho"] >= 0.80
    assert t2b["residual_calibrated_pbpk_held_out"]["interval_coverage_pct"] >= 85.0

    # Verify WP-01 SHA-256 ledger (`EvidenceItem` ONLY -> WP-10 48 ModelCards preserved!)
    ledger_p = t2dir / "track2_calibration_ledger.jsonl"
    lrep = verify_ledger_file(ledger_p)
    assert lrep.valid, f"Track 2 ledger invalid: {lrep}"
    assert lrep.entries_checked == 4
    for ln in ledger_p.read_text(encoding="utf-8").splitlines():
        assert json.loads(ln)["entity_type"] == "EvidenceItem"

    # Bit-for-bit deterministic offline reproduction
    shutil.copytree(t2dir / "datasets", tmp_path / "datasets")
    repro = run_track2_empirical_calibration(output_dir=tmp_path)
    assert repro["content_sha256"] == env["content_sha256"]
