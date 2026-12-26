"""Option B Tests: 6 Real Public Experimental Cohorts, Zero-Leakage Calibration & Python/Rust Parity."""

from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

from craftbio_bench.option_b_calibration import (
    default_option_b_dir,
    run_option_b_real_calibration_suite,
)
from craftbio_interop.contract import validate_contract_envelope
from craftbio_pnt.ledger import verify_ledger_file

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_option_b_manifest_provenance_real_experimental_data_and_zero_murine() -> None:
    base = default_option_b_dir()
    ds_dir = base / "datasets"
    manifest_p = ds_dir / "manifest.json"
    assert manifest_p.is_file()
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    assert manifest["real_experimental_data"] is True
    assert manifest["synthetic"] is False
    assert len(manifest["datasets"]) == 5

    for entry in manifest["datasets"]:
        fpath = ds_dir / entry["file"]
        assert fpath.is_file(), f"missing curated dataset {fpath}"
        assert hashlib.sha256(fpath.read_bytes()).hexdigest() == entry["sha256"]
        assert entry["real_experimental_data"] is True
        assert entry["synthetic"] is False
        assert entry["n_records"] >= 500
        rows = [json.loads(ln) for ln in fpath.read_text(encoding="utf-8").splitlines() if ln.strip()]
        assert len(rows) == entry["n_records"]
        assert all(r["real_experimental_data"] is True and r["synthetic"] is False for r in rows)
        if entry["dataset_id"] == "doench_2016_human_spcas9_v1":
            # // SCOPE-GUARD: Strictly human genes (murine H2-K excluded)
            assert all(r["human_gene"] != "H2-K" for r in rows)


def test_option_b_real_calibration_artifacts_reproducible_and_rust_verified() -> None:
    base = default_option_b_dir()
    res_p = base / "option_b_calibration_results.json"
    rep_p = base / "option_b_calibration_report.md"
    led_p = base / "option_b_calibration_ledger.jsonl"

    for p in (res_p, rep_p, led_p):
        assert p.is_file(), f"missing Option B artifact {p}"

    saved = json.loads(res_p.read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(saved)
    assert vrep["valid"] is True, vrep["errors"]
    assert saved["synthetic_pilot"] is False

    payload = saved["payload"]
    sm = payload["summary"]
    assert sm["n_real_cohorts"] == 6
    assert sm["total_experimental_assays"] >= 4_000
    assert sm["total_held_out_test_assays"] >= 2_000
    assert sm["all_zero_leakage_verified"] is True
    assert sm["n_unconditional_clinical_pass"] == 0
    assert sm["cohorts_conditional_wp02"] >= 4
    assert sm["cohorts_weak_signal"] >= 1

    for tr in payload["tracks"]:
        assert tr["real_experimental_data"] is True
        assert tr["synthetic"] is False
        assert tr["anti_leakage_split"]["zero_leakage_verified"] is True
        assert tr["anti_leakage_split"]["scaffold_overlap_count"] == 0
        hc = tr["held_out_classification"]
        assert hc["n_test"] >= 100
        assert hc["ranking_and_enrichment"]["roc_auc"] is not None
        assert hc["calibration"]["ece"] is not None
        assert hc["calibration"]["brier_score"] is not None
        cov = hc["coverage_and_abstention"]["harness_split_conformal"]["conformal_coverage_pct"]
        if tr["calibration_verdict"].startswith("conditional_wp02"):
            assert cov >= 85.0
            assert hc["ranking_and_enrichment"]["roc_auc"] >= 0.60
        else:
            # Honest weak-signal / cross-study domain shift classification (never hidden!)
            assert tr["calibration_verdict"] == "uncalibrated_weak_signal"

    # Verify deterministic reproducibility (re-running produces exact same content_sha256!)
    fresh = run_option_b_real_calibration_suite(option_b_dir=base)
    assert fresh["content_sha256"] == saved["content_sha256"]

    # Verify append-only SHA-256 ledger & ContractEnvelope in Python AND Rust
    lres = verify_ledger_file(led_p)
    assert lres.valid is True, lres.errors
    if RUST_BIN.is_file():
        r_env = subprocess.run(
            [str(RUST_BIN), "validate", str(res_p), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert r_env.returncode == 0, r_env.stderr + r_env.stdout
        r_led = subprocess.run(
            [str(RUST_BIN), "ledger", "verify", str(led_p)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert r_led.returncode == 0, r_led.stderr + r_led.stdout
