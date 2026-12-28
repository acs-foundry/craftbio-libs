"""WP-02 end-to-end tests: reproducibility, Rust/Python WP-01 ledger parity, tamper detection, and unblinding."""

from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import pytest

from craftbio_bench.cli import main as bench_cli_main
from craftbio_bench.prospective import (
    evaluate_blind_outcomes,
    verify_prospective_package,
)
from craftbio_bench.runner import repo_root, run_benchmark
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_pnt.validator import validate_file

ROOT = repo_root()
BASELINE_CONFIG = ROOT / "benchmarks" / "wp02" / "configs" / "baseline_wp02.json"
BASELINE_DIR = ROOT / "benchmarks" / "wp02" / "baseline"
PROSPECTIVE_DIR = ROOT / "benchmarks" / "wp02" / "prospective"
RUST_PNT_BIN = ROOT / "target" / "debug" / "craftbio-pnt"


def test_cli_check_prereqs_succeeds(capsys: pytest.CaptureFixture[str]) -> None:
    rc = bench_cli_main(["check-prereqs"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert out["wp01_ready"] is True
    assert out["allowlist_targets"] >= 45
    assert out["missing_schemas"] == []


def test_committed_baseline_and_prospective_ledgers_verify_in_python_and_rust() -> None:
    baseline_ledger = BASELINE_DIR / "baseline_ledger.jsonl"
    prospective_ledger = PROSPECTIVE_DIR / "prospective_ledger.jsonl"
    assert baseline_ledger.is_file()
    assert prospective_ledger.is_file()

    py_base = verify_ledger_file(baseline_ledger)
    assert py_base.valid is True, py_base.errors
    assert py_base.entries_checked == 27
    assert py_base.negative_results_preserved >= 1
    assert py_base.gate_decisions_preserved == 9

    py_prosp = verify_ledger_file(prospective_ledger)
    assert py_prosp.valid is True, py_prosp.errors
    assert py_prosp.entries_checked == 8
    assert py_prosp.gate_decisions_preserved == 2

    # Validate both pre-registered blind ProtocolPNT files
    for fname in ("protocol_peptide_blind_glp1r.pnt.json", "protocol_nucleic_blind_pnpla3.pnt.json"):
        rep = validate_file(PROSPECTIVE_DIR / fname, "ProtocolPNT")
        assert rep.valid is True, rep.errors

    # Cross-check bit-for-bit parity with Rust craftbio-pnt if compiled
    if RUST_PNT_BIN.is_file():
        r_base = subprocess.run(
            [str(RUST_PNT_BIN), "ledger", "verify", str(baseline_ledger)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert r_base.returncode == 0, r_base.stderr
        assert py_base.final_chain_sha256 in r_base.stdout

        r_prosp = subprocess.run(
            [str(RUST_PNT_BIN), "ledger", "verify", str(prospective_ledger)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert r_prosp.returncode == 0, r_prosp.stderr
        assert py_prosp.final_chain_sha256 in r_prosp.stdout


@pytest.mark.needs_cli("genecraft-cli", "biomolcraft-cli")
def test_harness_is_bit_for_bit_reproducible_same_seed(tmp_path: Path) -> None:
    """Running the full baseline config twice with the same seed yields identical canonical hashes."""
    # Use a compact 2-track subset (1 peptide + 1 nucleic) pointing to real manifest for fast CI runtime
    cfg = json.loads(BASELINE_CONFIG.read_text(encoding="utf-8"))
    subset_ids = {"genecraft_peptide_proteolysis", "biomolcraft_mrna_leader_audit"}
    cfg["run_id"] = "wp02-repro-check"
    cfg["bootstrap_resamples"] = 100
    cfg["tracks"] = [t for t in cfg["tracks"] if t["track_id"] in subset_ids]
    cfg_path = tmp_path / "repro_config.json"
    cfg_path.write_text(json.dumps(cfg, indent=2), encoding="utf-8")

    out_a = tmp_path / "run_a"
    out_b = tmp_path / "run_b"
    res_a = run_benchmark(cfg_path, out_a)
    res_b = run_benchmark(cfg_path, out_b)

    assert res_a["results_canonical_sha256"] == res_b["results_canonical_sha256"]
    assert res_a["ledger"]["final_chain_sha256"] == res_b["ledger"]["final_chain_sha256"]
    assert res_a["ledger"]["verified"] is True
    assert (out_a / "baseline_metrics.csv").read_text(encoding="utf-8") == (
        out_b / "baseline_metrics.csv"
    ).read_text(encoding="utf-8")
    assert (out_a / "baseline_report.md").read_text(encoding="utf-8") == (
        out_b / "baseline_report.md"
    ).read_text(encoding="utf-8")


def test_prospective_package_is_blinded_and_detects_tampering(tmp_path: Path) -> None:
    ver = verify_prospective_package(PROSPECTIVE_DIR)
    assert ver["valid"] is True, ver["errors"]
    assert ver["outcomes_status"] == "blinded_pending_external_validation"
    assert ver["lock_sha256"] is not None

    # Copy to tmp_path and tamper 1 prediction score -> MUST fail verification and block evaluation
    tampered_dir = tmp_path / "prospective_tampered"
    shutil.copytree(PROSPECTIVE_DIR, tampered_dir)
    locked_path = tampered_dir / "locked_predictions.json"
    pkg = json.loads(locked_path.read_text(encoding="utf-8"))
    pkg["peptide_predictions"][0]["composite_rank_score"] = round(
        pkg["peptide_predictions"][0]["composite_rank_score"] + 0.0001, 4
    )
    locked_path.write_text(json.dumps(pkg, indent=2), encoding="utf-8")

    tampered_ver = verify_prospective_package(tampered_dir)
    assert tampered_ver["valid"] is False
    assert any("hash mismatch" in e for e in tampered_ver["errors"])

    # CLI exit code must be non-zero
    rc = bench_cli_main(["prospective-verify", "--package-dir", str(tampered_dir)])
    assert rc != 0

    # Separate unblinding evaluation must refuse a tampered package
    dummy_outcomes = tmp_path / "outcomes.json"
    dummy_outcomes.write_text(json.dumps({"peptide": []}), encoding="utf-8")
    with pytest.raises(ValueError, match="tampered/invalid"):
        evaluate_blind_outcomes(tampered_dir, dummy_outcomes)


def test_separate_unblinding_evaluator_scores_external_outcomes_in_tmp(tmp_path: Path) -> None:
    """Verify separate unblinding evaluation on an intact copy without touching real blinded files."""
    work_dir = tmp_path / "prospective_copy"
    shutil.copytree(PROSPECTIVE_DIR, work_dir)

    # Synthetic in-test external outcomes fixture (never written to repo; tests math only)
    outcomes_payload = {
        "peptide": [
            {"blind_id": "BLIND-PEP-03", "binary_outcome": 1, "continuous_outcome": 0.92},
            {"blind_id": "BLIND-PEP-05", "binary_outcome": 1, "continuous_outcome": 0.80},
            {"blind_id": "BLIND-PEP-02", "binary_outcome": 1, "continuous_outcome": 0.71},
            {"blind_id": "BLIND-PEP-01", "binary_outcome": 0, "continuous_outcome": 0.45},
            {"blind_id": "BLIND-PEP-06", "binary_outcome": 0, "continuous_outcome": 0.15},
            {"blind_id": "BLIND-PEP-04", "binary_outcome": 0, "continuous_outcome": 0.10},
        ],
        "nucleic_acid": [
            {"blind_id": "BLIND-NUC-01", "binary_outcome": 1, "continuous_outcome": 0.90},
            {"blind_id": "BLIND-NUC-02", "binary_outcome": 1, "continuous_outcome": 0.85},
            {"blind_id": "BLIND-NUC-03", "binary_outcome": 1, "continuous_outcome": 0.80},
            {"blind_id": "BLIND-NUC-06", "binary_outcome": 0, "continuous_outcome": 0.25},
            {"blind_id": "BLIND-NUC-05", "binary_outcome": 0, "continuous_outcome": 0.20},
            {"blind_id": "BLIND-NUC-04", "binary_outcome": 0, "continuous_outcome": 0.05},
        ],
    }
    outcomes_path = tmp_path / "external_outcomes_test.json"
    outcomes_path.write_text(json.dumps(outcomes_payload, indent=2), encoding="utf-8")

    ev = evaluate_blind_outcomes(work_dir, outcomes_path, seed=20261225)
    assert ev["lock_sha256"] is not None
    assert ev["pilots"]["peptide"]["spearman_rho_vs_continuous"] == 1.0
    assert ev["pilots"]["peptide"]["classification"]["ranking_and_enrichment"]["top_k_precision"] == 1.0
    assert ev["pilots"]["nucleic_acid"]["classification"]["ranking_and_enrichment"]["top_k_precision"] == 1.0
    # Confirm BLIND-NUC-06 off-target control was flagged in locked predictions
    locked = json.loads((work_dir / "locked_predictions.json").read_text(encoding="utf-8"))
    nuc06 = next(x for x in locked["nucleic_acid_predictions"] if x["blind_id"] == "BLIND-NUC-06")
    assert nuc06["seqcraft_offtarget"]["offtarget_alert"] is True
    assert nuc06["seqcraft_offtarget"]["non_target_hits_le_2mm"] >= 1
    assert nuc06["predicted_rank"] > 3
