"""WP-04 tests: craftbio-bench dataset/calibration verification, CLI, reproducibility, and Python/Rust ledger parity."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_bench.runner import repo_root, verify_dataset_manifest
from craftbio_develop.cli import main as develop_cli_main
from craftbio_develop.triage import assess_candidates
from craftbio_pnt.ledger import verify_ledger_file

ROOT = repo_root()
RUST_PNT_BIN = ROOT / "target" / "debug" / "craftbio-pnt"
WP04_MANIFEST = ROOT / "developability" / "wp04" / "datasets" / "manifest.json"
WP04_CAL_LEDGER = ROOT / "developability" / "wp04" / "calibration" / "baseline_ledger.jsonl"
PEP_PILOT_DIR = ROOT / "developability" / "wp04" / "pilots" / "peptide_glp1r_diabetes"
NUC_PILOT_DIR = ROOT / "developability" / "wp04" / "pilots" / "nucleic_pnpla3_masld"
WP03_PEP_CANDS = ROOT / "discovery" / "wp03" / "pilots" / "peptide_glp1r_diabetes" / "candidates_wp01.json"


def test_wp04_datasets_manifest_sha256_and_zero_leakage() -> None:
    rep = verify_dataset_manifest(WP04_MANIFEST)
    assert rep["valid"] is True, rep["errors"]
    assert len(rep["datasets"]) == 7
    for ds in rep["datasets"]:
        assert ds["split_audit"]["zero_leakage_verified"] is True
        assert ds["split_audit"]["id_overlap_count"] == 0
        assert ds["split_audit"]["cluster_overlap_count"] == 0
        assert ds["split_audit"]["gene_overlap_count"] == 0


def test_assessment_is_reproducible_bit_for_bit() -> None:
    cands = json.loads(WP03_PEP_CANDS.read_text(encoding="utf-8"))[:3]
    a1 = assess_candidates(cands)
    a2 = assess_candidates(cands)
    assert a1["assessment_canonical_sha256"] == a2["assessment_canonical_sha256"]
    assert a1["counts"] == a2["counts"]


def test_committed_wp04_calibration_and_g4_pilot_ledgers_verify_in_python_and_rust() -> None:
    ledgers = [
        (WP04_CAL_LEDGER, 21, 0, 7),
        (PEP_PILOT_DIR / "g4_ledger.jsonl", 34, 4, 17),
        (NUC_PILOT_DIR / "g4_ledger.jsonl", 26, 0, 13),
    ]
    for path, exp_entries, exp_min_neg, exp_gates in ledgers:
        assert path.is_file(), f"missing ledger {path}"
        py_v = verify_ledger_file(path)
        assert py_v.valid is True, py_v.errors
        assert py_v.entries_checked == exp_entries
        assert py_v.negative_results_preserved >= exp_min_neg
        assert py_v.gate_decisions_preserved == exp_gates

        if RUST_PNT_BIN.is_file():
            r = subprocess.run(
                [str(RUST_PNT_BIN), "ledger", "verify", str(path)],
                capture_output=True,
                text=True,
                check=False,
            )
            assert r.returncode == 0, r.stderr
            assert py_v.final_chain_sha256 in r.stdout
            assert f"negative_results={py_v.negative_results_preserved}" in r.stdout

    # Confirm both pilot summaries declare conditional_pass, pending_wp06, and excluded WP-02 models
    for pdir in (PEP_PILOT_DIR, NUC_PILOT_DIR):
        s = json.loads((pdir / "g4_summary.json").read_text(encoding="utf-8"))
        assert s["campaign_g4_decision"] == "conditional_pass"
        assert s["delivery_criterion"] == "pending_wp06"
        assert "admetcraft_qsar_peptide" in s["excluded_wp02_fail_models"]
        assert "seqcraft_solubility_peptide" in s["excluded_wp02_fail_models"]


def test_cli_develop_commands_and_out_of_scope_rejection(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert develop_cli_main(["registry"]) == 0
    reg_out = json.loads(capsys.readouterr().out)
    assert len(reg_out["endpoints"]) == 12

    assert develop_cli_main(["index-benchmark"]) == 0
    idx_out = json.loads(capsys.readouterr().out)
    assert idx_out["records_indexed"] == 47
    assert idx_out["full_grch38_verified"] is False

    # Assess + report subcommands on 2 WP-03 candidates in tmp_path
    subset = json.loads(WP03_PEP_CANDS.read_text(encoding="utf-8"))[:2]
    sub_file = tmp_path / "two_cands.json"
    sub_file.write_text(json.dumps(subset, indent=2), encoding="utf-8")
    ass_file = tmp_path / "assessment.json"
    rep_file = tmp_path / "report.md"
    assert develop_cli_main(["assess", "--candidates", str(sub_file), "--out", str(ass_file)]) == 0
    assert ass_file.is_file()
    assert develop_cli_main(["report", "--assessment", str(ass_file), "--out", str(rep_file)]) == 0
    assert rep_file.is_file()

    # Out-of-scope candidate rejected with exit code 2
    bad = dict(subset[0])
    bad["human_target"] = "NON_HUMAN_VIRAL"
    bad_file = tmp_path / "bad_cand.json"
    bad_file.write_text(json.dumps([bad]), encoding="utf-8")
    assert develop_cli_main(["assess", "--candidates", str(bad_file)]) == 2
