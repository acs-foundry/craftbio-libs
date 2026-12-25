"""WP-05 tests: committed pilots G3/G4 integration, WP-01 schema compliance, CLI guards, and Python/Rust ledger parity."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_bench.runner import repo_root
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_pnt.validator import validate_entity
from craftbio_rna.cli import main as rna_cli_main

ROOT = repo_root()
RUST_PNT_BIN = ROOT / "target" / "debug" / "craftbio-pnt"
PILOT_DIRS = (
    ROOT / "design" / "wp05" / "pilots" / "mrna_fgf21_masld",
    ROOT / "design" / "wp05" / "pilots" / "somatic_editing_pnpla3_masld",
    ROOT / "design" / "wp05" / "pilots" / "aptamer_vegfa_diabetes",
)


def test_all_three_wp05_pilots_validate_wp01_and_match_rust_ledger_parity(tmp_path: Path) -> None:
    for pdir in PILOT_DIRS:
        summary_p = pdir / "wp05_summary.json"
        cands_p = pdir / "candidates_wp01.json"
        constructs_p = pdir / "constructs_wp05.json"
        ledger_p = pdir / "wp05_ledger.jsonl"
        assert summary_p.is_file()
        assert cands_p.is_file()
        assert constructs_p.is_file()
        assert ledger_p.is_file()

        summary = json.loads(summary_p.read_text(encoding="utf-8"))
        assert summary["g3_campaign_decision"] == "conditional_pass"
        assert summary["g4_campaign_decision"] == "conditional_pass"
        assert summary["delivery_criterion"] == "pending_wp06"
        assert summary["g4_counts"]["g4_pass"] == 0  # never unconditional pass while pending_wp06
        assert summary["g4_counts"]["g4_fail"] >= 1  # negative controls caught by WP-04 G4

        # Every WP-01 TherapeuticCandidate passes schema validation and links construct_sha256
        cands = json.loads(cands_p.read_text(encoding="utf-8"))
        for cand in cands:
            v = validate_entity(cand, "TherapeuticCandidate")
            assert v.valid is True, f"{pdir.name}/{cand['id']}: {v.errors}"
            assert "construct_sha256=" in (cand.get("notes") or "")

        # Python ledger verify
        py_v = verify_ledger_file(ledger_p)
        assert py_v.valid is True, py_v.errors
        assert py_v.negative_results_preserved >= 1
        assert py_v.gate_decisions_preserved >= 2

        # Bit-for-bit Rust craftbio-pnt parity on ledger AND sample TherapeuticCandidate
        if RUST_PNT_BIN.is_file():
            r_led = subprocess.run(
                [str(RUST_PNT_BIN), "ledger", "verify", str(ledger_p)],
                capture_output=True,
                text=True,
                check=False,
            )
            assert r_led.returncode == 0, r_led.stderr
            assert py_v.final_chain_sha256 in r_led.stdout
            assert f"negative_results={py_v.negative_results_preserved}" in r_led.stdout

            sample_p = tmp_path / f"{pdir.name}_cand0.json"
            sample_p.write_text(json.dumps(cands[0], indent=2), encoding="utf-8")
            r_val = subprocess.run(
                [str(RUST_PNT_BIN), "validate", str(sample_p), "--schema", "TherapeuticCandidate"],
                capture_output=True,
                text=True,
                check=False,
            )
            assert r_val.returncode == 0, r_val.stderr


def test_cli_craftbio_rna_fold_and_scope_biosafety_blocks(capsys: pytest.CaptureFixture[str]) -> None:
    rc_fold = rna_cli_main(["fold", "--seq", "GGGCUUCGGCCC", "--duplex"])
    assert rc_fold == 0
    out = json.loads(capsys.readouterr().out)
    assert out["fold"]["mfe_kcal_mol"] == pytest.approx(-7.34, abs=0.02)
    assert "duplex" in out

    # Out-of-scope target -> exit 2
    assert rna_cli_main(["design-mrna", "--target", "OUT_OF_SCOPE", "--indication", "MASLD"]) == 2
    # Germline editing attempt -> exit 2
    assert rna_cli_main(["design-editing", "--target", "PNPLA3", "--indication", "MASLD", "--unsafe-germline-test"]) == 2
    # Viral replication modification attempt -> exit 2
    assert rna_cli_main(["design-cassette", "--target", "FGF21", "--indication", "MASLD", "--unsafe-modify-replication"]) == 2
    # Viral tropism modification attempt -> exit 2
    assert rna_cli_main(["design-cassette", "--target", "FGF21", "--indication", "MASLD", "--unsafe-modify-tropism"]) == 2
