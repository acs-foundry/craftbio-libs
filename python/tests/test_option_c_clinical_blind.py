"""Tests for Option C — Blind Retrospective Clinical Validation (18 Real Clinical Drugs & Controls)."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from craftbio_bench.option_c_clinical_blind import (
    build_clinical_retrospective_panel,
    default_option_c_dir,
    run_option_c_blind_clinical_validation,
)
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


def test_option_c_artifacts_deterministic_and_honest(tmp_path: Path) -> None:
    out_dir = default_option_c_dir()
    committed_path = out_dir / "option_c_clinical_blind_results.json"
    assert committed_path.is_file()
    committed = json.loads(committed_path.read_text(encoding="utf-8"))

    # ContractEnvelope validity & frozen content hash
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

    # Honest audit assertions: nucleic acids 8/8, peptides 4/4 specificity & 6 honest FN domain-shift findings
    nuc = sm["nucleic_acids_combined"]
    pep = sm["peptides_combined"]
    ov = sm["overall_combined"]
    assert nuc["tp"] == 4 and nuc["tn"] == 4 and nuc["fp"] == 0 and nuc["fn"] == 0
    assert pep["tn"] == 4 and pep["fp"] == 0 and pep["fn"] == 6
    assert ov["specificity"] == 1.0
    assert len(payload["false_negative_diagnoses"]) == 6
    assert len(payload["false_positive_diagnoses"]) == 0

    # Bit-for-bit deterministic re-execution into tmp_path
    rerun = run_option_c_blind_clinical_validation(output_dir=tmp_path)
    assert rerun["content_sha256"] == committed["content_sha256"]
    assert rerun["envelope_id"] == committed["envelope_id"]


def test_option_c_ledger_python_and_rust_parity_without_touching_wp10_modelcards() -> None:
    out_dir = default_option_c_dir()
    ledger_path = out_dir / "option_c_clinical_blind_ledger.jsonl"
    assert ledger_path.is_file()

    # Python ledger verification
    py_ver = verify_ledger_file(ledger_path)
    assert py_ver.valid, py_ver.errors
    assert py_ver.entries_checked == 36

    # Ensure zero ModelCard entries were emitted (protects WP-10 frozen 48 ModelCards invariant)
    lines = [json.loads(ln) for ln in ledger_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    entity_types = {ln["entity_type"] for ln in lines}
    assert entity_types == {"EvidenceItem", "GateDecision"}
    assert "ModelCard" not in entity_types

    # Rust binary parity (if compiled)
    rust_bin = _repo_root() / "target" / "debug" / "craftbio-pnt"
    if rust_bin.is_file():
        p_led = subprocess.run(
            [str(rust_bin), "ledger", "verify", str(ledger_path)],
            check=False,
            capture_output=True,
            text=True,
        )
        assert p_led.returncode == 0, p_led.stderr + p_led.stdout

        p_env = subprocess.run(
            [
                str(rust_bin),
                "validate",
                str(out_dir / "option_c_clinical_blind_results.json"),
                "--schema",
                "ContractEnvelope",
            ],
            check=False,
            capture_output=True,
            text=True,
        )
        assert p_env.returncode == 0, p_env.stderr + p_env.stdout
