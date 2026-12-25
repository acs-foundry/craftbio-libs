"""WP-11 Tests: ContractEnvelope v1.0 Round-Trip Mappers, Negative Cases, Python/Rust Parity & Historical Audit."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from craftbio_interop.audit import audit_historical_artifacts, run_wp11_interoperability_suite
from craftbio_interop.contract import (
    migrate_to_contract_envelope,
    unwrap_original_payload,
    validate_contract_envelope,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_non_destructive_mappers_roundtrip_across_wp01_to_wp10_entities() -> None:
    sample_paths = [
        REPO_ROOT / "schemas" / "pnt" / "v1" / "pilots" / "pnt_peptide_incretin_glp1r_diabetes.json",
        REPO_ROOT / "schemas" / "pnt" / "v1" / "examples" / "therapeutic_candidate.example.json",
        REPO_ROOT / "schemas" / "pnt" / "v1" / "examples" / "evidence_item.example.json",
        REPO_ROOT / "schemas" / "pnt" / "v1" / "examples" / "model_card.example.json",
        REPO_ROOT / "schemas" / "pnt" / "v1" / "examples" / "gate_decision.example.json",
        REPO_ROOT / "delivery" / "wp06" / "pilots" / "peptide_glp1r_diabetes" / "handoff_wp07_wp08.json",
        REPO_ROOT / "pkpd" / "wp07" / "pilots" / "nucleic_pnpla3_masld" / "handoff_wp08_cmc.json",
        REPO_ROOT / "cmc" / "wp08" / "handoff_wp09_regulatory.json",
        REPO_ROOT / "regulatory" / "wp09" / "handoff_wp10.json",
        REPO_ROOT / "orchestration" / "wp10" / "campaign_state.json",
    ]
    for sp in sample_paths:
        raw = json.loads(sp.read_text(encoding="utf-8"))
        env = migrate_to_contract_envelope(raw, source_path_or_uri=str(sp.relative_to(REPO_ROOT)))
        vrep = validate_contract_envelope(env)
        assert vrep["valid"] is True, f"{sp.name}: {vrep['errors']}"
        unwrapped, sha_ok = unwrap_original_payload(env)
        assert sha_ok is True
        assert unwrapped == raw


def test_contract_envelope_negative_cases_python_and_rust_parity(tmp_path: Path) -> None:
    valid_path = REPO_ROOT / "interoperability" / "wp11" / "handoff_wp12.json"
    base = json.loads(valid_path.read_text(encoding="utf-8"))
    assert validate_contract_envelope(base)["valid"] is True

    # 1. Tampered payload -> HASH_MISMATCH
    tampered = json.loads(json.dumps(base))
    tampered["uncertainty"]["summary"] = "altered string"
    r_tamp = validate_contract_envelope(tampered)
    assert r_tamp["valid"] is False and any("HASH_MISMATCH" in e for e in r_tamp["errors"])

    # 2. Missing scope / empty targets -> rejected
    no_scope = json.loads(json.dumps(base))
    no_scope["scope"]["human_targets"] = []
    assert validate_contract_envelope(no_scope)["valid"] is False

    # 3. Out-of-allowlist target -> rejected
    bad_targ = json.loads(json.dumps(base))
    bad_targ["scope"]["human_targets"] = ["NONEXISTENT_GENE"]
    assert validate_contract_envelope(bad_targ)["valid"] is False

    # 4. Invalid evidence_type -> rejected
    bad_ev = json.loads(json.dumps(base))
    bad_ev["evidence_type"] = "unlabeled_magic"
    assert validate_contract_envelope(bad_ev)["valid"] is False

    # 5. Activated purchase / shipping / wet / submission guardrails -> rejected
    for flag in ("purchasing_enabled", "shipping_enabled", "wet_execution_enabled", "regulatory_submission_enabled"):
        bad_g = json.loads(json.dumps(base))
        bad_g["guardrails"][flag] = True
        rg = validate_contract_envelope(bad_g)
        assert rg["valid"] is False and any("PURCHASE_GUARD_VIOLATION" in e for e in rg["errors"])

    # 6. PII embedded in envelope -> rejected
    bad_pii = json.loads(json.dumps(base))
    bad_pii["uncertainty"]["summary"] = "Patient contact: john.doe@clinic.org"
    assert validate_contract_envelope(bad_pii)["valid"] is False

    # 7. Rust CLI bit-for-bit parity on valid & tampered ContractEnvelope
    if RUST_BIN.is_file():
        p_ok = subprocess.run(
            [str(RUST_BIN), "validate", str(valid_path), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert p_ok.returncode == 0, p_ok.stderr
        assert "OK [ContractEnvelope]" in p_ok.stdout

        tamp_file = tmp_path / "tampered_env.json"
        tamp_file.write_text(json.dumps(tampered, indent=2), encoding="utf-8")
        p_bad = subprocess.run(
            [str(RUST_BIN), "validate", str(tamp_file), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert p_bad.returncode != 0
        assert "HASH_MISMATCH" in (p_bad.stderr + p_bad.stdout)


def test_historical_audit_non_destructive_and_wp11_reproducibility(tmp_path: Path) -> None:
    res = audit_historical_artifacts(repo_root=REPO_ROOT)
    rep = res["report"]
    assert rep["historical_files_modified"] == 0
    assert rep["counts"]["total_audited"] >= 60
    assert rep["counts"]["conformant_v1_native"] >= 40
    assert rep["counts"]["conformant_via_non_destructive_mapper"] >= 20
    # Honestly flags WP-10 handoff_wp11.json for missing top-level self-contained scope
    non_conf = [r for r in rep["records"] if r["status"] == "non_conformant"]
    assert any(r["artifact_path"] == "orchestration/wp10/handoff_wp11.json" for r in non_conf)

    # Reproducibility across two fresh runs into tmp_path
    r1 = run_wp11_interoperability_suite(out_dir=tmp_path / "run1")
    r2 = run_wp11_interoperability_suite(out_dir=tmp_path / "run2")
    assert r1["matrix_sha256"] == r2["matrix_sha256"]
    assert r1["handoff_wp12_content_sha256"] == r2["handoff_wp12_content_sha256"]
