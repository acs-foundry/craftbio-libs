"""Cross-language parity tests between Rust `craftbio-pnt` and Python `craftbio_pnt`."""

from __future__ import annotations

import copy
import json
import subprocess
from pathlib import Path
from typing import Any

import pytest

from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.validator import validate_file


def _run_rust(rust_bin: Path, args: list[str]) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [str(rust_bin), *args],
        check=False,
        capture_output=True,
        text=True,
    )


def test_rust_and_python_agree_on_all_pilots_examples_and_hashes(
    rust_cli_bin: Path, pilots_dir: Path, examples_dir: Path
) -> None:
    if not rust_cli_bin.is_file():
        pytest.skip(f"Rust binary not built at {rust_cli_bin}")

    cases = [
        (pilots_dir / "pnt_peptide_incretin_glp1r_diabetes.json", "ProtocolPNT"),
        (pilots_dir / "pnt_nucleic_acid_galnac_sirna_pnpla3_masld.json", "ProtocolPNT"),
        (examples_dir / "protocol_pnt.example.json", "ProtocolPNT"),
        (examples_dir / "therapeutic_candidate.example.json", "TherapeuticCandidate"),
        (examples_dir / "campaign.example.json", "Campaign"),
        (examples_dir / "assay_result.example.json", "AssayResult"),
        (examples_dir / "evidence_item.example.json", "EvidenceItem"),
        (examples_dir / "model_card.example.json", "ModelCard"),
        (examples_dir / "gate_decision.example.json", "GateDecision"),
    ]
    for path, schema in cases:
        py_rep = validate_file(path, schema)
        proc = _run_rust(rust_cli_bin, ["validate", str(path), "--schema", schema, "--json"])
        assert proc.returncode == 0, f"Rust rejected {path.name}: {proc.stderr}"
        rs_rep = json.loads(proc.stdout)
        assert rs_rep["valid"] is True
        assert rs_rep["canonical_sha256"] == py_rep.canonical_sha256


def test_rust_and_python_canonical_hash_parity_on_float_and_unicode_edge_cases(
    rust_cli_bin: Path, tmp_path: Path, valid_evidence_item: dict[str, Any]
) -> None:
    if not rust_cli_bin.is_file():
        pytest.skip(f"Rust binary not built at {rust_cli_bin}")

    for edge_val, note in [
        (0.0, "zero"),
        (1.0, "integer-valued float"),
        (0.062, "sub-unit float"),
        (1e-5, "scientific small float"),
        (-3.14159265, "negative decimal"),
        ("péptido α/β con ñ y «comillas»", "UTF-8 accents and quotes"),
    ]:
        ev = copy.deepcopy(valid_evidence_item)
        ev["value"] = edge_val
        ev["interpretation"] = f"Parity test ({note}) for in silico GLP1R prediction."
        p = tmp_path / f"edge_{abs(hash(note))}.json"
        p.write_text(json.dumps(ev, ensure_ascii=False), encoding="utf-8")

        py_hash = canonical_sha256_hex(ev)
        proc = _run_rust(rust_cli_bin, ["validate", str(p), "--schema", "EvidenceItem", "--json"])
        assert proc.returncode == 0, proc.stderr
        rs_rep = json.loads(proc.stdout)
        assert rs_rep["canonical_sha256"] == py_hash


def test_rust_and_python_interoperate_on_shared_append_only_ledger(
    rust_cli_bin: Path,
    tmp_path: Path,
    valid_protocol_pnt: dict[str, Any],
    valid_assay_result: dict[str, Any],
) -> None:
    if not rust_cli_bin.is_file():
        pytest.skip(f"Rust binary not built at {rust_cli_bin}")

    pnt_file = tmp_path / "pnt.json"
    pnt_file.write_text(json.dumps(valid_protocol_pnt), encoding="utf-8")
    ledger = tmp_path / "shared.jsonl"

    # Entry 1 appended by Rust
    p1 = _run_rust(
        rust_cli_bin,
        [
            "ledger",
            "append",
            str(ledger),
            "--entity-file",
            str(pnt_file),
            "--schema",
            "ProtocolPNT",
            "--entry-id",
            "LED-MIX-001",
            "--author",
            "RustCLI",
            "--source",
            "parity:1",
            "--date",
            "2026-12-25T10:00:00Z",
        ],
    )
    assert p1.returncode == 0, p1.stderr

    # Entry 2 appended by Python (negative result)
    append_ledger_entry(
        ledger,
        valid_assay_result,
        entity_type="AssayResult",
        entry_id="LED-MIX-002",
        author="PythonAPI",
        source="parity:2",
        date="2026-12-25T10:05:00Z",
    )

    # Both Rust and Python verify the shared ledger and compute the exact same chain tip
    py_ver = verify_ledger_file(ledger)
    assert py_ver.valid, py_ver.errors

    rs_proc = _run_rust(rust_cli_bin, ["ledger", "verify", str(ledger), "--json"])
    assert rs_proc.returncode == 0, rs_proc.stderr
    rs_ver = json.loads(rs_proc.stdout)
    assert rs_ver["valid"] is True
    assert rs_ver["entries_checked"] == 2
    assert rs_ver["negative_results_preserved"] == 1
    assert rs_ver["final_chain_sha256"] == py_ver.final_chain_sha256
