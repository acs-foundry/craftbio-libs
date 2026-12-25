"""WP-08 Tests: ProductionPNT v1.1.0 Schema, Python/Rust Parity, Determinism & 5-Pilot Gate G8."""

from __future__ import annotations

import copy
import json
import subprocess
from pathlib import Path

from jsonschema import Draft202012Validator

from craftbio_cmc.gate_g8 import assess_candidate_cmc_g8
from craftbio_cmc.production_pnt import load_production_pnt_schema, validate_production_pnt
from craftbio_delivery.triage_integration import EXISTING_PILOTS_MANIFEST
from craftbio_pnt.ledger import verify_ledger_file

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"

REQUIRED_PILOT_FILES = (
    "production_pnts.json",
    "route_comparison.csv",
    "qc_spec.json",
    "coa_template.json",
    "supplier_budget.json",
    "tech_transfer_package.json",
    "g8_report.md",
    "g8_summary.json",
    "g8_ledger.jsonl",
)


def test_production_pnt_v1_1_schema_valid_and_rust_python_parity(tmp_path: Path) -> None:
    schema = load_production_pnt_schema()
    Draft202012Validator.check_schema(schema)
    assert schema["version"] == "1.1.0"
    assert schema["title"] == "ProductionPNT"
    assert schema["additionalProperties"] is False

    # Load a real emitted ProductionPNT from pilot 1
    pnts_doc = json.loads(
        (REPO_ROOT / "cmc/wp08/pilots/peptide_glp1r_diabetes/production_pnts.json").read_text(encoding="utf-8")
    )
    pnt = pnts_doc["production_pnts"][0]
    py_rep = validate_production_pnt(pnt)
    assert py_rep["valid"] is True
    assert len(py_rep["canonical_sha256"]) == 64

    # Validate in Rust CLI under BOTH ProductionPNT and OrderSpecification aliases
    pnt_file = tmp_path / "valid_production_pnt.json"
    pnt_file.write_text(json.dumps(pnt, indent=2), encoding="utf-8")
    if RUST_BIN.is_file():
        for alias in ("ProductionPNT", "OrderSpecification"):
            proc = subprocess.run(
                [str(RUST_BIN), "validate", str(pnt_file), "--schema", alias, "--json"],
                capture_output=True,
                text=True,
                check=False,
            )
            assert proc.returncode == 0, f"Rust validate failed for {alias}: {proc.stderr} {proc.stdout}"
            rust_rep = json.loads(proc.stdout)
            assert rust_rep["valid"] is True
            assert rust_rep["canonical_sha256"] == py_rep["canonical_sha256"]

    # Mutate purchasing_enabled=True -> MUST fail in BOTH Python and Rust!
    tampered = copy.deepcopy(pnt)
    tampered["order_specification"]["purchasing_enabled"] = True
    assert validate_production_pnt(tampered)["valid"] is False
    bad_file = tmp_path / "bad_purchasing_pnt.json"
    bad_file.write_text(json.dumps(tampered, indent=2), encoding="utf-8")
    if RUST_BIN.is_file():
        proc_bad = subprocess.run(
            [str(RUST_BIN), "validate", str(bad_file), "--schema", "ProductionPNT"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc_bad.returncode != 0


def test_cmc_assessment_is_deterministic_and_reproducible() -> None:
    cands = json.loads(
        (REPO_ROOT / "design/wp05/pilots/mrna_fgf21_masld/candidates_wp01.json").read_text(encoding="utf-8")
    )
    r1 = assess_candidate_cmc_g8(candidate=cands[0], probe_genecraft_lab=False)
    r2 = assess_candidate_cmc_g8(candidate=cands[0], probe_genecraft_lab=False)
    assert r1["production_pnt"] == r2["production_pnt"]
    assert r1["route_comparison"]["comparison_sha256"] == r2["route_comparison"]["comparison_sha256"]
    assert r1["budget"]["budget_sha256"] == r2["budget"]["budget_sha256"]


def test_five_pilots_wp08_artifacts_honest_g8_wp09_handoff_and_rust_ledger_parity() -> None:
    cmc_root = REPO_ROOT / "cmc" / "wp08"
    wp09_ho = json.loads((cmc_root / "handoff_wp09_regulatory.json").read_text(encoding="utf-8"))
    assert wp09_ho["descriptor_only"] is True
    assert wp09_ho["not_legal_or_regulatory_advice"] is True
    assert len(wp09_ho["pilots_covered"]) == 5

    idx = json.loads((cmc_root / "pilots" / "pilots_g8_index.json").read_text(encoding="utf-8"))
    assert idx["pilots_evaluated"] == 5

    for slug, _, _ in EXISTING_PILOTS_MANIFEST:
        pdir = cmc_root / "pilots" / slug
        for fname in REQUIRED_PILOT_FILES:
            assert (pdir / fname).is_file(), f"missing required WP-08 artifact {slug}/{fname}"

        summary = json.loads((pdir / "g8_summary.json").read_text(encoding="utf-8"))
        # Honest Gate G8: NEVER forces unconditional pass while yields/costs/CoA/WP-09 remain pending
        assert summary["counts"]["g8_pass"] == 0
        assert summary["campaign_g8_decision"] == "conditional_pass"
        assert summary["non_transactional_guards_verified"] is True

        # Every CoA entry strictly pending_measurement
        coa_doc = json.loads((pdir / "coa_template.json").read_text(encoding="utf-8"))
        assert coa_doc["template_status"] == "pending_measurement"
        for tpl in coa_doc["templates_by_candidate"].values():
            assert all(row["result"] == "pending_measurement" for row in tpl["analytical_results"])

        # Every ProductionPNT validates cleanly with purchasing/shipping/wet disabled
        pnts_doc = json.loads((pdir / "production_pnts.json").read_text(encoding="utf-8"))
        for pnt in pnts_doc["production_pnts"]:
            assert validate_production_pnt(pnt)["valid"] is True
            ospec = pnt["order_specification"]
            assert ospec["purchasing_enabled"] is False
            assert ospec["shipping_enabled"] is False
            assert ospec["wet_execution_enabled"] is False
            assert ospec["status"] == "draft_requires_human_approval"

        # Exact Python & Rust ledger parity
        ledger_path = pdir / "g8_ledger.jsonl"
        py_ver = verify_ledger_file(ledger_path)
        assert py_ver.valid, f"Python verify failed for {slug}: {py_ver.errors}"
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
