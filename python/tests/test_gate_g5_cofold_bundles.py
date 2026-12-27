"""Tests for Gate G5 3D Co-Folding (`Boltz-2` / `Chai-1`) bundles, Colab notebook & SHA-256 ingestion."""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from pathlib import Path

import pytest

from craftbio_interop.contract import validate_contract_envelope
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_struct.cofold_bundles import (
    CRAFT_COMPUTE_SCHEMA_VERSION,
    default_cofold_g5_dir,
    ingest_cofold_g5_result,
    main as cofold_main,
    stage_gate_g5_cofold_bundles,
)


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def test_staged_gate_g5_bundles_structure_biology_and_determinism(tmp_path: Path) -> None:
    committed_dir = default_cofold_g5_dir()
    committed_env = json.loads((committed_dir / "cofold_g5_staging_dossier.json").read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(committed_env)
    assert vrep["valid"], f"Committed staging envelope invalid: {vrep['errors']}"
    assert committed_env["synthetic_pilot"] is False
    assert committed_env["evidence_type"] == "predicted"
    assert committed_env["calibration_status"] == "uncalibrated_pending_wp02"

    payload = committed_env["payload"]
    sm = payload["summary"]
    assert sm["n_bundles_staged"] == 16
    assert sm["n_boltz2_bundles"] == 15
    assert sm["n_chai1_bundles"] == 1
    assert sm["n_pnpla3_i148m_bundles"] == 6
    assert sm["n_kras_g12dv_bundles"] == 8
    assert sm["n_clinical_positive_benchmarks"] == 2
    assert sm["n_unconditional_pass"] == 0
    assert sm["craft_compute_schema_version"] == CRAFT_COMPUTE_SCHEMA_VERSION

    # Verify every staged bundle's job_spec.json, SHA-256 manifest integrity, and runner syntax
    for rec in payload["staged_bundles"]:
        bid = rec["bundle_id"]
        bdir = committed_dir / "bundles" / bid
        spec = json.loads((bdir / "job_spec.json").read_text(encoding="utf-8"))
        assert spec["schema_version"] == CRAFT_COMPUTE_SCHEMA_VERSION
        assert spec["data_tier"] == "public_only"
        assert spec["ip_tier"] == "public"
        assert len(spec["inputs"]) == 1
        inp = spec["inputs"][0]
        inp_bytes = (bdir / inp["path"]).read_bytes()
        assert _sha256_bytes(inp_bytes) == inp["sha256"] == rec["manifest_sha256"]
        assert len(inp_bytes) == inp["size_bytes"]

        runner_src = (bdir / "run_cofold.py").read_text(encoding="utf-8")
        compile(runner_src, str(bdir / "run_cofold.py"), "exec")

    # Verify paired PNPLA3 I148M vs WT control differ by exact pathogenic c.444G vs WT c.444C single nt
    i148m_yaml = (committed_dir / "bundles" / "G5-PNPLA3-POS12-I148M-BOLTZ2" / "inputs" / "complex.yaml").read_text(
        encoding="utf-8"
    )
    wt_yaml = (committed_dir / "bundles" / "G5-PNPLA3-POS12-WTCTRL-BOLTZ2" / "inputs" / "complex.yaml").read_text(
        encoding="utf-8"
    )
    assert i148m_yaml != wt_yaml
    i148m_lines = i148m_yaml.splitlines()
    wt_lines = wt_yaml.splitlines()
    assert len(i148m_lines) == len(wt_lines)
    diffs = [(a, b) for a, b in zip(i148m_lines, wt_lines) if a != b]
    assert len(diffs) == 1
    seq_mut, seq_wt = diffs[0]
    nt_diffs = sum(1 for c1, c2 in zip(seq_mut, seq_wt) if c1 != c2)
    assert nt_diffs == 1

    # Verify Chai-1 FASTA uses [Mg+2] SMILES for catalytic Mg2+ ions and RNA headers
    chai_fasta = (committed_dir / "bundles" / "G5-PNPLA3-POS12-I148M-CHAI1" / "inputs" / "complex.fasta").read_text(
        encoding="utf-8"
    )
    assert ">protein|name=chain_A\n" in chai_fasta
    assert ">rna|name=rna_R\n" in chai_fasta
    assert ">ligand|name=ion_M\n[Mg+2]\n" in chai_fasta

    # Verify Google Colab notebook JSON
    nb = json.loads((committed_dir / "CraftBio_GateG5_Boltz2_Chai1_Colab.ipynb").read_text(encoding="utf-8"))
    assert nb["nbformat"] == 4
    assert len(nb["cells"]) >= 4
    nb_txt = json.dumps(nb)
    for rec in payload["staged_bundles"]:
        assert rec["bundle_id"] in nb_txt

    # Verify SHA-256 ledger integrity (16 EvidenceItems, 6 WT negative controls, 0 ModelCard)
    ledger_p = committed_dir / "cofold_g5_staging_ledger.jsonl"
    lrep = verify_ledger_file(ledger_p)
    assert lrep.valid, f"Staging ledger invalid: {lrep}"
    assert lrep.entries_checked == 16
    assert lrep.negative_results_preserved == 6
    assert lrep.gate_decisions_preserved == 0
    for line in ledger_p.read_text(encoding="utf-8").splitlines():
        assert json.loads(line)["entity_type"] == "EvidenceItem"

    # Bit-for-bit deterministic reproduction in an isolated temp directory
    repro_env = stage_gate_g5_cofold_bundles(output_dir=tmp_path)
    assert repro_env["content_sha256"] == committed_env["content_sha256"]


def _write_clean_pdb(path: Path) -> None:
    """Two well-separated chains (A and R, > 5 A apart) with zero steric clashes."""
    lines = [
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 88.00           C",
        "ATOM      2  CA  GLY A   2       3.800   0.000   0.000  1.00 89.00           C",
        "ATOM      3  P     U R   1       0.000   6.000   0.000  1.00 85.00           P",
        "ATOM      4  P     G R   2       3.800   6.000   0.000  1.00 86.00           P",
        "END",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _write_clashed_cif(path: Path) -> None:
    """Minimal mmCIF with 8 inter-chain severe steric clashes (< 2.0 A) between chain A and chain R."""
    lines = ["data_clashed", "loop_", "_atom_site.group_PDB"]
    for i in range(1, 9):
        lines.append(f"ATOM {i} C CA . ALA A 1 {i} ? 0.000 0.000 {i * 0.1:.3f} 1.00 85.0")
        lines.append(f"ATOM {i + 8} P P . U R 2 {i} ? 0.200 0.000 {i * 0.1:.3f} 1.00 85.0")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_ingest_cofold_g5_result_honest_conditional_pass_fail_and_tamper(tmp_path: Path) -> None:
    # 1. Clean high-confidence Boltz-2 output via cofold_run_summary.json -> conditional_pass (NEVER pass!)
    ok_dir = tmp_path / "ok_boltz"
    ok_dir.mkdir()
    pdb_p = ok_dir / "complex_model_0.pdb"
    _write_clean_pdb(pdb_p)
    conf_p = ok_dir / "confidence_complex_model_0.json"
    conf_p.write_text(
        json.dumps({"iptm": 0.81, "ptm": 0.84, "complex_plddt": 0.865}, indent=2) + "\n",
        encoding="utf-8",
    )
    summary = {
        "backend": "boltz",
        "rc": 0,
        "artifacts": [
            {"path": pdb_p.name, "sha256": _sha256_bytes(pdb_p.read_bytes()), "size_bytes": pdb_p.stat().st_size},
            {"path": conf_p.name, "sha256": _sha256_bytes(conf_p.read_bytes()), "size_bytes": conf_p.stat().st_size},
        ],
    }
    (ok_dir / "cofold_run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    env = ingest_cofold_g5_result(
        bundle_id="G5-PNPLA3-POS12-I148M-BOLTZ2",
        outputs_dir=ok_dir,
        human_target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        candidate_id="PNPLA3-I148M-POS12-5U",
        paired_wt_iptm=0.68,
    )
    assert validate_contract_envelope(env)["valid"]
    assert env["evidence_type"] == "predicted"
    assert env["calibration_status"] == "uncalibrated_pending_wp02"
    p = env["payload"]
    assert p["g5_decision"] == "conditional_pass"
    assert p["unconditional_pass_issued"] is False
    assert p["confidence_metrics"]["iptm"] == 0.81
    assert p["confidence_metrics"]["complex_plddt_0_100"] == 86.5
    assert p["confidence_metrics"]["delta_iptm_vs_wt_control"] == 0.13
    assert p["geometry_clash_audit"]["inter_chain_clashes_lt_2a"] == 0

    # Verify CLI `ingest` subcommand AND Rust craftbio-pnt parity on the emitted ContractEnvelope
    out_json = tmp_path / "ingested_g5.json"
    rc = cofold_main(
        [
            "ingest",
            "--bundle-id",
            "G5-PNPLA3-POS12-I148M-BOLTZ2",
            "--outputs-dir",
            str(ok_dir),
            "--human-target",
            "PNPLA3",
            "--indication",
            "MASLD",
            "--modality",
            "sirna_galnac",
            "--candidate-id",
            "PNPLA3-I148M-POS12-5U",
            "--paired-wt-iptm",
            "0.68",
            "--out-json",
            str(out_json),
        ]
    )
    assert rc == 0
    assert out_json.is_file()
    rust_pnt = _repo_root() / "target" / "debug" / "craftbio-pnt"
    if rust_pnt.is_file():
        res = subprocess.run(
            [str(rust_pnt), "validate", str(out_json), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, res.stderr

    # 2. Tampering 1 byte in structure file MUST trigger SHA-256 verification failure
    pdb_p.write_text(pdb_p.read_text(encoding="utf-8") + "REMARK TAMPERED\n", encoding="utf-8")
    with pytest.raises(ValueError, match="SHA-256 tamper/mismatch"):
        ingest_cofold_g5_result(
            bundle_id="G5-PNPLA3-POS12-I148M-BOLTZ2",
            outputs_dir=ok_dir,
            human_target="PNPLA3",
            indication="MASLD",
            modality="sirna_galnac",
            candidate_id="PNPLA3-I148M-POS12-5U",
        )

    # 3. `fw compute fetch` provenance.json format + severe inter-chain mmCIF clashes -> Gate G5 FAIL
    clash_dir = tmp_path / "clashed_fw"
    clash_dir.mkdir()
    cif_p = clash_dir / "pred.cif"
    _write_clashed_cif(cif_p)
    conf2_p = clash_dir / "confidence_scores.json"
    conf2_p.write_text(json.dumps({"iptm": 0.42, "ptm": 0.78, "complex_plddt": 80.0}) + "\n", encoding="utf-8")
    prov = {
        "schema_version": CRAFT_COMPUTE_SCHEMA_VERSION,
        "backend": "colab-cli",
        "outputs": [
            {"name": cif_p.name, "sha256": _sha256_bytes(cif_p.read_bytes())},
            {"name": conf2_p.name, "sha256": _sha256_bytes(conf2_p.read_bytes())},
        ],
    }
    (clash_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")
    fail_env = ingest_cofold_g5_result(
        bundle_id="G5-PNPLA3-POS12-I148M-BOLTZ2",
        outputs_dir=clash_dir,
        human_target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        candidate_id="PNPLA3-I148M-POS12-5U",
    )
    assert fail_env["payload"]["g5_decision"] == "fail"
    assert fail_env["payload"]["geometry_clash_audit"]["inter_chain_clashes_lt_2a"] > 5
    assert any("ipTM" in r for r in fail_env["payload"]["reasons"])
    assert any("clashes" in r for r in fail_env["payload"]["reasons"])

    # 4. Out-of-scope target/indication MUST be rejected by WP-01 scope guard
    with pytest.raises(ValueError):
        ingest_cofold_g5_result(
            bundle_id="G5-OOS-TEST",
            outputs_dir=clash_dir,
            human_target="NOT_A_REAL_GENE",
            indication="MASLD",
            modality="sirna_galnac",
            candidate_id="OOS-1",
        )


def test_live_rust_compute_and_fw_compute_dry_run_parity_if_installed() -> None:
    """Verify staged bundles against local Rust `craft-compute-cli` and ResearchFW `fw compute` when present."""
    committed_dir = default_cofold_g5_dir()
    bdir = committed_dir / "bundles" / "G5-PNPLA3-POS12-I148M-BOLTZ2"

    rust_compute = _repo_root() / "target" / "debug" / "craft-compute-cli"
    if rust_compute.is_file():
        res = subprocess.run(
            [str(rust_compute), "verify-bundle", str(bdir)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, res.stderr

    fw_bin = shutil.which("fw") or "/home/acs/.local/bin/fw"
    if Path(fw_bin).is_file():
        res = subprocess.run(
            [
                fw_bin,
                "compute",
                "submit",
                "--target",
                "colab-l4",
                "--dry-run",
                "craftbio/gate-g5-cofold",
                str(bdir),
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, res.stderr
        parsed = json.loads(res.stdout)
        assert parsed["ok"] is True
        assert parsed["guard"]["allowed"] is True
        assert parsed["runbook_check"]["ok"] is True
        assert parsed["runbook_check"]["runbook"] == "boltz2"


def test_committed_real_gpu_pnpla3_g5_ingestion_dossier_and_ledger() -> None:
    """Validate committed SHA-256-ingested real Boltz-2 GPU Gate G5 dossier (RTX 4080 + Colab T4)."""
    ing_dir = default_cofold_g5_dir() / "ingested"
    dossier_p = ing_dir / "g5_pnpla3_i148m_vs_wt_ingestion_dossier.json"
    ledger_p = ing_dir / "g5_pnpla3_i148m_vs_wt_ledger.jsonl"
    report_p = ing_dir / "g5_pnpla3_i148m_vs_wt_report.md"

    assert dossier_p.is_file()
    assert ledger_p.is_file()
    assert report_p.is_file()

    env = json.loads(dossier_p.read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(env)
    assert vrep["valid"], f"Real-GPU ingested G5 envelope invalid: {vrep['errors']}"
    assert env["synthetic_pilot"] is False
    assert env["evidence_type"] == "predicted"
    assert env["calibration_status"] == "uncalibrated_pending_wp02"

    p = env["payload"]
    sm = p["summary"]
    assert sm["n_real_gpu_runs_ingested"] == 3
    assert sm["colab_t4_end_to_end_verified"] is True
    assert sm["i148m_g5_decision"] == "conditional_pass"
    assert sm["unconditional_pass_issued"] is False

    # Verify pathogenic I148M vs paired WT control structural honesty
    i148m = p["i148m_pathogenic_matched_rtx4080"]
    wt_rtx = p["wt_ile148_mismatch_control_rtx4080"]
    wt_colab = p["wt_ile148_mismatch_control_colab_t4_replica"]
    assert i148m["g5_decision"] == "conditional_pass"
    assert i148m["unconditional_pass_issued"] is False
    assert i148m["geometry_clash_audit"]["inter_chain_clashes_lt_2a"] == 0
    assert wt_rtx["geometry_clash_audit"]["inter_chain_clashes_lt_2a"] == 3
    assert wt_colab["geometry_clash_audit"]["inter_chain_clashes_lt_2a"] == 3
    assert i148m["ligand_iptm"] > wt_rtx["ligand_iptm"]
    assert i148m["catalytic_mg_geometry"]["min_mg_to_target_backbone_a"] < 5.5
    assert wt_rtx["catalytic_mg_geometry"]["min_mg_to_target_backbone_a"] > 9.0
    assert wt_colab["catalytic_mg_geometry"]["min_mg_to_target_backbone_a"] > 9.0

    # Verify SHA-256 ledger integrity (3 EvidenceItem + 1 GateDecision, 0 ModelCard)
    lrep = verify_ledger_file(ledger_p)
    assert lrep.valid, f"Real-GPU G5 ledger invalid: {lrep}"
    assert lrep.entries_checked == 4
    assert lrep.negative_results_preserved == 2
    assert lrep.gate_decisions_preserved == 1
    for line in ledger_p.read_text(encoding="utf-8").splitlines():
        assert json.loads(line)["entity_type"] in ("EvidenceItem", "GateDecision")


def test_committed_real_gpu_clinical_and_kras_g5_dossier_and_ledger() -> None:
    """Validate committed SHA-256-ingested real RTX 4080 Gate G5 dossier for GLP1R, VEGFA, and KRAS G12D/G12V."""
    ing_dir = default_cofold_g5_dir() / "ingested"
    dossier_p = ing_dir / "g5_clinical_and_kras_ingestion_dossier.json"
    ledger_p = ing_dir / "g5_clinical_and_kras_ledger.jsonl"
    report_p = ing_dir / "g5_clinical_and_kras_report.md"

    assert dossier_p.is_file()
    assert ledger_p.is_file()
    assert report_p.is_file()

    env = json.loads(dossier_p.read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(env)
    assert vrep["valid"], f"Real-GPU clinical+KRAS G5 envelope invalid: {vrep['errors']}"
    assert env["synthetic_pilot"] is False
    assert env["evidence_type"] == "predicted"
    assert env["calibration_status"] == "uncalibrated_pending_wp02"

    p = env["payload"]
    sm = p["summary"]
    assert sm["n_real_gpu_runs_ingested"] == 6
    assert sm["n_clinical_benchmarks_ingested"] == 2
    assert sm["n_kras_runs_ingested"] == 4
    assert sm["unconditional_pass_issued"] is False
    assert sm["glp1r_g5_decision"] == "conditional_pass"
    assert sm["vegfa_g5_decision"] == "fail"
    assert sm["kras_g12d_g5_decision"] == "conditional_pass"
    assert sm["kras_g12v_g5_decision"] == "fail"

    assert p["clinical_positive_benchmarks"]["glp1r_semaglutide"]["confidence_metrics"]["iptm"] > 0.90
    assert p["clinical_positive_benchmarks"]["vegfa_pegaptanib"]["confidence_metrics"]["iptm"] < 0.65

    lrep = verify_ledger_file(ledger_p)
    assert lrep.valid, f"Real-GPU clinical+KRAS G5 ledger invalid: {lrep}"
    assert lrep.entries_checked == 10
    assert lrep.negative_results_preserved == 4
    assert lrep.gate_decisions_preserved == 4
    for line in ledger_p.read_text(encoding="utf-8").splitlines():
        assert json.loads(line)["entity_type"] in ("EvidenceItem", "GateDecision")


def test_committed_openmm_amber14_relax_and_kras_central_slicer_dossiers() -> None:
    """Validate committed OpenMM Amber14+OBC2 12-complex relaxation dossier and KRAS central-slicer redesign."""
    ing_dir = default_cofold_g5_dir() / "ingested"
    relax_p = ing_dir / "g5_openmm_amber14_relax_dossier.json"
    relax_ledger = ing_dir / "g5_openmm_amber14_relax_ledger.jsonl"
    assert relax_p.is_file() and relax_ledger.is_file()

    renv = json.loads(relax_p.read_text(encoding="utf-8"))
    assert validate_contract_envelope(renv)["valid"]
    assert renv["synthetic_pilot"] is False
    assert renv["evidence_type"] == "predicted"
    assert renv["calibration_status"] == "uncalibrated_pending_wp02"
    rsm = renv["payload"]["summary"]
    assert rsm["n_complexes_relaxed"] == 12
    assert rsm["unconditional_pass_issued"] is False
    assert rsm["max_heavy_atom_rmsd_a"] < 0.25
    assert rsm["n_raw_fail_rescued_by_clash_relaxation"] >= 3
    # Low-confidence VEGFA+Pegaptanib MUST remain fail even after clash removal
    by_id = {r["bundle_id"]: r for r in renv["payload"]["relaxed_complexes"]}
    assert by_id["G5-VEGFA-PEGAPTANIB-BOLTZ2"]["g5_decision_post_relax"] == "fail"
    assert by_id["G5-KRAS-G12V-P16-MUT-MIDPIWI-BOLTZ2"]["g5_decision_post_relax"] == "conditional_pass"
    # Every single complex must have 0 non-metal steric clashes after Amber14 relaxation
    for rec in renv["payload"]["relaxed_complexes"]:
        assert rec["non_metal_steric_clashes_after_lt_2a"] == 0

    rlrep = verify_ledger_file(relax_ledger)
    assert rlrep.valid and rlrep.entries_checked == 12

    cs_dir = _repo_root() / "programs" / "kras_g12dv_cancer"
    cs_p = cs_dir / "kras_central_slicer_redesign_dossier.json"
    cs_ledger = cs_dir / "kras_central_slicer_redesign_ledger.jsonl"
    assert cs_p.is_file() and cs_ledger.is_file()
    cs_env = json.loads(cs_p.read_text(encoding="utf-8"))
    assert validate_contract_envelope(cs_env)["valid"]
    assert cs_env["payload"]["summary"]["full_grch38_verified"] is True
    assert cs_env["payload"]["summary"]["n_zero_offtarget_cleared"] >= 40
    assert cs_env["payload"]["summary"]["n_unconditional_pass"] == 0
    for lead in cs_env["payload"]["selected_central_slicer_leads"]:
        assert lead["grch38_non_target_hits_le2mm"] == 0
        assert lead["snp_guide_pos_1based"] in (10, 11)
        assert lead["favorable_risc_loading"] is True
    cslrep = verify_ledger_file(cs_ledger)
    assert cslrep.valid and cslrep.entries_checked == 8



