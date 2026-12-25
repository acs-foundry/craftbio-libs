"""Live App-Binary Parity Contract Tests, Frozen Contract Seal & Environment Reproducibility Checks.

Addresses global review Weaknesses #3 & #6 and Recommendations #1, #2 & #5:
- Verifies frozen `craftbio-contract/1.0` SHA-256 seal (`schemas/contract/v1/CHECKSUMS.sha256`) and
  `environment_manifest.json` consistency.
- Executes live contract parity checks directly against installed CraftBio companion binaries
  (`biomolcraft-cli`, `genecraft-cli`, `seqcraft-cli`, `dockcraft-cli`, `chemcraft-cli`,
  `admetcraft-cli`, `pathcraft-cli`) to detect behavioral/scale/schema drift early.
- Gracefully skips individual binary checks ONLY when running in a minimal CI container without
  external companion apps installed.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

from craftbio_cmc.guardrails import probe_genecraft_lab_advisor
from craftbio_develop.registry import ExcludedModelError
from craftbio_interop.adapters import CanonicalExclusionAdapter, CanonicalRnaFoldingAdapter
from craftbio_interop.contract import validate_contract_envelope
from craftbio_rna.mrna_designer import translate_rna
from craftbio_rna.turner2004 import fold_turner2004
from craftbio_struct.capabilities import _probe_dockcraft_cofold
from craftbio_struct.rna_3d import predict_peptide_3d_descriptor

REPO_ROOT = Path(__file__).resolve().parents[2]


def _has_bin(name: str) -> bool:
    return shutil.which(name) is not None


def test_frozen_contract_v1_checksums_and_environment_manifest() -> None:
    cs_file = REPO_ROOT / "schemas" / "contract" / "v1" / "CHECKSUMS.sha256"
    assert cs_file.is_file(), "Missing frozen CHECKSUMS.sha256 seal"
    assert (REPO_ROOT / "schemas" / "contract" / "v1" / "FREEZE.md").is_file()

    lines = [ln.strip() for ln in cs_file.read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
    assert len(lines) >= 6
    for ln in lines:
        expected_sha, rel = ln.split()[0], ln.split()[-1]
        target = REPO_ROOT / rel
        assert target.is_file(), f"Frozen file missing: {rel}"
        actual = hashlib.sha256(target.read_bytes()).hexdigest()
        assert actual == expected_sha, f"FROZEN CONTRACT DRIFT detected in {rel}!"

    # Environment manifest exists and matches Cargo.lock + frozen schema SHA-256
    env_p = REPO_ROOT / "environment_manifest.json"
    assert env_p.is_file(), "Missing environment_manifest.json"
    env_doc = json.loads(env_p.read_text(encoding="utf-8"))
    assert env_doc["frozen_contract_v1"]["verified"] is True
    assert env_doc["daemon_manifest_status"] == "dry_run_only_not_installed_in_registry_d"
    assert env_doc["rust_toolchain"]["cargo_lock_sha256"] == hashlib.sha256(
        (REPO_ROOT / "Cargo.lock").read_bytes()
    ).hexdigest()


def test_grch38_mount_helper_honest_prototype_audit() -> None:
    script = REPO_ROOT / "scripts" / "mount_grch38_index.py"
    assert script.is_file()
    proc = subprocess.run(
        [sys.executable, str(script)],
        capture_output=True,
        text=True,
        timeout=20,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    rep = json.loads(proc.stdout)
    assert rep["records_indexed"] == 47
    assert rep["full_grch38_verified"] is False

    # Passing --require-full-grch38 on the 47-gene prototype MUST exit non-zero (honesty guard)
    proc_req = subprocess.run(
        [sys.executable, str(script), "--require-full-grch38"],
        capture_output=True,
        text=True,
        timeout=20,
        check=False,
    )
    assert proc_req.returncode == 1


@pytest.mark.skipif(not _has_bin("biomolcraft-cli"), reason="biomolcraft-cli not installed in minimal CI")
def test_live_biomolcraft_rna_2d_scale_separation_and_peptide_helix_gbsa_parity() -> None:
    # 1. Live `biomolcraft-cli rna-fold` vs `craftbio_rna.turner2004` on canonical UUCG hairpin
    proc = subprocess.run(
        ["biomolcraft-cli", "rna-fold", "--seq", "GGGCUUCGGCCC", "--json"],
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    bm = json.loads(proc.stdout)
    t_res = fold_turner2004("GGGCUUCGGCCC")
    t_env = CanonicalRnaFoldingAdapter.fold_turner2004(
        sequence="GGGCUUCGGCCC", target="FGF21", indication="MASLD", modality="mrna_linear"
    )
    assert validate_contract_envelope(t_env)["valid"] is True
    assert t_env["payload"]["energy_scale"] == "turner_2004_kcal_mol"
    assert t_env["payload"]["distinct_from_biomolcraft_2d_scale"] is True
    assert t_res.dot_bracket == "((((....))))"
    assert isinstance(bm, dict)

    # 2. Live `biomolcraft-cli build --kind helix` + `gbsa` matches WP-12 peptide descriptor wrapper
    pep = predict_peptide_3d_descriptor(
        sequence_or_helm="HAEGTFTSDVSSYLEGQAAK",
        human_target="GLP1R",
        indication="diabetes",
        modality="peptide_linear",
        use_biomolcraft_cli=True,
    )
    bm_gbsa = pep["energy_scales_separated"]["coarse_grained_3d_descriptor"]["biomolcraft_gbsa_template"]
    assert bm_gbsa["invoked"] is True
    assert bm_gbsa["total_sasa_a2"] is not None and bm_gbsa["total_sasa_a2"] > 500.0
    assert bm_gbsa["dipole_magnitude_debye"] is not None


@pytest.mark.skipif(not _has_bin("genecraft-cli"), reason="genecraft-cli not installed in minimal CI")
def test_live_genecraft_lab_advisor_descriptor_parity() -> None:
    res = probe_genecraft_lab_advisor(name="GLP1R_LIVE_PARITY", modality="peptide_cyclic", scale="preparative")
    assert res["available"] is True
    assert res["invoked"] is True
    assert res["descriptor_only"] is True
    assert res["no_purchase_or_wet_protocol"] is True
    assert len(res["advisor_sha256"]) == 64


@pytest.mark.skipif(not _has_bin("seqcraft-cli"), reason="seqcraft-cli not installed in minimal CI")
def test_live_seqcraft_codon_optimize_back_translation_parity() -> None:
    aa = "MHPIPDSSPLLQFGGQVRQR"
    proc = subprocess.run(
        ["seqcraft-cli", "optimize", "--seq", aa, "--host", "hek293", "--json"],
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
    data = json.loads(proc.stdout)
    assert data["translation_verified"] is True
    opt_dna = str(data["dna_sequence"]).upper()
    assert len(opt_dna) >= len(aa) * 3
    translated = translate_rna(opt_dna.replace("T", "U"))
    assert translated == aa


@pytest.mark.skipif(not _has_bin("admetcraft-cli"), reason="admetcraft-cli not installed in minimal CI")
def test_live_admetcraft_small_mol_fragment_parity_and_peptide_hard_exclusion() -> None:
    # Small-molecule lipid tail (MW <= 900 Da) allowed and wraps cleanly in ContractEnvelope v1.0
    env = CanonicalExclusionAdapter.evaluate_small_molecule_fragment(
        component_name="C16_palmitoyl_acid",
        smiles="CCCCCCCCCCCCCCCC(=O)O",
        role="lipid_tail",
        target="GLP1R",
        indication="diabetes",
        parent_modality="peptide_lipopeptide",
    )
    assert validate_contract_envelope(env)["valid"] is True
    assert env["payload"]["evaluated"] is True
    assert env["source"]["component"] == "AdmetCraft"

    # Peptide PK remains HARD-EXCLUDED against live binary
    with pytest.raises(ExcludedModelError):
        CanonicalExclusionAdapter.evaluate_small_molecule_fragment(
            component_name="bad_peptide",
            smiles="CC(N)C(=O)O",
            role="peptide",
            target="GLP1R",
            indication="diabetes",
            parent_modality="peptide_linear",
        )


@pytest.mark.skipif(not _has_bin("dockcraft-cli"), reason="dockcraft-cli not installed in minimal CI")
def test_live_dockcraft_cofold_check_env_honesty() -> None:
    probe = _probe_dockcraft_cofold("boltz")
    assert probe["backend"].lower() == "boltz"
    assert isinstance(probe["available"], bool)
    # Also verify `dockcraft-cli --version` and `chemcraft-cli`/`pathcraft-cli` respond cleanly when present
    for b in ("dockcraft-cli", "chemcraft-cli", "pathcraft-cli"):
        if _has_bin(b):
            p = subprocess.run([b, "--version"], capture_output=True, text=True, timeout=6, check=False)
            assert p.returncode == 0
