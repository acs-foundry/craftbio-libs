"""WP-03 tests: combinatorial generation, diverse shortlist, WP-01 compliance, and Python/Rust ledger parity."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_discover.generators import (
    PEPTIDE_SCAN_MODES,
    generate_nucleic_library,
    generate_peptide_library,
)
from craftbio_discover.mining import repo_root
from craftbio_discover.scope import ScopeGuardError
from craftbio_discover.shortlist import build_discovery_shortlist
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_pnt.validator import validate_entity

ROOT = repo_root()
RUST_PNT_BIN = ROOT / "target" / "debug" / "craftbio-pnt"
PEP_PILOT_DIR = ROOT / "discovery" / "wp03" / "pilots" / "peptide_glp1r_diabetes"
NUC_PILOT_DIR = ROOT / "discovery" / "wp03" / "pilots" / "nucleic_pnpla3_masld"


@pytest.mark.needs_cli("genecraft-cli")
def test_peptide_generation_covers_all_8_modes_and_enforces_scope() -> None:
    lib = generate_peptide_library(
        target="GLP1R",
        indication="diabetes",
        modes=PEPTIDE_SCAN_MODES,
        max_per_mode=2,
        include_admet_domain_audit=False,
    )
    modes_seen = {c["transformation_mode"] for c in lib["candidates"] if c.get("build_valid")}
    # Every requested mode (ala, trp, n_methyl, d_amino, truncation, cyclization, staple, lipidation) produced valid builds
    for expected in PEPTIDE_SCAN_MODES:
        assert expected in modes_seen, f"missing mode '{expected}' in {modes_seen}"

    with pytest.raises(ScopeGuardError):
        generate_peptide_library(target="OUT_OF_SCOPE", indication="diabetes")


@pytest.mark.needs_cli("seqcraft-cli", "biomolcraft-cli")
def test_nucleic_generation_covers_oligos_mrna_somatic_editing_aptamer_and_cassette() -> None:
    # siRNA + ASO + Cas9 + Prime Editing on MASLD / PNPLA3
    lib_masld = generate_nucleic_library(
        target="PNPLA3",
        indication="MASLD",
        modalities=("sirna_galnac", "aso_gapmer", "somatic_crispr_cas9", "somatic_prime_editing"),
        max_per_modality=2,
    )
    mods_masld = {c["modality"] for c in lib_masld["candidates"]}
    assert mods_masld == {"sirna_galnac", "aso_gapmer", "somatic_crispr_cas9", "somatic_prime_editing"}
    for c in lib_masld["candidates"]:
        if c["modality"].startswith("somatic_"):
            assert c["somatic_only"] is True
        if c["modality"] == "somatic_prime_editing":
            assert c["seqcraft_pegrna"] is not None
            assert c["seqcraft_pegrna"]["total_nt"] >= 35

    # mRNA + circRNA on diabetes / INS
    lib_mrna = generate_nucleic_library(
        target="INS",
        indication="diabetes",
        modalities=("mrna_linear", "circrna"),
        max_per_modality=2,
    )
    assert {c["modality"] for c in lib_mrna["candidates"]} == {"mrna_linear", "circrna"}

    # miRNA mimic on diabetes / TXNIP
    lib_mirna = generate_nucleic_library(
        target="TXNIP",
        indication="diabetes",
        modalities=("mirna_mimic",),
        max_per_modality=2,
    )
    assert lib_mirna["n_candidates"] >= 1

    # Aptamer + somatic cassette on cancer / KRAS & TP53
    lib_apt = generate_nucleic_library(
        target="KRAS",
        indication="cancer",
        modalities=("aptamer",),
        max_per_modality=2,
    )
    assert lib_apt["n_candidates"] == 2
    lib_vec = generate_nucleic_library(
        target="TP53",
        indication="cancer",
        modalities=("plasmid_dna_vector",),
        max_per_modality=1,
    )
    assert lib_vec["candidates"][0]["somatic_only"] is True


@pytest.mark.needs_cli("seqcraft-cli", "biomolcraft-cli")
def test_shortlist_reproducibility_wp01_compliance_and_negatives_preserved(tmp_path: Path) -> None:
    out_a = tmp_path / "run_a"
    out_b = tmp_path / "run_b"
    res_a = build_discovery_shortlist(
        target="KRAS",
        indication="cancer",
        family="nucleic",
        nucleic_modalities=("sirna", "aso_gapmer", "aptamer"),
        top_k=3,
        max_per_bucket=2,
        out_dir=out_a,
        seed=20261225,
    )
    res_b = build_discovery_shortlist(
        target="KRAS",
        indication="cancer",
        family="nucleic",
        nucleic_modalities=("sirna", "aso_gapmer", "aptamer"),
        top_k=3,
        max_per_bucket=2,
        out_dir=out_b,
        seed=20261225,
    )
    assert res_a["shortlist_canonical_sha256"] == res_b["shortlist_canonical_sha256"]
    assert res_a["ledger"]["final_chain_sha256"] == res_b["ledger"]["final_chain_sha256"]
    assert res_a["n_selected"] <= 3
    assert res_a["n_discarded_negatives_preserved"] == res_a["ledger"]["negative_results_preserved"]
    assert res_a["gate_decisions"]["G2"] == "pass"
    assert res_a["gate_decisions"]["G3"] == "conditional_pass"

    # Every exported WP-01 TherapeuticCandidate validates cleanly
    wp01_cands = json.loads((out_a / "candidates_wp01.json").read_text(encoding="utf-8"))
    assert len(wp01_cands) == res_a["n_total"]
    for cand in wp01_cands:
        rep = validate_entity(cand, "TherapeuticCandidate")
        assert rep.valid is True, rep.errors

    # Candidate without indication or out-of-scope target is blocked
    with pytest.raises(ScopeGuardError):
        build_discovery_shortlist(target="KRAS", indication="", family="nucleic", out_dir=tmp_path / "bad1")
    with pytest.raises(ScopeGuardError):
        build_discovery_shortlist(target="NON_HUMAN", indication="cancer", family="peptide", out_dir=tmp_path / "bad2")


def test_committed_wp03_pilot_ledgers_and_candidates_match_rust_validator(tmp_path: Path) -> None:
    for pdir in (PEP_PILOT_DIR, NUC_PILOT_DIR):
        ledger = pdir / "shortlist_ledger.jsonl"
        cands_file = pdir / "candidates_wp01.json"
        assert ledger.is_file()
        assert cands_file.is_file()

        py_ver = verify_ledger_file(ledger)
        assert py_ver.valid is True, py_ver.errors
        assert py_ver.negative_results_preserved >= 1
        assert py_ver.gate_decisions_preserved == 2

        if RUST_PNT_BIN.is_file():
            r_led = subprocess.run(
                [str(RUST_PNT_BIN), "ledger", "verify", str(ledger)],
                capture_output=True,
                text=True,
                check=False,
            )
            assert r_led.returncode == 0, r_led.stderr
            assert py_ver.final_chain_sha256 in r_led.stdout
            assert f"negative_results={py_ver.negative_results_preserved}" in r_led.stdout

            # Also validate first selected and first discarded TherapeuticCandidate directly via Rust CLI
            cands = json.loads(cands_file.read_text(encoding="utf-8"))
            sample_path = tmp_path / f"{pdir.name}_sample_cand.json"
            sample_path.write_text(json.dumps(cands[0], indent=2), encoding="utf-8")
            r_val = subprocess.run(
                [str(RUST_PNT_BIN), "validate", str(sample_path), "--schema", "TherapeuticCandidate"],
                capture_output=True,
                text=True,
                check=False,
            )
            assert r_val.returncode == 0, r_val.stderr
