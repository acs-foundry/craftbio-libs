"""Option A Tests: Real Ensembl GRCh38 Full-Transcriptome Nucleic Redesign, Negative Preservation & Rust Parity."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_develop.grch38_designer import (
    propose_real_grch38_windows,
    run_grch38_full_redesign,
    TranscriptRecord,
)
from craftbio_discover.scope import ScopeGuardError
from craftbio_interop.contract import validate_contract_envelope
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_pnt.schemas import load_allowlist
from craftbio_pnt.validator import validate_entity

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"
REDESIGN_DIR = REPO_ROOT / "developability" / "wp04" / "grch38_redesign"


def test_grch38_redesign_enforces_scope_and_preserves_offtarget_negatives(tmp_path: Path) -> None:
    # 1. Scope guard rejects unauthorized target/indication
    dummy_tr = [TranscriptRecord("ENST000001.1", "FAKEGENE", "protein_coding", "1:1:300:1", "A" * 200)]
    with pytest.raises(ScopeGuardError):
        propose_real_grch38_windows(
            human_target="FAKEGENE",
            indication="MASLD",
            modality="sirna_galnac",
            target_tissue="liver",
            transcripts=dummy_tr,
        )

    # 2. End-to-end synthetic Ensembl-format FASTA with one clean PNPLA3 window and one HADHB off-target collision
    clean_site = "ACTGTAGCATCTGAGATTCA"
    offtarget_site = "GGATCATGTCAGTAGCATTA"
    pnpla3_seq = (
        "GCTAGCATGCTAGCATGCAT" * 3
        + clean_site
        + "TGG"
        + "ATGCAGTCATGCTAGCATGC" * 3
        + offtarget_site
        + "AGG"
        + "GCTAGCATGCTAGCATGCAT" * 3
    )
    hadhb_seq = "CCCCCCCCCC" + offtarget_site + "TTTTTTTTTT"
    mini_fa = tmp_path / "mini_ensembl_grch38.fa"
    mini_fa.write_text(
        f">ENST00000216180.8 cdna chromosome:GRCh38:22:43923805:43947582:1 gene_symbol:PNPLA3 transcript_biotype:protein_coding\n{pnpla3_seq}\n"
        f">ENST00000317799.10 cdna chromosome:GRCh38:2:26243299:26289019:1 gene_symbol:HADHB transcript_biotype:protein_coding\n{hadhb_seq}\n",
        encoding="utf-8",
    )
    out = tmp_path / "out_redesign"
    env = run_grch38_full_redesign(
        fasta_path=mini_fa,
        specs=(
            {
                "human_target": "PNPLA3",
                "indication": "MASLD",
                "modalities": ("sirna_galnac", "somatic_crispr_cas9"),
                "target_tissue": "liver",
            },
        ),
        max_proposals_per_slot=6,
        keep_per_slot=2,
        out_dir=out,
        max_workers=1,
    )
    vrep = validate_contract_envelope(env)
    assert vrep["valid"] is True, vrep["errors"]
    p = env["payload"]
    assert p["summary"]["n_grch38_cleared_selected"] >= 1
    assert p["summary"]["n_unconditional_g4_pass"] == 0
    for rec in p["cleared_candidates"]:
        assert rec["offtarget_strict_pam_none"]["on_target_hits_count"] >= 1
        assert rec["offtarget_strict_pam_none"]["non_target_hits_count"] == 0

    ledger_res = verify_ledger_file(out / "grch38_redesign_ledger.jsonl")
    assert ledger_res.valid is True, ledger_res.errors


def test_committed_option_a_full_grch38_redesign_artifacts_and_rust_parity() -> None:
    dossier_p = REDESIGN_DIR / "grch38_redesign_dossier.json"
    cands_p = REDESIGN_DIR / "grch38_cleared_candidates_wp01.json"
    report_p = REDESIGN_DIR / "grch38_redesign_report.md"
    ledger_p = REDESIGN_DIR / "grch38_redesign_ledger.jsonl"

    for p in (dossier_p, cands_p, report_p, ledger_p):
        assert p.is_file(), f"missing Option A artifact: {p}"

    doc = json.loads(dossier_p.read_text(encoding="utf-8"))
    vrep = validate_contract_envelope(doc)
    assert vrep["valid"] is True, vrep["errors"]
    assert doc["synthetic_pilot"] is False

    payload = doc["payload"]
    rf = payload["reference_fasta"]
    assert rf["full_grch38_verified"] is True
    assert rf["records_indexed"] >= 400_000
    assert rf["bases_indexed"] >= 1_000_000_000
    assert rf["sha256"] == "683eb19310c40bf1396e4718f45afa2ce86755717c0990f47a171f535d248ea1"

    sm = payload["summary"]
    assert sm["n_grch38_cleared_selected"] >= 8
    assert sm["all_cleared_offtarget_verdict_pass"] is True
    assert sm["n_unconditional_g4_pass"] == 0
    assert set(sm["targets_redesigned"]) == {"KRAS", "PCSK9", "PNPLA3", "VEGFA"}

    # Every cleared candidate must have >=1 real Ensembl on-target hit and 0 <=2mm non-target hits
    for rec in payload["cleared_candidates"]:
        ot = rec["offtarget_strict_pam_none"]
        assert ot["full_grch38_verified"] is True
        assert ot["on_target_hits_count"] >= 1
        assert ot["non_target_hits_count"] == 0
        assert rec["wp04_g4"]["g4_decision"] == "conditional_pass"
        ot_ep = next(
            e for e in rec["wp04_g4"]["endpoint_results"] if e["endpoint_id"] == "nuc_grch38_offtarget_specificity"
        )
        assert ot_ep["verdict"] == "pass"
        assert ot_ep["ad_status"] == "in_domain"

    # Legacy WP-03 synthetic probes must transparently record the real off-target hits found in full GRCh38
    legacy = {lp["legacy_id"]: lp for lp in payload["legacy_synthetic_wp03_vs_full_grch38"]}
    assert legacy["NUC-PNPLA3-CRISPR-SYNTH-WP03"]["non_target_hits_count"] >= 100
    assert "HADHB" in legacy["NUC-PNPLA3-CRISPR-SYNTH-WP03"]["top_non_target_genes"]

    # Validate every WP-01 TherapeuticCandidate
    al = load_allowlist()
    cands = json.loads(cands_p.read_text(encoding="utf-8"))
    assert len(cands) == sm["n_grch38_cleared_selected"]
    for c in cands:
        cv = validate_entity(c, "TherapeuticCandidate", allowlist=al)
        assert cv.valid is True, cv.errors
        assert c["synthetic_pilot"] is False
        if c["modality"] == "somatic_crispr_cas9":
            assert c["scope_flags"]["somatic_only"] is True

    # Python & Rust ledger + ContractEnvelope verification
    lres = verify_ledger_file(ledger_p)
    assert lres.valid is True, lres.errors
    if RUST_BIN.is_file():
        r_env = subprocess.run(
            [str(RUST_BIN), "validate", str(dossier_p), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert r_env.returncode == 0, r_env.stderr + r_env.stdout
        r_led = subprocess.run(
            [str(RUST_BIN), "ledger", "verify", str(ledger_p)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert r_led.returncode == 0, r_led.stderr + r_led.stdout
