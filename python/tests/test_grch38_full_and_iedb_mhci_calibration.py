"""Tests for full Ensembl GRCh38 compact-buffer off-target scanner & real NIH IEDB MHC-I calibration."""

from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

import pytest

from craftbio_develop.mhci_iedb import (
    SUPPORTED_HLA1_ALLELES,
    default_iedb_mhci_calibration_path,
    default_iedb_mhci_dataset_path,
    evaluate_peptide_mhci_3allele,
    load_iedb_mhci_records,
    run_iedb_mhci_benchmark,
)
from craftbio_develop.offtarget_index import (
    Grch38OffTargetIndex,
    default_47gene_fasta,
)
from craftbio_develop.peptide_endpoints import assess_peptide_candidate
from craftbio_develop.triage import evaluate_candidate_g4
from craftbio_interop.contract import validate_contract_envelope

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_compact_buffer_pigeonhole_exact_parity_with_inverted_7mer() -> None:
    inv = Grch38OffTargetIndex(default_47gene_fasta(), index_mode="inverted_7mer")
    cmp = Grch38OffTargetIndex(default_47gene_fasta(), index_mode="compact_buffer_pigeonhole")
    assert len(inv.records) == len(cmp.records) == 47
    assert inv.bases_indexed == cmp.bases_indexed
    assert inv.fasta_sha256 == cmp.fasta_sha256
    assert inv.records[0] == cmp.records[0]

    for q, tgt, pam in [
        ("CAAAAGCAAAACAGGTCTAG", "PNPLA3", "none"),
        ("AGGTGATCTTCTGGATCCTG", "PNPLA3", "spcas9"),
        ("CCAGAAGATCACCTGCTCCA", "PNPLA3", "none"),
        ("AGGTGATCTTCTGGATCCTG", "PNPLA3", "cas12a"),
    ]:
        r_inv = inv.query(q, target_symbol=tgt, max_mismatches=2, pam_filter=pam)
        r_cmp = cmp.query(q, target_symbol=tgt, max_mismatches=2, pam_filter=pam)
        assert r_inv["total_hits"] == r_cmp["total_hits"]
        assert r_inv["on_target_hits_count"] == r_cmp["on_target_hits_count"]
        assert r_inv["non_target_hits_count"] == r_cmp["non_target_hits_count"]
        assert r_inv["non_target_hits"] == r_cmp["non_target_hits"]


def test_ensembl_header_gene_symbol_on_target_classification(tmp_path: Path) -> None:
    fa = tmp_path / "ensembl_mini.fa"
    fa.write_text(
        ">ENST00000216180.8 cdna chromosome:GRCh38:22:43923739:43947615:1 gene:ENSG00000100344.11 gene_symbol:PNPLA3 description:patatin\n"
        "AAAAAACCCCCAGGTGATCTTCTGGATCCTGAGGTTTTTGGGGG\n"
        ">ENST00000302118.5 cdna chromosome:GRCh38:1:55039447:55064852:1 gene:ENSG00000169174.11 gene_symbol:PCSK9 description:pcsk9\n"
        "GGGGGGTTTTTCAAAAGCAAAACAGGTCTAGAGGAAAAACCCCC\n",
        encoding="utf-8",
    )
    for mode in ("inverted_7mer", "compact_buffer_pigeonhole"):
        idx = Grch38OffTargetIndex(fa, index_mode=mode)
        on = idx.query("AGGTGATCTTCTGGATCCTG", target_symbol="PNPLA3", max_mismatches=2, pam_filter="spcas9")
        assert on["total_hits"] == 1
        assert on["on_target_hits_count"] == 1
        assert on["non_target_hits_count"] == 0

        off = idx.query("CAAAAGCAAAACAGGTCTAG", target_symbol="PNPLA3", max_mismatches=2, pam_filter="spcas9")
        assert off["total_hits"] == 1
        assert off["on_target_hits_count"] == 0
        assert off["non_target_hits_count"] == 1
        assert off["non_target_hits"][0]["gene_symbol"] == "PCSK9"


def test_full_grch38_mount_audit_envelope_python_and_rust_verified() -> None:
    audit_path = REPO_ROOT / "developability" / "wp04" / "references" / "grch38_full_transcriptome_mount_audit.json"
    assert audit_path.is_file(), f"missing {audit_path}"
    doc = json.loads(audit_path.read_text(encoding="utf-8"))

    vrep = validate_contract_envelope(doc)
    assert vrep["valid"] is True, vrep["errors"]
    assert doc["synthetic_pilot"] is False
    p = doc["payload"]
    assert p["full_grch38_verified"] is True
    assert p["records_indexed"] >= 200_000
    assert p["bases_indexed"] >= 1_000_000_000
    assert p["index_mode"] == "compact_buffer_pigeonhole"
    assert p["fasta_sha256"] == "683eb19310c40bf1396e4718f45afa2ce86755717c0990f47a171f535d248ea1"

    by_label = {pr["label"]: pr for pr in p["probe_results"]}
    assert by_label["ensembl_pnpla3_real_cdna_20mer"]["on_target_hits_count"] >= 1
    assert by_label["positive_offtarget_pcsk9_on_pnpla3"]["non_target_hits_count"] >= 1
    assert any(h["gene_symbol"] == "PCSK9" for h in by_label["positive_offtarget_pcsk9_on_pnpla3"]["top_non_target_hits"])
    # Scientific honesty: full GRCh38 revealed real HADHB off-target hits missed by the 47-gene prototype
    assert by_label["pilot_pnpla3_guide_wp03"]["non_target_hits_count"] >= 1

    if RUST_BIN.is_file():
        res = subprocess.run(
            [str(RUST_BIN), "validate", str(audit_path), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, res.stderr + res.stdout


def test_iedb_real_human_mhci_dataset_provenance_and_reproducible_calibration() -> None:
    dpath = default_iedb_mhci_dataset_path()
    mpath = dpath.parent / "iedb_human_mhci_manifest.json"
    cpath = default_iedb_mhci_calibration_path()
    assert dpath.is_file() and mpath.is_file() and cpath.is_file()

    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    actual_sha = hashlib.sha256(dpath.read_bytes()).hexdigest()
    assert manifest["sha256"] == actual_sha
    assert manifest["real_experimental_data"] is True
    assert manifest["synthetic"] is False
    assert manifest["query_filters"]["source_organism_iri"] == "NCBITaxon:9606"

    records = load_iedb_mhci_records(dpath)
    assert len(records) == manifest["n_records"] >= 150
    assert all(r["source_organism_iri"] == "NCBITaxon:9606" for r in records)
    assert all(r["real_experimental_data"] is True and r["synthetic"] is False for r in records)
    assert {r["mhc_restriction"] for r in records} == set(SUPPORTED_HLA1_ALLELES)

    # Re-running the benchmark must be bit-for-bit reproducible with the saved artifact
    fresh = run_iedb_mhci_benchmark(dataset_path=dpath)
    saved = json.loads(cpath.read_text(encoding="utf-8"))
    assert fresh["content_sha256"] == saved["content_sha256"]

    vrep = validate_contract_envelope(saved)
    assert vrep["valid"] is True, vrep["errors"]
    assert saved["synthetic_pilot"] is False
    assert saved["calibration_status"] == "conditional_wp02"

    p = saved["payload"]
    lk = p["anti_leakage_split"]["leakage_audit"]
    assert lk["zero_leakage_verified"] is True
    assert lk["scaffold_overlap_count"] == 0
    assert lk["max_cross_split_kmer_jaccard"] < 0.35

    hm = p["held_out_test_metrics"]
    assert hm["n_test"] >= 100
    assert hm["ranking_and_enrichment"]["roc_auc"] >= 0.80
    assert hm["calibration"]["ece"] <= 0.20
    assert hm["coverage_and_abstention"]["harness_split_conformal"]["conformal_coverage_pct"] >= 85.0

    if RUST_BIN.is_file():
        res = subprocess.run(
            [str(RUST_BIN), "validate", str(cpath), "--schema", "ContractEnvelope"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, res.stderr + res.stdout


def test_opt_in_iedb_mhci_3allele_screen_honest_bounds_and_default_compat() -> None:
    short = evaluate_peptide_mhci_3allele("HAEGTFSD")
    assert short["ad_status"] == "out_of_domain"
    assert short["abstain"] is True

    mod = evaluate_peptide_mhci_3allele("HAEGTFTSDVSSYLE", is_modified_noncanonical=True)
    assert mod["ad_status"] == "borderline"
    assert mod["abstain"] is False

    cand = {
        "id": "PEP-MHCI-OPTIN-01",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_linear",
        "sequence_or_structure": "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR",
        "modifications_chemistry": {"summary": "native GLP-1(7-36)", "modifications": []},
        "delivery": {"system": "free_peptide", "route": "SC", "target_tissue": "pancreas"},
    }
    # Default preserves WP-04 not_evaluated backward compatibility
    eps_default = {e.endpoint_id: e for e in assess_peptide_candidate(cand)}
    assert eps_default["pep_mhc1_immunogenicity"].verdict == "not_evaluated"

    # Opt-in 3-allele IEDB baseline emits real conditional_wp02 prediction and NEVER authorizes unconditional G4 pass
    eps_optin_list = assess_peptide_candidate(cand, enable_iedb_mhci_3allele_screen=True)
    eps_optin = {e.endpoint_id: e for e in eps_optin_list}
    m1 = eps_optin["pep_mhc1_immunogenicity"]
    assert m1.calibration_status == "conditional_wp02"
    assert m1.verdict in ("flag", "fail", "abstain")
    assert m1.verdict != "pass"
    g4 = evaluate_candidate_g4(cand, eps_optin_list, delivery_status="validated_wp06")
    assert g4["g4_decision"] != "pass"
