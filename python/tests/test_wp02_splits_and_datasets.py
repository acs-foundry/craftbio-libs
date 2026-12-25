"""WP-02 tests: dataset manifest verification, WP-01 scope guard, and anti-leakage splits."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from craftbio_bench.adapters import enforce_record_scope
from craftbio_bench.runner import repo_root, verify_dataset_manifest
from craftbio_bench.splits import (
    assign_anti_leakage_splits,
    build_anti_leakage_clusters,
    jaccard_similarity,
    kmer_set,
)
from craftbio_pnt.schemas import load_allowlist

WP02_MANIFEST = repo_root() / "benchmarks" / "wp02" / "datasets" / "manifest.json"


def test_real_dataset_manifest_hashes_scope_and_zero_leakage() -> None:
    report = verify_dataset_manifest(WP02_MANIFEST)
    assert report["valid"] is True, f"manifest errors: {report['errors']}"
    assert report["errors"] == []
    assert len(report["datasets"]) == 6

    expected_ids = {
        "peptides_proteolysis_bro5_v1",
        "peptides_halflife_regression_v1",
        "nucleic_sirna_aso_triage_v1",
        "nucleic_offtarget_specificity_v1",
        "nucleic_somatic_guides_v1",
        "nucleic_mrna_leader_audit_v1",
    }
    found_ids = {d["dataset_id"] for d in report["datasets"]}
    assert found_ids == expected_ids

    for ds in report["datasets"]:
        audit = ds["split_audit"]
        assert audit["zero_leakage_verified"] is True
        assert audit["id_overlap_count"] == 0
        assert audit["cluster_overlap_count"] == 0
        assert audit["scaffold_overlap_count"] == 0
        assert audit["gene_overlap_count"] == 0
        assert audit["n_calibration"] >= 1
        assert audit["n_test"] >= 1
        assert len(audit["split_sha256"]) == 64


def test_dataset_manifest_rejects_sha256_tampering(tmp_path: Path) -> None:
    dst_dir = tmp_path / "datasets"
    shutil.copytree(WP02_MANIFEST.parent, dst_dir)
    target = dst_dir / "peptides_proteolysis_bro5_v1.jsonl"
    # Mutate 1 byte while keeping valid JSONL
    text = target.read_text(encoding="utf-8")
    target.write_text(text + " ", encoding="utf-8")

    report = verify_dataset_manifest(dst_dir / "manifest.json")
    assert report["valid"] is False
    assert any("SHA-256 mismatch" in err for err in report["errors"])


def test_scope_guard_accepts_in_scope_and_rejects_out_of_scope() -> None:
    al = load_allowlist()
    valid_rec = {
        "record_id": "TEST-01",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide",
    }
    enforce_record_scope(valid_rec, al)

    # Reject out-of-scope indication
    bad_indication = {**valid_rec, "indication": "infectious_disease"}
    with pytest.raises(ValueError, match="out of scope"):
        enforce_record_scope(bad_indication, al)

    # Reject non-human / non-allowlisted target
    bad_target = {**valid_rec, "human_target": "SARS2_SPIKE"}
    with pytest.raises(ValueError, match="not authorized"):
        enforce_record_scope(bad_target, al)

    # Reject target-indication mismatch (e.g. PNPLA3 is MASLD, not diabetes)
    mismatched = {**valid_rec, "indication": "diabetes", "human_target": "PNPLA3"}
    with pytest.raises(ValueError, match="not authorized"):
        enforce_record_scope(mismatched, al)


def test_peptide_anti_leakage_merges_scaffold_and_kmer_similarity() -> None:
    records = [
        # Same scaffold group -> MUST merge
        {"record_id": "P1", "scaffold_group": "glp1", "aa_sequence": "HAEGTFTSDV"},
        {"record_id": "P2", "scaffold_group": "glp1", "aa_sequence": "HGEGTFTSDV"},
        # Different scaffold label, but near-identical sequence -> MUST merge via 3-mer Jaccard >= 0.35
        {"record_id": "P3", "scaffold_group": "other_label", "aa_sequence": "HAEGTFTSDL"},
        # Distinct scaffolds/sequences
        {"record_id": "P4", "scaffold_group": "mdm2", "aa_sequence": "QETFSDLWKLLP"},
        {"record_id": "P5", "scaffold_group": "bh3", "aa_sequence": "IWIAQELRRIGD"},
        {"record_id": "P6", "scaffold_group": "socs", "aa_sequence": "DTHFRTFRSHSD"},
        {"record_id": "P7", "scaffold_group": "fgf", "aa_sequence": "YPIPDSSPLLQF"},
    ]
    assert jaccard_similarity(kmer_set("HAEGTFTSDV", 3), kmer_set("HAEGTFTSDL", 3)) >= 0.35

    clusters = build_anti_leakage_clusters(
        records, strategy="scaffold_and_kmer_jaccard_cluster", k=3, jaccard_threshold=0.35
    )
    assert clusters["P1"] == clusters["P2"] == clusters["P3"]
    assert clusters["P4"] != clusters["P1"]

    split_a = assign_anti_leakage_splits(
        records,
        strategy="scaffold_and_kmer_jaccard_cluster",
        seed=20261225,
        calibration_fraction=0.35,
        k=3,
        jaccard_threshold=0.35,
    )
    split_b = assign_anti_leakage_splits(
        records,
        strategy="scaffold_and_kmer_jaccard_cluster",
        seed=20261225,
        calibration_fraction=0.35,
        k=3,
        jaccard_threshold=0.35,
    )
    assert split_a.calibration_ids == split_b.calibration_ids
    assert split_a.test_ids == split_b.test_ids
    assert split_a.leakage_audit["split_sha256"] == split_b.leakage_audit["split_sha256"]
    assert split_a.leakage_audit["zero_leakage_verified"] is True

    # Verify P1, P2, P3 all land on the SAME side of the split
    in_cal = {rid for rid in ("P1", "P2", "P3") if rid in split_a.calibration_ids}
    assert len(in_cal) in (0, 3)


def test_nucleic_anti_leakage_merges_same_gene_and_same_7mer_seed() -> None:
    records = [
        # Same gene -> MUST merge
        {"record_id": "N1", "human_target": "PNPLA3", "query_dna": "AGGTGATCTTCTGGATCCTG"},
        {"record_id": "N2", "human_target": "PNPLA3", "query_dna": "TCTTGAAGACTCTGGAATTC"},
        # Different gene, SAME 7-mer seed (nt 2..8 = "GGTGATC") -> MUST merge!
        {"record_id": "N3", "human_target": "PCSK9", "query_dna": "CGGTGATCAAAAAAAAAAAA"},
        # Distinct genes & seeds
        {"record_id": "N4", "human_target": "APOC3", "query_dna": "GCTAGTCAGTCTTGAGACTC"},
        {"record_id": "N5", "human_target": "DGAT2", "query_dna": "TGATCAGACTCTGATAGCTC"},
        {"record_id": "N6", "human_target": "KRAS", "query_dna": "CTACGCCACCAGCTCCAACT"},
    ]
    clusters = build_anti_leakage_clusters(records, strategy="gene_and_seed_cluster")
    assert clusters["N1"] == clusters["N2"] == clusters["N3"]
    assert clusters["N4"] != clusters["N1"]

    split = assign_anti_leakage_splits(
        records, strategy="gene_and_seed_cluster", seed=20261225, calibration_fraction=0.35
    )
    assert split.leakage_audit["zero_leakage_verified"] is True
    assert split.leakage_audit["gene_overlap_count"] == 0
    in_cal = {rid for rid in ("N1", "N2", "N3") if rid in split.calibration_ids}
    assert len(in_cal) in (0, 3)


def test_duplicate_record_ids_are_rejected() -> None:
    records = [
        {"record_id": "DUP-1", "human_target": "GLP1R", "aa_sequence": "HAEGTFTSDV"},
        {"record_id": "DUP-1", "human_target": "GLP1R", "aa_sequence": "HGEGTFTSDV"},
    ]
    with pytest.raises(ValueError, match="duplicate record_id"):
        build_anti_leakage_clusters(records, strategy="scaffold_and_kmer_jaccard_cluster")
