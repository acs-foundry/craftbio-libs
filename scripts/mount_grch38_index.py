#!/usr/bin/env python3
"""Operational helper to mount & audit a full human Ensembl GRCh38 cDNA/genome FASTA for off-target indexing.

// SCOPE-GUARD:
// - Enforces `assert_privacy_safe_path` (blocks restricted private directories).
// - Verifies SHA-256, record count, indexing throughput, and `full_grch38_verified` (`>= 20,000` records).
// - Strictly offline/local: NEVER downloads external data automatically or simulates full GRCh38 coverage.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))

from craftbio_develop.offtarget_index import Grch38OffTargetIndex, default_47gene_fasta
from craftbio_pkpd.omics_bridge import assert_privacy_safe_path


def audit_fasta_mount(fasta_path: Path, *, sample_query: str = "CCAGAAGATCACCTGCTCCA") -> dict:
    assert_privacy_safe_path(fasta_path)
    if not fasta_path.is_file():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")
    idx = Grch38OffTargetIndex(fasta_path)
    q_res = idx.query(sample_query, target_symbol="PNPLA3", max_mismatches=2)
    return {
        "schema_version": "craftbio-grch38-mount-audit/1.0",
        "fasta_path": str(fasta_path),
        "fasta_sha256": idx.fasta_sha256,
        "records_indexed": len(idx.records),
        "bases_indexed": idx.bases_indexed,
        "unique_7mers": len(idx._index),
        "index_build_ms": idx.index_build_ms,
        "sample_query_ms": q_res["query_ms"],
        "full_grch38_verified": idx.full_grch38_verified,
        "coverage_scope": idx.coverage_scope,
        "recommended_upgrade_command": (
            "Already full GRCh38 transcriptome!"
            if idx.full_grch38_verified
            else "Download Homo_sapiens.GRCh38.cdna.all.fa.gz from Ensembl (Apache-2.0) to $CRAFT_DATA_DIR/references/grch38/ and re-run: python3 scripts/mount_grch38_index.py --grch38-fasta <path>"
        ),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Verify & benchmark a local GRCh38 FASTA for CraftBio off-target indexing")
    ap.add_argument(
        "--grch38-fasta",
        default=str(default_47gene_fasta()),
        help="Path to local GRCh38 .fa/.fasta/.fa.gz (defaults to built-in 47-gene prototype panel)",
    )
    ap.add_argument("--require-full-grch38", action="store_true", help="Exit 1 if < 20,000 transcripts")
    args = ap.parse_args(argv)

    rep = audit_fasta_mount(Path(args.grch38_fasta))
    print(json.dumps(rep, indent=2, ensure_ascii=False))
    if args.require_full_grch38 and not rep["full_grch38_verified"]:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
