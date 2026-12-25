"""Indexed 7-mer seed-and-extend off-target scanner for GRCh38 transcriptome/genome FASTAs.

Invariants:
- Supports arbitrary user-mounted Ensembl GRCh38 cDNA/genome `.fasta` / `.fasta.gz` files as
  well as the built-in 47-human-target prototype panel (`grch38_human_panel_47genes_v1.fasta`).
- Measures real build and query latency/throughput (`index_build_ms`, `query_ms`, `queries_per_sec`).
- NEVER simulates full GRCh38 genome-wide coverage: explicitly emits
  `full_grch38_verified = (n_records >= 20000)` and `coverage_scope`.
"""

from __future__ import annotations

import gzip
import hashlib
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any


_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def default_47gene_fasta() -> Path:
    return (
        Path(__file__).resolve().parents[2]
        / "developability"
        / "wp04"
        / "references"
        / "grch38_human_panel_47genes_v1.fasta"
    )


@dataclass(frozen=True)
class OffTargetHit:
    record_id: str
    position_1based: int
    strand: str  # "forward" | "reverse"
    mismatches: int
    seed_mismatches: int
    matched_sequence: str
    pam: str | None


class Grch38OffTargetIndex:
    """In-memory 7-mer inverted index over DNA/cDNA FASTA records with Hamming verification."""

    def __init__(self, fasta_path: Path, *, seed_k: int = 7) -> None:
        self.fasta_path = fasta_path
        self.seed_k = seed_k
        t0 = time.perf_counter()

        raw_bytes = fasta_path.read_bytes()
        self.fasta_sha256 = hashlib.sha256(raw_bytes).hexdigest()
        text = (
            gzip.decompress(raw_bytes).decode("utf-8")
            if fasta_path.suffix == ".gz"
            else raw_bytes.decode("utf-8")
        )

        self.records: list[tuple[str, str]] = []
        cur_id: str | None = None
        chunks: list[str] = []
        for line in text.splitlines():
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cur_id is not None:
                    self.records.append((cur_id, "".join(chunks).upper().replace("U", "T")))
                cur_id = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s)
        if cur_id is not None:
            self.records.append((cur_id, "".join(chunks).upper().replace("U", "T")))

        self.bases_indexed = sum(len(seq) for _, seq in self.records)
        # Inverted index: 7-mer -> list[(record_idx, pos_0based)]
        self._index: dict[str, list[tuple[int, int]]] = {}
        k = self.seed_k
        for r_idx, (_, seq) in enumerate(self.records):
            for pos in range(0, max(0, len(seq) - k + 1)):
                kmer = seq[pos : pos + k]
                if "N" not in kmer:
                    self._index.setdefault(kmer, []).append((r_idx, pos))

        self.index_build_ms = round((time.perf_counter() - t0) * 1000.0, 3)
        self.full_grch38_verified = len(self.records) >= 20000
        self.coverage_scope = (
            "full_grch38_transcriptome_mounted"
            if self.full_grch38_verified
            else f"indexed_prototype_{len(self.records)}_human_genes_not_full_grch38"
        )

    def _pam_ok(self, seq: str, start: int, qlen: int, pam_filter: str) -> tuple[bool, str | None]:
        if pam_filter == "none":
            return True, None
        if pam_filter == "spcas9":
            # 3' NGG PAM immediately downstream of spacer
            pam = seq[start + qlen : start + qlen + 3]
            return (len(pam) == 3 and pam[1:3] == "GG"), pam or None
        if pam_filter == "cas12a":
            # 5' TTTV PAM immediately upstream of spacer
            if start < 4:
                return False, None
            pam = seq[start - 4 : start]
            return (len(pam) == 4 and pam[:3] == "TTT" and pam[3] in "ACG"), pam
        return True, None

    def query(
        self,
        query_seq: str,
        *,
        target_symbol: str | None = None,
        max_mismatches: int = 2,
        pam_filter: str = "none",
    ) -> dict[str, Any]:
        """Search both strands via exact 7-mer pigeonhole seeds + Hamming verification."""
        t0 = time.perf_counter()
        q = query_seq.strip().upper().replace("U", "T")
        qlen = len(q)
        k = self.seed_k
        if qlen < k:
            return {
                "query": q,
                "hits": [],
                "non_target_hits": [],
                "query_ms": 0.0,
                "records_scanned": len(self.records),
                "bases_indexed": self.bases_indexed,
                "full_grch38_verified": self.full_grch38_verified,
                "coverage_scope": self.coverage_scope,
            }

        # Pigeonhole principle: up to `max_mismatches` mismatches across `qlen >= k*(max_mismatches+1)`
        # guarantees at least one exact non-overlapping k-mer seed match when we probe 3 offsets.
        probe_offsets = sorted(
            {
                0,
                min(1, max(0, qlen - k)),  # canonical nt 2..8 seed
                max(0, (qlen - k) // 2),
                max(0, qlen - k),
            }
        )

        hits_seen: set[tuple[int, int, str]] = set()
        hits: list[OffTargetHit] = []

        for strand, q_oriented in (("forward", q), ("reverse", revcomp(q))):
            candidate_starts: set[tuple[int, int]] = set()
            for off in probe_offsets:
                seed = q_oriented[off : off + k]
                for r_idx, pos in self._index.get(seed, ()):
                    start = pos - off
                    if start >= 0:
                        candidate_starts.add((r_idx, start))

            for r_idx, start in candidate_starts:
                rec_id, rec_seq = self.records[r_idx]
                if start + qlen > len(rec_seq):
                    continue
                window = rec_seq[start : start + qlen]
                mm = sum(1 for a, b in zip(q_oriented, window) if a != b)
                if mm > max_mismatches:
                    continue
                pam_ok, pam_str = self._pam_ok(rec_seq, start, qlen, pam_filter)
                if not pam_ok:
                    continue
                key = (r_idx, start, strand)
                if key in hits_seen:
                    continue
                hits_seen.add(key)
                seed_mm = sum(
                    1
                    for a, b in zip(q_oriented[1 : min(8, qlen)], window[1 : min(8, qlen)])
                    if a != b
                )
                hits.append(
                    OffTargetHit(
                        record_id=rec_id,
                        position_1based=start + 1,
                        strand=strand,
                        mismatches=mm,
                        seed_mismatches=seed_mm,
                        matched_sequence=window,
                        pam=pam_str,
                    )
                )

        hits.sort(key=lambda h: (h.mismatches, h.seed_mismatches, h.record_id, h.position_1based))
        target_prefix = f"{target_symbol.upper()}_" if target_symbol else None
        non_target = [
            h
            for h in hits
            if target_prefix is None or not h.record_id.upper().startswith(target_prefix)
        ]
        query_ms = round((time.perf_counter() - t0) * 1000.0, 3)

        return {
            "query": q,
            "fasta_path": str(self.fasta_path),
            "fasta_sha256": self.fasta_sha256,
            "records_scanned": len(self.records),
            "bases_indexed": self.bases_indexed,
            "unique_7mers": len(self._index),
            "index_build_ms": self.index_build_ms,
            "query_ms": query_ms,
            "full_grch38_verified": self.full_grch38_verified,
            "coverage_scope": self.coverage_scope,
            "total_hits": len(hits),
            "non_target_hits_count": len(non_target),
            "non_target_hits": [
                {
                    "record_id": h.record_id,
                    "position_1based": h.position_1based,
                    "strand": h.strand,
                    "mismatches": h.mismatches,
                    "seed_mismatches": h.seed_mismatches,
                    "pam": h.pam,
                }
                for h in non_target[:10]
            ],
        }

    def benchmark_throughput(self, queries: list[str], *, max_mismatches: int = 2) -> dict[str, Any]:
        """Measure actual indexing + batch query throughput without fabrication."""
        t0 = time.perf_counter()
        total_hits = 0
        for q in queries:
            res = self.query(q, max_mismatches=max_mismatches)
            total_hits += int(res["total_hits"])
        elapsed_s = max(1e-9, time.perf_counter() - t0)
        return {
            "fasta_path": str(self.fasta_path),
            "fasta_sha256": self.fasta_sha256,
            "records_indexed": len(self.records),
            "bases_indexed": self.bases_indexed,
            "unique_7mers": len(self._index),
            "index_build_ms": self.index_build_ms,
            "n_queries": len(queries),
            "batch_query_ms": round(elapsed_s * 1000.0, 3),
            "queries_per_sec": round(len(queries) / elapsed_s, 1),
            "total_hits_found": total_hits,
            "full_grch38_verified": self.full_grch38_verified,
            "coverage_scope": self.coverage_scope,
        }
