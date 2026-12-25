"""Anti-leakage dataset splitting by scaffold, sequence k-mer similarity, gene, and seed.

Random splitting is explicitly forbidden in WP-02. Records sharing a scaffold group, high
sequence k-mer Jaccard similarity (peptides), target gene, or 7-mer seed (nucleic acids) are
merged via union-find into atomic clusters before deterministic seeded partition assignment.
"""

from __future__ import annotations

import hashlib
import random
from dataclasses import dataclass
from typing import Any


@dataclass(frozen=True)
class SplitAssignment:
    strategy: str
    seed: int
    calibration_ids: tuple[str, ...]
    test_ids: tuple[str, ...]
    cluster_map: dict[str, str]  # record_id -> cluster_id
    leakage_audit: dict[str, Any]


class _UnionFind:
    def __init__(self, items: list[str]) -> None:
        self.parent: dict[str, str] = {x: x for x in items}

    def find(self, x: str) -> str:
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a: str, b: str) -> None:
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            if ra < rb:
                self.parent[rb] = ra
            else:
                self.parent[ra] = rb


def kmer_set(seq: str, k: int = 3) -> frozenset[str]:
    cleaned = "".join(ch for ch in seq.upper() if ch.isalpha())
    if len(cleaned) < k:
        return frozenset({cleaned}) if cleaned else frozenset()
    return frozenset(cleaned[i : i + k] for i in range(len(cleaned) - k + 1))


def jaccard_similarity(a: frozenset[str], b: frozenset[str]) -> float:
    if not a and not b:
        return 1.0
    if not a or not b:
        return 0.0
    inter = len(a & b)
    union = len(a | b)
    return inter / union if union else 0.0


def _extract_sequence_for_clustering(record: dict[str, Any]) -> str:
    for key in ("aa_sequence", "query_dna", "mrna_window_5to3", "template_dna", "rna_sequence"):
        val = record.get(key)
        if isinstance(val, str) and val.strip():
            return val.strip().upper().replace("U", "T")
    return ""


def _extract_seed_7mer(record: dict[str, Any]) -> str:
    seq = _extract_sequence_for_clustering(record)
    if len(seq) >= 8:
        return seq[1:8]  # canonical nt 2..8 seed (0-based 1..8)
    return seq


def build_anti_leakage_clusters(
    records: list[dict[str, Any]],
    *,
    strategy: str,
    k: int = 3,
    jaccard_threshold: float = 0.35,
) -> dict[str, str]:
    """Group records into leak-free clusters using deterministic union-find."""
    ids = [str(r["record_id"]) for r in records]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate record_id detected in dataset")
    uf = _UnionFind(ids)

    # 1. Always merge records sharing an explicit scaffold_group
    by_scaffold: dict[str, list[str]] = {}
    for r in records:
        rid = str(r["record_id"])
        sg = str(r.get("scaffold_group") or "").strip()
        if sg:
            by_scaffold.setdefault(sg, []).append(rid)
    for grp in by_scaffold.values():
        for other in grp[1:]:
            uf.union(grp[0], other)

    if strategy == "scaffold_and_kmer_jaccard_cluster":
        kmers = {str(r["record_id"]): kmer_set(_extract_sequence_for_clustering(r), k=k) for r in records}
        for i in range(len(ids)):
            for j in range(i + 1, len(ids)):
                if jaccard_similarity(kmers[ids[i]], kmers[ids[j]]) >= jaccard_threshold:
                    uf.union(ids[i], ids[j])
    elif strategy == "gene_and_seed_cluster":
        # Merge by human_target gene AND by 7-mer seed so no gene or seed leaks across splits
        by_gene: dict[str, list[str]] = {}
        by_seed: dict[str, list[str]] = {}
        for r in records:
            rid = str(r["record_id"])
            gene = str(r.get("human_target") or "").strip().upper()
            if gene:
                by_gene.setdefault(gene, []).append(rid)
            seed7 = _extract_seed_7mer(r)
            if len(seed7) == 7:
                by_seed.setdefault(seed7, []).append(rid)
        for grp in by_gene.values():
            for other in grp[1:]:
                uf.union(grp[0], other)
        for grp in by_seed.values():
            for other in grp[1:]:
                uf.union(grp[0], other)
    else:
        raise ValueError(
            f"unsupported anti-leakage strategy '{strategy}' "
            "(expected: scaffold_and_kmer_jaccard_cluster or gene_and_seed_cluster)"
        )

    roots = sorted({uf.find(rid) for rid in ids})
    root_to_name = {root: f"CLU-{idx + 1:03d}" for idx, root in enumerate(roots)}
    return {rid: root_to_name[uf.find(rid)] for rid in ids}


def assign_anti_leakage_splits(
    records: list[dict[str, Any]],
    *,
    strategy: str,
    seed: int = 20261225,
    calibration_fraction: float = 0.35,
    k: int = 3,
    jaccard_threshold: float = 0.35,
    label_field: str | None = None,
) -> SplitAssignment:
    """Deterministically partition atomic clusters into `calibration` and held-out `test` sets.

    Guarantees zero cluster/scaffold/gene leakage and verifies both partitions are non-empty.
    """
    if not (0.1 <= calibration_fraction <= 0.6):
        raise ValueError("calibration_fraction must be within [0.1, 0.6]")
    cluster_map = build_anti_leakage_clusters(
        records, strategy=strategy, k=k, jaccard_threshold=jaccard_threshold
    )
    by_cluster: dict[str, list[dict[str, Any]]] = {}
    for r in records:
        cid = cluster_map[str(r["record_id"])]
        by_cluster.setdefault(cid, []).append(r)

    cluster_ids = sorted(by_cluster.keys())
    if len(cluster_ids) < 2:
        raise ValueError(
            f"need at least 2 distinct anti-leakage clusters to form calibration/test splits (got {len(cluster_ids)})"
        )

    rng = random.Random(seed)
    shuffled = list(cluster_ids)
    rng.shuffle(shuffled)

    # Sort deterministically with seeded tie-breaking to keep label balance across clusters when possible
    target_cal_n = max(1, round(len(records) * calibration_fraction))
    cal_clusters: list[str] = []
    test_clusters: list[str] = []
    cal_count = 0

    for cid in shuffled:
        c_size = len(by_cluster[cid])
        if cal_count < target_cal_n and (len(shuffled) - len(cal_clusters)) > 1:
            cal_clusters.append(cid)
            cal_count += c_size
        else:
            test_clusters.append(cid)

    # If a binary label_field is given and one split collapsed to a single class, swap one cluster deterministically
    if label_field:
        def _classes(cids: list[str]) -> set[Any]:
            return {r.get(label_field) for c in cids for r in by_cluster[c] if label_field in r}

        if len(_classes(test_clusters)) < 2 or len(_classes(cal_clusters)) < 2:
            for ci, cc in enumerate(list(cal_clusters)):
                for ti, tc in enumerate(list(test_clusters)):
                    cand_cal = list(cal_clusters)
                    cand_test = list(test_clusters)
                    cand_cal[ci], cand_test[ti] = tc, cc
                    if len(_classes(cand_cal)) >= 2 and len(_classes(cand_test)) >= 2:
                        cal_clusters, test_clusters = cand_cal, cand_test
                        break
                if len(_classes(cal_clusters)) >= 2 and len(_classes(test_clusters)) >= 2:
                    break

    cal_ids = tuple(
        sorted(str(r["record_id"]) for c in cal_clusters for r in by_cluster[c])
    )
    test_ids = tuple(
        sorted(str(r["record_id"]) for c in test_clusters for r in by_cluster[c])
    )

    audit = verify_zero_leakage(
        records,
        cal_ids=cal_ids,
        test_ids=test_ids,
        cluster_map=cluster_map,
        strategy=strategy,
        k=k,
        jaccard_threshold=jaccard_threshold,
    )
    if not audit["zero_leakage_verified"]:
        raise RuntimeError(f"anti-leakage invariant violated: {audit}")

    return SplitAssignment(
        strategy=strategy,
        seed=seed,
        calibration_ids=cal_ids,
        test_ids=test_ids,
        cluster_map=cluster_map,
        leakage_audit=audit,
    )


def verify_zero_leakage(
    records: list[dict[str, Any]],
    *,
    cal_ids: tuple[str, ...],
    test_ids: tuple[str, ...],
    cluster_map: dict[str, str],
    strategy: str,
    k: int = 3,
    jaccard_threshold: float = 0.35,
) -> dict[str, Any]:
    """Explicitly audit zero record, cluster, scaffold, gene, or high-similarity leakage."""
    cal_set = set(cal_ids)
    test_set = set(test_ids)
    id_overlap = sorted(cal_set & test_set)

    cal_clusters = {cluster_map[i] for i in cal_set}
    test_clusters = {cluster_map[i] for i in test_set}
    cluster_overlap = sorted(cal_clusters & test_clusters)

    by_id = {str(r["record_id"]): r for r in records}
    cal_scaffolds = {str(by_id[i].get("scaffold_group") or "") for i in cal_set} - {""}
    test_scaffolds = {str(by_id[i].get("scaffold_group") or "") for i in test_set} - {""}
    scaffold_overlap = sorted(cal_scaffolds & test_scaffolds)

    gene_overlap: list[str] = []
    max_cross_jaccard = 0.0
    if strategy == "gene_and_seed_cluster":
        cal_genes = {str(by_id[i].get("human_target") or "").upper() for i in cal_set} - {""}
        test_genes = {str(by_id[i].get("human_target") or "").upper() for i in test_set} - {""}
        gene_overlap = sorted(cal_genes & test_genes)
    elif strategy == "scaffold_and_kmer_jaccard_cluster":
        for ci in cal_set:
            ka = kmer_set(_extract_sequence_for_clustering(by_id[ci]), k=k)
            for ti in test_set:
                kb = kmer_set(_extract_sequence_for_clustering(by_id[ti]), k=k)
                sim = jaccard_similarity(ka, kb)
                if sim > max_cross_jaccard:
                    max_cross_jaccard = sim

    kmer_leak = (
        strategy == "scaffold_and_kmer_jaccard_cluster"
        and max_cross_jaccard >= jaccard_threshold
    )
    ok = (
        len(id_overlap) == 0
        and len(cluster_overlap) == 0
        and len(scaffold_overlap) == 0
        and len(gene_overlap) == 0
        and not kmer_leak
    )
    split_hash = hashlib.sha256(
        f"{strategy}|{','.join(cal_ids)}|{','.join(test_ids)}".encode("utf-8")
    ).hexdigest()
    return {
        "zero_leakage_verified": ok,
        "id_overlap_count": len(id_overlap),
        "cluster_overlap_count": len(cluster_overlap),
        "scaffold_overlap_count": len(scaffold_overlap),
        "gene_overlap_count": len(gene_overlap),
        "max_cross_split_kmer_jaccard": round(max_cross_jaccard, 4),
        "n_calibration": len(cal_ids),
        "n_test": len(test_ids),
        "n_clusters_total": len(cal_clusters | test_clusters),
        "split_sha256": split_hash,
    }
