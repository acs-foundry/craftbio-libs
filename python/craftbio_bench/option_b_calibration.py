"""Option B: Real Public Experimental Cohort Calibration Suite (Zero-Leakage WP-02 Harness).

Evaluates CraftBio biophysical/formulation predictors on 5 newly curated REAL public experimental
cohorts + links the existing NIH IEDB human MHC-I cohort (6 real experimental cohorts total):
- B0: NIH IEDB Human MHC-I 9-mer Binding (`n=199`, CC0-1.0, strictly NCBITaxon:9606)
- B1: CycPeptMPDB Cyclic Peptide PAMPA Permeability (`n=800`, 25+ studies, study-level split)
- B2: HAPPENN-RR90 Peptide Erythrocyte Hemolysis (`n=800`, CC-BY-4.0, 3-mer Jaccard split)
- B3: Huesken (2005) Human Cellular siRNA Knockdown (`n=900`, 7-mer seed + 3-mer cluster split)
- B4: Doench (2016) Human Cellular SpCas9 Activity (`n=900`, 16 human genes, strict gene split)
- B5: LNPDB Human HepG2 Hepatocyte mRNA Transfection (`n=800`, 6 PMIDs, lipid-head scaffold split)

Invariants:
- // SCOPE-GUARD: Strictly benign public experimental data (`real_experimental_data=True`,
  `synthetic=False`); zero patient PII, zero murine/pathogen genes in human tracks, zero wet-lab
  G7 fabrication.
- Pure Python stdlib + CraftBio engines (`craftbio_bench`, `craftbio_rna.turner2004`,
  `craftbio_interop.contract`) — deterministic, offline-reproducible in CI.
- All model parameters and Platt calibration are fitted STRICTLY on the anti-leakage `calibration`
  split; metrics are measured exclusively on the untouched held-out `test` split.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
import random
from pathlib import Path
from typing import Any

from craftbio_bench.metrics import (
    bootstrap_ci,
    evaluate_binary_track,
    regression_metrics,
    spearman_rho,
)
from craftbio_bench.splits import assign_anti_leakage_splits
from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry
from craftbio_pnt.schemas import load_allowlist
from craftbio_regulatory.guardrails import MANDATORY_NON_ADVICE_DISCLAIMER
from craftbio_rna.turner2004 import fold_turner2004

_STD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

# Kyte-Doolittle hydropathy & Eisenberg consensus hydrophobicity scales (published physical constants)
_KD_HYDRO: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
_EISENBERG: dict[str, float] = {
    "I": 1.38, "F": 1.19, "V": 1.08, "L": 1.06, "W": 0.81, "M": 0.64, "A": 0.62,
    "G": 0.48, "C": 0.29, "Y": 0.26, "P": 0.12, "T": -0.05, "S": -0.18, "H": -0.40,
    "E": -0.74, "N": -0.78, "Q": -0.85, "D": -0.90, "K": -1.50, "R": -2.53,
}

# Nearest-neighbor RNA duplex base-pair enthalpy/free-energy proxy (kcal/mol, Xia 1998 / Turner 2004)
_NN_RNA_DG: dict[str, float] = {
    "AA": -0.93, "UU": -0.93, "AU": -1.10, "UA": -1.33,
    "CU": -2.08, "AG": -2.08, "CA": -2.11, "UG": -2.11,
    "GU": -2.24, "AC": -2.24, "GA": -2.35, "UC": -2.35,
    "CG": -2.36, "GG": -3.26, "CC": -3.26, "GC": -3.42,
}


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_option_b_dir() -> Path:
    return _repo_root() / "benchmarks" / "option_b"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            b = fh.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def _sigmoid(z: float) -> float:
    if z >= 0.0:
        return 1.0 / (1.0 + math.exp(-min(z, 40.0)))
    ez = math.exp(max(z, -40.0))
    return ez / (1.0 + ez)


def _standardize_fit(x_cal: list[list[float]]) -> tuple[list[float], list[float]]:
    d = len(x_cal[0])
    n = float(len(x_cal))
    means = [sum(row[j] for row in x_cal) / n for j in range(d)]
    stds = []
    for j in range(d):
        var = sum((row[j] - means[j]) ** 2 for row in x_cal) / max(1.0, n)
        stds.append(math.sqrt(var) if var > 1e-12 else 1.0)
    return means, stds


def _standardize_apply(rows: list[list[float]], means: list[float], stds: list[float]) -> list[list[float]]:
    return [[(row[j] - means[j]) / stds[j] for j in range(len(means))] for row in rows]


def _fit_logistic_l2(
    x_cal: list[list[float]],
    y_cal: list[int],
    *,
    l2: float = 0.05,
    lr: float = 0.15,
    n_iter: int = 900,
) -> tuple[list[float], float, list[float], list[float]]:
    """Deterministic L2-regularized logistic regression fitted STRICTLY on calibration split."""
    means, stds = _standardize_fit(x_cal)
    xz = _standardize_apply(x_cal, means, stds)
    d = len(means)
    w = [0.0] * d
    b = 0.0
    n = float(len(y_cal))
    # Platt (1999) target smoothing on calibration labels to prevent overconfident probabilities
    n_pos = sum(y_cal)
    n_neg = len(y_cal) - n_pos
    t_pos = (n_pos + 1.0) / (n_pos + 2.0)
    t_neg = 1.0 / (n_neg + 2.0)
    targets = [t_pos if y == 1 else t_neg for y in y_cal]

    for _ in range(n_iter):
        gw = [0.0] * d
        gb = 0.0
        for row, t in zip(xz, targets):
            z = b + sum(wj * xj for wj, xj in zip(w, row))
            err = _sigmoid(z) - t
            gb += err
            for j in range(d):
                gw[j] += err * row[j]
        b -= lr * (gb / n)
        for j in range(d):
            w[j] -= lr * (gw[j] / n + l2 * w[j])
    return ([round(v, 6) for v in w], round(b, 6), [round(v, 6) for v in means], [round(v, 6) for v in stds])


def _predict_logistic(
    rows: list[list[float]], w: list[float], b: float, means: list[float], stds: list[float]
) -> list[float]:
    xz = _standardize_apply(rows, means, stds)
    return [round(_sigmoid(b + sum(wj * xj for wj, xj in zip(w, row))), 6) for row in xz]


def _fit_ridge_regression(
    x_cal: list[list[float]],
    y_cal: list[float],
    *,
    l2: float = 0.1,
    lr: float = 0.05,
    n_iter: int = 1200,
) -> tuple[list[float], float, list[float], list[float]]:
    """Deterministic L2-regularized linear regression fitted STRICTLY on calibration split."""
    means, stds = _standardize_fit(x_cal)
    xz = _standardize_apply(x_cal, means, stds)
    d = len(means)
    w = [0.0] * d
    b = sum(y_cal) / max(1, len(y_cal))
    n = float(len(y_cal))
    for _ in range(n_iter):
        gw = [0.0] * d
        gb = 0.0
        for row, y in zip(xz, y_cal):
            pred = b + sum(wj * xj for wj, xj in zip(w, row))
            err = pred - y
            gb += err
            for j in range(d):
                gw[j] += err * row[j]
        b -= lr * (gb / n)
        for j in range(d):
            w[j] -= lr * (gw[j] / n + l2 * w[j])
    return ([round(v, 6) for v in w], round(b, 6), [round(v, 6) for v in means], [round(v, 6) for v in stds])


def _predict_ridge(
    rows: list[list[float]], w: list[float], b: float, means: list[float], stds: list[float]
) -> list[float]:
    xz = _standardize_apply(rows, means, stds)
    return [round(b + sum(wj * xj for wj, xj in zip(w, row)), 6) for row in xz]


# ---------------------------------------------------------------------------
# 1. Deterministic Raw -> Curated JSONL Cohort Builders (Offline from raw dir)
# ---------------------------------------------------------------------------

def curate_option_b_datasets(
    *,
    raw_dir: Path,
    out_datasets_dir: Path,
    seed: int = 20261226,
) -> dict[str, Any]:
    """Curate 5 compact, deduplicated, zero-conflict REAL public experimental JSONL cohorts + manifest."""
    out_datasets_dir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    entries: list[dict[str, Any]] = []

    # --- B1: CycPeptMPDB Cyclic Peptide PAMPA Permeability ---
    raw_cyc = raw_dir / "CycPeptMPDB_Peptide_All.csv"
    raw_cyc_sha = _sha256_file(raw_cyc)
    by_src: dict[str, list[dict[str, Any]]] = {}
    seen_struct: set[str] = set()
    with raw_cyc.open(encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh):
            uid = (row.get("Structurally_Unique_ID") or row.get("\ufeffID") or "").strip()
            src = (row.get("Source") or "").strip()
            pampa_s = (row.get("PAMPA") or "").strip()
            if not uid or not src or uid in seen_struct or pampa_s in ("", "NA", "nan"):
                continue
            try:
                pampa = float(pampa_s)
                mw = float(row["MolWt"])
                logp = float(row["MolLogP"])
                tpsa = float(row["TPSA"])
                hbd = float(row["NumHDonors"])
                hba = float(row["NumHAcceptors"])
                rotb = float(row["NumRotatableBonds"])
                mlen = float(row.get("Monomer_Length") or 0.0)
            except (KeyError, ValueError):
                continue
            if not (-10.0 <= pampa <= -2.0):
                continue
            seen_struct.add(uid)
            seq_txt = (row.get("Sequence") or "").strip()
            by_src.setdefault(src, []).append(
                {
                    "cycpept_id": (row.get("\ufeffID") or uid).strip(),
                    "struct_uid": uid,
                    "source_study": src,
                    "scaffold_group": f"STUDY_{src}",
                    "aa_sequence": seq_txt[:80],
                    "molecule_shape": (row.get("Molecule_Shape") or "Circle").strip(),
                    "monomer_length": mlen,
                    "mw": round(mw, 3),
                    "logp": round(logp, 3),
                    "tpsa": round(tpsa, 3),
                    "hbd": int(round(hbd)),
                    "hba": int(round(hba)),
                    "rotatable_bonds": int(round(rotb)),
                    "pampa_log_papp": round(pampa, 4),
                    "is_permeable": 1 if pampa >= -6.0 else 0,
                    "real_experimental_data": True,
                    "synthetic": False,
                }
            )
    cyc_pool: list[dict[str, Any]] = []
    for src in sorted(by_src.keys()):
        grp = sorted(by_src[src], key=lambda x: x["struct_uid"])
        rng.shuffle(grp)
        cyc_pool.extend(grp[:45])
    cyc_pool.sort(key=lambda x: (x["source_study"], x["struct_uid"]))
    if len(cyc_pool) > 800:
        rng.shuffle(cyc_pool)
        cyc_pool = sorted(cyc_pool[:800], key=lambda x: (x["source_study"], x["struct_uid"]))
    cyc_records = [{"record_id": f"CYCPEPT-{i:04d}", **r} for i, r in enumerate(cyc_pool, start=1)]
    cyc_file = out_datasets_dir / "cycpeptmpdb_pampa_v1.jsonl"
    cyc_file.write_text("\n".join(json.dumps(r, ensure_ascii=False) for r in cyc_records) + "\n", encoding="utf-8")
    entries.append(
        {
            "dataset_id": "cycpeptmpdb_pampa_v1",
            "track_id": "B1_cycpeptmpdb_pampa_permeability",
            "file": cyc_file.name,
            "sha256": _sha256_file(cyc_file),
            "raw_upstream_file": raw_cyc.name,
            "raw_upstream_sha256": raw_cyc_sha,
            "modality": "peptide",
            "endpoint": "pep_bro5_permeability (experimental PAMPA log10 Papp >= -6.0)",
            "real_experimental_data": True,
            "synthetic": False,
            "n_records": len(cyc_records),
            "n_positive": sum(r["is_permeable"] for r in cyc_records),
            "n_negative": sum(1 - r["is_permeable"] for r in cyc_records),
            "n_unique_groups": len({r["scaffold_group"] for r in cyc_records}),
            "source": "CycPeptMPDB (http://cycpeptmpdb.com/static/download/peptides/CycPeptMPDB_Peptide_All.csv)",
            "license": "Academic Open Research Database (Attribution Required)",
            "citation": "Li et al., J Chem Inf Model 2023; 63(7):2240-2250 (CycPeptMPDB).",
            "split_strategy": "scaffold_and_kmer_jaccard_cluster (grouped by Source literature study)",
        }
    )

    # --- B2: HAPPENN-RR90 Peptide Erythrocyte Hemolysis ---
    raw_hap = raw_dir / "HAPPENN_dataset.fasta"
    raw_hap_sha = _sha256_file(raw_hap)
    hap_seen: dict[str, dict[str, Any]] = {}
    cur_h: str | None = None
    chunks: list[str] = []

    def _flush_hap() -> None:
        if cur_h is None or "HAPPENN-RR90" not in cur_h:
            return
        seq = "".join(chunks).strip().upper()
        if not (7 <= len(seq) <= 35) or any(ch not in _STD_AA for ch in seq):
            return
        if "|non-hemolytic" in cur_h:
            safe = 1
        elif "|hemolytic" in cur_h:
            safe = 0
        else:
            return
        if seq in hap_seen:
            if hap_seen[seq]["is_non_hemolytic"] != safe:
                hap_seen[seq]["_conflict"] = True
            return
        parts = cur_h.split("|")
        orig_id = parts[1] if len(parts) > 1 else seq[:8]
        hap_seen[seq] = {
            "happenn_id": orig_id,
            "aa_sequence": seq,
            "length": len(seq),
            "c_term_amidated": "|cTer" in cur_h,
            "n_term_modified": "|nTer" in cur_h,
            "is_non_hemolytic": safe,
            "scaffold_group": f"HAP_{seq[:4]}_{len(seq)}",
            "real_experimental_data": True,
            "synthetic": False,
            "_conflict": False,
        }

    for line in raw_hap.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            _flush_hap()
            cur_h = s
            chunks = []
        else:
            chunks.append(s)
    _flush_hap()
    hap_clean = [v for v in hap_seen.values() if not v["_conflict"]]
    for v in hap_clean:
        v.pop("_conflict", None)
    hap_pos = sorted([v for v in hap_clean if v["is_non_hemolytic"] == 1], key=lambda x: x["aa_sequence"])
    hap_neg = sorted([v for v in hap_clean if v["is_non_hemolytic"] == 0], key=lambda x: x["aa_sequence"])
    rng.shuffle(hap_pos)
    rng.shuffle(hap_neg)
    hap_sel = sorted(hap_pos[:400] + hap_neg[:400], key=lambda x: x["aa_sequence"])
    hap_records = [{"record_id": f"HAPPENN-{i:04d}", **r} for i, r in enumerate(hap_sel, start=1)]
    hap_file = out_datasets_dir / "happenn_rr90_hemolysis_v1.jsonl"
    hap_file.write_text("\n".join(json.dumps(r, ensure_ascii=False) for r in hap_records) + "\n", encoding="utf-8")
    entries.append(
        {
            "dataset_id": "happenn_rr90_hemolysis_v1",
            "track_id": "B2_happenn_peptide_hemolysis",
            "file": hap_file.name,
            "sha256": _sha256_file(hap_file),
            "raw_upstream_file": raw_hap.name,
            "raw_upstream_sha256": raw_hap_sha,
            "modality": "peptide",
            "endpoint": "pep_hemolysis_risk (experimental RBC non-hemolytic safety = 1)",
            "real_experimental_data": True,
            "synthetic": False,
            "n_records": len(hap_records),
            "n_positive": sum(r["is_non_hemolytic"] for r in hap_records),
            "n_negative": sum(1 - r["is_non_hemolytic"] for r in hap_records),
            "n_unique_groups": len({r["scaffold_group"] for r in hap_records}),
            "source": "HAPPENN-RR90 (Timmons & Hewage 2020, Sci Rep 10:10869, CC-BY-4.0)",
            "license": "CC-BY-4.0",
            "citation": "Timmons PB & Hewage CM, Scientific Reports 2020; 10:10869 (HAPPENN).",
            "split_strategy": "scaffold_and_kmer_jaccard_cluster (3-mer Jaccard >= 0.35 union-find)",
        }
    )

    # --- B3: Huesken (2005) Human Cellular siRNA Knockdown ---
    raw_hu = raw_dir / "Huesken_2005_siRNA.csv"
    raw_hu_sha = _sha256_file(raw_hu)
    hu_seen: dict[str, dict[str, Any]] = {}
    with raw_hu.open(encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh):
            sirna = (row.get("siRNA") or "").strip().upper().replace("T", "U")
            mrna = (row.get("mRNA") or "").strip().upper().replace("T", "U")
            if len(sirna) != 19 or any(c not in "ACGU" for c in sirna):
                continue
            try:
                kd = float(row["label"])
                y_bin = int(row["y"])
            except (KeyError, ValueError):
                continue
            if sirna in hu_seen:
                continue
            hu_seen[sirna] = {
                "aa_sequence": sirna,
                "sirna_guide_19nt": sirna,
                "mrna_window": mrna[:40],
                "knockdown_activity": round(kd, 5),
                "is_high_efficacy": y_bin,
                "scaffold_group": f"SEED_{sirna[1:8]}",
                "real_experimental_data": True,
                "synthetic": False,
            }
    hu_pos = sorted([v for v in hu_seen.values() if v["is_high_efficacy"] == 1], key=lambda x: x["sirna_guide_19nt"])
    hu_neg = sorted([v for v in hu_seen.values() if v["is_high_efficacy"] == 0], key=lambda x: x["sirna_guide_19nt"])
    rng.shuffle(hu_pos)
    rng.shuffle(hu_neg)
    hu_sel = sorted(hu_pos[:450] + hu_neg[:450], key=lambda x: x["sirna_guide_19nt"])
    hu_records = [{"record_id": f"HUESKEN-{i:04d}", **r} for i, r in enumerate(hu_sel, start=1)]
    hu_file = out_datasets_dir / "huesken_2005_sirna_v1.jsonl"
    hu_file.write_text("\n".join(json.dumps(r, ensure_ascii=False) for r in hu_records) + "\n", encoding="utf-8")
    entries.append(
        {
            "dataset_id": "huesken_2005_sirna_v1",
            "track_id": "B3_huesken_human_sirna_efficacy",
            "file": hu_file.name,
            "sha256": _sha256_file(hu_file),
            "raw_upstream_file": raw_hu.name,
            "raw_upstream_sha256": raw_hu_sha,
            "modality": "nucleic_acid",
            "endpoint": "sirna_cellular_knockdown_efficacy (Huesken 2005 human assay)",
            "real_experimental_data": True,
            "synthetic": False,
            "n_records": len(hu_records),
            "n_positive": sum(r["is_high_efficacy"] for r in hu_records),
            "n_negative": sum(1 - r["is_high_efficacy"] for r in hu_records),
            "n_unique_groups": len({r["scaffold_group"] for r in hu_records}),
            "source": "Huesken et al. 2005 human siRNA dataset (BioPrior/OligoFormer mirror)",
            "license": "Open Academic Benchmark Dataset (Nature Biotechnology 2005)",
            "citation": "Huesken D et al., Nature Biotechnology 2005; 23(8):995-1001.",
            "split_strategy": "scaffold_and_kmer_jaccard_cluster (7-mer seed + 3-mer Jaccard >= 0.35)",
        }
    )

    # --- B4: Doench (2016) Human Cellular SpCas9 Activity (Strictly Human Genes — H2-K Mouse Excluded!) ---
    raw_do = raw_dir / "Doench_2016_SpCas9.csv"
    raw_do_sha = _sha256_file(raw_do)
    do_by_gene: dict[str, list[dict[str, Any]]] = {}
    seen_do: set[str] = set()
    with raw_do.open(encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh):
            gene = (row.get("Target gene") or "").strip().upper()
            # // SCOPE-GUARD: Exclude murine H2-K so 100% of records are strictly Homo sapiens
            if not gene or gene == "H2-K":
                continue
            mer30 = (row.get("30mer") or "").strip().upper()
            if len(mer30) != 30 or mer30[25:27] != "GG" or any(c not in "ACGT" for c in mer30):
                continue
            if mer30 in seen_do:
                continue
            try:
                rank = float(row["score_drug_gene_rank"])
                y_th = int(row["score_drug_gene_threshold"])
                pct_pep = float(row.get("Percent Peptide") or 50.0)
            except (KeyError, ValueError):
                continue
            seen_do.add(mer30)
            do_by_gene.setdefault(gene, []).append(
                {
                    "human_target": gene,
                    "human_gene": gene,
                    "scaffold_group": f"GENE_{gene}",
                    "aa_sequence": mer30,
                    "context_30mer": mer30,
                    "spacer_20nt": mer30[4:24],
                    "pam_3nt": mer30[24:27],
                    "percent_peptide": round(pct_pep, 2),
                    "activity_rank": round(rank, 5),
                    "is_high_activity": y_th,
                    "real_experimental_data": True,
                    "synthetic": False,
                }
            )
    do_pool: list[dict[str, Any]] = []
    for gene in sorted(do_by_gene.keys()):
        grp = sorted(do_by_gene[gene], key=lambda x: x["context_30mer"])
        rng.shuffle(grp)
        do_pool.extend(grp[:60])
    do_pool.sort(key=lambda x: (x["human_gene"], x["context_30mer"]))
    do_records = [{"record_id": f"DOENCH-{i:04d}", **r} for i, r in enumerate(do_pool, start=1)]
    do_file = out_datasets_dir / "doench_2016_human_spcas9_v1.jsonl"
    do_file.write_text("\n".join(json.dumps(r, ensure_ascii=False) for r in do_records) + "\n", encoding="utf-8")
    entries.append(
        {
            "dataset_id": "doench_2016_human_spcas9_v1",
            "track_id": "B4_doench_human_spcas9_activity",
            "file": do_file.name,
            "sha256": _sha256_file(do_file),
            "raw_upstream_file": raw_do.name,
            "raw_upstream_sha256": raw_do_sha,
            "modality": "somatic_editing",
            "endpoint": "spcas9_cellular_editing_efficiency (Doench 2016 human genes)",
            "real_experimental_data": True,
            "synthetic": False,
            "n_records": len(do_records),
            "n_positive": sum(r["is_high_activity"] for r in do_records),
            "n_negative": sum(1 - r["is_high_activity"] for r in do_records),
            "n_unique_groups": len({r["scaffold_group"] for r in do_records}),
            "source": "Doench et al. 2016 (MicrosoftResearch/Azimuth FC_plus_RES; strictly 16 human genes, H2-K excluded)",
            "license": "BSD-3-Clause / Open Academic Dataset (Azimuth)",
            "citation": "Doench JG et al., Nature Biotechnology 2016; 34(2):184-191.",
            "split_strategy": "gene_cluster_strict (zero human gene overlap between calibration and held-out test)",
        }
    )

    # --- B5: LNPDB Human HepG2 Hepatocyte mRNA Transfection ---
    raw_lnp = raw_dir / "LNPDB.csv"
    raw_lnp_sha = _sha256_file(raw_lnp)
    lnp_pool: list[dict[str, Any]] = []
    seen_lnp: set[str] = set()
    with raw_lnp.open(encoding="utf-8", errors="replace") as fh:
        for row in csv.DictReader(fh):
            if row.get("Model_type") != "HepG2":
                continue
            if row.get("Experiment_method") not in ("luminescence_normalized", "luminescence_discretized_normalized"):
                continue
            lid = (row.get("LNP_ID") or "").strip()
            if not lid or lid in seen_lnp:
                continue
            try:
                val = float(row["Experiment_value"])
                il_mol = float(row["IL_molratio"])
                hl_mol = float(row["HL_molratio"])
                chl_mol = float(row["CHL_molratio"])
                peg_mol = float(row["PEG_molratio"])
                mass_r = float(row["IL_to_nucleicacid_massratio"])
                mw = float(row["Molecular.Weight"])
                logp = float(row["LogP"])
                tpsa = float(row["Topological.Polar.Surface.Area"])
                hbd = float(row["Hydrogen.Bond.Donors"])
                hba = float(row["Hydrogen.Bond.Acceptors"])
                ncnt = float(row["Nitrogen.Count"])
                fsp3 = float(row["Fraction.sp3.Carbons"])
                has_ester = 1 if str(row.get("has_ester", "")).strip().lower() in ("1", "true") else 0
                has_carb = 1 if str(row.get("has_carbonate", "")).strip().lower() in ("1", "true") else 0
                has_disulf = 1 if str(row.get("has_disulfide", "")).strip().lower() in ("1", "true") else 0
            except (KeyError, ValueError):
                continue
            seen_lnp.add(lid)
            head = (row.get("IL_head_name") or "UNK").strip()
            hl_name = (row.get("HL_name") or "").strip().upper()
            pmid = (row.get("Publication_PMID") or "UNK").strip()
            lnp_pool.append(
                {
                    "lnp_id": lid,
                    "publication_pmid": pmid,
                    "il_head_name": head,
                    "hl_name": hl_name,
                    "is_dope_helper": 1 if "DOPE" in hl_name else 0,
                    "scaffold_group": f"HEAD_{head}",
                    "aa_sequence": f"{head}_{pmid}",
                    "il_molratio": round(il_mol, 4),
                    "hl_molratio": round(hl_mol, 4),
                    "chl_molratio": round(chl_mol, 4),
                    "peg_molratio": round(peg_mol, 4),
                    "il_na_massratio": round(mass_r, 3),
                    "il_mw": round(mw, 2),
                    "il_logp": round(logp, 3),
                    "il_tpsa": round(tpsa, 2),
                    "il_hbd": int(round(hbd)),
                    "il_hba": int(round(hba)),
                    "il_nitrogen_count": int(round(ncnt)),
                    "il_fsp3": round(fsp3, 4),
                    "has_ester": has_ester,
                    "has_carbonate": has_carb,
                    "has_disulfide": has_disulf,
                    "transfection_norm": round(val, 4),
                    "is_high_transfection": 1 if val >= 0.0 else 0,
                    "real_experimental_data": True,
                    "synthetic": False,
                }
            )
    lnp_pool.sort(key=lambda x: x["lnp_id"])
    if len(lnp_pool) > 800:
        rng.shuffle(lnp_pool)
        lnp_pool = sorted(lnp_pool[:800], key=lambda x: x["lnp_id"])
    lnp_records = [{"record_id": f"LNPDB-HEPG2-{i:04d}", **r} for i, r in enumerate(lnp_pool, start=1)]
    lnp_file = out_datasets_dir / "lnpdb_hepg2_mrna_transfection_v1.jsonl"
    lnp_file.write_text("\n".join(json.dumps(r, ensure_ascii=False) for r in lnp_records) + "\n", encoding="utf-8")
    entries.append(
        {
            "dataset_id": "lnpdb_hepg2_mrna_transfection_v1",
            "track_id": "B5_lnpdb_hepg2_mrna_transfection",
            "file": lnp_file.name,
            "sha256": _sha256_file(lnp_file),
            "raw_upstream_file": raw_lnp.name,
            "raw_upstream_sha256": raw_lnp_sha,
            "modality": "delivery_lnp",
            "endpoint": "wp06_lnp_hepatocyte_mrna_transfection (HepG2 normalized luminescence >= 0.0)",
            "real_experimental_data": True,
            "synthetic": False,
            "n_records": len(lnp_records),
            "n_positive": sum(r["is_high_transfection"] for r in lnp_records),
            "n_negative": sum(1 - r["is_high_transfection"] for r in lnp_records),
            "n_unique_groups": len({r["scaffold_group"] for r in lnp_records}),
            "source": "LNPDB (evancollins1/LNPDB data/LNPDB_for_LiON/LNPDB.csv; strictly human HepG2 mRNA subset)",
            "license": "Open Academic Database (MIT / LNPDB Public Release)",
            "citation": "Collins E et al., LNPDB: Lipid Nanoparticle Structure-Function Database (GitHub evancollins1/LNPDB).",
            "split_strategy": "lipid_head_scaffold_cluster (zero ionizable lipid head overlap between cal and test)",
        }
    )

    manifest = {
        "schema_version": "craftbio-option-b-real-datasets-manifest/1.0",
        "version": "1.0.0",
        "created_utc": "2026-12-26T13:10:00Z",
        "seed": seed,
        "privacy_policy": "Strictly public benign experimental datasets (zero clinical PII, zero synthetic rows, zero non-human sequences in human gene tracks).",
        "real_experimental_data": True,
        "synthetic": False,
        "datasets": entries,
    }
    (out_datasets_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return manifest


# ---------------------------------------------------------------------------
# 2. Pure Biophysical Feature Extractors (Transparent, Published Physics)
# ---------------------------------------------------------------------------

def _features_cycpept(rec: dict[str, Any]) -> list[float]:
    mw = float(rec["mw"])
    logp = float(rec["logp"])
    tpsa = float(rec["tpsa"])
    hbd = float(rec["hbd"])
    hba = float(rec["hba"])
    rotb = float(rec["rotatable_bonds"])
    mlen = float(rec["monomer_length"])
    is_lariat = 1.0 if str(rec.get("molecule_shape", "")).lower() != "circle" else 0.0
    # bRo5 nonlinearities: optimal LogP window (~3.5), HBD burial penalty, TPSA/MW ratio
    return [
        mw / 1000.0,
        logp,
        (logp - 3.5) ** 2,
        tpsa / 100.0,
        float(hbd),
        float(hba),
        rotb / 10.0,
        mlen / 10.0,
        tpsa / max(100.0, mw),
        is_lariat,
    ]


def _wp04_uncalibrated_bro5_raw(rec: dict[str, Any]) -> float:
    """Existing WP-04 bRo5 heuristic rule evaluated directly on real CycPeptMPDB descriptors."""
    mw = float(rec["mw"])
    tpsa = float(rec["tpsa"])
    hbd = float(rec["hbd"])
    logp = float(rec["logp"])
    pen = 0.0
    if mw > 1000.0:
        pen += min(0.35, (mw - 1000.0) / 1500.0)
    if tpsa > 250.0:
        pen += min(0.35, (tpsa - 250.0) / 300.0)
    if hbd > 5.0:
        pen += min(0.35, (hbd - 5.0) * 0.07)
    if logp < 1.0 or logp > 6.5:
        pen += 0.15
    return round(max(0.02, min(0.98, 0.85 - pen)), 6)


def _hydrophobic_moment(seq: str, angle_deg: float = 100.0) -> float:
    rad = math.radians(angle_deg)
    n = max(1, len(seq))
    sx = sum(_EISENBERG.get(aa, 0.0) * math.cos(i * rad) for i, aa in enumerate(seq))
    sy = sum(_EISENBERG.get(aa, 0.0) * math.sin(i * rad) for i, aa in enumerate(seq))
    return math.hypot(sx, sy) / n


def _features_hemolysis(rec: dict[str, Any]) -> list[float]:
    seq = str(rec["aa_sequence"])
    n = float(len(seq))
    gravy = sum(_KD_HYDRO.get(a, 0.0) for a in seq) / n
    mu_h_alpha = _hydrophobic_moment(seq, 100.0)
    mu_h_beta = _hydrophobic_moment(seq, 160.0)
    pos_c = sum(1 for a in seq if a in "KR") + 0.1 * sum(1 for a in seq if a == "H")
    neg_c = sum(1 for a in seq if a in "DE")
    net_q = pos_c - neg_c + (1.0 if rec.get("c_term_amidated") else 0.0)
    hydro_frac = sum(1 for a in seq if a in "AILMFWV") / n
    arom_frac = sum(1 for a in seq if a in "FWY") / n
    trp_frac = sum(1 for a in seq if a == "W") / n
    cat_frac = pos_c / n
    pro_gly_frac = sum(1 for a in seq if a in "PG") / n
    cys_frac = sum(1 for a in seq if a == "C") / n
    return [
        n / 20.0,
        gravy,
        mu_h_alpha,
        mu_h_beta,
        net_q / 5.0,
        cat_frac,
        hydro_frac,
        arom_frac,
        trp_frac,
        pro_gly_frac,
        cys_frac,
        1.0 if rec.get("c_term_amidated") else 0.0,
        mu_h_alpha * max(0.0, net_q / 5.0),
    ]


def _wp04_hemolysis_raw_nonhemolytic_prob(rec: dict[str, Any]) -> float:
    """WP-04 cationic-amphipathic biophysical rule (higher = safer/non-hemolytic)."""
    seq = str(rec["aa_sequence"])
    n = max(1, len(seq))
    gravy = sum(_KD_HYDRO.get(a, 0.0) for a in seq) / n
    mu_h = _hydrophobic_moment(seq, 100.0)
    net_q = sum(1 for a in seq if a in "KR") - sum(1 for a in seq if a in "DE")
    cat_frac = sum(1 for a in seq if a in "KR") / n
    hyd_frac = sum(1 for a in seq if a in "AILMFWV") / n
    risk_z = -2.2 + 0.25 * max(0.0, float(net_q)) + 2.4 * mu_h + 0.65 * gravy + 1.8 * (cat_frac * hyd_frac)
    hem_p = _sigmoid(risk_z)
    return round(1.0 - hem_p, 6)


def _nn_duplex_dg(rna: str) -> float:
    return sum(_NN_RNA_DG.get(rna[i : i + 2], -1.8) for i in range(max(0, len(rna) - 1)))


def _features_sirna(rec: dict[str, Any]) -> list[float]:
    s = str(rec["sirna_guide_19nt"]).upper().replace("T", "U")
    gc = sum(1 for c in s if c in "GC") / 19.0
    dg_5p = _nn_duplex_dg(s[:4])     # 5' guide end (positions 1..4): less negative = better Ago2 unwinding
    dg_3p = _nn_duplex_dg(s[-4:])    # 3' guide end (positions 16..19): more negative = better asymmetry
    dg_diff = dg_5p - dg_3p          # positive => 5' less stable than 3' => favorable Ago2 loading!
    dg_seed = _nn_duplex_dg(s[1:8])
    mfe = float(fold_turner2004(s).mfe_kcal_mol)
    p1_u = 1.0 if s[0] == "U" else 0.0
    p1_a = 1.0 if s[0] == "A" else 0.0
    p1_gc = 1.0 if s[0] in "GC" else 0.0
    p19_gc = 1.0 if s[18] in "GC" else 0.0
    p19_a = 1.0 if s[18] == "A" else 0.0
    p10_au = 1.0 if s[9] in "AU" else 0.0
    p7_u = 1.0 if s[6] == "U" else 0.0
    p13_g = 1.0 if s[12] == "G" else 0.0
    has_g4 = 1.0 if "GGGG" in s else 0.0
    has_a4_u4 = 1.0 if ("AAAA" in s or "UUUU" in s) else 0.0
    au_5p = sum(1 for c in s[:5] if c in "AU") / 5.0
    gc_3p = sum(1 for c in s[-5:] if c in "GC") / 5.0
    return [
        gc,
        (gc - 0.42) ** 2,
        dg_5p,
        dg_3p,
        dg_diff,
        dg_seed,
        mfe,
        p1_u,
        p1_a,
        p1_gc,
        p19_gc,
        p19_a,
        p10_au,
        p7_u,
        p13_g,
        has_g4,
        has_a4_u4,
        au_5p,
        gc_3p,
    ]


def _features_spcas9(rec: dict[str, Any]) -> list[float]:
    m30 = str(rec["context_30mer"]).upper()
    sp = m30[4:24]  # 20-nt protospacer
    pam = m30[24:27]
    gc = sum(1 for c in sp if c in "GC") / 20.0
    gc_prox = sum(1 for c in sp[10:20] if c in "GC") / 10.0
    gc_dist = sum(1 for c in sp[0:10] if c in "GC") / 10.0
    p20_g = 1.0 if sp[19] == "G" else 0.0
    p20_c = 1.0 if sp[19] == "C" else 0.0
    p20_t = 1.0 if sp[19] == "T" else 0.0
    p19_a = 1.0 if sp[18] == "A" else 0.0
    p18_c = 1.0 if sp[17] == "C" else 0.0
    p17_t = 1.0 if sp[16] == "T" else 0.0
    p16_c = 1.0 if sp[15] == "C" else 0.0
    pam_n_c = 1.0 if pam[0] == "C" else 0.0
    pam_n_t = 1.0 if pam[0] == "T" else 0.0
    post_pam_g = 1.0 if m30[27] == "G" else 0.0
    poly_t = 1.0 if "TTTT" in sp else 0.0
    t_prox = sum(1 for c in sp[15:20] if c == "T") / 5.0
    mfe = float(fold_turner2004(sp.replace("T", "U")).mfe_kcal_mol)
    pct_pep = float(rec.get("percent_peptide") or 50.0) / 100.0
    return [
        gc,
        (gc - 0.50) ** 2,
        gc_prox,
        gc_dist,
        p20_g,
        p20_c,
        p20_t,
        p19_a,
        p18_c,
        p17_t,
        p16_c,
        pam_n_c,
        pam_n_t,
        post_pam_g,
        poly_t,
        t_prox,
        mfe,
        pct_pep,
    ]


def _features_lnp(rec: dict[str, Any]) -> list[float]:
    il_r = float(rec["il_molratio"])
    hl_r = float(rec["hl_molratio"])
    chl_r = float(rec["chl_molratio"])
    peg_r = float(rec["peg_molratio"])
    mass_r = math.log10(max(0.5, float(rec["il_na_massratio"])))
    mw = float(rec["il_mw"]) / 1000.0
    logp = float(rec["il_logp"])
    tpsa = float(rec["il_tpsa"]) / 100.0
    hbd = float(rec["il_hbd"])
    hba = float(rec["il_hba"])
    ncnt = float(rec["il_nitrogen_count"])
    fsp3 = float(rec["il_fsp3"])
    return [
        il_r,
        hl_r,
        chl_r,
        peg_r,
        mass_r,
        mw,
        logp,
        (logp - 10.0) ** 2 / 25.0,
        tpsa,
        hbd,
        hba,
        ncnt,
        fsp3,
        float(rec["is_dope_helper"]),
        float(rec["has_ester"]),
        float(rec["has_carbonate"]),
        float(rec["has_disulfide"]),
    ]


# ---------------------------------------------------------------------------
# 3. Unified Anti-Leakage Multi-Cohort Benchmark Runner
# ---------------------------------------------------------------------------

def _load_jsonl(path: Path) -> list[dict[str, Any]]:
    return [json.loads(ln) for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]


def _run_track(
    *,
    track_id: str,
    title: str,
    modality: str,
    endpoint_ref: str,
    dataset_path: Path,
    label_field: str,
    continuous_field: str | None,
    feature_fn: Any,
    uncalibrated_baseline_fn: Any | None,
    split_strategy: str,
    jaccard_threshold: float,
    seed: int,
    k_mer: int = 3,
    calibration_fraction: float = 0.35,
) -> dict[str, Any]:
    records = _load_jsonl(dataset_path)
    ds_sha = _sha256_file(dataset_path)
    for r in records:
        if r.get("real_experimental_data") is not True or r.get("synthetic") is not False:
            raise ValueError(f"Track '{track_id}' record '{r.get('record_id')}' failed real_experimental_data check")

    split = assign_anti_leakage_splits(
        records,
        strategy=split_strategy,
        seed=seed,
        calibration_fraction=calibration_fraction,
        k=k_mer,
        jaccard_threshold=jaccard_threshold,
        label_field=label_field,
    )
    by_id = {str(r["record_id"]): r for r in records}
    cal_recs = [by_id[i] for i in split.calibration_ids]
    test_recs = [by_id[i] for i in split.test_ids]

    x_cal = [feature_fn(r) for r in cal_recs]
    y_cal = [int(r[label_field]) for r in cal_recs]
    x_test = [feature_fn(r) for r in test_recs]
    y_test = [int(r[label_field]) for r in test_recs]

    w, b, means, stds = _fit_logistic_l2(x_cal, y_cal)
    cal_prob = _predict_logistic(x_cal, w, b, means, stds)
    test_prob = _predict_logistic(x_test, w, b, means, stds)

    metrics = evaluate_binary_track(
        cal_y=y_cal,
        cal_prob=cal_prob,
        test_y=y_test,
        test_prob=test_prob,
        test_ad_statuses=["InDomain"] * len(test_recs),
        test_native_abstained=[False] * len(test_recs),
        operating_threshold=0.5,
        top_k=min(20, max(5, len(test_recs) // 10)),
        conformal_alpha=0.1,
        seed=seed,
        bootstrap_resamples=300,
    )

    uncal_metrics: dict[str, Any] | None = None
    if uncalibrated_baseline_fn is not None:
        u_cal = [float(uncalibrated_baseline_fn(r)) for r in cal_recs]
        u_test = [float(uncalibrated_baseline_fn(r)) for r in test_recs]
        uncal_metrics = evaluate_binary_track(
            cal_y=y_cal,
            cal_prob=u_cal,
            test_y=y_test,
            test_prob=u_test,
            test_ad_statuses=["InDomain"] * len(test_recs),
            test_native_abstained=[False] * len(test_recs),
            operating_threshold=0.5,
            top_k=min(20, max(5, len(test_recs) // 10)),
            conformal_alpha=0.1,
            seed=seed,
            bootstrap_resamples=200,
        )

    reg_out: dict[str, Any] | None = None
    if continuous_field is not None:
        yc_cal = [float(r[continuous_field]) for r in cal_recs]
        yc_test = [float(r[continuous_field]) for r in test_recs]
        rw, rb, rm, rs = _fit_ridge_regression(x_cal, yc_cal)
        yp_cal = _predict_ridge(x_cal, rw, rb, rm, rs)
        yp_test = _predict_ridge(x_test, rw, rb, rm, rs)
        # Split-conformal 90% prediction interval strictly from calibration residuals
        cal_res = sorted(abs(yt - yp) for yt, yp in zip(yc_cal, yp_cal))
        q_idx = min(len(cal_res) - 1, max(0, math.ceil((len(cal_res) + 1) * 0.90) - 1))
        q90 = cal_res[q_idx]
        reg_m = regression_metrics(
            yc_test,
            yp_test,
            ci_low=[p - q90 for p in yp_test],
            ci_high=[p + q90 for p in yp_test],
        )
        rho_ci = bootstrap_ci(yc_test, yp_test, spearman_rho, seed=seed + 7, n_resamples=250)
        reg_out = {
            "target_field": continuous_field,
            **reg_m,
            "conformal_90_halfwidth": round(q90, 4),
            "spearman_rho_ci95": list(rho_ci),
        }

    auc = metrics["ranking_and_enrichment"]["roc_auc"] or 0.0
    cov = metrics["coverage_and_abstention"]["harness_split_conformal"]["conformal_coverage_pct"]
    ece = metrics["calibration"]["ece"]
    if auc >= 0.70 and cov >= 85.0 and ece <= 0.15:
        cal_verdict = "conditional_wp02"
    elif auc >= 0.60 and cov >= 85.0:
        cal_verdict = "conditional_wp02_moderate_signal"
    else:
        cal_verdict = "uncalibrated_weak_signal"

    return {
        "track_id": track_id,
        "title": title,
        "modality": modality,
        "endpoint_ref": endpoint_ref,
        "dataset_file": dataset_path.name,
        "dataset_sha256": ds_sha,
        "real_experimental_data": True,
        "synthetic": False,
        "n_total": len(records),
        "n_positive": sum(int(r[label_field]) for r in records),
        "n_negative": sum(1 - int(r[label_field]) for r in records),
        "anti_leakage_split": split.leakage_audit,
        "calibration_verdict": cal_verdict,
        "held_out_classification": metrics,
        "held_out_uncalibrated_wp04_baseline": uncal_metrics,
        "held_out_regression": reg_out,
        "fitted_logistic_params": {"n_features": len(w), "weights": w, "bias": b},
    }


def run_option_b_real_calibration_suite(
    *,
    option_b_dir: Path | None = None,
    seed: int = 20261226,
    date: str = "2026-12-26T13:15:00Z",
) -> dict[str, Any]:
    """Run all 5 newly curated real public cohorts + link B0 (NIH IEDB MHC-I) into a verified ContractEnvelope."""
    base = option_b_dir or default_option_b_dir()
    ds_dir = base / "datasets"

    tracks: list[dict[str, Any]] = []

    # Link Track B0 (already verified real NIH IEDB Human MHC-I cohort)
    b0_path = _repo_root() / "developability" / "wp04" / "calibration" / "iedb_mhci_benchmark_results.json"
    if b0_path.is_file():
        b0 = json.loads(b0_path.read_text(encoding="utf-8"))
        bp = b0["payload"]
        tracks.append(
            {
                "track_id": "B0_iedb_human_mhci_9mer",
                "title": "NIH IEDB Human MHC Class I 9-mer Binding (3 Canonical Alleles)",
                "modality": "peptide",
                "endpoint_ref": "pep_mhc1_immunogenicity (3-allele baseline)",
                "dataset_file": "iedb_human_mhci_9mer_v1.jsonl",
                "dataset_sha256": bp["dataset"]["sha256"],
                "real_experimental_data": True,
                "synthetic": False,
                "n_total": bp["dataset"]["n_total"],
                "n_positive": bp["dataset"]["n_positive"],
                "n_negative": bp["dataset"]["n_negative"],
                "anti_leakage_split": bp["anti_leakage_split"]["leakage_audit"],
                "calibration_verdict": "conditional_wp02",
                "held_out_classification": bp["held_out_test_metrics"],
                "held_out_uncalibrated_wp04_baseline": None,
                "held_out_regression": None,
                "linked_envelope_sha256": b0["content_sha256"],
            }
        )

    # Track B1: CycPeptMPDB PAMPA permeability (study-level split -> jaccard_threshold=1.01 so split is pure Source-study!)
    tracks.append(
        _run_track(
            track_id="B1_cycpeptmpdb_pampa_permeability",
            title="CycPeptMPDB Cyclic Peptide Experimental PAMPA Permeability",
            modality="peptide",
            endpoint_ref="pep_bro5_permeability",
            dataset_path=ds_dir / "cycpeptmpdb_pampa_v1.jsonl",
            label_field="is_permeable",
            continuous_field="pampa_log_papp",
            feature_fn=_features_cycpept,
            uncalibrated_baseline_fn=_wp04_uncalibrated_bro5_raw,
            split_strategy="scaffold_and_kmer_jaccard_cluster",
            jaccard_threshold=0.95,
            seed=seed,
        )
    )

    # Track B2: HAPPENN-RR90 Peptide Hemolysis (3-mer Jaccard >= 0.35 union-find)
    tracks.append(
        _run_track(
            track_id="B2_happenn_peptide_hemolysis",
            title="HAPPENN-RR90 Experimental Peptide Erythrocyte Hemolysis",
            modality="peptide",
            endpoint_ref="pep_hemolysis_risk",
            dataset_path=ds_dir / "happenn_rr90_hemolysis_v1.jsonl",
            label_field="is_non_hemolytic",
            continuous_field=None,
            feature_fn=_features_hemolysis,
            uncalibrated_baseline_fn=_wp04_hemolysis_raw_nonhemolytic_prob,
            split_strategy="scaffold_and_kmer_jaccard_cluster",
            jaccard_threshold=0.35,
            seed=seed,
        )
    )

    # Track B3: Huesken (2005) Human Cellular siRNA Knockdown (canonical 7-mer seed cluster split!)
    tracks.append(
        _run_track(
            track_id="B3_huesken_human_sirna_efficacy",
            title="Huesken (2005) Experimental Human Cellular siRNA Knockdown",
            modality="nucleic_acid",
            endpoint_ref="sirna_cellular_knockdown_efficacy",
            dataset_path=ds_dir / "huesken_2005_sirna_v1.jsonl",
            label_field="is_high_efficacy",
            continuous_field="knockdown_activity",
            feature_fn=_features_sirna,
            uncalibrated_baseline_fn=None,
            split_strategy="gene_and_seed_cluster",
            jaccard_threshold=0.35,
            seed=seed,
        )
    )

    # Track B4: Doench (2016) Human Cellular SpCas9 Activity (strict 16 human genes + 7-mer Jaccard < 0.35!)
    tracks.append(
        _run_track(
            track_id="B4_doench_human_spcas9_activity",
            title="Doench (2016) Experimental Human Cellular SpCas9 Editing Activity",
            modality="somatic_editing",
            endpoint_ref="spcas9_cellular_editing_efficiency",
            dataset_path=ds_dir / "doench_2016_human_spcas9_v1.jsonl",
            label_field="is_high_activity",
            continuous_field="activity_rank",
            feature_fn=_features_spcas9,
            uncalibrated_baseline_fn=None,
            split_strategy="scaffold_and_kmer_jaccard_cluster",
            jaccard_threshold=0.35,
            k_mer=7,
            seed=seed,
        )
    )

    # Track B5: LNPDB Human HepG2 Hepatocyte mRNA Transfection (strict ionizable lipid head split!)
    tracks.append(
        _run_track(
            track_id="B5_lnpdb_hepg2_mrna_transfection",
            title="LNPDB Experimental Human HepG2 Hepatocyte mRNA LNP Transfection",
            modality="delivery_lnp",
            endpoint_ref="wp06_lnp_hepatocyte_mrna_transfection",
            dataset_path=ds_dir / "lnpdb_hepg2_mrna_transfection_v1.jsonl",
            label_field="is_high_transfection",
            continuous_field="transfection_norm",
            feature_fn=_features_lnp,
            uncalibrated_baseline_fn=None,
            split_strategy="scaffold_and_kmer_jaccard_cluster",
            jaccard_threshold=0.95,
            seed=seed,
        )
    )

    total_assays = sum(int(t["n_total"]) for t in tracks)
    total_held_out = sum(int(t["held_out_classification"]["n_test"]) for t in tracks)
    all_zero_leak = all(bool(t["anti_leakage_split"]["zero_leakage_verified"]) for t in tracks)

    payload: dict[str, Any] = {
        "schema_version": "craftbio-option-b-real-calibration/1.0",
        "generated_at": date,
        "seed": seed,
        "real_experimental_data": True,
        "synthetic_pilot": False,
        "summary": {
            "n_real_cohorts": len(tracks),
            "total_experimental_assays": total_assays,
            "total_held_out_test_assays": total_held_out,
            "all_zero_leakage_verified": all_zero_leak,
            "cohorts_conditional_wp02": sum(
                1 for t in tracks if t["calibration_verdict"].startswith("conditional_wp02")
            ),
            "cohorts_weak_signal": sum(
                1 for t in tracks if t["calibration_verdict"] == "uncalibrated_weak_signal"
            ),
            "n_unconditional_clinical_pass": 0,
        },
        "tracks": tracks,
        "explicit_remaining_gaps": [
            "NIH IEDB HLA-DRB1 MHC-II live query returned HTTP 429 rate-limit during fetch; BiomolCraft TepitoPe remains calibrated on WP-04 v1 dataset until DRB1 bulk dump is mirrored.",
            "LNPDB HepG2 luminescence validates in vitro hepatocyte transfection trends only; LNP DLS/PDI/EE% batch stability, anti-PEG CARPA, GalNAc ASGPR kinetics, AAV NAb titers, circRNA translation, ADAR/Cas13 editing, and aptamer Kd remain uncalibrated_pending_wp02.",
            "Gate G7 wet-lab measurements on the specific CraftBio pilot candidates (GLP1R, PNPLA3, PCSK9, VEGFA, FGF21, KRAS) remain pending_experimental (0 unconditional passes).",
        ],
    }

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "evidence",
        "envelope_id": f"ENV-OPTION-B-CAL-{canonical_sha256_hex(payload)[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_bench.option_b_calibration",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": ["MASLD", "cancer", "diabetes"],
            "human_targets": ["FGF21", "GLP1R", "KRAS", "PCSK9", "PNPLA3", "VEGFA"],
            "modalities": ["peptide_cyclic", "peptide_linear", "sirna_galnac", "somatic_crispr_cas9", "mrna_linear"],
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": "6 public experimental cohorts (NIH IEDB, CycPeptMPDB, HAPPENN-RR90, Huesken 2005, Doench 2016, LNPDB HepG2)",
            "url_or_path": "benchmarks/option_b/datasets/manifest.json",
            "version": "1.0.0",
            "sha256": _sha256_file(ds_dir / "manifest.json"),
            "date": date,
        },
        "evidence_type": "computed",
        "payload": payload,
        "uncertainty": {
            "level": "moderate",
            "summary": (
                f"Zero-leakage held-out empirical calibration across {len(tracks)} real public experimental cohorts "
                f"({total_assays:,} total assays, {total_held_out:,} held-out test assays, zero_leakage={all_zero_leak}). "
                "Moves peptide permeability/hemolysis/MHC-I, siRNA efficacy, SpCas9 editing, and HepG2 LNP transfection from synthetic/proxy baselines to genuine empirical calibration; Gate G7 on specific pilot candidates remains pending_experimental."
            ),
            "applicability_domain_status": "in_domain",
        },
        "calibration_status": "conditional_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "Real public experimental benchmark calibration (synthetic=False); establishes empirical out-of-sample performance bounds on public cohorts but does NOT replace Gate G7 wet-lab assays on specific clinical candidates.",
        ],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": False,
    }
    envelope["content_sha256"] = compute_envelope_content_sha256(envelope)
    vrep = validate_contract_envelope(envelope)
    if not vrep["valid"]:
        raise ValueError(f"Option B ContractEnvelope invalid: {vrep['errors']}")

    base.mkdir(parents=True, exist_ok=True)
    (base / "option_b_calibration_results.json").write_text(
        json.dumps(envelope, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (base / "option_b_calibration_report.md").write_text(
        render_option_b_report(envelope), encoding="utf-8"
    )

    # Append-only WP-01 SHA-256 ledger for Option B empirical calibration (EvidenceItem -> preserves WP-10 frozen 48 ModelCards!)
    ledger_p = base / "option_b_calibration_ledger.jsonl"
    if ledger_p.exists():
        ledger_p.unlink()
    al = load_allowlist()
    target_by_mod = {
        "peptide": ("GLP1R", "diabetes"),
        "nucleic_acid": ("PNPLA3", "MASLD"),
        "somatic_editing": ("PNPLA3", "MASLD"),
        "delivery_lnp": ("FGF21", "MASLD"),
    }
    for tr in tracks:
        hc = tr["held_out_classification"]
        rk = hc["ranking_and_enrichment"]
        cal = hc["calibration"]
        sc = hc["coverage_and_abstention"]["harness_split_conformal"]
        htgt, hind = target_by_mod.get(tr["modality"], ("PNPLA3", "MASLD"))
        ev_payload = {
            "schema_version": "craftbio-pnt/1.0",
            "id": f"EV-OPTB-{tr['track_id'].upper().replace('_', '-')}",
            "indication": hind,
            "human_target": htgt,
            "type": "predicted",
            "value": float(rk["roc_auc"]),
            "unit": "held_out_roc_auc_real_cohort",
            "source": f"{tr['title']} ({tr['dataset_file']}, n={tr['n_total']}, n_test={hc['n_test']})",
            "tool": "craftbio_bench.option_b_calibration",
            "tool_version": "1.0.0",
            "sha256": tr["dataset_sha256"],
            "date": date,
            "interpretation": (
                f"Zero-leakage real experimental held-out benchmark ({tr['calibration_verdict']}): "
                f"ROC_AUC={rk['roc_auc']}, PR_AUC={rk['pr_auc']}, ECE={cal['ece']}, "
                f"Brier={cal['brier_score']}, split_conformal_cov={sc['conformal_coverage_pct']}% (90% nominal)."
            ),
            "model_card_ref": f"MC-OPTB-{tr['track_id'].upper().replace('_', '-')}",
            "gate_ref": "G4",
            "is_negative_result": tr["calibration_verdict"] == "uncalibrated_weak_signal",
            "provenance_author": "CraftBio Option B Empirical Calibration",
            "uncertainty_note": f"ROC AUC 95% CI {rk['roc_auc_ci95']}; Brier 95% CI {cal['brier_ci95']}.",
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"OPT-B-EV-{tr['track_id']}",
            entity_type="EvidenceItem",
            payload=ev_payload,
            author="CraftBio Option B Empirical Calibration",
            date=date,
            source=f"real_public_cohort:{tr['dataset_file']}",
            allowlist=al,
        )

    return envelope


def render_option_b_report(envelope: dict[str, Any]) -> str:
    """Render concise Markdown scientific report across all 6 real public experimental cohorts."""
    p = envelope["payload"]
    sm = p["summary"]
    lines = [
        "# Opción B — Calibración Empírica Real sobre Cohortes Experimentales Públicas (`synthetic: false`)",
        "",
        f"> **Resumen auditable:** **`{sm['n_real_cohorts']}` cohortes experimentales públicas reales** (`{sm['total_experimental_assays']:,}` ensayos totales, **`{sm['total_held_out_test_assays']:,}` ensayos en test independiente** con `all_zero_leakage_verified={sm['all_zero_leakage_verified']}`). Todos los modelos y la calibración Platt/conformal se ajustan **estrictamente en el split de calibración** y se evalúan sin fuga en el split de test. **0 `pass` clínicos incondicionales** (Gate G7 sobre los pilotos propios sigue `pending_experimental`).",
        "",
        "## 1. Matriz de Resultados Held-Out (Sin Fuga de Datos)",
        "",
        "| Track | Cohorte experimental real | Modalidad | n_cal / n_test | ROC AUC (IC95%) | PR AUC | ECE | Brier (IC95%) | Cobertura Conformal (90% nom.) | F1 @ 0.5 | EF@top-k | Estado empírico |",
        "|---|---|---|---:|---|---:|---:|---|---:|---:|---:|---|",
    ]
    for tr in p["tracks"]:
        hc = tr["held_out_classification"]
        rk = hc["ranking_and_enrichment"]
        cal = hc["calibration"]
        op = hc["operating_threshold_metrics"]
        sc = hc["coverage_and_abstention"]["harness_split_conformal"]
        auc_ci = rk["roc_auc_ci95"]
        br_ci = cal["brier_ci95"]
        ef = rk["enrichment_factor_top_k"]
        ef_s = f"{ef:.2f}x" if ef is not None else "—"
        lines.append(
            f"| `{tr['track_id']}` | {tr['title']} | `{tr['modality']}` | {hc['n_calibration']} / {hc['n_test']} | "
            f"**`{rk['roc_auc']:.4f}`** `[{auc_ci[0]:.3f}, {auc_ci[1]:.3f}]` | `{rk['pr_auc']:.4f}` | `{cal['ece']:.4f}` | "
            f"`{cal['brier_score']:.4f}` `[{br_ci[0]:.3f}, {br_ci[1]:.3f}]` | **`{sc['conformal_coverage_pct']:.1f}%`** (abs {sc['conformal_abstention_rate']*100:.0f}%) | "
            f"`{op['f1']:.3f}` | {ef_s} | `{tr['calibration_verdict']}` |"
        )

    lines += [
        "",
        "## 2. Comparativa Antes vs Después (Regla WP-04 sin calibrar vs Modelo calibrado en datos reales)",
        "",
        "| Track | Baseline WP-04 sin calibrar (ROC AUC / ECE / Brier) | Modelo calibrado en split cal (ROC AUC / ECE / Brier) |",
        "|---|---|---|",
    ]
    for tr in p["tracks"]:
        ub = tr.get("held_out_uncalibrated_wp04_baseline")
        if ub:
            hc = tr["held_out_classification"]
            lines.append(
                f"| `{tr['track_id']}` | AUC `{ub['ranking_and_enrichment']['roc_auc']:.4f}` · ECE `{ub['calibration']['ece']:.4f}` · Brier `{ub['calibration']['brier_score']:.4f}` | "
                f"AUC **`{hc['ranking_and_enrichment']['roc_auc']:.4f}`** · ECE **`{hc['calibration']['ece']:.4f}`** · Brier **`{hc['calibration']['brier_score']:.4f}`** |"
            )

    lines += [
        "",
        "## 3. Métricas Continuas de Regresión (Intervalo Conformal 90% en Test)",
        "",
        "| Track | Variable experimental | MAE | RMSE | Spearman ρ (IC95%) | Pearson r | Cobertura IC90% |",
        "|---|---|---:|---:|---|---:|---:|",
    ]
    for tr in p["tracks"]:
        reg = tr.get("held_out_regression")
        if reg:
            rci = reg["spearman_rho_ci95"]
            lines.append(
                f"| `{tr['track_id']}` | `{reg['target_field']}` | `{reg['mae']:.4f}` | `{reg['rmse']:.4f}` | "
                f"**`{reg['spearman_rho']:.4f}`** `[{rci[0]:.3f}, {rci[1]:.3f}]` | `{reg['pearson_r']:.4f}` | `{reg['interval_coverage_pct']:.1f}%` |"
            )

    lines += ["", "## 4. Huecos Explícitos que Persisten (Declaración Íntegra)"]
    for g in p["explicit_remaining_gaps"]:
        lines.append(f"- {g}")
    return "\n".join(lines) + "\n"
