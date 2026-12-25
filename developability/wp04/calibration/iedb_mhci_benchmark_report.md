# WP-04 Real Empirical Calibration Report: Human MHC Class I (`iedb_human_mhci_9mer_v1`)

> **Scientific Honesty & Scope:** Real experimental binding assays retrieved from the public NIH/NIAID Immune Epitope Database (`CC0-1.0 / Public Domain`), filtered strictly to benign *Homo sapiens* (`NCBITaxon:9606`) 9-mer antigens (`synthetic: false`, `real_experimental_data: true`). Evaluates a fixed published Rammensee (1999) / SYFPEITHI pocket scorer across 3 canonical HLA-I alleles (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`) with Platt (1999) calibration fitted strictly on the zero-leakage calibration split. **Status: `conditional_wp02`** — does NOT replace pan-HLA NetMHCpan/MHCflurry (~10,000 alleles, 8-14 aa) or Gate G7 PBMC/MAPPs validation.

## Dataset & Anti-Leakage Provenance
- **Envelope ID / `content_sha256`:** `ENV-EVIDENCE-IEDB-MHCI-e4b62d818f01` / `d7a68524f9bf5d06f15fd4a1f16c8c8e4cedc07eab3758dd1ea2a958f06b40e7`
- **Dataset File:** `developability/wp04/datasets/iedb_human_mhci_9mer_v1.jsonl` (`sha256=51e3b0ff689d73199b9ba90faaba43b162facfd482d60399891071abee2bb32b`)
- **Source / License:** NIH/NIAID Immune Epitope Database (IEDB) live query-api.iedb.org/mhc_search (`CC0-1.0 / Public Domain`)
- **Total Unique Peptide×Allele Assays:** `199` (`87` binders / `112` non-binders; `0` label conflicts; `100% NCBITaxon:9606`)
- **Anti-Leakage Split (`seed=20261225`):** Grouped by UniProt source antigen (`scaffold_group`) AND 3-mer Jaccard `>= 0.35` (`80` clusters) → `n_cal=70`, `n_test=129`, `scaffold_overlap=0`, `max_cross_split_kmer_jaccard=0.2727`, `zero_leakage_verified=True`.
- **Platt (1999) Calibration (Cal-Split Only):** `a=8.639826`, `b=-5.333356`, split-conformal `q_hat=0.681208` (`alpha=0.10`).

## Held-Out Test Metrics (`n_test = 129`)

| Metric | Value | 95% Bootstrap CI / Note |
|---|---:|---|
| **ROC AUC** | `0.8865` | `[0.832532, 0.939933]` |
| **PR AUC (Average Precision)** | `0.8774` | Base rate `0.437` |
| **ECE (10 bins)** | `0.1145` | Held-out probability calibration error |
| **Brier Score** | `0.1501` | `[0.121906, 0.182446]` |
| **Split-Conformal Coverage (`alpha=0.10`)** | `93.80%` | Singleton `59.7%`, Abstention `40.3%` |
| **Precision / Recall / Specificity @ 0.5** | `0.649` / `0.889` / `0.653` | TP=48, FP=26, TN=49, FN=6 |
| **F1 Score @ 0.5** | `0.7500` | `[0.653061, 0.827068]` |
| **Top-10 Precision / EF@10** | `1.000` (`10/10`) | `EF@10 = 2.39x` |

## Per-Allele Held-Out Breakdown

| HLA-I Allele | n_cal | n_test (pos/neg) | ROC AUC | PR AUC | ECE | Brier | F1 |
|---|---:|---|---:|---:|---:|---:|---:|
| `HLA-A*02:01` | 47 | 102 (41/61) | `0.8980` | `0.8897` | `0.1631` | `0.1585` | `0.7238` |
| `HLA-A*24:02` | 10 | 6 (3/3) | `1.0000` | `1.0000` | `0.2530` | `0.1521` | `0.8000` |
| `HLA-B*07:02` | 13 | 21 (10/11) | `0.9318` | `0.9588` | `0.1744` | `0.1089` | `0.8889` |

## Explicit Limitations
- Covers ONLY 3 canonical HLA Class I alleles (HLA-A*02:01, HLA-A*24:02, HLA-B*07:02) and canonical L-aa 9-mer windows.
- Does NOT cover full global HLA-A/B/C polymorphism (~10,000 alleles), lengths 8-14, proteasomal cleavage, TAP transport, or TCR immunogenicity.
- Non-canonical peptide chemistries (D-amino acids, N-methylation, macrocycles, lipopeptides) are flagged borderline AD.
- Status is conditional_wp02: cannot authorize unconditional clinical immunogenicity clearance or bypass Gate G7 PBMC/MAPPs validation.
