# Track 2 — Calibración Empírica Real: `HLA-DRB1` (NIH IEDB MHC-II) y `PBPK t1/2` Clínico Humano

> **Verificación sin fuga (`real_experimental_data=True`, `synthetic=False`, `all_zero_leakage_verified=True`):** Evaluados y recalibrados estrictamente en particiones anti-fuga (cero antígenos/9-mers compartidos en MHC-II; cero familias farmacológicas compartidas en PBPK).

## 1. Track 2A — `HLA-DRB1` MHC Clase II (8 Alelos BiomolCraft TepitoPe sobre NIH IEDB)

- **Cohorte:** `1200` ensayos experimentales reales (`n_cal=480`, `n_test=720`, `shared_9mers=0`, `shared_antigens=0`).

| Modelo | ROC AUC (test) | PR AUC (test) | ECE | Brier | F1 | Cobertura Conformal 90% | Estado |
|---|---:|---:|---:|---:|---:|---:|---|
| BiomolCraft TepitoPe crudo (`umbral 4.85`) | `0.704495` | `0.664267` | `0.14269` | `0.239004` | `0.546448` | `n/a` | `uncalibrated_baseline` |
| TepitoPe recalibrado Platt 1D | `0.704495` | `0.664267` | `0.077008` | `0.225315` | `0.669211` | `n/a` | `platt_1d` |
| **TepitoPe L2 por bolsillos (P1/P4/P6/P7/P9) + Conformal** | **`0.701841`** | `0.639668` | **`0.088339`** | `0.225424` | `0.672897` | **`0.8681`** | **`conditional_wp02`** |

## 2. Track 2B — `PBPK t1/2` Clínico Humano (42 Fármacos FDA/EMA Reales)

- **Cohorte:** `42` fármacos humanos aprobados/clínicos (`n_cal=19`, `n_test=23`, `n_drug_families=24`, `shared_families=0`).

| Modelo PBPK $t_{1/2}$ | MAE ($\log_{10}$ h) | RMSE ($\log_{10}$ h) | Spearman $\rho$ | Pearson $r$ | $q_{90}$ conformal ($\log_{10}$ h) | Cobertura IC90% | Estado |
|---|---:|---:|---:|---:|---:|---:|---|
| WP-07 PBPK mecanicista crudo | `0.622426` | `0.733009` | `0.685351` | `0.736633` | `1.4757` | `100.0%` | `raw_baseline` |
| **WP-07 PBPK recalibrado por modalidad + Conformal** | **`0.460804`** | `0.552758` | **`0.876614`** | `0.862096` | `1.4757` | **`100.0%`** | **`conditional_wp02`** |

## 3. Limitaciones Explícitas
- Track 2A measures HLA-DRB1 peptide-MHC-II binding affinity (NIH IEDB), which is a necessary precursor to CD4+ T-cell activation but does NOT directly measure clinical anti-drug antibody (ADA) incidence or central T-cell self-tolerance.
- Non-canonical peptide modifications (Aib, D-amino acids, fatty-acid lipidation) are mapped to their canonical amino-acid backbone and remain borderline AD.
- Track 2B calibrates systemic human plasma terminal t1/2 across 42 FDA/EMA drugs; tissue-compartment PD half-life (e.g., hepatic Ago2-RISC durability of GalNAc-siRNA lasting months despite ~6-9 h plasma clearance) and neutral PMO vs PS-ASO renal differences still require modality-specific mechanistic PK/PD parameters and Gate G7 verification.
