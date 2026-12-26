# Opción B — Calibración Empírica Real sobre Cohortes Experimentales Públicas (`synthetic: false`)

> **Resumen auditable:** **`6` cohortes experimentales públicas reales** (`4,459` ensayos totales, **`2,423` ensayos en test independiente** con `all_zero_leakage_verified=True`). Todos los modelos y la calibración Platt/conformal se ajustan **estrictamente en el split de calibración** y se evalúan sin fuga en el split de test. **0 `pass` clínicos incondicionales** (Gate G7 sobre los pilotos propios sigue `pending_experimental`).

## 1. Matriz de Resultados Held-Out (Sin Fuga de Datos)

| Track | Cohorte experimental real | Modalidad | n_cal / n_test | ROC AUC (IC95%) | PR AUC | ECE | Brier (IC95%) | Cobertura Conformal (90% nom.) | F1 @ 0.5 | EF@top-k | Estado empírico |
|---|---|---|---:|---|---:|---:|---|---:|---:|---:|---|
| `B0_iedb_human_mhci_9mer` | NIH IEDB Human MHC Class I 9-mer Binding (3 Canonical Alleles) | `peptide` | 70 / 129 | **`0.8865`** `[0.833, 0.940]` | `0.8774` | `0.1145` | `0.1501` `[0.122, 0.182]` | **`93.8%`** (abs 40%) | `0.750` | 2.39x | `conditional_wp02` |
| `B1_cycpeptmpdb_pampa_permeability` | CycPeptMPDB Cyclic Peptide Experimental PAMPA Permeability | `peptide` | 315 / 485 | **`0.5985`** `[0.546, 0.652]` | `0.6832` | `0.1464` | `0.2560` `[0.243, 0.273]` | **`82.3%`** (abs 55%) | `0.600` | 1.27x | `uncalibrated_weak_signal` |
| `B2_happenn_peptide_hemolysis` | HAPPENN-RR90 Experimental Peptide Erythrocyte Hemolysis | `peptide` | 284 / 516 | **`0.7204`** `[0.675, 0.760]` | `0.7590` | `0.0825` | `0.2109` `[0.194, 0.225]` | **`86.2%`** (abs 43%) | `0.643` | 1.81x | `conditional_wp02` |
| `B3_huesken_human_sirna_efficacy` | Huesken (2005) Experimental Human Cellular siRNA Knockdown | `nucleic_acid` | 315 / 585 | **`0.8074`** `[0.768, 0.840]` | `0.7890` | `0.0689` | `0.1816` `[0.169, 0.196]` | **`89.9%`** (abs 44%) | `0.760` | 1.93x | `conditional_wp02` |
| `B4_doench_human_spcas9_activity` | Doench (2016) Experimental Human Cellular SpCas9 Editing Activity | `somatic_editing` | 360 / 600 | **`0.6433`** `[0.588, 0.701]` | `0.3157` | `0.0619` | `0.1596` `[0.141, 0.180]` | **`86.5%`** (abs 21%) | `0.135` | 2.46x | `conditional_wp02_moderate_signal` |
| `B5_lnpdb_hepg2_mrna_transfection` | LNPDB Experimental Human HepG2 Hepatocyte mRNA LNP Transfection | `delivery_lnp` | 692 / 108 | **`0.6292`** `[0.528, 0.737]` | `0.5982` | `0.2379` | `0.2955` `[0.236, 0.370]` | **`75.9%`** (abs 35%) | `0.701` | 1.18x | `uncalibrated_weak_signal` |

## 2. Comparativa Antes vs Después (Regla WP-04 sin calibrar vs Modelo calibrado en datos reales)

| Track | Baseline WP-04 sin calibrar (ROC AUC / ECE / Brier) | Modelo calibrado en split cal (ROC AUC / ECE / Brier) |
|---|---|---|
| `B1_cycpeptmpdb_pampa_permeability` | AUC `0.5596` · ECE `0.2058` · Brier `0.2840` | AUC **`0.5985`** · ECE **`0.1464`** · Brier **`0.2560`** |
| `B2_happenn_peptide_hemolysis` | AUC `0.5274` · ECE `0.1350` · Brier `0.2776` | AUC **`0.7204`** · ECE **`0.0825`** · Brier **`0.2109`** |

## 3. Métricas Continuas de Regresión (Intervalo Conformal 90% en Test)

| Track | Variable experimental | MAE | RMSE | Spearman ρ (IC95%) | Pearson r | Cobertura IC90% |
|---|---|---:|---:|---|---:|---:|
| `B1_cycpeptmpdb_pampa_permeability` | `pampa_log_papp` | `0.9668` | `1.2485` | **`0.1780`** `[0.078, 0.268]` | `0.2370` | `89.3%` |
| `B3_huesken_human_sirna_efficacy` | `knockdown_activity` | `0.0992` | `0.1248` | **`0.5851`** `[0.532, 0.633]` | `0.5654` | `90.3%` |
| `B4_doench_human_spcas9_activity` | `activity_rank` | `0.2181` | `0.2632` | **`0.3988`** `[0.321, 0.461]` | `0.4050` | `83.8%` |
| `B5_lnpdb_hepg2_mrna_transfection` | `transfection_norm` | `1.0805` | `1.3084` | **`0.1527`** `[-0.011, 0.331]` | `0.1527` | `77.8%` |

## 4. Huecos Explícitos que Persisten (Declaración Íntegra)
- NIH IEDB HLA-DRB1 MHC-II live query returned HTTP 429 rate-limit during fetch; BiomolCraft TepitoPe remains calibrated on WP-04 v1 dataset until DRB1 bulk dump is mirrored.
- LNPDB HepG2 luminescence validates in vitro hepatocyte transfection trends only; LNP DLS/PDI/EE% batch stability, anti-PEG CARPA, GalNAc ASGPR kinetics, AAV NAb titers, circRNA translation, ADAR/Cas13 editing, and aptamer Kd remain uncalibrated_pending_wp02.
- Gate G7 wet-lab measurements on the specific CraftBio pilot candidates (GLP1R, PNPLA3, PCSK9, VEGFA, FGF21, KRAS) remain pending_experimental (0 unconditional passes).
