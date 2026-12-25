# Informe de línea base WP-02 — `wp04-calibration-2026-12-25`

- **Fecha UTC:** `2026-12-25T12:20:00Z` · **Semilla:** `20261225` · **Bootstrap:** `400`
- **Manifest datasets SHA-256:** `d2694bd57e49d07edb63a42329e3f16f33a6099f8ecb7580796f747b76a15888`
- **Ledger WP-01:** `baseline_ledger.jsonl` (`verified=True`, `entries=21`, `negative_results=0`, `gate_decisions=7`, `final_chain_sha256=b9592713b0068f158f86176da1f8db919fe2b6a600172f8caefeafdb1d050f87`)

> **Nota de honestidad (`ℹ️ HONESTY`):** Todos los splits son estrictamente anti-leakage (clusters por scaffold/k-mer o gen/seed; `zero_leakage_verified=true`). Los resultados negativos y fallos de dominio de aplicabilidad se conservan en el ledger sin maquillaje. Lo no evaluable se declara explícitamente al final sin cifras inventadas.

## 1. Tracks de clasificación binaria (calibración, cobertura, abstención, AD y enriquecimiento)

| Track | App | Modalidad | n (cal/test) | ECE | Brier (IC95) | Prec / Rec / F1 | ROC AUC | Top-k EF | Cobertura % (conformal) | Abstención nativa | AD (In/Bdr/OOD/Undec %) | Gate G10 |
| :--- | :--- | :--- | :---: | ---: | :---: | :---: | ---: | ---: | ---: | ---: | :---: | :---: |
| `wp04_pep_proteolytic_stability` | GeneCraft+WP04 | `peptide` | 10/16 | 0.078 | 0.029 `[0.000962, 0.079439]` | 1.00/0.89/0.94 | 1.0 | 1.777778 | 100.0% (harness) | 0.00 | 100/0/0/0 | **conditional_pass** |
| `wp04_pep_bro5_recalibrated` | GeneCraft+WP04 | `peptide` | 11/17 | 0.130 | 0.044 `[0.008758, 0.093754]` | 0.88/0.88/0.88 | 0.986111 | 2.125 | 88.2% (harness) | 0.00 | 100/0/0/0 | **conditional_pass** |
| `wp04_pep_hemolysis` | GeneCraft+WP04 | `peptide` | 9/17 | 0.056 | 0.005 `[0.002682, 0.008545]` | 1.00/1.00/1.00 | 1.0 | 1.888889 | 100.0% (harness) | 0.00 | 100/0/0/0 | **conditional_pass** |
| `wp04_pep_mhc2_drb1` | BiomolCraft+WP04 | `peptide` | 9/17 | 0.231 | 0.223 `[0.118245, 0.344822]` | 0.62/1.00/0.76 | 0.694444 | 1.275 | 100.0% (harness) | 0.00 | 100/0/0/0 | **conditional_pass** |
| `wp04_nuc_innate_immunity` | BiomolCraft+WP04 | `nucleic_acid` | 8/16 | 0.070 | 0.008 `[0.002856, 0.016302]` | 1.00/1.00/1.00 | 1.0 | 2.0 | 93.8% (harness) | 0.00 | 100/0/0/0 | **conditional_pass** |
| `wp04_nuc_serum_stability` | WP04-Chemistry | `nucleic_acid` | 9/15 | 0.091 | 0.025 `[0.00251, 0.062966]` | 1.00/0.88/0.93 | 1.0 | 1.875 | 73.3% (harness) | 0.00 | 100/0/0/0 | **conditional_pass** |
| `wp04_nuc_somatic_editing_safety` | SeqCraft+WP04 | `somatic_editing` | 8/14 | 0.163 | 0.042 `[0.018759, 0.075394]` | 1.00/1.00/1.00 | 1.0 | 2.0 | 100.0% (harness) | 0.00 | 100/0/0/0 | **conditional_pass** |

## 2. Tracks de regresión (auditoría de transferencia molécula pequeña → péptidos)

| Track | App | Modalidad | n (cal/test) | MAE (IC95) | RMSE (IC95) | Spearman ρ | Cobertura IC90 % | Abstención OOD | AD (In/Bdr/OOD %) | Gate G10 |
| :--- | :--- | :--- | :---: | :---: | :---: | ---: | ---: | ---: | :---: | :---: |

## 3. Capacidades declaradas NO evaluables / pendientes (sin cifras inventadas)

| App | Modalidad | Endpoint | Estado | Motivo explícito / hueco |
| :--- | :--- | :--- | :---: | :--- |
| WP04-MHC-I | `peptide` | `pep_mhc1_immunogenicity` | `no_evaluable` | No local NetMHCpan/MHCflurry weights installed offline; explicitly not_evaluated and blocks unconditional G4 pass. |
| WP04-PK-Rules | `peptide` | `pep_renal_albumin_tmdd_pk` | `pendiente` | Biophysical filtration/albumin/TMDD rules only (evidence_type=assumption, uncalibrated_pending_wp02); full PBPK/TMDD deferred to WP-07. |
| WP04-Formulation | `peptide` | `pep_aggregation_formulation` | `pendiente` | Deterministic GRAVY/pI/liability rules without experimental DLS/ThT calibration dataset; SeqCraft linear solubility excluded (WP-02 FAIL). |
| WP04-GRCh38-Index | `nucleic_acid` | `nuc_grch38_offtarget_specificity` | `pendiente` | Measured 7-mer inverted index prototype over 47 human targets (44.5k q/s); full Ensembl GRCh38 transcriptome/genome FASTA not installed locally. |
| WP04-Nucleic-Tox | `nucleic_acid` | `nuc_genotoxicity_reactogenicity` | `pendiente` | Class-level DSB/integration/LNP/PS safety rules without experimental tox calibration; LNP delivery criterion pending_wp06. |
| AdmetCraft (EXCLUDED) | `peptide` | `small_mol_qsar_bioavailability_and_halflife` | `no_evaluable` | Hard-excluded from WP-04 peptide developability due to confirmed WP-02 domain-shift failure (bioavailability AUC=0.375; half_life_obach 50% CI90 coverage, 0% OOD abstention). |
| SeqCraft (EXCLUDED) | `peptide` | `linear_soluble_expression_biophysics` | `no_evaluable` | Hard-excluded from WP-04 peptide developability due to confirmed WP-02 failure on modified peptides (ECE=0.335, F1=0.471). |
