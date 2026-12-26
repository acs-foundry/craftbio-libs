# Opción C (v2 Post-Fix) — Comparativa Antes vs Después Tras Corregir los 2 Defectos WP-04

> **Declaración de integridad científica (`audit_mode=post_fix_comparative_retest_not_blind`):** Este informe verifica los dos arreglos de ingeniería revelados por la Opción C (**NO** es una primera ejecución ciega). La instantánea ciega original sin modificar permanece intacta y sellada en `benchmarks/option_c/option_c_clinical_blind_results.json`. **0 `pass` incondicionales.**

## 1. Comparativa Antes (v1 Ciego Congelado) vs Después (v2 Post-Fix)

| Estrato | v1 Ciego (TP/FN/TN/FP) | v2 Post-Fix (TP/FN/TN/FP) | Sensibilidad v1 → v2 | Especificidad v1 → v2 | F1 v1 → v2 | Balanced Acc v1 → v2 | MCC v1 → v2 |
|---|---|---|---|---|---|---|---|
| **Global (n=18)** | `4/6/8/0` | **`8/2/8/0`** | `0.400` → **`0.800`** | `1.000` → **`1.000`** | `0.5714` → **`0.8889`** | `0.7000` → **`0.9000`** | `0.4781` → **`0.8000`** |
| **Péptidos (n=10)** | `0/6/4/0` | **`4/2/4/0`** | `0.000` → **`0.667`** | `1.000` → **`1.000`** | `0.0000` → **`0.8000`** | `0.5000` → **`0.8333`** | `0.0000` → **`0.6667`** |
| **Ácidos nucleicos (n=8)** | `4/0/4/0` | **`4/0/4/0`** | `1.000` → **`1.000`** | `1.000` → **`1.000`** | `1.0000` → **`1.0000`** | `1.0000` → **`1.0000`** | `1.0000` → **`1.0000`** |

- **MAE de $t_{1/2}$ sistémica PBPK (`n=13`):** `0.8135` → **`0.6800` $\log_{10}(\text{h})$** (sin tocar `pbpk.py`: Semaglutide `146.3 h` vs `168 h` real; Tirzepatide/Survodutide/Retatrutide `153.4 h` vs `110–144 h` real).
- **Prueba adversarial del parser químico estructurado (`without 5-methylcytosine, lacking 2'-OMe, no 2'-F, absent Cap1` en Oblimersen):** `zero_false_mitigations=True`, `innate_safety_prob=0.3274`, `serum_stability_prob=0.1874`.

## 2. Tabla Completa v2 por Fármaco / Control (`18/18`)

| ID | Fármaco / Control | Real | v2 | Clase | G4 | G6 | Fallos residuales | $t_{1/2}$ pred / real (h) |
|---|---|---:|---:|---|---|---|---|---|
| `CLIN-PEP-SEMAGLUTIDE` | Semaglutide (Ozempic / Wegovy) | 1 | 1 | **`TP`** | `conditional_pass` | `conditional_pass` | — | `146.263` / 168.0 |
| `CLIN-PEP-LIRAGLUTIDE` | Liraglutide (Victoza / Saxenda) | 1 | 1 | **`TP`** | `conditional_pass` | `conditional_pass` | — | `91.548` / 13.0 |
| `CLIN-PEP-TIRZEPATIDE` | Tirzepatide (Mounjaro / Zepbound) | 1 | 0 | **`FN`** | `fail` | `fail` | `pep_mhc2_hla_drb1` | `153.437` / 120.0 |
| `CLIN-PEP-EXENATIDE` | Exenatide (Byetta / Exendin-4) | 1 | 1 | **`TP`** | `conditional_pass` | `conditional_pass` | — | `0.538` / 2.4 |
| `CLIN-PEP-SURVODUTIDE` | Survodutide (BI 456906) | 1 | 1 | **`TP`** | `conditional_pass` | `conditional_pass` | — | `153.437` / 110.0 |
| `CLIN-PEP-RETATRUTIDE` | Retatrutide (LY3437943) | 1 | 0 | **`FN`** | `fail` | `fail` | `pep_mhc2_hla_drb1` | `153.437` / 144.0 |
| `CLIN-NUC-INCLISIRAN` | Inclisiran (Leqvio / ALN-PCSsc) | 1 | 1 | **`TP`** | `conditional_pass` | `conditional_pass` | — | `31.245` / 9.0 |
| `CLIN-NUC-OLEZARSEN` | Olezarsen (Tryngolza / AKCEA-APOCIII-LRx) | 1 | 1 | **`TP`** | `conditional_pass` | `conditional_pass` | — | `31.245` / 480.0 |
| `CLIN-NUC-DANVATIRSEN` | Danvatirsen (AZD9150 / ISIS 481464) | 1 | 1 | **`TP`** | `conditional_pass` | `conditional_pass` | — | `24.884` / 240.0 |
| `CLIN-NUC-PEGAPTANIB` | Pegaptanib (Macugen / NX1838) | 1 | 1 | **`TP`** | `conditional_pass` | `conditional_pass` | — | `17.224` / 240.0 |
| `NEG-PEP-GLP1-NATIVE` | Native Endogenous Human GLP-1(7-36)-NH2 (PK Failure Control) | 0 | 0 | **`TN`** | `fail` | `fail` | `deliv_conjugate_targeting_uptake`, `pep_proteolytic_stability`, `pkpd_systemic_pk_pbpk` | `0.135` / 0.033 |
| `NEG-PEP-MELITTIN-HEMOLYTIC` | Melittin (Cationic Amphipathic Hemolytic Toxin Control) | 0 | 0 | **`TN`** | `fail` | `fail` | `deliv_conjugate_targeting_uptake`, `pep_hemolysis_risk`, `pep_proteolytic_stability`, `pkpd_systemic_pk_pbpk` | `0.148` / — |
| `NEG-PEP-CATIONIC-LYTIC` | KLW-12 Cationic Amphipathic Hemolytic Peptide Control | 0 | 0 | **`TN`** | `fail` | `fail` | `deliv_conjugate_targeting_uptake`, `pep_hemolysis_risk`, `pep_mhc2_hla_drb1`, `pep_proteolytic_stability`, `pkpd_systemic_pk_pbpk` | `0.133` / — |
| `NEG-PEP-PADRE-DRB1` | PADRE Pan-HLA-DRB1 Promiscuous T-Cell Epitope Control | 0 | 0 | **`TN`** | `fail` | `fail` | `deliv_conjugate_targeting_uptake`, `pep_mhc2_hla_drb1`, `pep_proteolytic_stability`, `pkpd_systemic_pk_pbpk` | `0.133` / — |
| `NEG-NUC-OBLIMERSEN-G3139` | Oblimersen Sodium (Genasense / G3139 — Phase 3 FDA Rejection) | 0 | 0 | **`TN`** | `fail` | `fail` | `deliv_conjugate_targeting_uptake`, `nuc_innate_immunogenicity`, `nuc_serum_stability_chemistry`, `pkpd_immunogenicity_pk_impact`, `pkpd_systemic_pk_pbpk` | `1.154` / 2.0 |
| `NEG-NUC-UNMOD-TLR78-SIRNA` | Naked Unmodified GU-Rich TLR7/8-Activating siRNA (Judge et al. 2005) | 0 | 0 | **`TN`** | `fail` | `fail` | `nuc_innate_immunogenicity`, `nuc_serum_stability_chemistry`, `pkpd_immunogenicity_pk_impact` | `15.835` / 0.08 |
| `NEG-NUC-CROSS-OFFTARGET-PNPLA3` | Cross-Gene Off-Target siRNA (PCSK9 Exon Sequence Misassigned to PNPLA3) | 0 | 0 | **`TN`** | `fail` | `fail` | `nuc_grch38_offtarget_specificity` | `31.245` / — |
| `NEG-NUC-UNMOD-POLYT-CAS9` | Unmodified Poly-T Premature-Termination SpCas9 sgRNA Control | 0 | 0 | **`TN`** | `fail` | `fail` | `nuc_serum_stability_chemistry`, `pkpd_exposure_response_margin`, `pkpd_tmdd_and_duration` | `11.578` / — |

## 3. Falsos Negativos Residuales (Conservados por Honestidad Inmunológica)
- FALSE NEGATIVE (CLIN-PEP-TIRZEPATIDE, Tirzepatide (Mounjaro / Zepbound)): G4 hard-fail on ['pep_mhc2_hla_drb1']; G6 hard-fail on [] — ROOT CAUSE: Exenatide/GIP-derived non-self 9-mers trigger BiomolCraft HLA-DRB1 TepitoPe (reflecting genuine clinical ADA incidence of exenatide ~38-45%, which is clinically manageable rather than fatal).
- FALSE NEGATIVE (CLIN-PEP-RETATRUTIDE, Retatrutide (LY3437943)): G4 hard-fail on ['pep_mhc2_hla_drb1']; G6 hard-fail on [] — ROOT CAUSE: Exenatide/GIP-derived non-self 9-mers trigger BiomolCraft HLA-DRB1 TepitoPe (reflecting genuine clinical ADA incidence of exenatide ~38-45%, which is clinically manageable rather than fatal).

## 4. Limitaciones Explícitas
- This v2 dossier is a POST-FIX comparative verification retest (NOT a first blind run); the original frozen v1 blind audit remains untouched at benchmarks/option_c/option_c_clinical_blind_results.json.
- Tirzepatide and Retatrutide remain honest FN on `pep_mhc2_hla_drb1` due to chimeric GIP/exendin-4 non-self 9-mers (consistent with real ~51% clinical ADA incidence in SURPASS trials; MHC-II safety threshold was intentionally NOT weakened).
- Long-peptide (>14 aa) proteolytic stability is tagged `ad_status='borderline'` and `calibration_status='conditional_wp02'` until prospective Gate G7 human serum stability data is ingested.
