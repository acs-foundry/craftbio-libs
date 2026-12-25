# Ficha de Handoff WP-06 -> WP-07 (PK/PD) y WP-08 (CMC) — peptide_glp1r_diabetes (GLP1R / diabetes)

> **Alcance:** Solo descriptores in silico (sin recetas húmedas, sin compras ni ejecución experimental). Todas las predicciones biofísicas de entrega están marcadas `uncalibrated_pending_wp02`.

| Candidato | Modalidad | Sistema WP-06 | Tejido | G4 con entrega | Criterio entrega | Riesgos clave |
| :--- | :--- | :--- | :--- | :---: | :--- | :--- |
| `PEP-GLP1R-012` | `peptide_cyclic` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~0.9 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-006` | `peptide_n_methylated` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-008` | `peptide_d_amino` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-009` | `peptide_d_amino` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-007` | `peptide_n_methylated` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-013` | `peptide_stapled` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-016` | `peptide_lipopeptide` | `lipid_conjugate` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `PEP-GLP1R-011` | `peptide_linear` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~0.9 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-015` | `peptide_lipopeptide` | `lipid_conjugate` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `PEP-GLP1R-010` | `peptide_linear` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.0 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-002` | `peptide_linear` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-001` | `peptide_linear` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-003` | `peptide_linear` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-014` | `peptide_stapled` | `unconjugated_reference` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-005` | `peptide_linear` | `unconjugated_reference` | `pancreas` | **fail** | `wp06_fail` | Cargo failed WP-04 serum stability; non-encapsulated conjugate cannot shield unprotected backbone from plasma nucleases/proteases.; Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |
| `PEP-GLP1R-004` | `peptide_linear` | `unconjugated_reference` | `pancreas` | **fail** | `wp06_fail` | Cargo failed WP-04 serum stability; non-encapsulated conjugate cannot shield unprotected backbone from plasma nucleases/proteases.; Unconjugated free peptide (MW~1.1 kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension. |

## Variables de entrada para WP-07 (PBPK/PD) y CQAs preliminares para WP-08 (CMC)

### `PEP-GLP1R-012` (`peptide_cyclic` · `unconjugated_reference`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=rapid_renal_clearance_unconjugated_risk`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_unconjugated_reference_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `f36e13f3aa39145237239386fb68f3f5a4da55e4d2a0d1f9b8ffcbe3fbe3afa3`

### `PEP-GLP1R-006` (`peptide_n_methylated` · `unconjugated_reference`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=rapid_renal_clearance_unconjugated_risk`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_unconjugated_reference_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `ecba702088783785c27fe0ee5ebd26d5b6a5b080e8b1b346c00753e258d9645f`

### `PEP-GLP1R-008` (`peptide_d_amino` · `unconjugated_reference`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=rapid_renal_clearance_unconjugated_risk`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_unconjugated_reference_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `02cc877412a24dc148dc8e3cae50631d65129af43e356919ab7a4804c89fc5d3`

### `PEP-GLP1R-009` (`peptide_d_amino` · `unconjugated_reference`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=rapid_renal_clearance_unconjugated_risk`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_unconjugated_reference_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `ac5cf691ddad1356c46c9d9b18c0672643e162520b9d20b9a3aade7441b4357b`

### `PEP-GLP1R-007` (`peptide_n_methylated` · `unconjugated_reference`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=rapid_renal_clearance_unconjugated_risk`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_unconjugated_reference_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `0484a178ce36aa4c139062fe14b57d6ff278a22dfb2a88d8bae078bc96a87ab7`

### `PEP-GLP1R-013` (`peptide_stapled` · `unconjugated_reference`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=rapid_renal_clearance_unconjugated_risk`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_unconjugated_reference_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `548d8bbd5c1e261a3af3aa682f46f6f4f88d12ce63589b4d4e0e53a481b8cb06`

### `PEP-GLP1R-016` (`peptide_lipopeptide` · `lipid_conjugate`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=True`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=shielded_by_albumin_or_40kDa_PEG`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_lipid_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `1d7a9d92efa296ca80822bee40d2a134104d9cc1944404b3ff7f42ae6d271a3b`

### `PEP-GLP1R-011` (`peptide_linear` · `unconjugated_reference`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=rapid_renal_clearance_unconjugated_risk`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_unconjugated_reference_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `75f8232c939fafefcb6e68761a6fe6a8806c940fe828af6834102894ed120e0e`

_Nota: ficha completa de los 16 candidatos disponible en `handoff_wp07_wp08.json`._
