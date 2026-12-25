# Ficha de Handoff WP-06 -> WP-07 (PK/PD) y WP-08 (CMC) — nucleic_pnpla3_masld (PNPLA3 / MASLD)

> **Alcance:** Solo descriptores in silico (sin recetas húmedas, sin compras ni ejecución experimental). Todas las predicciones biofísicas de entrega están marcadas `uncalibrated_pending_wp02`.

| Candidato | Modalidad | Sistema WP-06 | Tejido | G4 con entrega | Criterio entrega | Riesgos clave |
| :--- | :--- | :--- | :--- | :---: | :--- | :--- |
| `NUC-PNPLA3-007` | `somatic_crispr_cas9` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `NUC-PNPLA3-008` | `somatic_crispr_cas9` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `NUC-PNPLA3-009` | `somatic_crispr_cas9` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `NUC-PNPLA3-010` | `somatic_prime_editing` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `NUC-PNPLA3-011` | `somatic_prime_editing` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `NUC-PNPLA3-012` | `somatic_prime_editing` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `NUC-PNPLA3-001` | `sirna_galnac` | `galnac_conjugate` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `NUC-PNPLA3-004` | `aso_gapmer` | `unconjugated_reference` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated gymnotic PS-ASO has 5-10x lower hepatocyte potency than GalNAc-ASO and higher renal proximal-tubule accumulation. |
| `NUC-PNPLA3-002` | `sirna_galnac` | `galnac_conjugate` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `NUC-PNPLA3-003` | `sirna_galnac` | `galnac_conjugate` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `NUC-PNPLA3-005` | `aso_gapmer` | `unconjugated_reference` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated gymnotic PS-ASO has 5-10x lower hepatocyte potency than GalNAc-ASO and higher renal proximal-tubule accumulation. |
| `NUC-PNPLA3-006` | `aso_gapmer` | `unconjugated_reference` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated gymnotic PS-ASO has 5-10x lower hepatocyte potency than GalNAc-ASO and higher renal proximal-tubule accumulation. |

## Variables de entrada para WP-07 (PBPK/PD) y CQAs preliminares para WP-08 (CMC)

### `NUC-PNPLA3-007` (`somatic_crispr_cas9` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=1495.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=96.0`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `545d71adbb46eccb37bfecccbdf57fd18589965949392b6f2f08662892854f19`

### `NUC-PNPLA3-008` (`somatic_crispr_cas9` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=1495.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=96.0`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `8f70f4d3ea890565390d39de433cb0ede6311fb9302617e711edf79a891d46a5`

### `NUC-PNPLA3-009` (`somatic_crispr_cas9` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=1495.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=96.0`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `bf295f65e43d6659af573b2ccc5af6b29dd1e01747d741bac92a98f20dd3fb15`

### `NUC-PNPLA3-010` (`somatic_prime_editing` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=2080.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=97.9`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `f2083900aa93f3c31b5f2aac1de3e61d588e7a0d48c309535c67ac3a52a3d8af`

### `NUC-PNPLA3-011` (`somatic_prime_editing` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=2080.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=97.9`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `aef4a76ab705c7a59b161d3e931c8d2578a900bceaf29f056f4488f9fc6727cc`

### `NUC-PNPLA3-012` (`somatic_prime_editing` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=2080.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=97.9`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `43064dc86e0d29f853cda740323803d06fa901721351c73d7e1350d57cbda9b9`

### `NUC-PNPLA3-001` (`sirna_galnac` · `galnac_conjugate`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=triantennary_high_proxy`, `escape=rate_limiting_endosomal_bottleneck_proxy`, `renal=moderate_hepatic_vs_renal_partition`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_galnac_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `066aaed2464358b1b2033df977239773ac20953a814fc1a41aa74d878c840266`

### `NUC-PNPLA3-004` (`aso_gapmer` · `unconjugated_reference`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=rate_limiting_endosomal_bottleneck_proxy`, `renal=rapid_renal_clearance_unconjugated_risk`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_unconjugated_reference_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `e5dfd2c7a8a5985d9ed09cc2ead6ef63b68a968d3eb5f485240ac8719a85660c`

_Nota: ficha completa de los 12 candidatos disponible en `handoff_wp07_wp08.json`._
