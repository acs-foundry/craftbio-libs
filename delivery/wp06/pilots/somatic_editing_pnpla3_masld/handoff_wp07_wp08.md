# Ficha de Handoff WP-06 -> WP-07 (PK/PD) y WP-08 (CMC) — somatic_editing_pnpla3_masld (PNPLA3 / MASLD)

> **Alcance:** Solo descriptores in silico (sin recetas húmedas, sin compras ni ejecución experimental). Todas las predicciones biofísicas de entrega están marcadas `uncalibrated_pending_wp02`.

| Candidato | Modalidad | Sistema WP-06 | Tejido | G4 con entrega | Criterio entrega | Riesgos clave |
| :--- | :--- | :--- | :--- | :---: | :--- | :--- |
| `EDIT-PNPLA3-CAS9-FE-01` | `somatic_crispr_cas9` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `EDIT-PNPLA3-BE-01` | `somatic_base_editing` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `EDIT-PNPLA3-PE-01` | `somatic_prime_editing` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `EDIT-PNPLA3-CAS9-FE-02` | `somatic_crispr_cas9` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `EDIT-PNPLA3-BE-02` | `somatic_base_editing` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `EDIT-PNPLA3-PE-02` | `somatic_prime_editing` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `EDIT-PNPLA3-NEG-OFFTARGET-BYSTANDER` | `somatic_crispr_cas9` | `lnp_formulation` | `liver` | **fail** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `OLIGO-PNPLA3-SIRNA_GALNAC-01` | `sirna_galnac` | `galnac_conjugate` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `OLIGO-PNPLA3-ASO_GAPMER-01` | `aso_gapmer` | `unconjugated_reference` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Unconjugated gymnotic PS-ASO has 5-10x lower hepatocyte potency than GalNAc-ASO and higher renal proximal-tubule accumulation. |

## Variables de entrada para WP-07 (PBPK/PD) y CQAs preliminares para WP-08 (CMC)

### `EDIT-PNPLA3-CAS9-FE-01` (`somatic_crispr_cas9` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=1495.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=96.0`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `4eda87de16cd3bd2564763ed94025bef2fde60e9f2f33f3c4ea444276eb39a83`

### `EDIT-PNPLA3-BE-01` (`somatic_base_editing` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=1690.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=96.7`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `cf788629b107f359c276c6bb05d18c49f0356a1090c0fc3a687d94a404d732b9`

### `EDIT-PNPLA3-PE-01` (`somatic_prime_editing` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=2080.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=97.9`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `2f3d4d7e11496e2c282ac68054ccfad020d3d4ba85789e34ecef5cb328b3cd79`

### `EDIT-PNPLA3-CAS9-FE-02` (`somatic_crispr_cas9` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=1495.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=96.0`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `96bf7a859f3d82e6c01d2c9b4651d7a4f66e5dd9bdad56cc10b7e9dd3b47f4ed`

### `EDIT-PNPLA3-BE-02` (`somatic_base_editing` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=1690.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=96.7`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `94cac518b718f4205cd44cbfb5dfbb373b75b9db119f6c06b10df9e500e6e567`

### `EDIT-PNPLA3-PE-02` (`somatic_prime_editing` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=2080.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=97.9`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `148e95357136557c884919235ef49a6b70a38c49401085b0ec9333885fe0b21b`

### `EDIT-PNPLA3-NEG-OFFTARGET-BYSTANDER` (`somatic_crispr_cas9` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=1495.0`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=96.0`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `ccb21103c9a98b13a61c52163e09bd78a94e3f3582a1869287474cd7d8980deb`

### `OLIGO-PNPLA3-SIRNA_GALNAC-01` (`sirna_galnac` · `galnac_conjugate`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=triantennary_high_proxy`, `escape=rate_limiting_endosomal_bottleneck_proxy`, `renal=moderate_hepatic_vs_renal_partition`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_galnac_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `f33bd46e86e9c14480aa4cb97ca1a60ca61cab57587a304a3846a3ff86156e24`

_Nota: ficha completa de los 9 candidatos disponible en `handoff_wp07_wp08.json`._
