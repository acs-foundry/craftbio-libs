# Ficha de Handoff WP-06 -> WP-07 (PK/PD) y WP-08 (CMC) — mrna_fgf21_masld (FGF21 / MASLD)

> **Alcance:** Solo descriptores in silico (sin recetas húmedas, sin compras ni ejecución experimental). Todas las predicciones biofísicas de entrega están marcadas `uncalibrated_pending_wp02`.

| Candidato | Modalidad | Sistema WP-06 | Tejido | G4 con entrega | Criterio entrega | Riesgos clave |
| :--- | :--- | :--- | :--- | :---: | :--- | :--- |
| `RNA-FGF21-MRNA-CAP1-M1PSI` | `mrna_linear` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `RNA-FGF21-CIRCRNA-PIE-IRES` | `circrna` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `RNA-FGF21-SARNA-SUBGENOMIC` | `sarna` | `lnp_formulation` | `liver` | **conditional_pass** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |
| `RNA-FGF21-MRNA-NEG-UNCAPPED` | `mrna_linear` | `lnp_formulation` | `liver` | **fail** | `wp06_conditional_uncalibrated` | Ningún fallo duro (proxies no calibrados) |

## Variables de entrada para WP-07 (PBPK/PD) y CQAs preliminares para WP-08 (CMC)

### `RNA-FGF21-MRNA-CAP1-M1PSI` (`mrna_linear` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=237.9`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=83.9`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `2852c9e0a8cf4ed5bd3abbb4e8cd327e8e16e79d01f7987e23b435b3ce1bedeb`

### `RNA-FGF21-CIRCRNA-PIE-IRES` (`circrna` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=163.8`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=81.7`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `b892b047d6057ca951412ccb1487e965f27275e7c036c116976696b16163136d`

### `RNA-FGF21-SARNA-SUBGENOMIC` (`sarna` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=189.8`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=85.0`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `a203b1a28def25c8af65fea4411d6f39bf7b04d16d0a479ff691eb949ef22f92`

### `RNA-FGF21-MRNA-NEG-UNCAPPED` (`mrna_linear` · `lnp_formulation`)
- **WP-07 PBPK/PD:** `target_tissue=liver`, `payload_mw_kda=136.825`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=81.2`, `albumin_binding=False`, `asgpr=none`, `escape=favorable_proxy`, `renal=shielded_by_nanoparticle_size`, `repeat_dosing=True`.
- **WP-08 CMC (IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation):** Hydrodynamic diameter 60-100 nm; PDI <= 0.15; Encapsulation efficiency >= 85% (RiboGreen); Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel; RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis).
- **Handoff SHA-256:** `0627a9f34612d73f16615c8b7a1dfc1b13f8e24bc0db7450d6ef572ab51b16e2`
