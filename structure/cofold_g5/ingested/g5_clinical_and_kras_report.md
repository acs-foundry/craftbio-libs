# Gate G5 — Co-Folding 3D Real (`Boltz-2 v2.2.1` en RTX 4080): Controles Clínicos (`GLP1R`, `VEGFA`) + Leads Oncológicos `KRAS` G12D / G12V vs WT

> **6 ejecuciones reales verificadas por SHA-256 (`synthetic_pilot=False`, `evidence_type=predicted`, `uncalibrated_pending_wp02`):** 2 controles clínicos positivos (péptido GPCR `GLP1R+Semaglutide` + aptámero ARN `VEGF165+Pegaptanib`) y 4 corridas apareadas de oncología `KRAS` (`G12D` y `G12V` frente a sus controles WT `Gly12` en el lóbulo catalítico `AGO2` MID–PIWI). **0 `pass` incondicionales.**

| Complejo (RTX 4080, `seed=42`, 3 muestras) | Diana / Ind. | `ipTM` | `ligand_ipTM` | `pTM` | `pLDDT` | `iPDE` (Å) | Choques `<2 Å` | Dist. mín Mg²⁺–P | Gate G5 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **Control Clínico: `GLP1R` + Semaglutide** (backbone 31 aa) | `GLP1R` / `diabetes` | `0.9557` | — | `0.9168` | `90.58` | `0.7399` | `1` | — | **`conditional_pass`** |
| **Control Clínico: `VEGF165` homodímero + Pegaptanib** (aptámero 27 nt) | `VEGFA` / `diabetes` | `0.5429` | — | `0.5867` | `78.41` | `2.8835` | `12` | — | **`fail`** |
| **`KRAS` G12D lead (`P15-NAT`) + ARNm `c.35G>A`** | `KRAS` / `cancer` | `0.9458` | `0.8712` | `0.9559` | `90.71` | `0.6844` | `5` | `3.43 Å` | **`conditional_pass`** |
| Control WT `KRAS` `Gly12` (`P15-NAT`, wobble `G:U` pos. 15) | `KRAS` / `cancer` | `0.9501` | `0.8945` | `0.9622` | `88.21` | `0.5842` | `7` | `3.58 Å` | **`fail`** |
| **`KRAS` G12V lead (`P16-5U`) + ARNm `c.35G>T`** | `KRAS` / `cancer` | `0.9654` | `0.881` | `0.9737` | `90.87` | `0.4967` | `8` | `5.96 Å` | **`fail`** |
| Control WT `KRAS` `Gly12` (`P16-5U`, choque `A:G` pos. 16) | `KRAS` / `cancer` | `0.9622` | `0.8865` | `0.9709` | `89.29` | `0.5137` | `4` | `4.23 Å` | **`conditional_pass`** |

## Deltas Apareados `KRAS` Mutante vs WT (`AGO2` MID–PIWI)
- **G12D (`P15-NAT`, mismatch WT = wobble `G:U` pos. 15):** $\Delta\text{ipTM}=-0.0043$, $\Delta\text{ligand\_ipTM}=-0.0233$, $\Delta\text{R-T ipTM}=-0.0038$, choques mut vs WT = `[5, 7]`, desplazamiento Mg²⁺ = `0.15 Å`.
- **G12V (`P16-5U`, mismatch WT = choque `A:G` pos. 16):** $\Delta\text{ipTM}=+0.0032$, $\Delta\text{ligand\_ipTM}=-0.0055$, $\Delta\text{R-T ipTM}=+0.0032$, choques mut vs WT = `[8, 4]`, desplazamiento Mg²⁺ = `-1.73 Å`.
