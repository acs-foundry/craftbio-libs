# Dinámica Molecular 300 K + MM/GBSA Real (`OpenMM 8.6.1` `Aib2`) — `GLP1R` & `GCGR` frente a `Semaglutide`

> **Evidencia dinámica real en GPU RTX 4080 (`synthetic_pilot=False`, `evidence_type=predicted`, `uncalibrated_pending_wp02`):** 5 trayectorias Langevin a `300 K` (`seed=42`, bolsillo ortostérico `12 Å` sin restricciones, cirugía explícita `Aib2` `ΔQ = 0.0 e`, `Amber14 + OBC2`, `Force Group 0` sin restricción de contorno).

| Complejo | Rol | Receptor | `ΔG_MM/GBSA` 300 K (kcal/mol) | `ΔG` 0 K | `<His1→TMD>` 300 K (Å) | RMSF péptido (Å) | `Aib2 ΔQ` (e) |
|---|---|---|---:|---:|---:|---:|---:|
| `GLP1R_SEMAGLUTIDE` | `clinical_positive_control` | `GLP1R` | **`-198.1 ± 3.1`** | `-176.7` | **`2.73`** | `0.49` | `0.0` |
| `GLP1R_DUAL_GG_08` | `designed_dual_agonist_lead` | `GLP1R` | **`-165.1 ± 2.8`** | `-157.8` | **`2.93`** | `0.55` | `0.0` |
| `GCGR_DUAL_GG_08` | `designed_dual_agonist_lead` | `GCGR` | **`-162.5 ± 3.6`** | `-146.8` | **`3.05`** | `0.60` | `0.0` |
| `GLP1R_DUAL_GG_29` | `designed_dual_agonist_lead` | `GLP1R` | **`-180.2 ± 4.6`** | `-171.6` | **`2.87`** | `0.57` | `0.0` |
| `GCGR_DUAL_GG_29` | `designed_dual_agonist_lead` | `GCGR` | **`-178.6 ± 3.4`** | `-173.6` | **`2.96`** | `0.59` | `0.0` |

## Comparativa Dual-Receptor vs Control Clínico (`GLP1R + Semaglutide`)

- **`DUAL-GG-08`:** `ΔΔG(GLP1R vs Semaglutide) = +33.0 ± 4.2 kcal/mol` (`GLP1R -165.1` vs `GCGR -162.5 kcal/mol`, `<His1→TMD>`: `GLP1R=2.93 Å`, `GCGR=3.05 Å`, `retención_dual_300K=True`).
- **`DUAL-GG-29`:** `ΔΔG(GLP1R vs Semaglutide) = +17.9 ± 5.5 kcal/mol` (`GLP1R -180.2` vs `GCGR -178.6 kcal/mol`, `<His1→TMD>`: `GLP1R=2.87 Å`, `GCGR=2.96 Å`, `retención_dual_300K=True`).
