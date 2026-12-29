# Paquete Ejecutivo de Portafolio Pre-G7 — CraftBio (3 Programas Terapéuticos Reales)

> **Portafolio real unificado (`synthetic_pilot=False`, `0` `pass` incondicionales):** **3 programas** (`MASLD` `PNPLA3`, `Cancer` `KRAS` G12D/G12V, `Diabetes+MASLD` `GLP1R/GCGR`), **5 leads priorizados por VOI**, **`17` corridas GPU reales `Boltz-2 v2.2.1`**, **`16` complejos relajados `OpenMM Amber14+OBC2`**, **`13` trayectorias MD 300 K** y **`4` resultados negativos DBTL preservados**.

## 1. Ranking Ejecutivo VOI para Gate G7 (Descomposición Transparente WP-10)

| Rank | Programa | Lead | Modalidad | Utilidad VOI | Evidencia 3D / MD real | FTO | Coste Tier-1/2 G7 | Gates (G4/G5/G6/G7) |
|---:|---|---|---|---:|---|---|---:|---|
| **1** | `PROG-1-PNPLA3-MASLD` | **`PNPLA3-I148M-POS12-5U`** | `sirna_galnac` | **`0.7630`** | ipTM=0.961, MD ΔΔG=`+37.6±4.0` | `medium` | `$45,000` | `conditional_pass` / `conditional_pass` / `conditional_pass` / `pending_experimental` |
| **2** | `PROG-2-KRAS-G12DV-CANCER` | **`KRAS-G12V-P11-5U`** | `sirna` | **`0.7240`** | ipTM=0.954, MD ΔΔG=`+68.2±8.6` | `medium` | `$65,000` | `conditional_pass` / `conditional_pass` / `conditional_pass` / `pending_experimental` |
| **3** | `PROG-3-GLP1R-GCGR-DIABETES-MASLD` | **`DUAL-GG-08`** | `peptide_lipopeptide` | **`0.6420`** | GLP1R `0.951` (`-165`) / GCGR `0.936` (`-163` kcal/mol) | `high` | `$50,000` | `conditional_pass` / `conditional_pass` / `conditional_pass` / `pending_experimental` |
| **4** | `PROG-2-KRAS-G12DV-CANCER` | **`KRAS-G12D-P10-5U-MM13C`** | `sirna` | **`0.6305`** | ipTM=0.955, MD ΔΔG=`+3.1±4.2` | `medium` | `$65,000` | `conditional_pass` / `conditional_pass` / `conditional_pass` / `pending_experimental` |
| **5** | `PROG-3-GLP1R-GCGR-DIABETES-MASLD` | **`DUAL-GG-29`** | `peptide_lipopeptide` | **`0.5710`** | GLP1R `0.956` (`-180`) / GCGR `0.941` (`-179` kcal/mol) | `high` | `$35,000` | `conditional_pass` / `conditional_pass` / `conditional_pass` / `pending_experimental` |

## 2. Escenarios de Asignación Presupuestaria Gate G7 (CRO húmedo)

- **`lean_pilot_100k` (tope `$100,000` → asignado `$95,000`, `2` leads, `2/3` programas):** `PNPLA3-I148M-POS12-5U` ($45,000), `DUAL-GG-08` ($50,000)
- **`core_triad_200k` (tope `$200,000` → asignado `$195,000`, `4` leads, `3/3` programas):** `PNPLA3-I148M-POS12-5U` ($45,000), `KRAS-G12V-P11-5U` ($65,000), `DUAL-GG-08` ($50,000), `DUAL-GG-29` ($35,000)
- **`full_5lead_300k` (tope `$300,000` → asignado `$260,000`, `5` leads, `3/3` programas):** `PNPLA3-I148M-POS12-5U` ($45,000), `KRAS-G12V-P11-5U` ($65,000), `DUAL-GG-08` ($50,000), `KRAS-G12D-P10-5U-MM13C` ($65,000), `DUAL-GG-29` ($35,000)

## 3. Resultados Negativos y Aprendizaje Cerrado DBTL Preservados

- **`NEG-DBTL-KRAS-G12V-P16-MD` (`KRAS-G12V-SIRNA-P16-5U`):** Demoted from top-tier after 300 K OpenMM MD MM/GBSA showed ddG(WT-mut) = -1.57 +/- 5.13 kcal/mol (no catalytic Mg2+ displacement); replaced via DBTL redesign by central-slicer KRAS-G12V-P11-5U (ddG = +68.21 kcal/mol).
- **`NEG-DBTL-TIRZEPATIDE-HLA-DRB1` (`BENCH-TIRZEPATIDE-CLASS`):** Clinical benchmark flagged by Track 2A IEDB HLA-DRB1 (low_immuno=0.1921, verdict=flag), consistent with ~51% clinical ADA in SURPASS trials; guided rational de-immunization of DUAL-GG-08 (0.5117) & DUAL-GG-29 (0.4007).
- **`NEG-DBTL-VEGF165-PEGAPTANIB-G5` (`VEGF165-PEGAPTANIB`):** Global Boltz-2 ipTM=0.5429 remained honest Gate G5 `fail` even after OpenMM Amber14 clash relaxation (12->0 clashes), documenting global ipTM limits on flexible multi-domain proteins + modified aptamers.
- **`NEG-DBTL-CYCPEPTMPDB-B1-CHAMELEONIC` (`CYCPEPTMPDB-1D-CHAMELEONIC-RULE`):** Honest negative result on exact Option B CycPeptMPDB split (315/485): sequence-level chameleonic rules degraded ROC AUC from 0.5985 to 0.5378 (status=uncalibrated_no_improvement_over_1d_baseline); excluded from ranking.
