# Gate G5 Dual-Receptor Real `Boltz-2 v2.2.1` + `OpenMM Aib2` — `GLP1R` & `GCGR` (RTX 4080)

> **Evidencia 3D real (`synthetic_pilot=False`, `evidence_type=predicted`, `0` `pass` incondicionales):** Los 2 leads de-inmunizados principales (`DUAL-GG-08` y `DUAL-GG-29`) co-plegados en GPU local RTX 4080 con `Aib2` explícito (`ccd: AIB`) frente a los receptores maduros Ensembl GRCh38 **`GLP1R` (406 aa)** y **`GCGR` (405 aa)**, seguidos de relajación `OpenMM 8.6.1 Amber14+OBC2` con cirugía `Aib2` (`ΔQ=0.0 e`). Control positivo clínico de referencia: `GLP1R + Semaglutide` (`ipTM=0.9557`, `pLDDT=90.58`).

| Complejo | Lead | Receptor | `ipTM` | `pTM` | `pLDDT` | `iPDE` (Å) | Contactos `<4.5Å` | `His1→TMD` (Å) | Choques raw→OpenMM | RMSD (Å) | Gate G5 |
|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|---|
| `GLP1R_DUAL_GG_08` | **`DUAL-GG-08`** | `GLP1R` | **`0.9506`** | `0.9067` | `88.34` | `0.859` | `594` | `2.936` | `0 → 0` | `0.0587` | `conditional_pass` |
| `GCGR_DUAL_GG_08` | **`DUAL-GG-08`** | `GCGR` | **`0.9363`** | `0.8953` | `89.12` | `0.817` | `492` | `2.75` | `1 → 0` | `0.0507` | `conditional_pass` |
| `GLP1R_DUAL_GG_29` | **`DUAL-GG-29`** | `GLP1R` | **`0.9562`** | `0.9187` | `87.38` | `0.877` | `477` | `2.768` | `0 → 0` | `0.0604` | `conditional_pass` |
| `GCGR_DUAL_GG_29` | **`DUAL-GG-29`** | `GCGR` | **`0.9410`** | `0.9011` | `88.41` | `0.837` | `592` | `2.698` | `1 → 0` | `0.076` | `conditional_pass` |
