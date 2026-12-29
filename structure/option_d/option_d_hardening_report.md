# Opción D — Endurecimiento Estructural ARN (Pseudoknots + $\Delta G$ Modificado) e Integración Operativa Live

> **Resumen auditable:** Escala termodinámica extendida separada (`turner_2004_modified_pk_kcal_mol`, `uncalibrated_pending_wp02`): **`5/5`** clasificaciones de pseudoknot H-type exactas (incluido `hTERC` humano PDB `1YMO` con 6 pb P2b + 9 pb P3) y **`3` dúplex clínicos modificados** (`m1Psi`, `2'-OMe`, `2'-F`, `2'-MOE`, `LNA`, `PS`). Contrato MCP solo lectura WP-10 verificado (`6/5` herramientas OK, mutación rechazada `-32601`). **`0` `pass` incondicionales.**

## 1. Plegado Extendido Turner-2004 (Pseudoknots H-Type + Bases Modificadas)

| Caso | Diana / Ind. | Modificaciones | MFE canónico | $\Delta\Delta G_{\text{PK}}$ | $\Delta\Delta G_{\text{mod}}$ | MFE extendido | Pseudoknot | Estructura extendida |
|---|---|---|---:|---:|---:|---:|---|---|
| `OPT-D-PK-HTERC-1YMO` | `TP53` / `cancer` | ninguna | `-9.77` | `-8.80` | `0.00` | **`-18.57`** | **Sí** (9 pb) | `((((((........[[[[[[[[[))))))........]]]]]]]]].` |
| `OPT-D-PK-5PRIME-CTRL` | `KRAS` / `cancer` | ninguna | `-11.05` | `-10.39` | `0.00` | **`-21.44`** | **Sí** (6 pb) | `[[[[[[...((((((]]]]]]....))))))` |
| `OPT-D-HAIRPIN-UUCG-NEG` | `GLP1R` / `diabetes` | ninguna | `-7.34` | `0.00` | `0.00` | **`-7.34`** | No | `((((....))))` |
| `OPT-D-MOD-PEGAPTANIB` | `VEGFA` / `diabetes` | 2'-OMe, 2'-F | `-1.86` | `0.00` | `-2.56` | **`-4.42`** | No | `((((((.(((....))).))...))))` |
| `OPT-D-MOD-FGF21-M1PSI` | `FGF21` / `MASLD` | m1Psi | `-5.02` | `0.00` | `-0.30` | **`-5.32`** | No | `..........................................((((....` |

## 2. Estabilidad de Dúplex Químicamente Modificados (Oligonucleótidos Clínicos)

| Caso | Fármaco / Oligo | Modificaciones | $\Delta G$ canónico | $\Delta\Delta G_{\text{mod}}$ | $\Delta G$ modificado | $\Delta T_m$ aprox. (°C) |
|---|---|---|---:|---:|---:|---:|
| `OPT-D-DUP-INCLISIRAN` | Inclisiran GalNAc-siRNA Duplex (2'-OMe + 2'-F + terminal PS) | 2'-OMe, 2'-F, PS | `-28.54` | `-3.79` | **`-32.33`** | `+8.0` |
| `OPT-D-DUP-OLEZARSEN` | Olezarsen 5-10-5 2'-MOE Gapmer ASO Duplex (2'-MOE + full PS) | 2'-MOE, PS | `-31.62` | `-2.66` | **`-34.28`** | `+5.6` |
| `OPT-D-DUP-DANVATIRSEN` | Danvatirsen 3-10-3 cEt/LNA Gapmer ASO Duplex (LNA + full PS) | LNA, PS | `-25.41` | `-5.09` | **`-30.50`** | `+10.7` |

## 3. Verificación MCP Solo Lectura WP-10 y Estado de Repositorios Compañeros

- **Servidor MCP WP-10 (`craftbio-campaign-readonly-mcp`, protocolo `2024-11-05`):** `6` herramientas solo lectura (`campaign_status, campaign_gates, model_registry, drift_alerts, next_round_proposal, executive_portfolio`), `6` recursos, `all_readonly_tools_passed=True`, rechazo de mutación (`-32601`) = `True`.
- **Registro central congelado intacto:** `n_models=48`, `n_drift_alerts=14`.

| Repositorio | Rama / versión | Commit | Binario instalado | Estado de integración |
|---|---|---|---|---|
| `BiomolCraft` | `feat/wp12-rna-duplex-gbsa-hairpin` | `77911c2` | `biomolcraft-cli` | `local_feature_branch_verified_pending_user_merge_approval` |
| `DockCraft` | `feat/wp12-nucleic-typing-cofold` | `a77d6fa` | `dockcraft-cli` | `local_feature_branch_verified_pending_user_merge_approval` |
| `craftbio-daemon (private consumer)` | `installed_operator_binary` | `v0.1.0` | `craftbiod` | `external_private_consumer_never_modified_by_craftbio_libs` |

## 4. Huecos Explícitos que Persisten
- Extended Turner-2004 H-type pseudoknot penalties (Dirks & Pierce 2003) and modified-base ddG increments (m1Psi, 2'-OMe, 2'-F, 2'-MOE, LNA, PS) are literature biophysical parameters tagged `uncalibrated_pending_wp02`; UV melting calibration & Gate G7 remain required.
- Complex kissing-loop / non-H-type pseudoknots, divalent Mg2+ tertiary folding, and full atomistic MD are NOT modeled.
- External optional engines ViennaRNA (`RNAfold`), `Boltz-2`, and `Chai-1` are NOT installed in this environment; all co-folding remains explicitly stub/dry-run with zero fabricated 3D predictions.
- Merging & pushing `BiomolCraft` (`feat/wp12-rna-duplex-gbsa-hairpin`), `DockCraft` (`feat/wp12-nucleic-typing-cofold`), and `craftbio-libs` Option A/B/C/D branches to `main`/`origin` awaits explicit user confirmation.
