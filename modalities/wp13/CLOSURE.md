# Cierre Integral del Plan In Silico CraftBio (WP-01 a WP-13)

- **Repositorio:** `craftbio-libs` (árbol de trabajo local; sin commit ni push; cero modificaciones en repositorios de apps externas ni en `craftbio-daemon`).
- **Ámbito verificado:** exclusivamente terapéuticas humanas in silico para **diabetes**, **MASLD** y **cáncer** sobre las **47 dianas humanas** de `schemas/pnt/v1/human_target_allowlist.json`.
- **Invariantes intactos en todo el plan:** solo descriptores/PNT (cero compras, síntesis, envíos, presentaciones regulatorias ni ejecución húmeda), `ComplianceGate`, `somatic_only=true`, vectores existentes no replicativos, privacidad local sin PII, dirección estricta de dependencias `privado → público`, separación de 3 escalas energéticas (Turner-2004 / BiomolCraft 2D / CG 3D) y honestidad Gate G5 (`predicted != measured`; **0 `pass` incondicionales** en G4–G10 sin datos experimentales G7).

---

## 1. Mapa completo de entregas WP-01..WP-13

| WP | Paquete / CLI | Esquemas / Artefactos clave | Estado real de calibración / Gate |
| :---: | :--- | :--- | :--- |
| **WP-01** | `craftbio_pnt` / `craftbio-pnt` (Python + Rust) | `schemas/pnt/v1/` (8 JSON Schemas v1.0.0, allowlist 47 dianas, 2 PNT piloto, ADR-0001) | Fundamento verificado (`python == rust` SHA-256) |
| **WP-02** | `craftbio_bench` / `craftbio-bench` | `benchmarks/wp02/` (6 datasets v1.0, splits anti-leakage, línea base 9 tracks, protocolo ciego GLP1R + PNPLA3) | Calibración parcial (`conditional_wp02`); exclusión dura de AdmetCraft QSAR y SeqCraft solubilidad en péptidos |
| **WP-03** | `craftbio_discover` / `craftbio-discover` | `discovery/wp03/` (scope guard único, catálogos péptidos + GRCh38, pilotos GLP1R y PNPLA3) | G2/G3 `conditional_pass`; PathCraft `uncalibrated_pending_wp02`; ML actividad bloqueado sin etiquetas |
| **WP-04** | `craftbio_develop` / `craftbio-develop` | `developability/wp04/` (12 endpoints con AD/incertidumbre/abstención, índice 47 genes, TepitoPe, Gate G4) | G4 `conditional_pass`/`fail`; `pep_mhc1_immunogenicity=not_evaluated`; `full_grch38_verified=False` |
| **WP-05** | `craftbio_rna` / `craftbio-rna` | `design/wp05/` (`turner2004.py`, mRNA/circRNA/saRNA, oligos posicionales, edición somática, aptámeros, 3 pilotos) | G3/G4 `conditional_pass`/`fail`; sin pseudoknots ni $\Delta G$ de `m1Ψ`/`2'-OMe`/`LNA` |
| **WP-06** | `craftbio_delivery` / `craftbio-delivery` | `delivery/wp06/` (LNP, conjugados, 7 vectores gobernados, reevaluación G4 `--with-delivery` en 5 pilotos) | `delivery_criterion` real pero proxies `uncalibrated_pending_wp02`; 0 `pass` incondicional |
| **WP-07** | `craftbio_pkpd` / `craftbio-pkpd` | `pkpd/wp07/` (PBPK 7 compartimentos, TMDD, ASGPR-RISC, puente `omics-analyst`, calibración $t_{1/2}$, Gate G6) | $t_{1/2}$ calibrado (`MAE 0.321–0.365 log10(h)`, $n=12\text{–}14$); EC50/$K_p$/$f_{\text{esc}}$/ADA `uncalibrated_pending_wp02` |
| **WP-08** | `craftbio_cmc` / `craftbio-cmc` | `schemas/pnt/v1.1/production_pnt.schema.json`, `cmc/wp08/` (rutas, QC/CoA, tech transfer, `ProductionPNT`, Gate G8) | CoA 100% `pending_measurement`; presupuestos son supuestos; `PURCHASE_GUARD_VIOLATION` en Python+Rust |
| **WP-09** | `craftbio_regulatory` / `craftbio-regulatory` | `regulatory/wp09/` (catálogo 17 guías FDA/EMA/ICH, 12 familias patentes FTO, 11 NCT, eCTD M3, Gate G9) | Descriptor técnico (NO asesoría legal/regulatoria/inversión); conectores live en sandbox = `connector_unavailable` |
| **WP-10** | `craftbio_orchestrator` / `craftbio-campaign` | `schemas/pnt/v1.2/campaign_state.schema.json`, `orchestration/wp10/` (DBTL G0–G10, 48 ModelCards, 14 alertas deriva, VOI, MCP read-only) | G7 `pending_experimental`; G10 `conditional_pass`; manifiesto `craftbiod` listo (`--dry-run`) |
| **WP-11** | `craftbio_interop` / `craftbio-interop` | `schemas/contract/v1/contract_envelope.schema.json` (soporte Rust), `interoperability/wp11/` (matriz 19×23, 8 solapamientos, auditoría 65 históricos, ADR-0003) | `dependency_direction_clean=true` (0 violaciones); 64/65 conformes + 1 histórico (`handoff_wp11.json`) conservado como no conforme |
| **WP-12** | `craftbio_struct` / `craftbio-struct` | `structure/wp12/` (inventario real, CG-3D ARN/péptido, $\Delta G_{\text{open}}$ exacto, complejos + stub Boltz-2/Chai-1, membranas HH/$\mu_H$, Gate G5 en 5 pilotos) | G5 `conditional_pass` (43) / `fail` (4) / `pass` (0); `predicted != measured`; propuesta BiomolCraft/DockCraft no aplicada |
| **WP-13** | `craftbio_modalities` / `craftbio-modalities` | `modalities/wp13/` (6 fichas, revisión seguridad, 6 benchmarks anti-leakage `synthetic_labeled_v1`, 6 pilotos + KRAS/cáncer + PNPLA3/oligo, `handoff_cierre.json`) | 6/6 splits `zero_leakage_verified=True`; estado experimental real `not_evaluated` (`uncalibrated_pending_wp02`); 0 `pass` incondicional |

---

## 2. Cobertura final por modalidad terapéutica

| Modalidad | Diseño | Estructura / Accesibilidad (WP-12) | Developability / Entrega / PK / CMC / Reg | Benchmark anti-leakage | Estado real de calibración |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Péptidos lineales / cíclicos / D-aa / N-Me / stapled | WP-03 | Plantilla hélice/anillo + GBSA/ANM + $\mu_H$ | WP-04/06/07/08/09 (AdmetCraft/SeqCraft excluidos) | WP-02 / WP-04 / WP-07 | Parcial (`conditional_wp02` proteólisis/TepitoPe/$t_{1/2}$; MHC-I `not_evaluated`) |
| Péptidos conjugados (C18/GalNAc/AOC) | WP-06 + **WP-13** | $\mu_H$ + farmacóforo posicional | WP-04/06/07/08/09 | **WP-13** (`synthetic_labeled_v1`) | `not_evaluated` / `uncalibrated_pending_wp02` |
| siRNA-GalNAc / ASO gapmer | WP-03 + WP-05 | CG-3D + $\Delta G_{\text{open}}$ + Ago2/RNase H | WP-04/06/07/08/09 | WP-02 / WP-04 / WP-07 | Parcial (estabilidad/inmuno/off-target 47 genes; IC50/$f_{\text{esc}}$ sin calibrar) |
| mRNA lineal / circRNA / saRNA avanzados | WP-05 + **WP-13** | Abstención 3D $>320\text{ nt}$ + ventanas $\le 120\text{ nt}$ + LNP HH | WP-04/06/07/08/09 | WP-04 + **WP-13** (`synthetic_labeled_v1`) | `not_evaluated` / `uncalibrated_pending_wp02` |
| Edición ADN somática (Cas9/BE/PE) | WP-03 + WP-05 | CG-3D + R-loop/PAM/PBS-RTT + stub co-fold | WP-04/06/07/08/09 (`somatic_only=True`) | WP-02 / WP-04 | Parcial (reglas bystander; eficiencia/indels/translocaciones sin calibrar) |
| Edición ARN somática (`ADAR` / `RfxCas13d`) | **WP-13** | $\Delta G_{\text{open}}$ + escudos bystander G–A + off-target 47 genes | `somatic_only=True` + WP-04 innata | **WP-13** (`synthetic_labeled_v1`) | `not_evaluated` / `uncalibrated_pending_wp02` |
| Aptámeros (N30/N40, truncados, G4) | WP-05 + **WP-13** | CG-3D tallo/G4 + SASA epítopo + stub co-fold | WP-04/06/07/08/09 (`PEG40k`) | **WP-13** (`synthetic_labeled_v1`) | `not_evaluated` / `uncalibrated_pending_wp02` |
| Casetes AAV gobernados (serotipos existentes) | WP-05/06 + **WP-13** | Descriptor superficie sin alterar tropismo/replicación | Presupuesto exacto pb + WP-06/08/09 | **WP-13** (`synthetic_labeled_v1`) | `not_evaluated` / `uncalibrated_pending_wp02` |
| Bibliotecas combinatorias (péptidos y oligos) | WP-03 + **WP-13** | Cardinalidad, diversidad 3-mer y novedad exactas (`computed`) | WP-01 allowlist + `ComplianceGate` por miembro | **WP-13** (`synthetic_labeled_v1`) | `not_evaluated` (ML actividad bloqueado sin datos etiquetados) |

---

## 3. Limitaciones acumuladas (declaración íntegra)

1. **Sin validación experimental húmeda (Gate G7 = `pending_experimental`):** 100% de los CoA de WP-08 son `pending_measurement`, 0 candidatos alcanzan `pass` incondicional en G4–G10.
2. **Calibración experimental pendiente en las 6 modalidades WP-13:** los datasets v1.0 de WP-13 son `synthetic_labeled_v1` únicamente para validar los splits anti-leakage y el harness `craftbio-bench`; su estado experimental real es `not_evaluated`.
3. **Cobertura genómica/inmunológica incompleta:** el índice off-target opera sobre el prototipo de 47 genes (`full_grch38_verified=False`) por ausencia de FASTA completo de GRCh38 en el entorno; `pep_mhc1_immunogenicity=not_evaluated`.
4. **Física estructural y biofísica:** Turner-2004 no modela pseudoknots (`tevopreQ1`), coordinación $\text{Mg}^{2+}/\text{K}^+$ ni parámetros $\Delta G$ de `m1Ψ`/`2'-OMe`/`2'-F`/`LNA`; la estructura 3D es coarse-grained; `Boltz-2`/`Chai-1` están en `is_stub=True`; no hay MD explícita ARN-$\text{Mg}^{2+}$ ni bicapa lipídica en la suite offline; `f_esc`, $K_d$, $\text{EC}_{50}$, $K_p$ y ADA/NAb siguen `uncalibrated_pending_wp02`.
5. **Exclusiones permanentes y fronteras:** `AdmetCraft` QSAR y `SeqCraft` solubilidad siguen excluidos en péptidos; `handoff_wp11.json` histórico se mantiene sin reescribir como no conforme; el manifiesto `craftbiod_registry_manifest.json` permanece en `--dry-run`; las propuestas a `BiomolCraft`/`DockCraft` no se han aplicado en repositorios externos.

---

## 4. Backlog priorizado para Gate G7 e iteraciones futuras

- **P0-1 (Validación húmeda G7 prioritaria por VOI WP-10):** ejecutar la ronda G7 priorizada (GLP1R cAMP/HSA/proteólisis, PNPLA3 hepatocitos knockdown/editing, FGF21 IVT/LNP DLS/EE%/RNase R, VEGFA SPR/CD) e ingerir los resultados locales anonimizados vía `craftbio-campaign ingest-g7` para recalibración anti-leakage real.
- **P0-2 (FASTA humano GRCh38 completo):** montar Ensembl GRCh38 cDNA/genoma vía `--grch38-fasta` para elevar el escáner off-target de 47 genes a `full_grch38_verified=True` en siRNA, ASO, Cas9, ADAR y Cas13.
- **P0-3 (Curación de cohortes experimentales públicas/locales):** incorporar datasets etiquetados reales de MHC-I peptídico (IEDB), DLS/EE%/transfección LNP, captación GalNAc, títulos NAb/transducción AAV, traducción circRNA/IRES y edición ADAR/Cas13 para sustituir `not_evaluated` por calibraciones WP-02 verificadas.
- **P1-1 (Motores estructurales externos y parches en apps):** instalar pesos opt-in de `Boltz-2`/`Chai-1` y aplicar los parches documentados en `structure/wp12/biomolcraft_dockcraft_extension_proposal.md` dentro de `BiomolCraft` y `DockCraft`.
- **P1-2 (Activación operativa en `craftbiod`):** decisión explícita del operador para ejecutar `craftbio-interop registry-install --apply --confirm-install` y validar la consulta MCP en vivo desde `craftbio-daemon` (mantenido en `--dry-run` por decisión expresa del operador).

---

## 5. Endurecimiento operativo aplicado tras la valoración global WP-01..WP-13

- **Congelación de contrato (`craftbio-contract/1.0`):** sellado en `schemas/contract/v1/FREEZE.md` y `schemas/contract/v1/CHECKSUMS.sha256` (verificado en CI y tests).
- **Reproducibilidad de entorno:** `environment_manifest.json` + `scripts/verify_environment.py` (versiones de Python, `rustc`/`cargo`, `Cargo.lock` SHA-256, `pytest`, `jsonschema`, los 7 binarios CraftBio + `craftbiod`).
- **CI reproducible y verificación offline:** `.github/workflows/craftbio-wp01-wp13-ci.yml` + `scripts/ci_verify_all.sh` (8 etapas: sello de contrato, `rustfmt --edition 2024 --check`, `cargo test` + `clippy -D warnings`, `pytest`, `docs-check`, 43/43 ledgers Rust, `ContractEnvelope` Rust y 0 cachés).
- **Paridad viva contra binarios reales de apps:** `python/tests/test_live_app_binary_parity.py` (verifica en vivo `biomolcraft-cli`, `genecraft-cli`, `seqcraft-cli`, `admetcraft-cli`, `dockcraft-cli`, `chemcraft-cli`, `pathcraft-cli`).
- **Preparación de montaje GRCh38 completo:** `scripts/mount_grch38_index.py` (audita FASTA local, latencia y `full_grch38_verified`, exigiendo ≥20 000 transcritos con `--require-full-grch38`).
- **Gobernanza Git (conforme a `AGENTS.md`):** rama `feat/wp01-wp13-in-silico-pipeline` con commits locales separados, `Co-Authored-By:` y etiquetas locales (`craftbio-contract-v1.0.0`, `wp01-wp13-in-silico-v1.0.0`, `wp01-wp13-in-silico-v1.1.0`), sin push directo ni commits directos en `main`.

---

## 6. Actualización empírica real aplicada (`v1.1.0`, tras orden priorizado)

1. **Transcriptoma humano completo Ensembl GRCh38 verificado (`full_grch38_verified=True`):**
   - Descargado y verificado fuera de git en `/home/acs/Datos/CraftBio/references/grch38/Homo_sapiens.GRCh38.cdna.all.fa.gz` (`175.3 MB`, licencia Apache-2.0, `CHECKSUMS` Ensembl exacto `22380 179589`, SHA-256 `683eb19310c40bf1396e4718f45afa2ce86755717c0990f47a171f535d248ea1`).
   - `Grch38OffTargetIndex` actualizado con modo de memoria acotada `compact_buffer_pigeonhole` + parseo de cabeceras Ensembl `gene_symbol:<SYM>` (paridad bit-a-bit con `inverted_7mer` verificada en tests).
   - Auditoría real ejecutada y sellada en `developability/wp04/references/grch38_full_transcriptome_mount_audit.json` (`craftbio-contract/1.0`, verificado en Python y Rust): **`465 769` transcritos humanos (`1 276 790 359` pb)**, `build=14.1 s`, `query=13.6–16.5 s`. Hallazgo científico real: las guías piloto sintéticas de PNPLA3 (`AGGTGATCTTCTGGATCCTG`, `CCAGAAGATCACCTGCTCCA`) que tenían `0` hits en el prototipo de 47 genes revelan en el transcriptoma completo **116 hits en `HADHB` (2mm/0 seed mm)** y **8 hits en `MLLT1`/`GRID1`**, confirmando empíricamente el rigor de haber bloqueado `pass` incondicional en WP-04. Un 20-mer auténtico de `PNPLA3` (`AGCGCGGCTGGAGCTTGTCC`) clasifica correctamente **27 isoformas `PNPLA3`** como *on-target*.
2. **Calibración empírica real de MHC Clase I humano sobre NIH IEDB (`iedb_human_mhci_9mer_v1`):**
   - Curado desde la API pública de NIH/NIAID IEDB (`CC0-1.0 / Public Domain`, filtro estricto `NCBITaxon:9606` *Homo sapiens*, `real_experimental_data=True`, `synthetic=False`, `0` conflictos): **`n=199` ensayos experimentales únicos de 9-mers** en `HLA-A*02:01` (62+/87−), `HLA-A*24:02` (10+/6−) y `HLA-B*07:02` (15+/19−), guardados en `developability/wp04/datasets/iedb_human_mhci_9mer_v1.jsonl` + manifiesto con SHA-256.
   - Evaluado con matriz fija publicada Rammensee (1999) / SYFPEITHI + calibración Platt (1999) ajustada exclusivamente en el split de calibración anti-leakage (agrupado por proteína fuente UniProt + Jaccard 3-mer ≥ 0.35; `80` clústeres, `scaffold_overlap=0`, `max_cross_split_kmer_jaccard=0.2727`): en el test independiente (`n_test=129`) obtiene **ROC AUC = `0.8865` (`IC95 [0.8325, 0.9399]`)**, **PR AUC = `0.8774`**, **ECE = `0.1145`**, **Brier = `0.1501` (`IC95 [0.1219, 0.1824]`)**, **cobertura split-conformal = `93.80%`** (`α=0.10`, nominal 90%) y **Top-10 Precision = `1.000` (`EF@10 = 2.39x`)**.
   - Sellado en `developability/wp04/calibration/iedb_mhci_benchmark_results.json` (`craftbio-contract/1.0`, verificado Python y Rust) y `iedb_mhci_benchmark_report.md`, con bandera opt-in `enable_iedb_mhci_3allele_screen=True` en `assess_peptide_candidate`. Mantiene estado honesto **`conditional_wp02`** (solo 3 alelos HLA-I y 9-mers L-aa; no sustituye a NetMHCpan/MHCflurry pan-alelo ni a PBMC/MAPPs en G7).
3. **Qué sigue estrictamente pendiente (sin simular):**
   - Fusión a `main` y `git push` (requieren revisión escrita de Claude sobre `H-003` y autorización expresa de SM).
   - Validación húmeda experimental Gate G7 (`pending_experimental`) y cohortes experimentales reales para LNP, GalNAc, AAV, circRNA, ADAR/Cas13 y aptámeros (`not_evaluated` / `uncalibrated_pending_wp02`).
   - Instalación opcional del manifiesto `craftbiod` (mantenido en `--dry-run`) y parches propuestos a `BiomolCraft`/`DockCraft` (sin aplicar fuera de `craftbio-libs`).

Ver hashes exactos de cierre WP-01..WP-13 en [`handoff_cierre.json`](handoff_cierre.json) (verificado Python y Rust `ContractEnvelope`).
