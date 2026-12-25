# WP-02 — Benchmark por Modalidad y Validación Prospectiva Ciega (`craftbio-bench`)

> **Ámbito estricto:** Terapéuticas humanas *in silico* para **`diabetes`**, **`MASLD`** y **`cancer`** (modalidades de péptidos y ácidos nucleicos: siRNA, ASO, mRNA y edición somática). Solo descriptores y PNT; sin ejecución experimental, compras ni envíos. Reutiliza íntegramente los contratos WP-01 (`schemas/pnt/v1/`, allowlist de 47 dianas humanas y ledger SHA-256 verificable en Python y Rust).

## Estructura de entregables

```text
benchmarks/wp02/
├── README.md                              # Esta guía (uso, datasets, limitaciones, WP-03)
├── CAPABILITY_MATRIX.md                   # Matriz app × modalidad × endpoint × estado
├── capability_matrix.json                 # Versión machine-readable de la matriz
├── configs/
│   └── baseline_wp02.json                 # Configuración reproducible (9 tracks + 8 no evaluables)
├── datasets/
│   ├── manifest.json                      # Versionado, licencias, citas y hashes SHA-256
│   ├── peptides_proteolysis_bro5_v1.jsonl # n=28 (diabetes/MASLD/cancer)
│   ├── peptides_halflife_regression_v1.jsonl # n=12 regresión t1/2 plasma (dominio pequeño → péptido)
│   ├── nucleic_sirna_aso_triage_v1.jsonl  # n=24 ventanas mRNA siRNA/ASO
│   ├── nucleic_offtarget_specificity_v1.jsonl # n=24 especificidad off-target local
│   ├── nucleic_offtarget_reference_panel.fasta # Panel FASTA de 10 genes humanos del ámbito
│   ├── nucleic_somatic_guides_v1.jsonl    # n=20 guías CRISPR somáticas (SpCas9 / Cas12a)
│   └── nucleic_mrna_leader_audit_v1.jsonl # n=20 líderes 5'-UTR / Kozak / motivos TLR7/8-G4
├── baseline/
│   ├── baseline_results.json              # Resultados completos por track + auditoría de splits
│   ├── baseline_metrics.csv               # Tabla plana de métricas
│   ├── baseline_report.md                 # Informe legible con ECE/Brier/AD/cobertura/huecos
│   └── baseline_ledger.jsonl              # Ledger WP-01 (27 entradas: 9 ModelCard, 9 EvidenceItem, 9 GateDecision G10)
└── prospective/
    ├── PROSPECTIVE_PROTOCOL.md            # Protocolo ciego pre-registrado + tablas bloqueadas
    ├── protocol_peptide_blind_glp1r.pnt.json  # ProtocolPNT WP-01 (diabetes / GLP1R)
    ├── protocol_nucleic_blind_pnpla3.pnt.json # ProtocolPNT WP-01 (MASLD / PNPLA3)
    ├── locked_predictions.json            # Predicciones bloqueadas con `lock_sha256` (sin resultados húmedos)
    └── prospective_ledger.jsonl           # Ledger WP-01 (8 entradas: 2 ProtocolPNT, 2 ModelCard, 2 EvidenceItem, 2 GateDecision G7)
```

---

## 1. Comandos CLI reproducibles

> Usa el entorno Python con `jsonschema` (o añade `python/` a `PYTHONPATH` tras `pip install -e python/`). Todos los comandos respetan `CRAFT_DATA_DIR` (por defecto `~/Datos/CraftBio` para el modelo QSAR de `admetcraft-cli`).

```bash
export PYTHONPATH=/home/acs/Projects/dev/data/craftbio-libs/python

# 1. Comprobar prerrequisitos WP-01 y binarios reales de CraftBio
python3 -m craftbio_bench check-prereqs

# 2. Verificar hashes SHA-256, alcance WP-01 y cero fuga (anti-leakage) en todos los datasets
python3 -m craftbio_bench verify-datasets \
  --manifest benchmarks/wp02/datasets/manifest.json

# 3. Ejecutar el benchmark de línea base reproducible (JSON, CSV, Markdown + ledger WP-01)
python3 -m craftbio_bench run \
  --config benchmarks/wp02/configs/baseline_wp02.json \
  --out-dir benchmarks/wp02/baseline

# 4. Verificar el ledger de línea base con el validador WP-01 (Rust y Python)
./target/debug/craftbio-pnt ledger verify benchmarks/wp02/baseline/baseline_ledger.jsonl
python3 -m craftbio_pnt ledger verify benchmarks/wp02/baseline/baseline_ledger.jsonl

# 5. Pre-registrar y bloquear el paquete de validación prospectiva ciega (1 péptido + 1 siRNA)
python3 -m craftbio_bench prospective-lock \
  --out-dir benchmarks/wp02/prospective

# 6. Verificar integridad criptográfica del paquete ciego antes de cualquier desenmascaramiento
python3 -m craftbio_bench prospective-verify \
  --package-dir benchmarks/wp02/prospective
./target/debug/craftbio-pnt ledger verify benchmarks/wp02/prospective/prospective_ledger.jsonl

# 7. Evaluación separada (SOLO cuando existan resultados experimentales externos aprobados)
python3 -m craftbio_bench prospective-evaluate \
  --package-dir benchmarks/wp02/prospective \
  --outcomes /ruta/a/resultados_experimentales_aprobados.json
```

---

## 2. Datasets versionados, procedencia, licencias y splits anti-leakage

Ningún dataset utiliza splits aleatorios. Todos los splits son deterministas con semilla fija (`20261225`) tras clustering union-find:
- **Péptidos (`scaffold_and_kmer_jaccard_cluster`):** une registros con el mismo `scaffold_group` o similitud Jaccard de 3-mers $\ge 0.35$.
- **Ácidos nucleicos (`gene_and_seed_cluster`):** une registros por gen diana humano (`human_target`) y por semilla 7-mer (nt 2–8), garantizando **0 solapamiento** de IDs, clusters, scaffolds y genes entre calibración y test (`zero_leakage_verified=true`).

| Dataset (`v1.0.0`) | Modalidad | n (lit / sint) | Split (cal/test) | Licencia | SHA-256 |
| :--- | :--- | :---: | :---: | :--- | :--- |
| `peptides_proteolysis_bro5_v1.jsonl` | Péptidos | 28 (8 / 20) | 11 / 17 (19 clusters) | MIT/Apache-2.0 + Public-Domain/CC-BY-4.0 | `c1ddfec1f71c4fd05e41d8e2c02766fef9bd8e14c421d72cb602a6476229430c` |
| `peptides_halflife_regression_v1.jsonl` | Péptidos PK ($t_{1/2}$) | 12 (8 / 4) | 4 / 8 (10 clusters) | MIT/Apache-2.0 + Public-Domain/CC-BY-4.0 | `515f63de26a9d922e742ac1c912e86ef1b789d0bd426793204223520bc00a738` |
| `nucleic_sirna_aso_triage_v1.jsonl` | siRNA / ASO | 24 (1 / 23) | 8 / 16 (11 clusters) | MIT/Apache-2.0 + CC-BY-4.0 | `2797aeb5b8fbb49e468e28dd485dbc3a7eb37b261cb420e4bad039f2626bf19d` |
| `nucleic_offtarget_specificity_v1.jsonl` | Off-target local | 24 (7 / 17) | 10 / 14 (10 clusters) | MIT/Apache-2.0 + Public-Domain | `9a8bc079d6bb44de6b82651921f746005022fb65e29e84b9eb6a91cbba086ea9` |
| `nucleic_offtarget_reference_panel.fasta` | Panel FASTA (10 genes) | 10 secuencias | Compañero | MIT/Apache-2.0 + Public-Domain | `489fd0ae90b8f7c26c9be69cd0cc79eea09e31a987158fbbc26592caad556daf` |
| `nucleic_somatic_guides_v1.jsonl` | CRISPR somático | 20 (4 / 16) | 8 / 12 (9 clusters) | MIT/Apache-2.0 + Public-Domain | `e0f674b0914ae733b6b1464721a1bbdf773bdf9c77c6e220476876f536226788` |
| `nucleic_mrna_leader_audit_v1.jsonl` | mRNA 5'-UTR / líder | 20 (2 / 18) | 8 / 12 (5 clusters) | MIT/Apache-2.0 + Public-Domain | `c6c6048729a55acf6cef81c54d1f9b4f059273588217d62223438254df7ae5ff` |

Artefactos públicos locales de referencia adicional citados (solo lectura, no modificados):
- `admetcraft_tdc_v1.json` (v1.1.0, TDC MIT/CC-BY-4.0): SHA-256 `b668a4225a506fcf10cbd009b4e1bebd394cafcfd1e8abcf5712be3f339299f3`.
- Study cards públicas de `craftbio-curator`: `semaglutide_glp1r_ckd_mash_pk.study_card.yaml` (`a61ed060b09bafb81f955d9fe3ebb29069bcf3cf0893e31dd549af16d3cdc4df`) e `inclisiran_pcsk9_sirna_galnac.study_card.yaml` (`1571522f4a6a6eaa1de2b1881bb119e08b2f8d88379a69e43980d27059a705b1`).

---

## 3. Dominio de aplicabilidad, abstención y limitaciones por modelo

| App / Modelo | Dominio de aplicabilidad (AD) declarado | Abstención nativa | Limitaciones empíricas confirmadas en WP-02 |
| :--- | :--- | :---: | :--- |
| **`genecraft-cli` 0.4.2** (`nrp build`) | No declarado (`Undeclared` 100%) | No (0.00) | Preciso en detección/blindaje de sitios de proteasa (`ECE=0.017, F1=1.00`) y buen ordenamiento bRo5 (`AUC=0.986`), pero bRo5 no está calibrado (`ECE=0.196`) y no predice afinidad a diana ni PK sistémico. |
| **`seqcraft-cli` 1.1.0** (`analyze`, `guides`, `offtarget`) | Solo explícito en `offtarget` (FASTA local); `Undeclared` en `analyze` y `guides` | No (0.00) | **`FAIL` en solubilidad peptídica modificada** (`ECE=0.335, F1=0.47, AUC=0.686`): ignora ciclación, D-aa, N-metilación y colas lipídicas. `offtarget` es exacto en panel local (`F1=1.00`), pero **0 hits locales ≠ seguridad genómica GRCh38**. `oligo` declara explícitamente no predecir potencia. |
| **`biomolcraft-cli` 1.3.0** (`design-oligo`, `rna-fold`) | `len <= 320 nt` en `rna-fold`; `Undeclared` en `design-oligo` | No (0.00) | Buen triaje siRNA/ASO (`F1=0.89, AUC=0.906, ECE=0.099`) y auditoría 5'-UTR (`F1=1.00, ECE=0.039`), pero usa escala termodinámica 2D propia (no Turner-2004), no modela modificaciones químicas (2'-OMe/2'-F/PS) ni predice potencia IC50 real; `lnp_spec` es receta fija no predictiva; inmunogenicidad HLA-DRB1 TepitoPe no está expuesta para péptidos lineales/macrocíclicos. |
| **`admetcraft-cli` 1.4.0** (`eval`, TDC v1.1.0) | Explícito (`InDomain` / `Borderline` / `OutOfDomain`) | Sí en clasificación binaria (`1.00` en péptidos); **fallo de AD en regresión `half_life_obach` (`0.00` OOD)** | **`FAIL` doble en transferencia molécula pequeña → péptidos:** en `bioavailability_ma` (`AUC=0.375, Brier=0.278`), su abstención conformal protegió 100% de las muestras; pero en `half_life_obach` (`MAE=1.029 log10(h), Spearman ρ=-0.143`), marcó 38% `InDomain` y 62% `Borderline` (0% OOD) con cobertura IC90 de solo **50.0%** frente al 90% nominal. No ingesta ácidos nucleicos. |
| **`dockcraft-cli` 1.1.0** | Molécula pequeña (Vina/HYDE); co-fold requiere pesos Boltz-2/Chai-1 | N/A | **No evaluable offline** para afinidad proteína-péptido (pesos Boltz-2/Chai-1 ausentes). |
| **`pathcraft-cli` 1.4.0** | Nivel gen/ruta humana (`pathcraft-human-kg/2.2`) | N/A | **Pendiente** de benchmark target-modalidad (no puntúa secuencias candidatas). |
| **`omics-analyst`** | Análisis estadístico experimental (Stage 7/10) | N/A | **No evaluable** como predictor *in silico*. |

---

## 4. Protocolo de validación prospectiva ciega (sin resultados húmedos)

El paquete en [`prospective/`](prospective/PROSPECTIVE_PROTOCOL.md) pre-registra dos `ProtocolPNT` válidos en WP-01 antes de conocer ningún resultado experimental:
1. **Péptido (`PNT-PROSP-PEP-001`):** `diabetes` / `GLP1R` — 6 descriptores ciegos (`BLIND-PEP-01..06`, incluyendo controles lineales/hidrofóbicos y análogos cíclicos/N-metilados/D-aa/lipopeptídicos).
2. **Ácido nucleico (`PNT-PROSP-NUC-001`):** `MASLD` / `PNPLA3` — 6 descriptores ciegos de siRNA-GalNAc (`BLIND-NUC-01..06`), incluyendo control G4 (`BLIND-NUC-04`), control inmune TLR7/8 (`BLIND-NUC-05`) y control de especificidad off-target cruzada contra `PCSK9` (`BLIND-NUC-06`, correctamente detectado y degradado fuera del Top-3).

Estado bloqueado: `outcomes_status = "blinded_pending_external_validation"`. Cualquier alteración de 1 byte en `locked_predictions.json`, en los PNT o en `prospective_ledger.jsonl` hace fallar `prospective-verify` y bloquea `prospective-evaluate`.

---

## 5. Qué hace falta para pasar a WP-03

1. **Datasets experimentales públicos más amplios por modalidad (sin PII):** incorporar cohortes públicas curadas de péptidos (p. ej. CycPeptMPDB para permeabilidad PAMPA/Caco-2 de péptidos cíclicos, PepDB/THPdb para $t_{1/2}$ y estabilidad sérica, IEDB MHC-II para inmunogenicidad) y de ácidos nucleicos (p. ej. Huesken/siRecords/Reynolds para potencia real de siRNA, datasets públicos de ASO RNase H1 y eficiencia SpCas9/Cas12a/PE en líneas celulares humanas de genes del ámbito), respetando el mismo contrato anti-leakage y manifest SHA-256.
2. **Cerrar el hueco de AD en `AdmetCraft`:** exigir rechazo `OutOfDomain` automático para péptidos (MW / recuento de enlaces peptídicos / huellas de macrolactamas) antes de emitir intervalos de `half_life_obach` o toxicidad.
3. **Exponer capacidades faltantes en la suite (WP-03 a WP-06):**
   - Benchmark target-modalidad de `PathCraft` (WP-03).
   - Afinidad proteína-péptido (co-folding / scoring calibrado) y exposición CLI de HLA-DRB1 TepitoPe para péptidos en `BiomolCraft` (WP-04).
   - Off-target transcriptómico/genómico completo GRCh38, potencia siRNA/ASO sensible a modificaciones químicas y modelos de edición somática/bystander (WP-05).
   - Modelo predictivo de encapsulación y tropismo LNP (WP-06).
4. **Calibración post-hoc y conformal nativo:** dotar a `GeneCraft`, `SeqCraft` y `BiomolCraft` de probabilidad calibrada, intervalo conformal y campo `applicability_domain` estructurado para salir de `conditional_pass` en el gate G10.
