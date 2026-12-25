# WP-03 — Capa de Descubrimiento y Generación con Procedencia y Ámbito (`craftbio-discover`)

> **Ámbito estricto:** Terapéuticas humanas *in silico* para **`diabetes`**, **`MASLD`** y **`cancer`** (péptidos y ácidos nucleicos: siRNA, ASO, miRNA, mRNA/circRNA/saRNA, edición somática `somatic_only`, aptámeros y casetes). Solo descriptores/PNT; sin compras, síntesis, envíos ni ejecución experimental. Reutiliza como fuente única de verdad los esquemas y la allowlist de 47 dianas humanas de WP-01 y los benchmarks/calibración de WP-02.

## Estructura de entregables

```text
discovery/wp03/
├── README.md                              # Esta guía (uso, fuentes, conectores, límites, WP-04)
├── ALLOWLIST_GOVERNANCE.md                # Proceso formal para añadir dianas a la allowlist WP-01
├── catalogs/
│   ├── manifest.json                      # Manifiesto versionado con SHA-256, fuentes y licencias
│   ├── peptide_mining_catalog_v1.jsonl    # 14 semillas de péptidos (UniProt/ChEMBL/PDB/NRPS/peptidómica)
│   └── nucleic_grch38_catalog_v1.jsonl    # 10 loci humanos GRCh38.p14 (coordenadas, isoformas, SNPs, splice, miRNA)
└── pilots/
    ├── peptide_glp1r_diabetes/            # Shortlist + 16 candidatos WP-01 (5 sel / 11 neg) + G2/G3 + ledger SHA-256
    └── nucleic_pnpla3_masld/              # Shortlist + 12 candidatos WP-01 (5 sel / 7 neg) + G2/G3 + ledger SHA-256
```

---

## 1. Comandos CLI reproducibles (`craftbio-discover`)

```bash
export PYTHONPATH=/home/acs/Projects/dev/data/craftbio-libs/python

# 1. Scope guard por defecto denegar (exit 0 permitido, exit 2 bloqueado)
python3 -m craftbio_discover scope check --target GLP1R --indication diabetes
python3 -m craftbio_discover scope check --target PNPLA3 --indication diabetes  # exit 2 (mismatch)

# 2. Verificar integridad SHA-256 y ámbito de catálogos offline
python3 -m craftbio_discover verify-catalogs

# 3. Minería de semillas de péptidos y loci humanos GRCh38 (con enriquecimiento en vivo)
python3 -m craftbio_discover mine-peptides --indication diabetes --target GLP1R
python3 -m craftbio_discover mine-nucleic --indication MASLD --target PNPLA3

# 4. Generación de librerías (reutilizando GeneCraft, BiomolCraft y SeqCraft)
python3 -m craftbio_discover generate-peptide \
  --target GLP1R --indication diabetes \
  --modes ala,trp,n_methyl,d_amino,truncation,cyclization,staple,lipidation

python3 -m craftbio_discover generate-nucleic \
  --target PNPLA3 --indication MASLD \
  --modalities sirna_galnac,aso_gapmer,somatic_crispr_cas9,somatic_prime_editing

# 5. Shortlist explicable con diversidad/novelty, exportación WP-01 y ledger SHA-256
python3 -m craftbio_discover shortlist \
  --target GLP1R --indication diabetes --family peptide --top-k 5 \
  --out-dir discovery/wp03/pilots/peptide_glp1r_diabetes

# Verificación cruzada del ledger en Rust y Python
./target/debug/craftbio-pnt ledger verify discovery/wp03/pilots/peptide_glp1r_diabetes/shortlist_ledger.jsonl
python3 -m craftbio_pnt ledger verify discovery/wp03/pilots/peptide_glp1r_diabetes/shortlist_ledger.jsonl

# 6. Conectores externos SOTA (detección real + stubs honestos / job bundles)
python3 -m craftbio_discover connectors list
python3 -m craftbio_discover connectors run --name rfdiffusion --target GLP1R --indication diabetes
python3 -m craftbio_discover connectors run --name rfdiffusion --target GLP1R --indication diabetes --strict  # exit 3
```

---

## 2. Fuentes de datos, licencias y hashes SHA-256

| Catálogo (`v1.0.0`) | Fuentes y citas | Licencia | Registros | SHA-256 |
| :--- | :--- | :--- | :---: | :--- |
| `peptide_mining_catalog_v1.jsonl` | UniProtKB 2026_01, ChEMBL 35, RCSB PDB (`6X18`, `6LMK`, `5VAQ`, `3V3B`, `5XCO`, `2VM6`, `5O45`), MIBiG 3.1 / NORINE / antiSMASH (análogos NRPS marcados) y peptidómica sintética | CC0-1.0 / CC-BY-4.0 / CC-BY-SA-3.0 / MIT OR Apache-2.0 | 14 | `1ce783216b727f6f96e1d9c20e95464330fcfcef0b440b93c09e69296c13c83f` |
| `nucleic_grch38_catalog_v1.jsonl` | Ensembl 113 (`GRCh38.p14`), NCBI RefSeq (`NM_025225.3`, `NM_178135.5`, `NM_174936.4`, `NM_000207.3`, `NM_002827.4`, `NM_006472.6`, `NM_004985.5`, `NM_000546.6`, `NM_005228.5`), dbSNP 156 (`rs738409`, `rs72613567`, `rs121913529`, `rs28934578`), miRBase 22.1 | Apache-2.0 / Public-Domain / CC0-1.0 / MIT OR Apache-2.0 | 10 | `b21d66ba6ad43a7bf4da318d1147cc750f50835ca0c3d7faf129cc9d63e6890f` |
| `manifest.json` | Manifiesto maestro WP-03 | MIT OR Apache-2.0 | 2 | `d58a54893fd73ead1ef94b82f764b0c8073a184e90feb66ff537e5e1525bbbeb` |

Contexto adicional consultado en solo lectura:
- **PathCraft KG** (`pathcraft_kg_v1.sqlite`, `pathcraft-human-kg/2.2`): toda anotación se etiqueta obligatoriamente `calibration_status = "uncalibrated_pending_wp02"` porque el benchmark target-modalidad de PathCraft quedó `pendiente` en WP-02.
- **Panel FASTA off-target WP-02** (`nucleic_offtarget_reference_panel.fasta`, SHA-256 `489fd0ae90b8f7c26c9be69cd0cc79eea09e31a987158fbbc26592caad556daf`): 10 genes humanos del ámbito.

---

## 3. Cómo añadir una diana a la allowlist

Sigue el protocolo en [`ALLOWLIST_GOVERNANCE.md`](ALLOWLIST_GOVERNANCE.md): justificación biológica/clínica en `diabetes`/`MASLD`/`cancer`, verificación HGNC + UniProt humano, cita primaria, bump semver de `schemas/pnt/v1/human_target_allowlist.json`, actualización de tests Python/Rust y aprobación humana explícita.

---

## 4. Cómo añadir un conector externo con procedencia

Los conectores viven en [`python/craftbio_discover/connectors.py`](../../python/craftbio_discover/connectors.py):

1. Registra un `ConnectorSpec` en `CONNECTOR_REGISTRY` declarando `name`, `category`, `modalities`, `description` y `backend_hint`.
2. Implementa la detección real en `probe_connector(name)` verificando binarios/pesos en `$CRAFT_DATA_DIR/envs/<tool>` o `PATH` (nunca asumiendo disponibilidad).
3. En `run_connector(...)`:
   - Ejecuta siempre `enforce_scope(target, indication)` (`// SCOPE-GUARD:`) antes de invocar cualquier subproceso.
   - Registra `tool`, `tool_version`, `parameters`, `seed`, `input_sha256`, `output_sha256`, `provenance` y `calibration_status` (`uncalibrated_pending_wp02` hasta tener benchmark WP-02).
   - Si el backend no está instalado: devuelve `status: "stub_unavailable"`, `is_stub: true`, `predictions_executed: false`, `predictions: []` (o lanza `ConnectorUnavailableError` con `strict=True`). **Nunca** simules salidas reales.
4. Añade un test en `python/tests/test_wp03_mining_and_connectors.py` validando detección, modo stub, modo `--strict` y bloqueo fuera de ámbito.

---

## 5. Limitaciones, sesgos y siguiente paso (WP-04)

- **Sin ML supervisado de actividad sin datos etiquetados:** `evaluate_activity_ml_eligibility()` bloquea el entrenamiento cuando no existe un dataset etiquetado verificado ($\ge 20$ registros) con split anti-leakage WP-02.
- **Sesgos y límites conocidos:**
  - Los catálogos v1 combinan secuencias de referencia pública con ventanas sintéticas benignas marcadas (`synthetic_pilot: true`) para ejecución 100% offline.
  - Los puntajes de shortlist de péptidos reflejan heurísticas de proteólisis y bRo5 de `GeneCraft` (WP-02 `conditional_pass` sin AD nativo) y excluyen deliberadamente `AdmetCraft` QSAR y `SeqCraft` solubilidad lineal porque WP-02 demostró su fallo en péptidos modificados; **no miden afinidad a diana**.
  - En ácidos nucleicos, `BiomolCraft` usa una escala 2D propia (no Turner-2004) y `SeqCraft offtarget` audita solo el panel local de 10 genes humanos (0 hits locales ≠ seguridad transcriptómica/genómica GRCh38).
  - Conectores externos: `ProteinMPNN` tiene pesos locales en `$CRAFT_DATA_DIR/models/proteinmpnn` (requiere PDB receptor); `Boltz-2` solo emite manifiesto `--dry-run` (sin pesos locales); `RFdiffusion`, `BindCraft`, `sota_sirna_aso`, `sota_editing` y `sota_mrna` operan como stubs explícitos.
- **Qué hace falta para WP-04 (developability y seguridad específica por modalidad):**
  1. Modelos calibrados de estabilidad sérica, aclaramiento renal, permeabilidad peptídica y exposición CLI de inmunogenicidad MHC-I/II (HLA-DRB1 TepitoPe en `BiomolCraft` para péptidos).
  2. Auditoría completa de inmunogenicidad innata de ácidos nucleicos (TLR7/8/9, RIG-I, PKR, OAS, dsRNA), estabilidad sérica sensible a 2'-OMe/2'-F/PS y escaneo off-target sobre transcriptoma/genoma humano GRCh38 completo.
  3. Capa de abstención y dominio de aplicabilidad estructurado en cada salida de developability/seguridad para evaluar Gate G4 con calibración verificada en el harness WP-02.
