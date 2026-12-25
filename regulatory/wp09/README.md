# WP-09 — Regulatorio, IP/FTO Preliminar, TPP Competitivo y Portafolio (Solo Descriptores)

> **DISCLAIMER (NO ASESORÍA LEGAL, REGULATORIA NI DE INVERSIÓN):** Toda salida de WP-09 es un **descriptor técnico in silico** de soporte de decisión de programa basado en fuentes públicas citadas. **NO** constituye opinión jurídica de libertad de operación (FTO) ni de patentabilidad, **NO** es asesoría regulatoria vinculante de FDA/EMA/ICH y **NO** es recomendación de inversión. No se ejecutan compras, envíos, síntesis, ensayos húmedos ni presentaciones IND/CTA (`regulatory_submission_enabled=false`, `purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`).

---

## 1. Alineación con la skill `researchfw-translational-regulatory-strategy`

WP-09 operacionaliza de forma programática el marco de 8 pasos de la skill `researchfw-translational-regulatory-strategy` (sin duplicar el bloqueo SQLite interactivo de sesiones ResearchFW, diferido a WP-10):

1. Producto, uso previsto, población, jurisdicciones (US/EU) y comparadores (`tpp_competitive.json`, `pre_ind_scientific_advice_outline`).
2. Catálogo versionado de guías oficiales FDA/EMA/ICH/USP con versión, fecha y SHA-256 ([`snapshots/regulatory_catalog_v1.json`](snapshots/regulatory_catalog_v1.json)).
3. Clasificación regulatoria (CDER/CBER/ATMP), vías Pre-IND/EMA Scientific Advice e hitos CMC/clínicos (`regulatory_guidance_map.json`).
4. Paisaje de patentes USPTO/EPO/Orange Book por familias, prioridad, vencimiento estimado y jurisdicciones ([`snapshots/patent_landscape_snapshot_v1.json`](snapshots/patent_landscape_snapshot_v1.json)).
5. *Claim chart* preliminar elemento-por-elemento, espacios de *design-around* y preguntas para abogado de patentes (`fto_landscape.json`), con bloqueo estricto de afirmaciones absolutas ("libre de infracción", "patentable").
6. Preparación **CDISC/SEND** (`SENDIG v3.1.1`) y brechas de trazabilidad (`not_started`, enlazadas a G7).
7. Plan **3Rs** (Reemplazo, Reducción, Refinamiento) en `pre_ind_scientific_advice_outline` y `ectd_module3_checklist.json`.
8. Competencia clínica/literatura ([`snapshots/clinical_literature_snapshot_v1.json`](snapshots/clinical_literature_snapshot_v1.json)), TPP competitivo y comparativa explicable de portafolio (`portfolio_comparison.json` / `.md`).

---

## 2. Fuentes públicas, licencias/ToS y modo offline vs. live

| Conector / Snapshot | Endpoint / URL oficial | Versión / Fecha consultada | Licencia / Términos de uso | Modo offline / live |
| :--- | :--- | :--- | :--- | :--- |
| Catálogo regulatorio (17 guías FDA/EMA/ICH/USP) | `fda.gov`, `ema.europa.eu`, `ich.org`, `usp.org` | `v1.0.0` (`2026-12-25`) | Dominio público US Gov / Aviso legal EMA / Acceso público ICH / Vista pública USP | Snapshot versionado SHA-256 (`snapshots/regulatory_catalog_v1.json`) |
| `surechembl` (EMBL-EBI) | `https://www.ebi.ac.uk/surechembl/api` | REST v1 (`2026-12-25`) | CC BY 4.0 (EMBL-EBI ToS; `<=2 req/s`) | Snapshot curado offline + GET live (devuelve `connector_unavailable` sin red) |
| `espacenet_ops` (EPO OPS) | `https://ops.epo.org/3.2/rest-services` | OPS v3.2 (`2026-12-25`) | Licencia no exclusiva EPO OPS (gratis hasta `4 GB/semana`; `<=1 req/s` familia) | Snapshot offline + live requiere `EPO_OPS_KEY`/`EPO_OPS_SECRET` (sin credenciales → `connector_unavailable`) |
| `fda_orange_purple_book` (openFDA) | `https://api.fda.gov/drug/drugsfda.json` | openFDA v1 (`2026-12-25`) | CC0 Dominio Público (openFDA ToS `<=240 req/min`) | Snapshot offline + GET live (`connector_unavailable` sin red) |
| `clinicaltrials_gov` | `https://clinicaltrials.gov/api/v2/studies` | API v2 OpenAPI 3.0 (`2026-12-25`) | Dominio Público NLM/NIH (sin clave) | Snapshot offline de 11 ensayos NCT verificados + GET live |
| `europepmc` | `https://www.ebi.ac.uk/europepmc/webservices/rest/search` | REST v6.9 (`2026-12-25`) | Metadatos abiertos EMBL-EBI / CC BY (sin clave) | Snapshot offline + GET live |

---

## 3. Resultados de Gate G9 en los 5 pilotos (`regulatory/wp09/pilots/`)

Ningún piloto obtiene `pass` incondicional (todos quedan en **`conditional_pass`** o **`fail`** por requisitos de opinión legal FTO, ítems `pending_wp09` en agencia, CoA `pending_measurement`, modelos WP-06/WP-07 `uncalibrated_pending_wp02` y ausencia de validación experimental G7). Todos los descartes previos y las búsquedas FTO sin resultados (*zero-hit*) quedan preservados en `g9_ledger.jsonl` con paridad exacta Python/Rust:

| Piloto (`n`) | G8 → G9 (`pass/cond/fail`) | FTO líder (familias citadas) | `pending_wp09` resueltos / pendientes | eCTD M3 (`in_silico` / `G7` / `not_started`) | Ledger G9 SHA-256 (Python = Rust) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `peptide_glp1r_diabetes` (16) | `conditional_pass` (`0/9/7`) | `high` (`US8129343B2` OB exp. `2031-12-05`) | `4 / 0` | `3 / 4 / 2` | `2044991ccffe...` (`entries=50, neg=30, gates=17`) |
| `nucleic_pnpla3_masld` (12) | `conditional_pass` (`0/12/0`) | `high` (LNP+Cas9; GalNAc `US9290760B2`; ASO `unclear`) | `4 / 1` *(oligos `4/0`)* | `3 / 4 / 2` | `d6286cbc7a32...` (`entries=38, neg=12, gates=13`) |
| `mrna_fgf21_masld` (4) | `conditional_pass` (`0/3/1`) | `high` (3 LNP + CleanCap `US10519189B2`/`US10913768B2`; PIE `WO2019118919A1`) | `4 / 1` *(pDNA/T7 RNAP)* | `3 / 4 / 2` | `e7becaae2c9f...` (`entries=14, neg=6, gates=5`) |
| `somatic_editing_pnpla3_masld` (9) | `conditional_pass` (`0/8/1`) | `high` (3 LNP + `US8697359B1` / `US10113163B2` / `US11447770B1`) | `4 / 1` *(pDNA/T7 RNAP)* | `3 / 4 / 2` | `ce221f497644...` (`entries=29, neg=11, gates=10`) |
| `aptamer_vegfa_diabetes` (6) | `conditional_pass` (`0/3/3`) | `medium` (`US6051698A` expirada; secuencia/PEG sin despejar) | `2 / 2` *(endotoxina IVT + USP `<789>`)* | `3 / 4 / 2` | `b19daca7158f...` (`entries=20, neg=12, gates=7`) |

---

## 4. Uso del CLI (`craftbio-regulatory`)

```bash
# Catálogo regulatorio oficial versionado y con SHA-256
PYTHONPATH=python python3 -m craftbio_regulatory landscape

# Mapeo de ítems pending_wp09 desde un qc_spec.json de WP-08
PYTHONPATH=python python3 -m craftbio_regulatory guidance-map --qc-spec cmc/wp08/pilots/mrna_fgf21_masld/qc_spec.json

# Cribado técnico FTO preliminar y claim chart (NO opinión legal)
PYTHONPATH=python python3 -m craftbio_regulatory fto --candidate-id RNA-FGF21-MRNA-CAP1-M1PSI --target FGF21 --indication MASLD --modality mrna_linear --delivery-class lnp_formulation

# Búsqueda en conectores públicos (offline_snapshot o live con fallo explícito si no hay red/credenciales)
PYTHONPATH=python python3 -m craftbio_regulatory patent-search --connector espacenet_ops --terms cleancap_cap1 --mode offline_snapshot

# Comparativa explicable de portafolio, checklist eCTD y handoff a WP-10
PYTHONPATH=python python3 -m craftbio_regulatory portfolio
PYTHONPATH=python python3 -m craftbio_regulatory handoff

# Reevaluar los 5 pilotos con Gate G9 y ledgers SHA-256 verificables
PYTHONPATH=python python3 -m craftbio_regulatory run-pilots
```

---

## 5. Limitaciones explícitas y paso siguiente (WP-10)

- **Limitaciones:** (1) los conectores `live` no tienen acceso de red dentro del sandbox y EPO OPS requiere credenciales `EPO_OPS_KEY`/`EPO_OPS_SECRET`, por lo que los pilotos se ejecutan sobre snapshots públicos verificados (`2026-12-25`); (2) las bases comerciales de homología de secuencias en patentes (STN/GenomeQuest/PatBase) no están indexadas — toda ausencia de hits se etiqueta `unclear` y se preserva como negativo; (3) persisten `uncalibrated_pending_wp02` (WP-04/06/07), `pending_measurement` (WP-08), `pep_mhc1_immunogenicity=not_evaluated` y prototipo off-target de 47 genes.
- **Handoff a WP-10 ([`handoff_wp10.json`](handoff_wp10.json)):** integrar el objeto `Campaign` en `craftbiod`, acoplar optimización bayesiana / aprendizaje activo priorizando los experimentos G7 de mayor valor de información (recalibración de $f_{\text{esc}}$, $K_p$, $\text{IC}_{50}/\text{EC}_{50}$, inmunogenicidad), penalizar densidad de FTO frente a rutas *design-around* y cerrar el bucle DBTL con registro de modelos y vigilancia de deriva.
