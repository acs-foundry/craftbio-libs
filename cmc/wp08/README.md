# WP-08 — Paquete CMC, Producción, QC/CoA y Gate G8 (Solo Descriptores)

> **Ámbito e invariantes:** Exclusivamente in silico para terapéuticas humanas en **diabetes**, **MASLD** y **cáncer** sobre las 47 dianas de la allowlist WP-01 (`schemas/pnt/v1/human_target_allowlist.json`). Toda salida es un **descriptor/PNT** (`purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`, `status="draft_requires_human_approval"`). Cualquier intento de compra, pedido, envío o síntesis húmeda dispara `ProhibitedTransactionError` (código CLI `2`). **No constituye asesoría legal ni regulatoria vinculante.**

---

## 1. Herramientas y módulos reutilizados vs. nuevos en WP-08

| Componente | Qué se reutiliza / integra | Licencia / Fuente | Restricción de uso en WP-08 |
| :--- | :--- | :--- | :--- |
| `craftbio-pnt` (WP-01, Python + Rust) | Allowlist de 47 dianas, ledger SHA-256 encadenado y nuevo esquema aditivo v1.1.0 [`schemas/pnt/v1.1/production_pnt.schema.json`](../../schemas/pnt/v1.1/production_pnt.schema.json) sin romper v1.0.0. | MIT OR Apache-2.0 | Validación idéntica Python/Rust de `ProductionPNT`/`OrderSpecification` y ledgers `g8_ledger.jsonl`. |
| `GeneCraft` (`gene-core ComplianceGate` + `genecraft-cli lab plan` v0.4.2) | Reglas deterministas `CompliancePolicy::default()` (riesgo, host, longitud, alfabeto, motivos prohibidos, GC/homopolímeros) y asesor descriptivo `lab plan`. | Repositorio local CraftBio | Solo lectura/descriptor (`descriptor_only=True`); nunca genera protocolos húmedos ni compras. |
| `SeqCraft` (`seqcraft-cli vendor-order` v1.1.0) | Referenciado únicamente como descriptor de cebadores sin emisión de pedidos. | Repositorio local CraftBio | Prohibida cualquier ejecución de pedido comercial. |
| `craftbio-delivery` (WP-06) + `craftbio-pkpd` (WP-07) | `handoff_wp07_wp08.json` (`lipid_to_payload_mass_ratio_ww`, CQAs preliminares) y `handoff_wp08_cmc.json` (régimen proyectado, demanda anual API en mg/paciente, concentración mínima SC). | MIT OR Apache-2.0 | Todos los insumos no calibrados mantienen `uncalibrated_pending_wp02` y bloquean `pass` incondicional en G8. |

---

## 2. Ecuaciones, supuestos, fuentes y estado de calibración

- **Cálculos exactos (`evidence_type="computed"`):**
  - Rendimiento global acumulado a partir de los rendimientos de etapa declarados: $Y_{\text{total}} = \prod_i y_i$ (incluyendo $(y_{\text{paso}})^{L-1}$ en SPPS/fosforamidita).
  - Demanda neta anual para cohorte de 100 pacientes (g/año): $M_{\text{net}} = \text{API}_{\text{mg/paciente/año}} \cdot 100 / 1000$.
  - Masa bruta de partida requerida (g/año): $M_{\text{gross}} = M_{\text{net}} / Y_{\text{total}}$.
  - Masa total de lípidos LNP (g/año): $M_{\text{lipid}} = (M_{\text{net}} / y_{\text{LNP}}) \cdot \text{Lipid:Payload}_{w/w}$ (reutilizando el ratio exacto de WP-06).
- **Supuestos etiquetados (`assumption` / `literature` / `pending_wp09`):**
  - Eficiencias por paso, recuperaciones de purificación, impurezas críticas y bandas de coste **USD 2026** (`min`/`base`/`high`, confianza `±50–80%`, `order_of_magnitude_in_silico_estimate_not_a_quote`, **no cotización comercial**).
  - Fuentes bibliográficas de parámetros: Isidro-Llobet *J Org Chem* 2019; Bray *NRDD* 2003; Sanghvi 2011; Andrews *OPRD* 2021; Rosa *Vaccine* 2021; Schoenmaker *Int J Pharm* 2021; Packer *Nat Commun* 2021; Wang *NRDD* 2019; EMA EPARs Comirnaty/Spikevax; ICH Q1A(R2)/Q1B/Q3C(R8)/Q5C/Q6A/Q6B; USP `<61>`/`<71>`/`<85>`/`<788>`/`<790>`/`<921>` y Borrador USP mRNA (2023/2024); FDA Gene Therapy CMC Guidance (Ene 2020).
  - **CoA (`coa_template.json`):** el 100% de las pruebas analíticas lleva `result="pending_measurement"` y `status="pending_measurement"` (cero valores medidos simulados).

---

## 3. Resultados de Gate G8 en los 5 pilotos existentes (`cmc/wp08/pilots/`)

Cada piloto genera los 9 artefactos obligatorios (`production_pnts.json`, `route_comparison.csv`, `qc_spec.json`, `coa_template.json`, `supplier_budget.json`, `tech_transfer_package.json`, `g8_report.md`, `g8_summary.json`, `g8_ledger.jsonl`), todos verificados con paridad exacta Python/Rust:

| Piloto (`n`) | G6 → G8 (`pass/cond/fail`) | Ruta líder | Presupuesto est. líder min / base / alto (USD, supuesto) | Ledger G8 SHA-256 (Python = Rust) |
| :--- | :--- | :--- | :--- | :--- |
| `peptide_glp1r_diabetes` (16) | `cond_pass` (`0/9/7`) | `spps_fmoc_peptide` *(lipopéptido QW: `17.9 g/a` brutos → `$178k`; cíclico QD: `$680k`)* | `$442k / $680k / $1.12M` *(líder #1)*; `$116k / $178k / $293k` *(lipopéptido)* | `3b658e39b047...` (`entries=34, neg=14, gates=17`) |
| `nucleic_pnpla3_masld` (12) | `cond_pass` (`0/12/0`) | `ivt_rna_plus_lnp_formulation` & `phosphoramidite_oligo` | `$585k / $836k / $1.46M` *(LNP editor)*; `$404k` *(GalNAc-siRNA)* | `de4a2b63aa0a...` (`entries=26, neg=0, gates=13`) |
| `mrna_fgf21_masld` (4) | `cond_pass` (`0/3/1`) | `ivt_rna_plus_lnp_formulation` | `$693k / $990k / $1.73M` *(mRNA)*; `$1.24M` *(circRNA)* | `da09b6134c4a...` (`entries=10, neg=2, gates=5`) |
| `somatic_editing_pnpla3_masld` (9) | `cond_pass` (`0/8/1`) | `ivt_rna_plus_lnp_formulation` & `phosphoramidite_oligo` | `$585k / $836k / $1.46M` *(editor LNP)*; `$404k` *(GalNAc)* | `b153da0b7b58...` (`entries=20, neg=2, gates=10`) |
| `aptamer_vegfa_diabetes` (6) | `cond_pass` (`0/3/3`) | `phosphoramidite_oligo` *(truncado 24 nt gana en rendimiento 27% vs 18.8%)* | `$392k / $604k / $1.03M` *(aptámero truncado)* | `1bd2bb19f14e...` (`entries=14, neg=6, gates=7`) |

---

## 4. Uso del CLI (`craftbio-cmc` y validador Rust `craftbio-pnt`)

```bash
# Comparar rutas de producción (masas/lípidos exactos + supuestos de rendimiento/coste)
PYTHONPATH=python python3 -m craftbio_cmc routes --target FGF21 --indication MASLD --modality mrna_linear --seq AUGGCCUGA --annual-mg 365 --lipid-ww 22.91

# Especificación QC y plantilla de CoA (todo pending_measurement)
PYTHONPATH=python python3 -m craftbio_cmc qc-spec --target PNPLA3 --indication MASLD --modality sirna_galnac
PYTHONPATH=python python3 -m craftbio_cmc coa --target PNPLA3 --indication MASLD --modality sirna_galnac --candidate-id NUC-PNPLA3-001

# Catálogo de proveedores no transaccional (cualquier flag --place-order / --enable-purchasing -> exit code 2)
PYTHONPATH=python python3 -m craftbio_cmc suppliers

# Validar ProductionPNT v1.1.0 en Rust (alias ProductionPNT u OrderSpecification)
target/debug/craftbio-pnt validate <production_pnt.json> --schema ProductionPNT

# Ejecutar WP-08 completo sobre los 5 pilotos WP-07
PYTHONPATH=python python3 -m craftbio_cmc run-pilots
```

---

## 5. Limitaciones y checklist de handoff a WP-09 (Regulatorio, IP y Portafolio)

- **Limitaciones explícitas:** rendimientos por paso, perfiles de impurezas y presupuestos USD son supuestos de orden de magnitud (no cotizaciones reales ni datos de lote); el 100% de los CoA está `pending_measurement`; los criterios USP/ICH/FDA son objetivos no vinculantes (`pending_wp09`); se heredan las limitaciones de calibración de WP-04/WP-06/WP-07 (`uncalibrated_pending_wp02`, `pep_mhc1_immunogenicity=not_evaluated`, prototipo off-target 47 genes).
- **Handoff a WP-09 ([`handoff_wp09_regulatory.json`](handoff_wp09_regulatory.json)):** (1) alinear criterios `pending_wp09` con guías FDA/EMA/ICH por modalidad; (2) realizar análisis preliminar de patentes/FTO (lípidos ionizables, linkers GalNAc, CleanCap/PIE, editores) vía SureChEMBL/Espacenet/Orange-Purple Book (no simulado en WP-08); (3) definir estrategia pre-IND/Scientific Advice, TPP competitivo y checklist eCTD Módulo 3 cuando los lotes experimentales G7 reemplacen `pending_measurement`.
