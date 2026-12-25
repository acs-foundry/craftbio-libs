# WP-10 — Orquestador de Campaña DBTL, Registro de Modelos y Aprendizaje Activo

> **Ámbito e invariantes:** Exclusivamente in silico para dianas humanas de la allowlist WP-01 en **diabetes**, **MASLD** y **cáncer**. Toda salida es un **descriptor/PNT** (`purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`, `regulatory_submission_enabled=false`). Las propuestas G7 son planes descriptivos falsables; **no** constituyen asesoría legal/regulatoria/de inversión ni ejecutan ensayos ni compras.

---

## 1. Arquitectura del bucle DBTL (G0–G10)

```mermaid
flowchart LR
    D["draft"] -->|"G0 Provenance & G1 Scope/TPP"| S["scoped"]
    S -->|"G2 Discovery (WP-03)"| DI["discovered"]
    DI -->|"G3 Construct (WP-05) & G5 Struct"| DE["designed"]
    DE -->|"G4 Develop+Delivery (WP-04/06)"| TR["triaged"]
    TR -->|"G6 PK/PD (WP-07)"| PR["profiled"]
    PR -->|"G8 CMC/QC (WP-08)"| CM["cmc"]
    CM -->|"G9 Reg/FTO/TPP (WP-09)"| RE["regulatory"]
    RE -->|"G7 Falsifiable Plan (pending_experimental)"| G7["awaiting_g7"]
    G7 -->|"G10 VOI Active Learning + ModelRegistry"| NR["next_round"]
    NR -.->|"Ingesta G7 anonimizada + recalibración (stale propagation)"| TR
```

- **Gates reutilizados sin duplicación:** G2/G3 (`craftbio_discover`/`craftbio_rna`), G4 (`craftbio_develop`/`craftbio_delivery`), G6 (`craftbio_pkpd`), G8 (`craftbio_cmc`), G9 (`craftbio_regulatory`). Si falta un módulo opcional, se declara `gate_evaluator_missing` sin simular decisiones.
- **Gates formalizados en WP-10:** **G0** (procedencia SHA-256 y barrera de privacidad), **G1** (allowlist WP-01, `somatic_only`, vectores gobernados y TPP), **G5** (honestidad de hipótesis estructurales etiquetadas `predicted`), **G7** (plan falsable y umbrales go/no-go en estado `pending_experimental`) y **G10** (priorización de siguiente ronda con incertidumbre y auditoría de calibración/deriva).

---

## 2. Registro de modelos, deriva y aprendizaje activo (VOI)

- **Registro centralizado ([`model_registry.json`](model_registry.json) / [`model_registry.md`](model_registry.md)):** agrupa **48 modelos** reales de WP-02..WP-09 (`conditional_wp02=16`, `uncalibrated_pending_wp02=28`, `not_evaluated=1`, `excluded=3`, `calibrated_wp02=0`), conservando `null` explícito cuando no hay benchmark medido.
- **Monitor de deriva ([`drift_report.json`](drift_report.json)):** detecta **14 alertas bloqueantes** reales (3 modelos WP-02 excluidos, `pep_mhc1_immunogenicity=not_evaluated`, 3 constructos ARN > 320 nt fuera de AD de BiomolCraft y 7 químicas modificadas m1Ψ/2'-OMe/LNA sin parámetros Turner-2004), más reglas de deriva por hash de dataset, versión de herramienta y degradación de ECE/Brier/MAE/cobertura.
- **Utilidad explicable de aprendizaje activo ([`next_round_proposal.json`](next_round_proposal.json) / [`next_round_proposal.md`](next_round_proposal.md)):**
  $$\text{Índice neto} = w_{\text{VOI}}\cdot\text{VOI} + w_{\text{gate}}\cdot\text{GateImpact} - w_{\text{CMC}}\cdot\text{CMC}_{\text{norm}} - w_{\text{FTO}}\cdot\text{FTO}_{\text{pen}} - w_t\cdot t_{\text{norm}}$$
  Validado además en un oráculo cuadrático sintético cerrado (`oracle-check`), demostrando convergencia (`>=0.98`), superioridad frente a muestreo aleatorio, respeto estricto de presupuesto y bloqueo de señuelos fuera de ámbito.

---

## 3. Integración con `craftbio-daemon` y API/MCP local de solo lectura

- Respeta el invariante `private → public` de `craftbio-daemon`: no modifica `craftbio-daemon` ni rompe APIs existentes.
- Entrega:
  1. **Servidor MCP local de solo lectura** (`craftbio-campaign mcp`): JSON-RPC 2.0 sobre STDIO (`campaign_status`, `campaign_gates`, `model_registry`, `drift_alerts`, `next_round_proposal`), sin red, sin escrituras y con filtro anti-PII/rutas privadas.
  2. **Manifiesto *drop-in* para `craftbiod`** ([`craftbiod_registry_manifest.json`](craftbiod_registry_manifest.json)): esquema exacto de `daemon-core/src/registry.rs::ToolManifest` (`is_private=false`, `allows_external_network=false`), listo para registrar en `$CRAFT_DATA_DIR/registry.d/`.

---

## 4. Uso del CLI (`craftbio-campaign` y `craftbio-pnt`)

```bash
# Ejecutar campaña piloto de punta a punta sobre los 5 pilotos (o --dry-run)
PYTHONPATH=python python3 -m craftbio_orchestrator run-pilot --budget-cap 250000 --seed 20261225

# Consultas de solo lectura (CLI o servidor MCP STDIO)
PYTHONPATH=python python3 -m craftbio_orchestrator status
PYTHONPATH=python python3 -m craftbio_orchestrator gates
PYTHONPATH=python python3 -m craftbio_orchestrator models
PYTHONPATH=python python3 -m craftbio_orchestrator drift
PYTHONPATH=python python3 -m craftbio_orchestrator next-round
PYTHONPATH=python python3 -m craftbio_orchestrator mcp

# Benchmark continuo, oráculo sintético e ingesta gobernada de G7 local anonimizado
PYTHONPATH=python python3 -m craftbio_orchestrator bench-check
PYTHONPATH=python python3 -m craftbio_orchestrator oracle-check
PYTHONPATH=python python3 -m craftbio_orchestrator ingest-g7 --records <g7_anon.jsonl> --kind assay_results_jsonl

# Validación Rust de CampaignState v1.2.0 y paridad del ledger
target/debug/craftbio-pnt validate orchestration/wp10/campaign_state.json --schema CampaignState
target/debug/craftbio-pnt ledger verify orchestration/wp10/gates_ledger.jsonl
```

---

## 5. Limitaciones y handoff a WP-11 ([`handoff_wp11.json`](handoff_wp11.json))

- **Limitaciones:** no existen datos experimentales reales G7 (por lo que G7 permanece `pending_experimental` y G4/G6/G8/G9/G10 siguen en `conditional_pass`); los pesos VOI y costes de ensayo son supuestos descriptivos; el manifiesto de `craftbiod` no se instaló en el árbol privado de `craftbio-daemon` para preservar las fronteras de repositorio.
- **Siguiente paso (WP-11 — Interoperabilidad):** consolidar la matriz de responsabilidades entre apps (`PathCraft`, `GeneCraft`, `SeqCraft`, `BiomolCraft`, `DockCraft`, `ChemCraft`, `AdmetCraft` y `craftbio-libs`), unificar sobres de evidencia/handoff v1.0/v1.1/v1.2 con tests de contrato e instalar el registro *drop-in* en `craftbio-daemon`.
