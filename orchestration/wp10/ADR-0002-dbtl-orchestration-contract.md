# ADR-0002 — Contrato de Orquestación DBTL (`CampaignState` v1.2.0), Registro de Modelos e Integración con `craftbio-daemon`

- **Estado:** Aceptada (`2026-12-25`)
- **Ámbito:** WP-10 (`craftbio_orchestrator`, `schemas/pnt/v1.2/campaign_state.schema.json`, `crates/kb/src/pnt.rs`)

## 1. Decisión de esquema aditivo (`v1.2.0`)
- Los esquemas WP-01 (`schemas/pnt/v1/`, `craftbio-pnt/1.0`, `v1.0.0`) y WP-08 (`schemas/pnt/v1.1/production_pnt.schema.json`, `craftbio-pnt/1.1`, `v1.1.0`) permanecen intactos sin cambios incompatibles.
- Se añade [`schemas/pnt/v1.2/campaign_state.schema.json`](../../schemas/pnt/v1.2/campaign_state.schema.json) (`craftbio-pnt/1.2`, `version: 1.2.0`) con soporte paralelo en Python (`craftbio_orchestrator.schema_v12`) y Rust (`craftbio_kb::pnt::PntEntityKind::CampaignState`).
- Todo objeto `CampaignState` exige `guardrails` inmutables (`purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`, `regulatory_submission_enabled=false`, `somatic_only=true`, `compliance_gate_verified=true`, `not_legal_regulatory_or_investment_advice=true`).

## 2. Máquina de estados y propagación `stale`
- Ciclo de vida determinista: `draft → scoped (G0/G1) → discovered (G2) → designed (G3/G5) → triaged (G4) → profiled (G6) → cmc (G8) → regulatory (G9) → awaiting_g7 (G7) → next_round (G10)`.
- Ningún gate con `fail`, `blocked_scope` o `stale=true` permite avance hacia delante; todo cambio en una decisión o hash aguas arriba marca automáticamente `stale=true` en los gates aguas abajo sin borrar la historia en `gates_ledger.jsonl` (append-only SHA-256).
- Los bloqueos de calibración (`uncalibrated_pending_wp02`), `pending_measurement`, `pending_experimental` o `drift_alert` bloqueante impiden emitir `pass` incondicional en G4/G6/G7/G8/G9/G10.

## 3. Frontera con `craftbio-daemon` (`craftbiod`)
- `craftbio-daemon` mantiene el invariante arquitectónico estricto **`private → public`**: los repositorios públicos (`craftbio-libs`) nunca importan ni modifican `craftbio-daemon`.
- En lugar de romper ese límite o duplicar el daemon Rust, WP-10 entrega:
  1. Un servidor MCP local de **solo lectura** JSON-RPC 2.0 STDIO (`craftbio-campaign mcp`) sin red ni escrituras.
  2. Un manifiesto *drop-in* [`craftbiod_registry_manifest.json`](craftbiod_registry_manifest.json) compatible con `daemon-core/src/registry.rs::ToolManifest` (`is_private: false`, `allows_external_network: false`) listo para copiar a `$CRAFT_DATA_DIR/registry.d/` en WP-11.
