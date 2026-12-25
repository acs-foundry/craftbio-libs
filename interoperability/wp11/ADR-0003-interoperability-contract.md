# ADR-0003 — Contrato Común de Interoperabilidad (`craftbio-contract/1.0`), Propietario Canónico y Dirección de Dependencias

- **Estado:** Aceptada (`2026-12-25`)
- **Ámbito:** WP-11 (`schemas/contract/v1/`, `python/craftbio_interop/`, `crates/kb/src/pnt.rs`, `interoperability/wp11/`)

## 1. Contexto y problema
Tras WP-01..WP-10 coexistían 7 apps Rust, 10 paquetes Python en `craftbio-libs`, 1 consumidor privado (`craftbio-daemon`), varios sobres de handoff con `schema_version` distintos y solapamientos de capacidades (scoring siRNA/ASO, plegado ARN 2D vs Turner-2004, TepitoPe portado, exclusiones de modelos WP-02 y `ComplianceGate`).

## 2. Decisiones arquitectónicas
1. **Un único propietario canónico por capacidad atómica ([`responsibility_matrix.json`](responsibility_matrix.json)):** `craftbio-libs` valida, orquesta y envuelve; nunca reimplementa motores de las apps ni mezcla escalas físicas distintas (`Turner-2004 kcal/mol` frente a escala 2D propia de `BiomolCraft`).
2. **Sobre común tipado `craftbio-contract/1.0` ([`schemas/contract/v1/contract_envelope.schema.json`](../../schemas/contract/v1/contract_envelope.schema.json)):** unifica `scope`, `provenance`, `evidence_type`, `uncertainty`, `calibration_status`, `disclaimers`, `guardrails` y `content_sha256` con validación idéntica bit a bit en Python (`craftbio_interop.contract`) y Rust (`craftbio-pnt validate --schema ContractEnvelope`), manteniendo 100% intactos los esquemas `v1.0.0`, `v1.1.0` y `v1.2.0`.
3. **Migración no destructiva:** todos los sobres y entidades WP-01..WP-10 se mapean sin alterar los ficheros históricos, preservando `original_schema_version` y `original_sha256` con reversibilidad exacta (`unwrap_original_payload`).
4. **Dirección de dependencias estricta `private → public`:** `craftbio-libs` jamás importa ni modifica `craftbio-daemon` ni las apps privadas; la integración se gobierna por descubrimiento en `$CRAFT_DATA_DIR/registry.d/` con instalador `--dry-run` por defecto ([`daemon_install_descriptor.json`](daemon_install_descriptor.json)).
5. **Exclusiones e invariantes no derogables:** las exclusiones WP-02 (`AdmetCraft` QSAR y `SeqCraft` solubilidad en péptidos), `ComplianceGate`, `somatic_only=true`, vectores gobernados, privacidad y `purchasing/shipping/wet/submission=false` se centralizan vía adaptadores finos y se prueban contra regresiones.
