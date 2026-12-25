# WP-11 — Consolidación de Fronteras e Interoperabilidad (`craftbio-contract/1.0`)

> **Invariantes:** `craftbio-libs` es un repositorio público que cumple estrictamente la dirección de dependencias **`private → public`** (nunca importa ni modifica `craftbio-daemon` ni apps privadas). Toda salida es un descriptor in silico (`purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`, `regulatory_submission_enabled=false`).

---

## 1. Matriz de responsabilidades y resolución de solapamientos

- **Matriz única de verdad:** [`responsibility_matrix.json`](responsibility_matrix.json) / [`responsibility_matrix.md`](responsibility_matrix.md) — cubre **19 componentes** (7 apps verificadas con versión real: `PathCraft 1.4.0`, `GeneCraft 0.4.2`, `SeqCraft 1.1.0`, `BiomolCraft 1.3.0`, `DockCraft 1.1.0`, `ChemCraft 2.3.0`, `AdmetCraft 1.4.0`; 11 paquetes `craftbio_pnt..craftbio_interop`; y `craftbio-daemon 0.1.0` exclusivamente como consumidor privado) y **23 capacidades atómicas** (`canonical=19`, `wrapper=1`, `excluded=2`, `not_evaluated=1`).
- **Auditoría de solapamientos ([`overlap_audit.json`](overlap_audit.json)):** resuelve los **8 solapamientos confirmados (`OLAP-01..OLAP-08`)** mediante adaptadores finos en `craftbio_interop.adapters` sin debilitar ninguna guarda ni romper APIs existentes:
  - `OLAP-01` siRNA/ASO (`SeqCraft` secuencia canónica + `craftbio_rna` química posicional + `BiomolCraft` auditoría estructural).
  - `OLAP-02` plegado ARN (`CanonicalRnaFoldingAdapter` separa explícitamente `turner_2004_kcal_mol` de la escala 2D propia de `BiomolCraft`).
  - `OLAP-03` HLA-DRB1 TepitoPe (`CanonicalTepitoPeAdapter` preserva `BiomolCraft` como propietario canónico sobre el wrapper verificado en `craftbio_develop`).
  - `OLAP-04` / `OLAP-06` exclusiones WP-02 y frontera PK (`CanonicalExclusionAdapter` delega en `craftbio_develop.registry.guard_against_excluded_model`; bloquea `AdmetCraft` QSAR y `SeqCraft` solubilidad en péptidos; restringe `AdmetCraft` a fragmentos `MW <= 900 Da`).
  - `OLAP-05` `ComplianceGate` (`CanonicalComplianceAdapter` alineado con `GeneCraft gene-core`).
  - `OLAP-07` `PathCraft` (`CanonicalPathCraftAdapter` impone `calibration_status="uncalibrated_pending_wp02"`).
  - `OLAP-08` sobres de handoff (`craftbio-contract/1.0` + mappers no destructivos con paridad Python/Rust).

---

## 2. Contrato común `craftbio-contract/1.0` y política de migración

- **Esquema:** [`schemas/contract/v1/contract_envelope.schema.json`](../../schemas/contract/v1/contract_envelope.schema.json) (`v1.0.0`), [`CHANGELOG.md`](../../schemas/contract/v1/CHANGELOG.md) y [`DEPRECATION_POLICY.md`](../../schemas/contract/v1/DEPRECATION_POLICY.md).
- **Paridad Python / Rust:** tanto `craftbio_interop.contract.validate_contract_envelope` como `craftbio-pnt validate <file> --schema ContractEnvelope` recalculan `content_sha256` sobre JSON canónico (excluyendo `content_sha256`) y rechazan manipulaciones de 1 byte (`HASH_MISMATCH`), dianas fuera de allowlist, guardrails activados o PII.
- **Migración no destructiva:** `migrate_to_contract_envelope()` envuelve cualquier entidad WP-01 (`v1.0`), WP-08 (`v1.1`), WP-10 (`v1.2`) o handoff WP-06..WP-10 conservando intacto el `payload` original y verificando `original_sha256` al extraer (`unwrap_original_payload()`).

---

## 3. Auditoría de artefactos históricos y dirección de dependencias

- **Dirección de dependencias ([`dependency_direction_audit.json`](dependency_direction_audit.json)):** análisis AST de todos los módulos Python bajo `python/craftbio_*` y todos los `Cargo.toml` → **`0` violaciones** (`clean=true`).
- **Conformidad de históricos ([`historical_artifacts_audit.md`](historical_artifacts_audit.md)):** **65 artefactos** auditados sin modificar ninguno (`historical_files_modified=0`):
  - **42 conformes nativos** (`v1.0/v1.1/v1.2`: los 32 ledgers SHA-256, 2 PNT piloto, 5 `production_pnts.json`, `campaign_state.json`, `model_registry.json`, etc.).
  - **22 conformes vía mapper no destructivo** a `craftbio-contract/1.0` con reversibilidad verificada.
  - **1 no conforme reportado honestamente (`orchestration/wp10/handoff_wp11.json`):** el sobre `craftbio-wp10-to-wp11-handoff/1.0` omitía `indications`/`human_targets` autocontenidos a nivel superior (referenciando `campaign_state.json` por hash), lo cual justifica la exigencia de `scope` autocontenido en `craftbio-contract/1.0` (ya aplicado en [`handoff_wp12.json`](handoff_wp12.json)).

---

## 4. Instalación gobernada en `craftbio-daemon` (`--dry-run` por defecto)

- Descriptor generado: [`daemon_install_descriptor.json`](daemon_install_descriptor.json) — valida `orchestration/wp10/craftbiod_registry_manifest.json` contra `daemon-core::registry::ToolManifest`, calcula SHA-256 y exige permisos `0644` en `$CRAFT_DATA_DIR/registry.d/craftbio-campaign.json`.
- **Contrato de consumo:** `craftbio-daemon` descubre `craftbio-campaign` en tiempo de ejecución y consulta el servidor MCP local de solo lectura (`craftbio-campaign mcp`) sin red, sin escrituras y sin PII; el repositorio privado `craftbio-daemon` permanece completamente intacto.

---

## 5. Uso del CLI (`craftbio-interop`)

```bash
PYTHONPATH=python python3 -m craftbio_interop matrix
PYTHONPATH=python python3 -m craftbio_interop audit-overlaps
PYTHONPATH=python python3 -m craftbio_interop validate-envelope interoperability/wp11/handoff_wp12.json
PYTHONPATH=python python3 -m craftbio_interop migrate-envelope cmc/wp08/handoff_wp09_regulatory.json
PYTHONPATH=python python3 -m craftbio_interop validate-artifacts
PYTHONPATH=python python3 -m craftbio_interop registry-install --dry-run
PYTHONPATH=python python3 -m craftbio_interop docs-check
target/debug/craftbio-pnt validate interoperability/wp11/handoff_wp12.json --schema ContractEnvelope
```

---

## 6. Limitaciones y handoff a WP-12 ([`handoff_wp12.json`](handoff_wp12.json))

- **Limitaciones:** no se modificaron las apps ni `craftbio-daemon` (los ports offline de TepitoPe y ComplianceGate se mantienen como wrappers verificados); las limitaciones científicas heredadas (sin G7 experimental, `pending_measurement`, `uncalibrated_pending_wp02`, `pep_mhc1_immunogenicity=not_evaluated`, prototipo off-target de 47 genes, Turner-2004 sin pseudoknots ni $\Delta G$ de m1$\Psi$) siguen vigentes.
- **Siguiente paso (WP-12 — Estructura de ARN, complejos y membranas):** emitir predicciones estructurales 3D de ARN, complejos proteína–ácido nucleico y membranas/endosomas sobre `BiomolCraft`/`DockCraft` envueltas en `craftbio-contract/1.0` (`evidence_type="predicted"`), respetando Gate G5 y la separación estricta de escalas energéticas.
