# Política de Versionado Semántico y Deprecación — CraftBio Contract v1

1. **Compatibilidad hacia atrás (SemVer 2.0.0):**
   - `PATCH` (`1.0.x`): aclaraciones de documentación o patrones más descriptivos sin rechazar documentos válidos existentes.
   - `MINOR` (`1.x.0`): campos opcionales aditivos o nuevos valores de `kind` compatibles con consumidores `1.0`.
   - `MAJOR` (`2.0.0`): cualquier eliminación de campo obligatorio, cambio de semántica de `guardrails` o cambio de algoritmo de canonicalización SHA-256 (requiere nuevo directorio `schemas/contract/v2/` y mappers de migración).
2. **Invariantes no derogables:** ninguna versión futura puede debilitar `in_silico_only=true`, `descriptor_only=true`, `purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`, `regulatory_submission_enabled=false`, `somatic_only=true`, la allowlist humana WP-01 ni la exclusión de modelos WP-02 fallidos.
3. **Política de deprecación de formatos y adaptadores heredados:**
   - Los sobres de handoff específicos de WP-06..WP-10 (`craftbio-wp07-wp08-handoff/1.0`, `craftbio-wp08-to-wp09-regulatory-handoff/1.0`, `craftbio-wp09-to-wp10-handoff/1.0`, `craftbio-wp10-to-wp11-handoff/1.0`) se mantienen soportados como `deprecated_compatible` durante todo el ciclo `v1.x` mediante mappers no destructivos que preservan `original_schema_version` y `original_sha256`.
   - Los ports internos (`craftbio_develop` TepitoPe y `craftbio_cmc` ComplianceGate) permanecen como wrappers verificados con tests de contrato y paridad hasta que las apps canónicas (`BiomolCraft` / `GeneCraft`) expongan subcomandos CLI dedicados sin ruptura.
   - Los modelos fallidos en WP-02 (`AdmetCraft` QSAR en péptidos y `SeqCraft` solubilidad en péptidos) tienen estado permanente **`excluded`** (no meramente `deprecated`) y requieren recalibración prospectiva aprobada en WP-02 antes de levantar el bloqueo.
