# Gobernanza de la Allowlist de Dianas Humanas (`schemas/pnt/v1/human_target_allowlist.json`)

> **Fuente única de verdad (`// SCOPE-GUARD:`):** Todo el ecosistema WP-01/WP-02/WP-03 lee exclusivamente [`schemas/pnt/v1/human_target_allowlist.json`](../../schemas/pnt/v1/human_target_allowlist.json). Queda prohibido crear allowlists paralelas o desactivar el bloqueo por defecto.

## Procedimiento obligatorio para añadir o modificar una diana

1. **Verificación de ámbito:** Confirmar que la diana es un gen/proteína humana (*Homo sapiens*) con vínculo biológico/terapéutico documentado en al menos una indicación autorizada (`diabetes`, `MASLD` o `cancer`).
2. **Justificación y fuentes primarias:** Documentar antes del cambio:
   - Símbolo HGNC oficial (`symbol`) e identificador `hgnc_id`.
   - Identificador `uniprot` humano verificado.
   - Indicación(es) autorizada(s) y cita primaria verificable (PMID/DOI, GWAS/Open Targets/ClinVar o ensayo clínico).
   - Fecha UTC y responsable humano de la revisión.
3. **Actualización versionada (bump semver):**
   - Añadir la entrada a [`schemas/pnt/v1/human_target_allowlist.json`](../../schemas/pnt/v1/human_target_allowlist.json).
   - Incrementar el campo `"version"` (p. ej. `1.0.0` → `1.1.0` para alta de diana compatible; `2.0.0` si se retira una diana).
   - Calcular y registrar el nuevo SHA-256 de `human_target_allowlist.json` en el ledger de campaña o en una `GateDecision` G0/G1.
4. **Tests obligatorios:**
   - Actualizar el conteo esperado en `python/tests/test_wp03_scope_guard.py` y `python/tests/test_schemas.py`.
   - Verificar que `craftbio-discover scope check --target <NUEVA_DIANA> --indication <IND>` devuelve `exit 0` y que cualquier otra indicación no declarada sigue devolviendo `exit 2` (`TARGET_INDICATION_MISMATCH`).
   - Ejecutar `pytest` completo (Python) y `cargo test -p craftbio-kb --offline` (Rust) confirmando paridad total entre ambos validadores.
5. **Revisión humana:** Ningún agente puede ampliar la allowlist silenciosamente; el cambio requiere aprobación explícita del responsable humano del proyecto.
