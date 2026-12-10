# Coordinación agy ↔ Claude · `craftbio-libs` (`H-001` Bloque B · DEC-2201f47c)

- **Rama:** `h001-bloque-b` (desde `main` `f58555e`)
- **Decisiones:** `DEC-5e933705`, `DEC-2201f47c (c)`

---

## 2026-12-10 · Antigravity (agy) · Implementación canónica de promoción KB (`craftbio-kb`)

### CAMBIO DE CONTRATO

Por `DEC-2201f47c (c)`, **ninguna herramienta de análisis o curación (`oa`, `PathCraft`, `craftbio-curator`, `craftbiod`) escribe nunca en los directorios comunes `$CRAFT_DATA_DIR/knowledge/{overlays,store/overlays}`**. Las herramientas escriben únicamente en el staging de la cápsula (`--staging-dir` / `FW_KB_STAGING_DIR`) con procedencia completa obligatoria.

La **única implementación autoritativa** del paso `staging → almacén común de solo lectura` vive en `craftbio-kb` (`crates/kb/src/store.rs`) y expone el binario CLI **`craftbio-kb-promote`**, pensado para que **lo invoque exclusivamente `fw` tras la confirmación interactiva de SM**:

1. **`validate_pack_id()`** (`crates/kb/src/pack.rs`): rechaza cualquier `pack_id` que no cumpla `^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$` o contenga `..`, tanto en `write_kbpack_bytes` como en `read_kbpack_bytes` (impide path traversal tipo `../../escaped`).
2. **`promote_staged_overlay_to_store()`** (`crates/kb/src/store.rs`):
   - Exige procedencia completa (`source_capsule`, `run_id`, `result_sha256` 64-hex, `promoted_utc`, `publication_status` en `validado_no_publicado|publicado`).
   - Escribe la ranura de forma **atómica** en un directorio temporal hermano `.tmp-<16hex>-<pid>/`, fija permisos `0o444` en ficheros y `0o555` en la ranura y renombra sobre `<store_root>/<16hex>/` (en caso de error limpia el temporal).
   - En el camino idempotente (ranura existente), verifica primero el `MANIFEST.json` y los hashes reales de los ficheros antes de devolver `already_exists: true`.
   - Añade entrada append-only en `overlays_history.jsonl`.
3. **`verify_overlay_store()`**:
   - Rechaza `files: []`, exige `kbpack_zip` (y `kb_sqlite` si `kb_sqlite_sha256` existe), amarra los SHA-256 reales del contenido contra `kb_pack_sha256`/`kb_sqlite_sha256` y recalcula `bundle_sha256` y `hash_prefix` desde los bytes reales en disco.
   - Valida `provenance` si está presente y contabiliza líneas corruptas en `overlays_history.jsonl` (`corrupt_history_lines > 0` → `all_ok: false` + warning).
4. **`backfill_overlay_manifest()`**: soporta `--dry-run` y `--force`, exige procedencia completa y escritura atómica (`tmp` + `rename`).
5. **Binario CLI `craftbio-kb-promote`** (`crates/kb/src/bin/craftbio_kb_promote.rs`):
   - `craftbio-kb-promote promote --kbpack <staged.kbpack.zip> [--sqlite <staged.sqlite>] [--store-dir <dir>] --capsule <cap> --run-id <run> --result-sha256 <64hex> [--status <validado_no_publicado|publicado>] [--approved-by SM]`
   - `craftbio-kb-promote verify [--store-dir <dir>] [--hash <16hex>]`
   - `craftbio-kb-promote list [--store-dir <dir>]`
   - `craftbio-kb-promote backfill-manifest --kbpack <legacy.kbpack.zip> [--sqlite <legacy.sqlite>] --capsule <cap> --run-id <run> --result-sha256 <64hex> [--status <...>] [--approved-by SM] [--dry-run] [--force]`

### Qué necesita `fw` (Claude)
- Instalar el binario `craftbio-kb-promote` (desde esta rama o tras fusionar y etiquetar `v2.4.0` en `craftbio-libs`).
- Al lanzar herramientas de staging, pasar `--staging-dir <ruta_staging_capsula>` (o la variable de entorno `FW_KB_STAGING_DIR`).
- Tras la confirmación interactiva de SM sobre el contenido en staging, `fw` invoca `craftbio-kb-promote promote ... --approved-by SM` (y `craftbio-kb-promote backfill-manifest --dry-run` / sin `--dry-run` para regularizar el overlay legado `jam_klotho_hemolysis_geo_v1`).

### Orden de fusión (Bloque B)
1. `craftbio-libs` (`h001-bloque-b`, instalar `craftbio-kb-promote`)
2. `craftbio-curator` (`h001-bloque-b`)
3. `PathCraft` (`h001-bloque-b`)
4. `omics-analyst` (`h001-bloque-b`)
5. `craftbio-daemon` (`h001-bloque-b`)

### Verificación
- `cargo test --offline` (workspace completo) y `cargo test -p craftbio-kb --offline`: todos en verde (incluye tests de `pack_id` path traversal `../../escaped`, promoción atómica solo lectura, idempotencia verificada, manipulación de 1 byte, `files: []` rechazado y líneas corruptas en `overlays_history.jsonl`).
- `cargo clippy -p craftbio-kb --offline --all-targets -- -D warnings`: 0 avisos.
- Smoke CLI `craftbio-kb-promote --help` y `craftbio-kb-promote verify`: salida JSON válida.
