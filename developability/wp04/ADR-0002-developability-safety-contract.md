# ADR-0002 — Contrato de Developability, Seguridad por Modalidad y Gate G4 (WP-04)

- **Estado:** Aceptado (`v1.0.0`, 2026-12-25)
- **Contexto:** Tras WP-01 (esquemas/ledger), WP-02 (benchmark y calibración con splits anti-leakage) y WP-03 (descubrimiento y shortlists), el pipeline necesitaba una capa temprana de developability y seguridad específica por modalidad (Gate G4) que evitara tres riesgos críticos: (1) usar un score opaco único que oculte fallos letales de seguridad, (2) reutilizar modelos fallidos en WP-02 (`AdmetCraft` QSAR y `SeqCraft` solubilidad lineal en péptidos), y (3) fingir calibración o cobertura genómica completa cuando faltan datos o referencias locales.

## Decisiones

1. **Contrato obligatorio por `candidato × endpoint` (`EndpointResult`):**
   - Cada evaluación debe declarar `value`, `unit`, `evidence_type` (`computed | predicted | literature | assumption`), `uncertainty` (`method` + `summary` obligatorios), `ad_status` (`in_domain | borderline | out_of_domain | unknown`), `abstain`, `verdict` (`pass | flag | fail | abstain | not_evaluated | not_applicable`), `reason`, `calibration_status` y `provenance_sha256`.
   - El validador (`validate_endpoint_result`) rechaza cualquier salida sin evidencia, sin incertidumbre o que declare simultáneamente `not_evaluated` y `calibrated_wp02`.

2. **Exclusión dura de modelos fallidos en WP-02 (`EXCLUDED_WP02_FAIL_MODELS`):**
   - `admetcraft_qsar_peptide` y `seqcraft_solubility_peptide` quedan bloqueados por código (`ExcludedModelError`) para péptidos hasta que exista recalibración aprobada en `craftbio-bench`.

3. **Semántica estricta de `GateDecision` G4 (sin score opaco único):**
   - **`fail`:** si cualquier endpoint aplicable devuelve `fail`. Todo descarte se registra con `is_negative_result: true` en el ledger WP-01.
   - **`conditional_pass`:** si no hay ningún `fail`, pero existe al menos un endpoint `not_evaluated` (p. ej. MHC-I offline), `abstain`/`flag` (p. ej. índice off-target prototipo de 47 genes o péptido `<9 aa` en MHC-II), `uncalibrated_pending_wp02`, o el criterio de entrega sigue en `pending_wp06`.
   - **`pass` incondicional:** únicamente si **todos** los endpoints aplicables están calibrados y en `pass` y la entrega está validada (WP-06).

4. **Prototipo medido de índice off-target GRCh38 (`Grch38OffTargetIndex`):**
   - Como el entorno local offline carece del FASTA transcriptómico/genómico completo GRCh38 (~200k transcritos / 3.1 Gb), se implementa un índice invertido real de 7-mers + verificación Hamming con métricas de latencia y rendimiento medidas (`index_build_ms`, `query_ms`, `queries_per_sec`) sobre un panel de los 47 genes humanos de la allowlist WP-01.
   - El índice declara `full_grch38_verified = False` cuando `< 20,000` transcritos están montados y permite montar un FASTA GRCh38 completo vía `--grch38-fasta` sin cambios de código.

5. **Portabilidad auditada de HLA-DRB1 TepitoPe (`BiomolCraft`):**
   - Se portan literalmente los perfiles de bolsillo P1/P4/P6/P7/P9 de 8 alelos HLA-DRB1 de `BiomolCraft/crates/bio-develop/src/immunogenicity.rs` para péptidos (añadiendo sustracción de auto-tolerancia frente a hormonas/proteínas humanas endógenas y abstención OOD para `<9 aa`), y se calibran en `craftbio-bench` reportando su rendimiento real sin maquillaje (`AUC=0.694, ECE=0.231, cobertura conformal 100%`).

## Consecuencias
- Los dos pilotos WP-03 (`GLP1R`/`diabetes` y `PNPLA3`/`MASLD`) reciben `conditional_pass` transparente en G4 (con 2 péptidos lineales lábiles en `fail` preservados en el ledger) en lugar de un falso `pass` incondicional.
- La integración con WP-05 (diseño fino de ARN/edición/aptámeros) y WP-06 (entrega/LNP) queda acoplada mediante contratos explícitos (`pending_wp06`, `--grch38-fasta`).
