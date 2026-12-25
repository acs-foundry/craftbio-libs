# Propuesta de Extensión Documentada (NO APLICADA) para BiomolCraft y DockCraft

> **Regla de fronteras WP-11/WP-12:** `craftbio-libs` NO modifica repositorios de apps externas ni el repositorio privado `craftbio-daemon`. Este documento registra hallazgos verificados por ejecución durante WP-12 y propone parches mínimos para aplicar en el futuro dentro de cada repositorio propietario si el equipo lo decide.

## 1. BiomolCraft (`biomolcraft-cli 1.3.0`) — 3 hallazgos verificados

Durante la sonda en vivo sobre `GGGCUUCGGCCC` (`biomolcraft-cli build --kind rna`, `inspect`, `measure`, `gbsa`), se observaron tres brechas concretas:

1. **Choques estéricos en dúplex A-form recién construidos (`build --kind rna`):**
   - Evidencia: `biomolcraft-cli inspect` reportó `60 inter-residue heavy-atom clash(es) < 1.85 Å` (p. ej. `A:U5.C4` vs `B:A8.N6` a `0.89 Å`).
   - Propuesta mínima: ajustar el desplazamiento radial/inclinación de la hebra antiparalela B (`+1.6 Å` separación C1'–C1' hacia `10.4 Å` canónicos A-form) o ejecutar relajación local de 20 pasos antes de emitir el PDB.
2. **Carga formal nula en ácidos nucleicos dentro de `gbsa`:**
   - Evidencia: `biomolcraft-cli gbsa` reportó `net_charge_e = 0.0` y `dipole_magnitude_debye = 0.0` en el dúplex ARN de 12 pb (`chains A, B`).
   - Propuesta mínima: asignar carga formal `-1.0 e` por grupo fosfato (`P`/`OP1`/`OP2`) en residuos `A/C/G/U/DA/DC/DG/DT` dentro del calculador Still GB/SA y documentar fuerza iónica (`150 mM NaCl` / `Mg2+` implícito).
3. **Soporte de topologías 3D de horquilla/lazo/G4 en `build --kind rna`:**
   - Evidencia: `build --kind rna` genera siempre un dúplex bicatenario A+B incluso para una horquilla monocatenaria (`GGGCUUCGGCCC`).
   - Propuesta mínima: aceptar `--dot-bracket` opcional para construir tallos A-form + arcos de lazo/G4 sin colisiones, alineando su salida con el descriptor coarse-grained de `craftbio_struct.rna_3d`.

## 2. DockCraft (`dockcraft-cli 1.1.0`) — 2 extensiones propuestas

1. **Tipado de receptores/ligandos de ácidos nucleicos:**
   - Evidencia: `dock`, `score-pose` y `prepare-receptor` operan sobre proteínas y moléculas pequeñas (`MW <= 900 Da`); no admiten oligos/aptámeros ni complejos guía–Cas9 / Ago2–RISC / RNase H1.
   - Propuesta mínima: añadir perfil de tipado de nucleótidos (cargas fosfato + átomos N/O donores/aceptores de surco menor) o enrutar directamente complejos proteína–ARN al backend opt-in `co-fold`.
2. **Instalación opt-in de `Boltz-2` / `Chai-1` (fuera de `craftbio-libs`):**
   - Evidencia: `dockcraft-cli co-fold --check-env` confirmó ausencia de `$CRAFT_DATA_DIR/envs/cofold/bin/boltz` y `chai-lab`.
   - Propuesta mínima: cuando el operador instale pesos locales opt-in, emitir el resultado envuelto en `craftbio-contract/1.0` (`evidence_type="predicted"`, `calibration_status="uncalibrated_pending_wp02"`) y verificar en WP-02 antes de habilitar cualquier mejora sobre Gate G5.
