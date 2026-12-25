# Protocolo de Validación Prospectiva Ciega — WP-02

- **Estado de resultados:** `blinded_pending_external_validation` (sin ejecución experimental ni resultados húmedos simulados)
- **Fecha de bloqueo UTC:** `2026-12-25T11:30:00Z`
- **Sello SHA-256 de predicciones bloqueadas (`lock_sha256`):** `4edcddb3248d62885916dad2fe3e389be2c8286b1709ff3014b95ebaaf0d8bf0`
- **Cadena final del ledger WP-01 (`prospective_ledger.jsonl`):** `967b24258b4afe9469741a0a6843362af33b24553c16e2b3cc5180a7640e2b2c`
- **Invariantes:** `in_silico_only=true`, `descriptor_only=true`, `human_approval_required=true`, `synthetic_pilot=true`.

## 1. Pilotos pre-registrados

| Piloto | ProtocolPNT | Indicación | Diana humana | Modalidad | N candidatos ciegos | Endpoints evaluables | Criterio de éxito | Criterio de parada |
| :--- | :--- | :--- | :--- | :--- | ---: | :--- | :--- | :--- |
| **Péptido** | `PNT-PROSP-PEP-001` | `diabetes` | `GLP1R` | `peptide_lipopeptide` (+ controles) | 6 (`BLIND-PEP-01..06`) | Estabilidad proteolítica, permeabilidad bRo5, solubilidad + auditoría AD | Spearman $\rho \ge 0.60$ y Top-3 EF $\ge 1.5\times$ | Error confiado fuera de dominio o bloqueo `ComplianceGate` |
| **Ácido nucleico** | `PNT-PROSP-NUC-001` | `MASLD` | `PNPLA3` | `sirna_galnac` | 6 (`BLIND-NUC-01..06`) | Knockdown mRNA hepático, accesibilidad 2D y especificidad off-target local | Precisión@3 $\ge 0.67$ y detección del control off-target (`BLIND-NUC-06`) | Fallo al detectar control off-target o motivos TLR7/8/G4 no alertados |

## 2. Procedimiento de ciego y desenmascaramiento separado

1. **Pre-registro (`PROSP-PNT-001/002`):** Los dos `ProtocolPNT` con criterios de éxito y parada se registran primero en `prospective_ledger.jsonl`.
2. **Generación y bloqueo (`locked_predictions.json`):** Las predicciones se generan con los binarios reales instalados (`genecraft-cli`, `seqcraft-cli`, `biomolcraft-cli`, `admetcraft-cli`), se calcula `lock_sha256` canónico y se sellan con `ModelCard`, `EvidenceItem` y `GateDecision` (`G7`, `decision: hold`) en `prospective_ledger.jsonl` antes de existir ningún resultado experimental.
3. **Verificación previa al desenmascaramiento:** `craftbio-bench prospective-verify --package-dir benchmarks/wp02/prospective` comprueba la cadena del ledger y el hash del paquete.
4. **Evaluación separada:** Solo cuando existan datos experimentales aprobados por revisión humana, se invoca `craftbio-bench prospective-evaluate --package-dir benchmarks/wp02/prospective --outcomes <fichero_externo.json>`, que aborta si cualquier hash del paquete bloqueado ha cambiado.

## 3. Predicciones bloqueadas — Piloto Péptido (`diabetes` / `GLP1R`)

| Rank predicho | ID ciego | Modalidad | Score compuesto | Proteasa blindada | bRo5 | Solubilidad | AdmetCraft AD (abstención) |
| ---: | :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| 1 | `BLIND-PEP-03` | `peptide_cyclic` | **0.7414** | 1.00 (0 act / 3 sh) | 0.678 | 0.19 | `Borderline` (abstain=`False`) |
| 2 | `BLIND-PEP-05` | `peptide_n_methylated` | **0.5395** | 0.80 (1 act / 4 sh) | 0.385 | 0.12 | `OutOfDomain` (abstain=`True`) |
| 3 | `BLIND-PEP-02` | `peptide_d_amino` | **0.4389** | 0.60 (2 act / 3 sh) | 0.383 | 0.12 | `OutOfDomain` (abstain=`True`) |
| 4 | `BLIND-PEP-01` | `peptide_lipopeptide` | **0.3455** | 0.40 (3 act / 2 sh) | 0.405 | 0.12 | `OutOfDomain` (abstain=`True`) |
| 5 | `BLIND-PEP-06` | `peptide_linear` | **0.1711** | 0.00 (9 act / 0 sh) | 0.537 | 0.05 | `OutOfDomain` (abstain=`True`) |
| 6 | `BLIND-PEP-04` | `peptide_linear` | **0.1380** | 0.00 (6 act / 0 sh) | 0.380 | 0.12 | `OutOfDomain` (abstain=`True`) |

## 4. Predicciones bloqueadas — Piloto Ácido Nucleico (`MASLD` / `PNPLA3`)

| Rank predicho | ID ciego | Modalidad | Score compuesto | BiomolCraft design_score | Guía MFE (escala propia) | Motivos TLR7/8 · G4 | Off-target no diana (≤2mm) |
| ---: | :--- | :--- | ---: | ---: | ---: | :---: | ---: |
| 1 | `BLIND-NUC-01` | `sirna_galnac` | **0.8900** | 89.0 | -10.41 | 0 · 0 | 0 |
| 2 | `BLIND-NUC-02` | `sirna_galnac` | **0.8900** | 89.0 | -6.03 | 0 · 0 | 0 |
| 3 | `BLIND-NUC-03` | `sirna_galnac` | **0.8900** | 89.0 | -8.96 | 0 · 0 | 0 |
| 4 | `BLIND-NUC-06` | `sirna_galnac` | **0.3100** | 100.0 | -4.64 | 3 · 0 | 1 |
| 5 | `BLIND-NUC-05` | `sirna_galnac` | **0.1400** | 89.0 | -4.05 | 11 · 0 | 0 |
| 6 | `BLIND-NUC-04` | `sirna_galnac` | **0.0000** | 0.0 | -12.11 | 0 · 0 | 0 |
