# Informe de Triaje WP-04 y Gate G4 — `PNPLA3` (MASLD)

- **Decisión de campaña Gate G4:** **`conditional_pass`**
- **Candidatos evaluados:** `12` · `pass=0` · `conditional_pass=12` · `fail=0`
- **Criterio de entrega/formulación:** `pending_wp06` (sin simular WP-06)
- **Modelos excluidos por fallo WP-02:** `admetcraft_qsar_peptide, seqcraft_solubility_peptide`
- **Hash calibración WP-04:** `29bb76bd02d12bea6c9b32fef346d28e6cc6e908a719a1dd365950a8a16c7326`
- **Índice off-target:** `indexed_prototype_47_human_genes_not_full_grch38` (`records=47`, `bases=3828`, `build_ms=1.345`, `full_grch38_verified=False`)
- **Ledger WP-01:** `g4_ledger.jsonl` (`verified=True`, `entries=26`, `negatives=0`, `gates=13`, `chain=adefd47d106438698abc36bda5bd512a52e447ee45ee9526741d5dc1d319ffc7`)

## Resumen explicable por candidato (sin score opaco único)

| Candidato | Modalidad | G4 | Pass | Flag | Fail | Abstain | Not Eval | Motivo principal |
| :--- | :--- | :---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `NUC-PNPLA3-007` | `somatic_crispr_cas9` | **conditional_pass** | 3 | 2 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity, nuc_genotoxicity_reactogenicity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-008` | `somatic_crispr_cas9` | **conditional_pass** | 3 | 2 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity, nuc_genotoxicity_reactogenicity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-009` | `somatic_crispr_cas9` | **conditional_pass** | 3 | 2 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity, nuc_genotoxicity_reactogenicity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-010` | `somatic_prime_editing` | **conditional_pass** | 4 | 1 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-011` | `somatic_prime_editing` | **conditional_pass** | 4 | 1 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-012` | `somatic_prime_editing` | **conditional_pass** | 4 | 1 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-001` | `sirna_galnac` | **conditional_pass** | 3 | 1 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-004` | `aso_gapmer` | **conditional_pass** | 3 | 1 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-002` | `sirna_galnac` | **conditional_pass** | 3 | 1 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-003` | `sirna_galnac` | **conditional_pass** | 3 | 1 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-005` | `aso_gapmer` | **conditional_pass** | 3 | 1 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `NUC-PNPLA3-006` | `aso_gapmer` | **conditional_pass** | 3 | 1 | 0 | 0 | 0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
