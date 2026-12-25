# Informe Piloto WP-05 — `somatic_editing_pnpla3` (`PNPLA3` / MASLD)

- **Decisión Gate G3 (Diseño):** `conditional_pass` · **Decisión Gate G4 (WP-04):** **`conditional_pass`**
- **Conteo G4:** `total=9` · `pass=0` · `conditional_pass=8` · `fail=1`
- **Criterio de entrega/formulación:** `pending_wp06` (sin simular WP-06)
- **Bundle WP-05 SHA-256:** `1d9d5e3b4b9ab5f581d3651340d1acaf467ff110aa1af79ed6eef24549157449`
- **Ledger WP-01:** `wp05_ledger.jsonl` (`verified=True`, `entries=39`, `negatives=3`, `gates=11`, `chain=eefd224fddbc3d2f05606e513ed54fd4c17447afc0e1250b8150c7124aabb902`)

| ID | Modalidad | Control neg. | G4 | Pass/Flag/Fail/Abst | Motivo explicable WP-04 G4 |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `EDIT-PNPLA3-CAS9-FE-01` | `somatic_crispr_cas9` | `False` | **conditional_pass** | 3/2/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity, nuc_genotoxicity_reactogenicity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `EDIT-PNPLA3-BE-01` | `somatic_base_editing` | `False` | **conditional_pass** | 4/1/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `EDIT-PNPLA3-PE-01` | `somatic_prime_editing` | `False` | **conditional_pass** | 4/1/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `EDIT-PNPLA3-CAS9-FE-02` | `somatic_crispr_cas9` | `False` | **conditional_pass** | 3/2/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity, nuc_genotoxicity_reactogenicity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `EDIT-PNPLA3-BE-02` | `somatic_base_editing` | `False` | **conditional_pass** | 4/1/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `EDIT-PNPLA3-PE-02` | `somatic_prime_editing` | `False` | **conditional_pass** | 4/1/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `EDIT-PNPLA3-NEG-OFFTARGET-BYSTANDER` | `somatic_crispr_cas9` | `True` | **fail** | 2/2/1/0 | Hard G4 failure on endpoint(s): nuc_serum_stability_chemistry |
| `OLIGO-PNPLA3-SIRNA_GALNAC-01` | `sirna_galnac` | `False` | **conditional_pass** | 3/1/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `OLIGO-PNPLA3-ASO_GAPMER-01` | `aso_gapmer` | `False` | **conditional_pass** | 3/1/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
