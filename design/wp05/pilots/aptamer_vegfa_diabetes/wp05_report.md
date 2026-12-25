# Informe Piloto WP-05 — `aptamer_vegfa` (`VEGFA` / diabetes)

- **Decisión Gate G3 (Diseño):** `conditional_pass` · **Decisión Gate G4 (WP-04):** **`conditional_pass`**
- **Conteo G4:** `total=6` · `pass=0` · `conditional_pass=3` · `fail=3`
- **Criterio de entrega/formulación:** `pending_wp06` (sin simular WP-06)
- **Bundle WP-05 SHA-256:** `9f5fcfb2be8e3c7e842d6ffbe033cd8af9efc5f682af331578d1a68ddbd78e0e`
- **Ledger WP-01:** `wp05_ledger.jsonl` (`verified=True`, `entries=27`, `negatives=7`, `gates=8`, `chain=8593aa5808001ff21ca21f8ccf9e886d0767d1bf38fb69a03cef94eaffe11fae`)

| ID | Modalidad | Control neg. | G4 | Pass/Flag/Fail/Abst | Motivo explicable WP-04 G4 |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `APT-VEGFA-SL-FULL-01` | `aptamer` | `False` | **fail** | 2/1/1/0 | Hard G4 failure on endpoint(s): nuc_innate_immunogenicity |
| `APT-VEGFA-SL-TRUNC-02` | `aptamer` | `False` | **conditional_pass** | 3/1/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `APT-VEGFA-SL-STAB-03` | `aptamer` | `False` | **conditional_pass** | 3/1/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `APT-VEGFA-G4-04` | `aptamer` | `False` | **conditional_pass** | 3/1/0/0 | Zero hard failures, but unconditional G4 pass blocked by: flagged endpoints (nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `APT-VEGFA-NEG-UNMOD-UNFOLDED` | `aptamer` | `True` | **fail** | 0/2/2/0 | Hard G4 failure on endpoint(s): nuc_innate_immunogenicity, nuc_serum_stability_chemistry |
| `CASS-VEGFA-LNP_CPG_DEPLETED_PDNA` | `plasmid_dna_vector` | `False` | **fail** | 0/3/1/0 | Hard G4 failure on endpoint(s): nuc_innate_immunogenicity |
