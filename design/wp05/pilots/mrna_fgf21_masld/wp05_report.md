# Informe Piloto WP-05 — `mrna_fgf21` (`FGF21` / MASLD)

- **Decisión Gate G3 (Diseño):** `conditional_pass` · **Decisión Gate G4 (WP-04):** **`conditional_pass`**
- **Conteo G4:** `total=4` · `pass=0` · `conditional_pass=3` · `fail=1`
- **Criterio de entrega/formulación:** `pending_wp06` (sin simular WP-06)
- **Bundle WP-05 SHA-256:** `1410a36fd4d5887cbb3538e314fc91da1d498c6a2f094f61b098ff2c8924826c`
- **Ledger WP-01:** `wp05_ledger.jsonl` (`verified=True`, `entries=19`, `negatives=3`, `gates=6`, `chain=bceb12f17e5b60ad54f49124f086e121f257c129efd09823d421bcf8d919789e`)

| ID | Modalidad | Control neg. | G4 | Pass/Flag/Fail/Abst | Motivo explicable WP-04 G4 |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `RNA-FGF21-MRNA-CAP1-M1PSI` | `mrna_linear` | `False` | **conditional_pass** | 1/2/0/1 | Zero hard failures, but unconditional G4 pass blocked by: abstained/OOD endpoints (nuc_innate_immunogenicity); flagged endpoints (nuc_serum_stability_chemistry, nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `RNA-FGF21-CIRCRNA-PIE-IRES` | `circrna` | `False` | **conditional_pass** | 1/2/0/1 | Zero hard failures, but unconditional G4 pass blocked by: abstained/OOD endpoints (nuc_innate_immunogenicity); flagged endpoints (nuc_serum_stability_chemistry, nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `RNA-FGF21-SARNA-SUBGENOMIC` | `sarna` | `False` | **conditional_pass** | 1/2/0/1 | Zero hard failures, but unconditional G4 pass blocked by: abstained/OOD endpoints (nuc_innate_immunogenicity); flagged endpoints (nuc_serum_stability_chemistry, nuc_grch38_offtarget_specificity); uncalibrated endpoints (nuc_genotoxicity_reactogenicity); delivery/formulation criterion pending_wp06 |
| `RNA-FGF21-MRNA-NEG-UNCAPPED` | `mrna_linear` | `True` | **fail** | 1/1/1/1 | Hard G4 failure on endpoint(s): nuc_serum_stability_chemistry |
