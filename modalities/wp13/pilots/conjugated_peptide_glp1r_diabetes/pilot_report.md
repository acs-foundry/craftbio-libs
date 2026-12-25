# Piloto WP-13 — `conjugated_peptide_glp1r_diabetes` (`GLP1R` / `diabetes`)

- **Familia de modalidad:** `conjugated_peptides` | **G3:** `conditional_pass` | **G5 (lead `WP13-CPEP-C18-K20-GLP1R-01`):** **`conditional_pass`** (`predicted`, nunca `measured`)
- **Conteo:** total=`4`, `conditional_pass=3`, `fail/negativos=1`, `pass incondicional=0`
- **Ledger SHA-256:** `wp13_ledger.jsonl` (`entries=7`, `negatives=1`, `chain=f55ea945110bdc2e...`)

| ID | Subtipo / Química | Veredicto | Negativo | Motivo |
| :--- | :--- | :---: | :---: | :--- |
| `WP13-CPEP-C18-K20-GLP1R-01` | `lipid` | **`conditional_pass`** | `False` | Positional lipid conjugate at pos 20 (K) clears pharmacophore; TepitoPe & Eisenberg audited; uncalibrated |
| `WP13-CPEP-GALNAC-CTERM-GLP1R-02` | `galnac` | **`conditional_pass`** | `False` | Positional galnac conjugate at pos 31 (G) clears pharmacophore; TepitoPe & Eisenberg audited; uncalibrate |
| `WP13-CPEP-AB-CTERM-GLP1R-03` | `antibody` | **`conditional_pass`** | `False` | Positional antibody conjugate at pos 31 (G) clears pharmacophore; TepitoPe & Eisenberg audited; uncalibra |
| `WP13-CPEP-NEG-NTERM-POS1-GLP1R-04` | `lipid` | **`fail`** | `True` | BLOCKED/FAIL: attachment at position 1 falls inside protected receptor pharmacophore core (1, 9). |
