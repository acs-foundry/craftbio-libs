# Ficha de Dosis, PBPK/PD y Gate G6 (WP-07) — `peptide_glp1r_diabetes`

- **Diana / Indicación:** `GLP1R` / `diabetes`
- **Decisión de campaña Gate G6:** **`conditional_pass`** (`pass=0`, `conditional_pass=9`, `fail=7` / `16`)
- **Ledger WP-01:** `g6_pkpd_ledger.jsonl` (`verified=True`, `entries=34`, `negatives=14`, `gates=17`, `chain=76b3691ef0edff61e32b6c60ebefbb7cf4a167e5757023f76564d1055a9a109d`)
- **Separación de evidencia:** conservación de masa ODE es `computed` (`<1e-6`); `t1/2` tiene calibración condicional en `craftbio-bench`; EC50/IC50, escape endosomal y proxies de entrega WP-06 permanecen `uncalibrated_pending_wp02` (bloquean `pass` incondicional).

| Candidato | Modalidad | G4→G6 | Régimen | t1/2 (h) | Kp diana | PD pico / valle (%) | Margen | Especie | Driver sensibilidad |
| :--- | :--- | :---: | :--- | ---: | ---: | :---: | ---: | :--- | :--- |
| `PEP-GLP1R-012` | `peptide_cyclic` | `conditional_pass` → **conditional_pass** | `10.0 mg SC q1.0d` | 3.492 | 0.7 | 99.23 / 93.69 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-006` | `peptide_n_methylated` | `conditional_pass` → **conditional_pass** | `10.0 mg SC q1.0d` | 2.22 | 0.7 | 99.05 / 79.01 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-008` | `peptide_d_amino` | `conditional_pass` → **conditional_pass** | `10.0 mg SC q1.0d` | 2.423 | 0.7 | 99.08 / 83.53 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-009` | `peptide_d_amino` | `conditional_pass` → **conditional_pass** | `10.0 mg SC q1.0d` | 2.423 | 0.7 | 99.08 / 83.53 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-007` | `peptide_n_methylated` | `conditional_pass` → **conditional_pass** | `10.0 mg SC q1.0d` | 1.671 | 0.7 | 98.92 / 55.67 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-013` | `peptide_stapled` | `conditional_pass` → **conditional_pass** | `10.0 mg SC q1.0d` | 2.558 | 0.7 | 99.11 / 85.81 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-016` | `peptide_lipopeptide` | `conditional_pass` → **conditional_pass** | `1.0 mg SC q7.0d` | 81.646 | 0.55 | 91.97 / 83.69 | 15.0x | `cynomolgus_monkey` | `clearance_CL` |
| `PEP-GLP1R-011` | `peptide_linear` | `conditional_pass` → **fail** | `5.0 mg SC q1.0d` | 0.252 | 0.651 | 95.61 / 0.0 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-015` | `peptide_lipopeptide` | `conditional_pass` → **conditional_pass** | `1.0 mg SC q7.0d` | 81.646 | 0.55 | 91.97 / 83.69 | 15.0x | `cynomolgus_monkey` | `clearance_CL` |
| `PEP-GLP1R-010` | `peptide_linear` | `conditional_pass` → **fail** | `5.0 mg SC q1.0d` | 0.252 | 0.651 | 95.61 / 0.0 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-002` | `peptide_linear` | `conditional_pass` → **fail** | `5.0 mg SC q1.0d` | 0.252 | 0.651 | 95.61 / 0.0 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-001` | `peptide_linear` | `conditional_pass` → **fail** | `5.0 mg SC q1.0d` | 0.252 | 0.651 | 95.61 / 0.0 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-003` | `peptide_linear` | `conditional_pass` → **fail** | `5.0 mg SC q1.0d` | 0.252 | 0.651 | 95.61 / 0.0 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-014` | `peptide_stapled` | `conditional_pass` → **conditional_pass** | `10.0 mg SC q1.0d` | 2.247 | 0.7 | 99.05 / 79.69 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-005` | `peptide_linear` | `fail` → **fail** | `5.0 mg SC q1.0d` | 0.154 | 0.651 | 93.93 / 0.0 | 10.0x | `rat` | `clearance_CL` |
| `PEP-GLP1R-004` | `peptide_linear` | `fail` → **fail** | `5.0 mg SC q1.0d` | 0.154 | 0.651 | 93.93 / 0.0 | 10.0x | `rat` | `clearance_CL` |
