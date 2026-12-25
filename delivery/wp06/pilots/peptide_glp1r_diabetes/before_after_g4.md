# Reevaluación Gate G4 con Entrega WP-06 — `peptide_glp1r_diabetes`

- **Diana / Indicación:** `GLP1R` / `diabetes`
- **Antes (sin WP-06):** `campaign_g4=conditional_pass` · `delivery=pending_wp06` · `pass=0, cond_pass=14, fail=2`
- **Después (con WP-06):** `campaign_g4=conditional_pass` · `delivery=wp06_evaluated_mixed_conditional_and_fail` · `pass=0, cond_pass=14, fail=2`
- **Cambios de decisión G4 por candidato:** `0` / `16` (nota: ningún `conditional_pass` se fuerza a `pass` porque los proxies de entrega son `uncalibrated_pending_wp02`).
- **Ledger WP-01:** `g4_delivery_ledger.jsonl` (`verified=True`, `entries=34`, `negatives=4`, `gates=17`, `chain=0579ce1ca7244153577522149272cdebc4b9fbc320f4cece4916113e1f281395`)

| Candidato | Modalidad | Antes G4 | Después G4 | Criterio entrega WP-06 | Sistema entrega | Veredictos entrega |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| `PEP-GLP1R-012` | `peptide_cyclic` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-006` | `peptide_n_methylated` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-008` | `peptide_d_amino` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-009` | `peptide_d_amino` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-007` | `peptide_n_methylated` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-013` | `peptide_stapled` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-016` | `peptide_lipopeptide` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lipid_conjugate` | `deliv_conjugate_targeting_uptake=pass` |
| `PEP-GLP1R-011` | `peptide_linear` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-015` | `peptide_lipopeptide` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lipid_conjugate` | `deliv_conjugate_targeting_uptake=pass` |
| `PEP-GLP1R-010` | `peptide_linear` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-002` | `peptide_linear` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-001` | `peptide_linear` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-003` | `peptide_linear` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-014` | `peptide_stapled` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `PEP-GLP1R-005` | `peptide_linear` | `fail` | **fail** | `wp06_fail` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=fail` |
| `PEP-GLP1R-004` | `peptide_linear` | `fail` | **fail** | `wp06_fail` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=fail` |
