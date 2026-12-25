# Reevaluación Gate G4 con Entrega WP-06 — `aptamer_vegfa_diabetes`

- **Diana / Indicación:** `VEGFA` / `diabetes`
- **Antes (sin WP-06):** `campaign_g4=conditional_pass` · `delivery=pending_wp06` · `pass=0, cond_pass=3, fail=3`
- **Después (con WP-06):** `campaign_g4=conditional_pass` · `delivery=wp06_evaluated_mixed_conditional_and_fail` · `pass=0, cond_pass=3, fail=3`
- **Cambios de decisión G4 por candidato:** `0` / `6` (nota: ningún `conditional_pass` se fuerza a `pass` porque los proxies de entrega son `uncalibrated_pending_wp02`).
- **Ledger WP-01:** `g4_delivery_ledger.jsonl` (`verified=True`, `entries=14`, `negatives=6`, `gates=7`, `chain=0516db1f2014edab99c8883c83e3e531ff4d0236be923a906be62f6e003c8c81`)

| Candidato | Modalidad | Antes G4 | Después G4 | Criterio entrega WP-06 | Sistema entrega | Veredictos entrega |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| `APT-VEGFA-SL-FULL-01` | `aptamer` | `fail` | **fail** | `wp06_conditional_uncalibrated` | `peg_aptamer_conjugate` | `deliv_conjugate_targeting_uptake=flag` |
| `APT-VEGFA-SL-TRUNC-02` | `aptamer` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `peg_aptamer_conjugate` | `deliv_conjugate_targeting_uptake=flag` |
| `APT-VEGFA-SL-STAB-03` | `aptamer` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `peg_aptamer_conjugate` | `deliv_conjugate_targeting_uptake=flag` |
| `APT-VEGFA-G4-04` | `aptamer` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `peg_aptamer_conjugate` | `deliv_conjugate_targeting_uptake=flag` |
| `APT-VEGFA-NEG-UNMOD-UNFOLDED` | `aptamer` | `fail` | **fail** | `wp06_fail` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=fail` |
| `CASS-VEGFA-LNP_CPG_DEPLETED_PDNA` | `plasmid_dna_vector` | `fail` | **fail** | `wp06_conditional_uncalibrated` | `lnp_plus_governed_pdna_vector` | `deliv_vector_governance_packaging=flag, deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=flag` |
