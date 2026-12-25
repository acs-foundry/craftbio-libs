# Reevaluación Gate G4 con Entrega WP-06 — `nucleic_pnpla3_masld`

- **Diana / Indicación:** `PNPLA3` / `MASLD`
- **Antes (sin WP-06):** `campaign_g4=conditional_pass` · `delivery=pending_wp06` · `pass=0, cond_pass=12, fail=0`
- **Después (con WP-06):** `campaign_g4=conditional_pass` · `delivery=wp06_conditional_uncalibrated` · `pass=0, cond_pass=12, fail=0`
- **Cambios de decisión G4 por candidato:** `0` / `12` (nota: ningún `conditional_pass` se fuerza a `pass` porque los proxies de entrega son `uncalibrated_pending_wp02`).
- **Ledger WP-01:** `g4_delivery_ledger.jsonl` (`verified=True`, `entries=26`, `negatives=0`, `gates=13`, `chain=5bb9f3aba46c5161564f6bab2f1a36d3f7d9b492a1dc91f32bfdd2a287d5539a`)

| Candidato | Modalidad | Antes G4 | Después G4 | Criterio entrega WP-06 | Sistema entrega | Veredictos entrega |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| `NUC-PNPLA3-007` | `somatic_crispr_cas9` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `NUC-PNPLA3-008` | `somatic_crispr_cas9` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `NUC-PNPLA3-009` | `somatic_crispr_cas9` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `NUC-PNPLA3-010` | `somatic_prime_editing` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `NUC-PNPLA3-011` | `somatic_prime_editing` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `NUC-PNPLA3-012` | `somatic_prime_editing` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `NUC-PNPLA3-001` | `sirna_galnac` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `galnac_conjugate` | `deliv_conjugate_targeting_uptake=pass` |
| `NUC-PNPLA3-004` | `aso_gapmer` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `NUC-PNPLA3-002` | `sirna_galnac` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `galnac_conjugate` | `deliv_conjugate_targeting_uptake=pass` |
| `NUC-PNPLA3-003` | `sirna_galnac` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `galnac_conjugate` | `deliv_conjugate_targeting_uptake=pass` |
| `NUC-PNPLA3-005` | `aso_gapmer` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
| `NUC-PNPLA3-006` | `aso_gapmer` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
