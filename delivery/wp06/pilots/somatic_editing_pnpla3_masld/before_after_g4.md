# Reevaluación Gate G4 con Entrega WP-06 — `somatic_editing_pnpla3_masld`

- **Diana / Indicación:** `PNPLA3` / `MASLD`
- **Antes (sin WP-06):** `campaign_g4=conditional_pass` · `delivery=pending_wp06` · `pass=0, cond_pass=8, fail=1`
- **Después (con WP-06):** `campaign_g4=conditional_pass` · `delivery=wp06_conditional_uncalibrated` · `pass=0, cond_pass=8, fail=1`
- **Cambios de decisión G4 por candidato:** `0` / `9` (nota: ningún `conditional_pass` se fuerza a `pass` porque los proxies de entrega son `uncalibrated_pending_wp02`).
- **Ledger WP-01:** `g4_delivery_ledger.jsonl` (`verified=True`, `entries=20`, `negatives=2`, `gates=10`, `chain=17131dfba47cdd470dff568599b8efb5903ad5130799c5f413dd8aa4ba5def08`)

| Candidato | Modalidad | Antes G4 | Después G4 | Criterio entrega WP-06 | Sistema entrega | Veredictos entrega |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| `EDIT-PNPLA3-CAS9-FE-01` | `somatic_crispr_cas9` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `EDIT-PNPLA3-BE-01` | `somatic_base_editing` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `EDIT-PNPLA3-PE-01` | `somatic_prime_editing` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `EDIT-PNPLA3-CAS9-FE-02` | `somatic_crispr_cas9` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `EDIT-PNPLA3-BE-02` | `somatic_base_editing` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `EDIT-PNPLA3-PE-02` | `somatic_prime_editing` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `EDIT-PNPLA3-NEG-OFFTARGET-BYSTANDER` | `somatic_crispr_cas9` | `fail` | **fail** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `OLIGO-PNPLA3-SIRNA_GALNAC-01` | `sirna_galnac` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `galnac_conjugate` | `deliv_conjugate_targeting_uptake=pass` |
| `OLIGO-PNPLA3-ASO_GAPMER-01` | `aso_gapmer` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `unconjugated_reference` | `deliv_conjugate_targeting_uptake=flag` |
