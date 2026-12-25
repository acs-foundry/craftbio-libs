# Reevaluación Gate G4 con Entrega WP-06 — `mrna_fgf21_masld`

- **Diana / Indicación:** `FGF21` / `MASLD`
- **Antes (sin WP-06):** `campaign_g4=conditional_pass` · `delivery=pending_wp06` · `pass=0, cond_pass=3, fail=1`
- **Después (con WP-06):** `campaign_g4=conditional_pass` · `delivery=wp06_conditional_uncalibrated` · `pass=0, cond_pass=3, fail=1`
- **Cambios de decisión G4 por candidato:** `0` / `4` (nota: ningún `conditional_pass` se fuerza a `pass` porque los proxies de entrega son `uncalibrated_pending_wp02`).
- **Ledger WP-01:** `g4_delivery_ledger.jsonl` (`verified=True`, `entries=10`, `negatives=2`, `gates=5`, `chain=28c0a860351db8a2e844843814cfc6ef00f8b06c863aaddefefac57dc2306f26`)

| Candidato | Modalidad | Antes G4 | Después G4 | Criterio entrega WP-06 | Sistema entrega | Veredictos entrega |
| :--- | :--- | :---: | :---: | :--- | :--- | :--- |
| `RNA-FGF21-MRNA-CAP1-M1PSI` | `mrna_linear` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `RNA-FGF21-CIRCRNA-PIE-IRES` | `circrna` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `RNA-FGF21-SARNA-SUBGENOMIC` | `sarna` | `conditional_pass` | **conditional_pass** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
| `RNA-FGF21-MRNA-NEG-UNCAPPED` | `mrna_linear` | `fail` | **fail** | `wp06_conditional_uncalibrated` | `lnp_formulation` | `deliv_lnp_stoichiometry_encapsulation=pass, deliv_lnp_endosomal_tropism_safety=pass` |
