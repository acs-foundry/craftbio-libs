# Comparativa Explicable de Portafolio y Sensibilidad por Escenarios (WP-09)

> **DISCLAIMER (NOT LEGAL, REGULATORY, OR INVESTMENT ADVICE): This WP-09 artifact is an in silico technical program-decision descriptor citing public regulatory guidelines, public patent records, and public clinical/scientific literature. It does NOT constitute legal advice, a formal patent attorney freedom-to-operate (FTO) or patentability opinion, binding regulatory advice from FDA/EMA/ICH, nor investment advice. No regulatory submission, commercial purchase, synthesis, or wet-lab execution is authorized or performed. Independent qualified patent counsel, regulatory affairs specialists, and experimental validation (Gate G7) are mandatory prior to any clinical, IP, or capital commitment.**

- **Metodología:** evaluación por criterios explícitos y umbrales (`pass | conditional | high_risk | pending_data`); **sin score agregado opaco**.

| Piloto | Diana / Ind. | Líder (Modalidad) | G9 | Diferenciación SoC | CMC est. base (USD, supuesto) | Riesgo FTO | `pending_wp09` pend. | Recomendación escenario base (descriptor) |
| :--- | :--- | :--- | :---: | :---: | ---: | :---: | ---: | :--- |
| `peptide_glp1r_diabetes` | `GLP1R` / `diabetes` | `PEP-GLP1R-012` (`peptide_cyclic`) | **conditional_pass** | `high_risk` | $680,164 | `high` | 0 | `pivot_lead_from_cyclic_qd_to_lipopeptide_qw_before_g7` |
| `nucleic_pnpla3_masld` | `PNPLA3` / `MASLD` | `NUC-PNPLA3-007` (`somatic_crispr_cas9`) | **conditional_pass** | `conditional` | $835,647 | `high` | 1 | `prioritize_galnac_sirna_for_g7_and_attorney_fto` |
| `mrna_fgf21_masld` | `FGF21` / `MASLD` | `RNA-FGF21-MRNA-CAP1-M1PSI` (`mrna_linear`) | **conditional_pass** | `high_risk` | $989,678 | `high` | 1 | `design_around_cleancap_pie_and_test_circrna_durability_in_g7_before_scaleup` |
| `somatic_editing_pnpla3_masld` | `PNPLA3` / `MASLD` | `EDIT-PNPLA3-CAS9-FE-01` (`somatic_crispr_cas9`) | **conditional_pass** | `conditional` | $835,647 | `high` | 1 | `conditional_g7_specificity_benchmark_after_ip_licensing_assessment` |
| `aptamer_vegfa_diabetes` | `VEGFA` / `diabetes` | `APT-VEGFA-SL-TRUNC-02` (`aptamer`) | **conditional_pass** | `high_risk` | $603,778 | `medium` | 2 | `g7_pan_vegf_potency_and_vitreous_durability_gate_before_cmc_investment` |

## Observaciones estratégicas transversales (soporte de decisión, no inversión)

- PNPLA3/MASLD (GalNAc-siRNA track within nucleic_pnpla3_masld) currently presents the clearest near-term balance of genetic stratification, moderate CMC descriptor burden ($404k base est.), and reversible safety profile—pending formal GalNAc/sequence FTO and G7 validation.
- GLP1R/diabetes should internally re-rank lipopeptide QW candidates (PEP-GLP1R-015/016, $178k est.) ahead of cyclic QD (PEP-GLP1R-012, $680k est.) on dosing TPP and CMC mass, while evaluating dual-agonist differentiation before any wet-lab spend.
- Somatic editing (PNPLA3) and FGF21 mRNA/circRNA carry high platform IP stacking (LNP + CleanCap/PIE/CRISPR) and regulatory complexity (CBER Genome Editing / repeat IV LNP); both require explicit design-around/licensing review prior to G7 scale-up.
- VEGFA/diabetes aptamer benefits from legacy Macugen patent expiration (US6051698A) and truncated oligo yield, but faces the steepest clinical durability hurdle against Q12W-Q16W faricimab/Eylea HD.
