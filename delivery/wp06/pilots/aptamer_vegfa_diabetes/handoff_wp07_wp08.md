# Ficha de Handoff WP-06 -> WP-07 (PK/PD) y WP-08 (CMC) — aptamer_vegfa_diabetes (VEGFA / diabetes)

> **Alcance:** Solo descriptores in silico (sin recetas húmedas, sin compras ni ejecución experimental). Todas las predicciones biofísicas de entrega están marcadas `uncalibrated_pending_wp02`.

| Candidato | Modalidad | Sistema WP-06 | Tejido | G4 con entrega | Criterio entrega | Riesgos clave |
| :--- | :--- | :--- | :--- | :---: | :--- | :--- |
| `APT-VEGFA-SL-FULL-01` | `aptamer` | `peg_aptamer_conjugate` | `pancreas` | **fail** | `wp06_conditional_uncalibrated` | 40 kDa PEGylation prevents rapid renal clearance of ~8-14 kDa aptamer, but anti-PEG immunogenicity & local/intravitreal viscosity require CMC/PK confirmation.; Cargo failed WP-04 innate immunogenicity; endosomal TLR7/8 activation risk amplified during receptor-mediated endocytosis. |
| `APT-VEGFA-SL-TRUNC-02` | `aptamer` | `peg_aptamer_conjugate` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | 40 kDa PEGylation prevents rapid renal clearance of ~8-14 kDa aptamer, but anti-PEG immunogenicity & local/intravitreal viscosity require CMC/PK confirmation. |
| `APT-VEGFA-SL-STAB-03` | `aptamer` | `peg_aptamer_conjugate` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | 40 kDa PEGylation prevents rapid renal clearance of ~8-14 kDa aptamer, but anti-PEG immunogenicity & local/intravitreal viscosity require CMC/PK confirmation. |
| `APT-VEGFA-G4-04` | `aptamer` | `peg_aptamer_conjugate` | `pancreas` | **conditional_pass** | `wp06_conditional_uncalibrated` | 40 kDa PEGylation prevents rapid renal clearance of ~8-14 kDa aptamer, but anti-PEG immunogenicity & local/intravitreal viscosity require CMC/PK confirmation. |
| `APT-VEGFA-NEG-UNMOD-UNFOLDED` | `aptamer` | `unconjugated_reference` | `pancreas` | **fail** | `wp06_fail` | Cargo failed WP-04 innate immunogenicity; endosomal TLR7/8 activation risk amplified during receptor-mediated endocytosis.; Cargo failed WP-04 serum stability; non-encapsulated conjugate cannot shield unprotected backbone from plasma nucleases/proteases. |
| `CASS-VEGFA-LNP_CPG_DEPLETED_PDNA` | `plasmid_dna_vector` | `lnp_plus_governed_pdna_vector` | `pancreas` | **fail** | `wp06_conditional_uncalibrated` | Low/moderate public tropism of existing lnp_cpg_depleted_pdna for human 'pancreas' (fit=0.35); Constrained by both extrahepatic LNP barrier and nuclear entry.; Non-viral LNP-pDNA avoids viral NAb and is repeat-dosable, but nuclear entry in non-dividing cells and cGAS-STING sensing require validation. |

## Variables de entrada para WP-07 (PBPK/PD) y CQAs preliminares para WP-08 (CMC)

### `APT-VEGFA-SL-FULL-01` (`aptamer` · `peg_aptamer_conjugate`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=shielded_by_albumin_or_40kDa_PEG`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_peg_aptamer_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `49b138a4489b95d39bb381fd257a643ad88c957bbd4e7c9dc732d0b38b2d33a6`

### `APT-VEGFA-SL-TRUNC-02` (`aptamer` · `peg_aptamer_conjugate`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=shielded_by_albumin_or_40kDa_PEG`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_peg_aptamer_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `8239a344f5686339d9a7aea0db8563dfe084105fb204b3e106ab60c9807aae0f`

### `APT-VEGFA-SL-STAB-03` (`aptamer` · `peg_aptamer_conjugate`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=shielded_by_albumin_or_40kDa_PEG`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_peg_aptamer_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `2105dde6a47cd1b35f23e8a71ef4321d2fc3313bdf8b02cce9e13d493903eeab`

### `APT-VEGFA-G4-04` (`aptamer` · `peg_aptamer_conjugate`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=shielded_by_albumin_or_40kDa_PEG`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_peg_aptamer_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `6b7872fac9f456e8a0527dddf80db42fb25f3e04627d16fb967962a5039708a0`

### `APT-VEGFA-NEG-UNMOD-UNFOLDED` (`aptamer` · `unconjugated_reference`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=None`, `apparent_pka=None`, `np_ratio=None`, `size_nm=None`, `albumin_binding=False`, `asgpr=none`, `escape=extracellular_target_no_escape_required`, `renal=rapid_renal_clearance_unconjugated_risk`, `repeat_dosing=True`.
- **WP-08 CMC (SPPS_or_phosphoramidite_synthesis_plus_unconjugated_reference_conjugation):** Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS); Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC); Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg).
- **Mediciones experimentales mínimas (G7):** Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC); Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2; Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC).
- **Handoff SHA-256:** `8df964e368269d0e6fd6573b23d999424e003f08b5da740986657bdd0f54ea8b`

### `CASS-VEGFA-LNP_CPG_DEPLETED_PDNA` (`plasmid_dna_vector` · `lnp_plus_governed_pdna_vector`)
- **WP-07 PBPK/PD:** `target_tissue=pancreas`, `payload_mw_kda=940.45`, `apparent_pka=6.68`, `np_ratio=6.0`, `size_nm=95.8`, `albumin_binding=False`, `asgpr=none`, `escape=viral_transduction_or_pdna_nuclear_entry_barrier`, `renal=none_vector_or_nanoparticle_cleared_by_RES`, `repeat_dosing=True`.
- **WP-08 CMC (E. coli GMP plasmid/minicircle fermentation + LNP microfluidic encapsulation; endotoxin (<5 EU/kg) & supercoiled >=90% QC.):** Supercoiled DNA fraction (>=90%) & antibiotic-resistance-free minicircle verification; Residual E. coli genomic DNA, RNA, protein & endotoxin (<5 EU/kg); LNP encapsulation efficiency (>=85%), hydrodynamic diameter (<110 nm) & PDI (<=0.15).
- **Mediciones experimentales mínimas (G7):** DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15); LNP encapsulation efficiency (>=85%), hydrodynamic diameter (<110 nm) & PDI (<=0.15); Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel.
- **Handoff SHA-256:** `37fe060b1962b7d893c39431f52abc675bec74cf984ac52eec503d2dd8075f70`
