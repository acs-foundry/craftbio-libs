# Registro Centralizado de Modelos y Estado de Calibración (WP-10)

- **Modelos registrados (WP-02..WP-09):** `48` (`registry_sha256=0adb643454189b37...`)
- **Distribución por estado:** `{'calibrated_wp02': 0, 'conditional_wp02': 16, 'uncalibrated_pending_wp02': 28, 'not_evaluated': 1, 'excluded': 3}`
- **Alertas de deriva bloqueantes:** `14` (impiden `pass` incondicional en G4/G10)

| Modelo | WP | Estado | ECE | Brier | Cobertura (%) | MAE | Abstención |
| :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `MC-WP02-ADMETCRAFT-PEPTIDE-DOMAIN-SHIFT` | WP-02 | `excluded` | 0.2373 | 0.2777 | 100.0000 | null | 1.0000 |
| `MC-WP02-ADMETCRAFT-PEPTIDE-HALFLIFE-REG` | WP-02 | `excluded` | null | null | 50.0000 | 1.0290 | 0.0000 |
| `MC-WP02-BIOMOLCRAFT-MRNA-LEADER-AUDIT` | WP-02 | `conditional_wp02` | 0.0387 | 0.0074 | 100.0000 | null | 0.0000 |
| `MC-WP02-BIOMOLCRAFT-SIRNA-ASO-TRIAGE` | WP-02 | `conditional_wp02` | 0.0988 | 0.1174 | 93.7500 | null | 0.0000 |
| `MC-WP02-GENECRAFT-PEPTIDE-BRO5` | WP-02 | `conditional_wp02` | 0.1956 | 0.0998 | 94.1200 | null | 0.0000 |
| `MC-WP02-GENECRAFT-PEPTIDE-PROTEOLYSIS` | WP-02 | `conditional_wp02` | 0.0172 | 0.0026 | 100.0000 | null | 0.0000 |
| `MC-WP02-PROSP-NUCLEIC-V1` | WP-02 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP02-PROSP-PEPTIDE-V1` | WP-02 | `uncalibrated_pending_wp02` | null | null | null | null | 0.8333 |
| `MC-WP02-SEQCRAFT-LOCAL-OFFTARGET` | WP-02 | `conditional_wp02` | 0.0000 | 0.0000 | 100.0000 | null | 0.0000 |
| `MC-WP02-SEQCRAFT-PEPTIDE-SOLUBILITY` | WP-02 | `excluded` | 0.3353 | 0.2445 | 100.0000 | null | 0.0000 |
| `MC-WP02-SEQCRAFT-SOMATIC-GUIDES` | WP-02 | `conditional_wp02` | 0.0442 | 0.0064 | 100.0000 | null | 0.0000 |
| `MC-WP02-WP04-NUC-INNATE-IMMUNITY` | WP-04 | `conditional_wp02` | 0.0700 | 0.0077 | 93.7500 | null | 0.0000 |
| `MC-WP02-WP04-NUC-SERUM-STABILITY` | WP-04 | `conditional_wp02` | 0.0909 | 0.0252 | 73.3300 | null | 0.0000 |
| `MC-WP02-WP04-NUC-SOMATIC-EDITING-SAFETY` | WP-04 | `conditional_wp02` | 0.1634 | 0.0423 | 100.0000 | null | 0.0000 |
| `MC-WP02-WP04-PEP-BRO5-RECALIBRATED` | WP-04 | `conditional_wp02` | 0.1299 | 0.0444 | 88.2400 | null | 0.0000 |
| `MC-WP02-WP04-PEP-HEMOLYSIS` | WP-04 | `conditional_wp02` | 0.0558 | 0.0052 | 100.0000 | null | 0.0000 |
| `MC-WP02-WP04-PEP-MHC2-DRB1` | WP-04 | `conditional_wp02` | 0.2313 | 0.2235 | 100.0000 | null | 0.0000 |
| `MC-WP02-WP04-PEP-PROTEOLYTIC-STABILITY` | WP-04 | `conditional_wp02` | 0.0780 | 0.0292 | 100.0000 | null | 0.0000 |
| `MC-WP03-NUC-PNPLA3` | WP-03 | `uncalibrated_pending_wp02` | 0.0988 | null | 93.7500 | null | 0.0000 |
| `MC-WP03-PATHCRAFT-TARGET-MODALITY` | WP-03 | `uncalibrated_pending_wp02` | null | null | null | null | null |
| `MC-WP03-PEP-GLP1R` | WP-03 | `uncalibrated_pending_wp02` | 0.1956 | null | 94.1200 | null | 0.0000 |
| `MC-WP04-NUCLEIC_ACID-PNPLA3` | WP-04 | `conditional_wp02` | 0.1550 | null | 94.5000 | null | 0.0000 |
| `MC-WP04-PEP-MHC1-NOT-EVALUATED` | WP-04 | `not_evaluated` | null | null | null | null | 1.0000 |
| `MC-WP04-PEPTIDE-GLP1R` | WP-04 | `conditional_wp02` | 0.1550 | null | 94.5000 | null | 0.0000 |
| `MC-WP05-APTAMER_VEGFA-VEGFA` | WP-05 | `uncalibrated_pending_wp02` | 0.1290 | null | 93.8000 | null | 0.0000 |
| `MC-WP05-MRNA_FGF21-FGF21` | WP-05 | `uncalibrated_pending_wp02` | 0.1290 | null | 93.8000 | null | 0.0000 |
| `MC-WP05-SOMATIC_EDITING_PNPLA3-PNPLA3` | WP-05 | `uncalibrated_pending_wp02` | 0.1290 | null | 93.8000 | null | 0.0000 |
| `MC-WP06-DELIV-APTAMER_VEGFA_DIABETES` | WP-06 | `uncalibrated_pending_wp02` | null | null | null | null | null |
| `MC-WP06-DELIV-MRNA_FGF21_MASLD` | WP-06 | `uncalibrated_pending_wp02` | null | null | null | null | null |
| `MC-WP06-DELIV-NUCLEIC_PNPLA3_MASLD` | WP-06 | `uncalibrated_pending_wp02` | null | null | null | null | null |
| `MC-WP06-DELIV-PEPTIDE_GLP1R_DIABETES` | WP-06 | `uncalibrated_pending_wp02` | null | null | null | null | null |
| `MC-WP06-DELIV-SOMATIC_EDITING_PNPLA3_MASLD` | WP-06 | `uncalibrated_pending_wp02` | null | null | null | null | null |
| `MC-WP07-PBPK-HALFLIFE-CALIBRATION` | WP-07 | `conditional_wp02` | null | null | 87.5000 | 0.3214 | 0.0000 |
| `MC-WP07-PKPD-APTAMER_VEGFA_DIABETES` | WP-07 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP07-PKPD-MRNA_FGF21_MASLD` | WP-07 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP07-PKPD-NUCLEIC_PNPLA3_MASLD` | WP-07 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP07-PKPD-PEPTIDE_GLP1R_DIABETES` | WP-07 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP07-PKPD-SOMATIC_EDITING_PNPLA3_MASLD` | WP-07 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP08-CMC-APTAMER_VEGFA_DIABETES` | WP-08 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP08-CMC-MRNA_FGF21_MASLD` | WP-08 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP08-CMC-NUCLEIC_PNPLA3_MASLD` | WP-08 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP08-CMC-PEPTIDE_GLP1R_DIABETES` | WP-08 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP08-CMC-SOMATIC_EDITING_PNPLA3_MASLD` | WP-08 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP09-REG-FTO-APTAMER_VEGFA_DIABETES` | WP-09 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP09-REG-FTO-MRNA_FGF21_MASLD` | WP-09 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP09-REG-FTO-NUCLEIC_PNPLA3_MASLD` | WP-09 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP09-REG-FTO-PEPTIDE_GLP1R_DIABETES` | WP-09 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
| `MC-WP09-REG-FTO-SOMATIC_EDITING_PNPLA3_MASLD` | WP-09 | `uncalibrated_pending_wp02` | null | null | null | null | 0.0000 |
