# Shortlist WP-03 — `GLP1R` (diabetes / `peptide`)

- **Allowlist WP-01:** v`1.0.0` (`046cd260488eb8696fc1e67c39148ac5ffef20eb4075278ed14f85d0c48b40ba`)
- **Candidatos totales:** `16` · **Seleccionados:** `5` · **Descartes/negativos preservados:** `11`
- **Gates:** `G2 = pass` · `G3 = conditional_pass` · **ModelCard:** `MC-WP03-PEP-GLP1R`
- **Activity ML Gate:** `skipped_no_labeled_data` (`uncalibrated_pending_wp02`)
- **PathCraft KG:** `calibration_status = uncalibrated_pending_wp02`
- **Ledger WP-01:** `shortlist_ledger.jsonl` (`verified=True`, `entries=35`, `negatives=11`, `chain=03d10dd60dbfc74b3ce1a75d09d36044b574332bbf68d4b0f12a902ad53192a9`)

| Estado | Rank | ID | Modalidad | Score | Novelty | Filtros | Motivo de selección / descarte |
| :--- | ---: | :--- | :--- | ---: | ---: | :--- | :--- |
| **SELECTED** | 1 | `PEP-GLP1R-012` | `peptide_cyclic` | 0.8964 | 0.938 | `none` | Selected rank #1 (score=0.8964, diversity_novelty=0.938, all modality safety/developability filters passed) |
| **SELECTED** | 2 | `PEP-GLP1R-006` | `peptide_n_methylated` | 0.5676 | 0.500 | `none` | Selected rank #2 (score=0.5676, diversity_novelty=0.500, all modality safety/developability filters passed) |
| **SELECTED** | 3 | `PEP-GLP1R-008` | `peptide_d_amino` | 0.5653 | 0.292 | `none` | Selected rank #3 (score=0.5653, diversity_novelty=0.292, all modality safety/developability filters passed) |
| **SELECTED** | 4 | `PEP-GLP1R-009` | `peptide_d_amino` | 0.5653 | 0.360 | `none` | Selected rank #4 (score=0.5653, diversity_novelty=0.360, all modality safety/developability filters passed) |
| **SELECTED** | 5 | `PEP-GLP1R-007` | `peptide_n_methylated` | 0.5652 | 0.292 | `none` | Selected rank #5 (score=0.5652, diversity_novelty=0.292, all modality safety/developability filters passed) |
| discarded | — | `PEP-GLP1R-013` | `peptide_stapled` | 0.5641 | 0.500 | `below_top_k_cutoff` | Passed filters (score=0.5641) but ranked below shortlist top_k=5 |
| discarded | — | `PEP-GLP1R-016` | `peptide_lipopeptide` | 0.5026 | 0.261 | `below_top_k_cutoff` | Passed filters (score=0.5026) but ranked below shortlist top_k=5 |
| discarded | — | `PEP-GLP1R-011` | `peptide_linear` | 0.4900 | 0.348 | `below_top_k_cutoff` | Passed filters (score=0.4900) but ranked below shortlist top_k=5 |
| discarded | — | `PEP-GLP1R-015` | `peptide_lipopeptide` | 0.4795 | 0.261 | `below_top_k_cutoff` | Passed filters (score=0.4795) but ranked below shortlist top_k=5 |
| discarded | — | `PEP-GLP1R-010` | `peptide_linear` | 0.4657 | 0.375 | `below_top_k_cutoff` | Passed filters (score=0.4657) but ranked below shortlist top_k=5 |
| discarded | — | `PEP-GLP1R-002` | `peptide_linear` | 0.4565 | 0.304 | `below_top_k_cutoff` | Passed filters (score=0.4565) but ranked below shortlist top_k=5 |
| discarded | — | `PEP-GLP1R-001` | `peptide_linear` | 0.4551 | 0.182 | `parent_reference_baseline;low_diversity_near_duplicate` | Discarded for shortlist diversity (3-mer Jaccard=0.82 > threshold 0.78 vs higher-ranked selected candidate) |
| discarded | — | `PEP-GLP1R-003` | `peptide_linear` | 0.4551 | 0.375 | `below_top_k_cutoff` | Passed filters (score=0.4551) but ranked below shortlist top_k=5 |
| discarded | — | `PEP-GLP1R-014` | `peptide_stapled` | 0.4536 | 0.694 | `below_top_k_cutoff` | Passed filters (score=0.4536) but ranked below shortlist top_k=5 |
| discarded | — | `PEP-GLP1R-005` | `peptide_linear` | 0.4327 | 0.375 | `below_top_k_cutoff` | Passed filters (score=0.4327) but ranked below shortlist top_k=5 |
| discarded | — | `PEP-GLP1R-004` | `peptide_linear` | 0.4282 | 0.304 | `below_top_k_cutoff` | Passed filters (score=0.4282) but ranked below shortlist top_k=5 |
