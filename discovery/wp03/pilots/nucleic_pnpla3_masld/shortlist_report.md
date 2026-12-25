# Shortlist WP-03 — `PNPLA3` (MASLD / `nucleic`)

- **Allowlist WP-01:** v`1.0.0` (`046cd260488eb8696fc1e67c39148ac5ffef20eb4075278ed14f85d0c48b40ba`)
- **Candidatos totales:** `12` · **Seleccionados:** `5` · **Descartes/negativos preservados:** `7`
- **Gates:** `G2 = pass` · `G3 = conditional_pass` · **ModelCard:** `MC-WP03-NUC-PNPLA3`
- **Activity ML Gate:** `skipped_no_labeled_data` (`uncalibrated_pending_wp02`)
- **PathCraft KG:** `calibration_status = uncalibrated_pending_wp02`
- **Ledger WP-01:** `shortlist_ledger.jsonl` (`verified=True`, `entries=27`, `negatives=7`, `chain=d7a29e000b1fc3c4bbe3be208c147e9da1554dadd91cf933459f1bf3b84e9eab`)

| Estado | Rank | ID | Modalidad | Score | Novelty | Filtros | Motivo de selección / descarte |
| :--- | ---: | :--- | :--- | ---: | ---: | :--- | :--- |
| **SELECTED** | 1 | `NUC-PNPLA3-007` | `somatic_crispr_cas9` | 0.9000 | 1.000 | `none` | Selected rank #1 (score=0.9000, diversity_novelty=1.000, all modality safety/developability filters passed) |
| discarded | — | `NUC-PNPLA3-008` | `somatic_crispr_cas9` | 0.9000 | 0.000 | `low_diversity_near_duplicate` | Discarded for shortlist diversity (3-mer Jaccard=1.00 > threshold 0.78 vs higher-ranked selected candidate) |
| **SELECTED** | 2 | `NUC-PNPLA3-009` | `somatic_crispr_cas9` | 0.9000 | 0.808 | `none` | Selected rank #2 (score=0.9000, diversity_novelty=0.808, all modality safety/developability filters passed) |
| **SELECTED** | 3 | `NUC-PNPLA3-010` | `somatic_prime_editing` | 0.9000 | 0.273 | `none` | Selected rank #3 (score=0.9000, diversity_novelty=0.273, all modality safety/developability filters passed) |
| discarded | — | `NUC-PNPLA3-011` | `somatic_prime_editing` | 0.9000 | 0.043 | `low_diversity_near_duplicate` | Discarded for shortlist diversity (3-mer Jaccard=0.96 > threshold 0.78 vs higher-ranked selected candidate) |
| **SELECTED** | 4 | `NUC-PNPLA3-012` | `somatic_prime_editing` | 0.9000 | 0.400 | `none` | Selected rank #4 (score=0.9000, diversity_novelty=0.400, all modality safety/developability filters passed) |
| **SELECTED** | 5 | `NUC-PNPLA3-001` | `sirna_galnac` | 0.8900 | 0.720 | `none` | Selected rank #5 (score=0.8900, diversity_novelty=0.720, all modality safety/developability filters passed) |
| discarded | — | `NUC-PNPLA3-004` | `aso_gapmer` | 0.6800 | 0.368 | `below_top_k_cutoff` | Passed filters (score=0.6800) but ranked below shortlist top_k=5 |
| discarded | — | `NUC-PNPLA3-002` | `sirna_galnac` | 0.6700 | 0.478 | `below_top_k_cutoff` | Passed filters (score=0.6700) but ranked below shortlist top_k=5 |
| discarded | — | `NUC-PNPLA3-003` | `sirna_galnac` | 0.5700 | 0.550 | `below_top_k_cutoff` | Passed filters (score=0.5700) but ranked below shortlist top_k=5 |
| discarded | — | `NUC-PNPLA3-005` | `aso_gapmer` | 0.5600 | 0.792 | `below_top_k_cutoff` | Passed filters (score=0.5600) but ranked below shortlist top_k=5 |
| discarded | — | `NUC-PNPLA3-006` | `aso_gapmer` | 0.5600 | 0.455 | `below_top_k_cutoff` | Passed filters (score=0.5600) but ranked below shortlist top_k=5 |
