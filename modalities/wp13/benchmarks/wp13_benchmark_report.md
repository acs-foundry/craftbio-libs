# WP-13 Benchmarks Anti-Leakage por Modalidad Ampliada (`craftbio-bench`)

> **AVISO DE HONESTIDAD CIENTÍFICA:** Los 6 datasets v1.0 son `synthetic_labeled_v1` (`real_experimental_data=false`) utilizados únicamente para verificar los splits anti-leakage y el harness `craftbio-bench`. El estado de validación experimental real es **`not_evaluated` / `uncalibrated_pending_wp02`** en las 6 modalidades; las cifras sintéticas de humo del harness **NO** son validación experimental ni desbloquean ningún gate.

| Modalidad | Estrategia anti-leakage | Zero-leakage | Estado real | Smoke sintético ECE | Smoke sintético Brier | Smoke F1 | Smoke cobertura (%) | Abstención |
| :--- | :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `circrna_sarna_advanced` | `gene_and_seed_cluster` | `True` | **`not_evaluated`** | 0.248 | 0.065 | 1.000 | 100.0% | 0.18 |
| `aptamers` | `gene_and_seed_cluster` | `True` | **`not_evaluated`** | 0.288 | 0.094 | 1.000 | 81.8% | 0.00 |
| `aav_cassettes_governed` | `gene_and_seed_cluster` | `True` | **`not_evaluated`** | 0.271 | 0.085 | 1.000 | 90.9% | 0.00 |
| `rna_editing_adar_cas13` | `gene_and_seed_cluster` | `True` | **`not_evaluated`** | 0.224 | 0.062 | 1.000 | 90.9% | 0.00 |
| `conjugated_peptides` | `scaffold_and_kmer_jaccard_cluster` | `True` | **`not_evaluated`** | 0.235 | 0.068 | 1.000 | 100.0% | 0.00 |
| `combinatorial_libraries` | `scaffold_and_kmer_jaccard_cluster` | `True` | **`not_evaluated`** | 0.172 | 0.036 | 1.000 | 100.0% | 0.00 |
