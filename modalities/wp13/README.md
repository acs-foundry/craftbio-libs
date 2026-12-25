# WP-13 — Ampliación de Modalidades y Cierre del Plan (`craftbio-modalities`)

Paquete aditivo que amplía el pipeline in silico de CraftBio con **6 familias de modalidades** (fichas de diseño, motores compatibles sin duplicación, benchmarks anti-leakage `craftbio-bench`, revisión de ámbito/seguridad, 6 pilotos con ledgers SHA-256 verificados Python/Rust y cierre integral del plan WP-01..WP-13):

1. `circrna_sarna_advanced` (PIE vs. circularización sin cicatrices, variantes IRES `CVB3`/`HRV-B3`/`EMCV`, arquitectura trans-amplificante saRNA).
2. `aptamers` (bibliotecas iniciales sembradas N30/N40, truncamiento racional, G4, estabilización `2'-F`/`2'-OMe`/`3'-invdT`/`PEG40k`).
3. `aav_cassettes_governed` (casetes modulares con presupuesto exacto de pb para `ssAAV`/`scAAV` existentes no replicativos; prohibición estricta de alterar replicación/tropismo/cápside).
4. `rna_editing_adar_cas13` (guías transitorias somáticas `ADAR` A→I con escudos G–A frente a bystander y `RfxCas13d`; índice off-target prototipo de 47 genes declarado explícitamente).
5. `conjugated_peptides` (conjugación posicional protegiendo núcleo farmacóforo, linkers escindibles/no escindibles, C18/GalNAc/anticuerpo; exclusiones WP-02 de AdmetCraft/SeqCraft intactas).
6. `combinatorial_libraries` (espacio combinatorio exacto, diversidad 3-mer Jaccard, novedad frente a catálogos WP-03 y cribado `ComplianceGate` por miembro; sin propuesta de síntesis).

## Uso del CLI `craftbio-modalities`

```bash
# Fichas de diseño y revisión firmable de ámbito/seguridad
craftbio-modalities sheets
craftbio-modalities safety-review

# Diseño aditivo por modalidad (todos emiten craftbio-contract/1.0)
craftbio-modalities circrna-sarna --target FGF21 --indication MASLD
craftbio-modalities aptamer --target VEGFA --indication diabetes
craftbio-modalities aav-cassette --target FGF21 --indication MASLD --tissue liver --vector ssAAV8
craftbio-modalities adar-cas13 --target PNPLA3 --indication MASLD
craftbio-modalities conjugated-peptide --target GLP1R --indication diabetes
craftbio-modalities combinatorial --target GLP1R --indication diabetes --family peptide --sample-size 8

# Benchmarks anti-leakage y ejecución completa de cierre WP-13
craftbio-modalities benchmark
craftbio-modalities run-all
craftbio-modalities closure
```

## Estructura de artefactos (`modalities/wp13/`)

- `design_sheets/`: 6 fichas en JSON (`craftbio-contract/1.0`) + 6 en Markdown.
- `scope_and_safety_review.json` / `.md`: checklist firmable de doble uso, bioseguridad y bloqueos verificados.
- `benchmarks/`: 6 datasets `synthetic_labeled_v1`, `manifest.json`, `wp13_benchmark_config.json`, `wp13_benchmark_results.json` y `wp13_benchmark_report.md` (estado experimental real estrictamente `not_evaluated`).
- `capability_matrix_wp13.json` / `.md`: extensión aditiva de la matriz de capacidades (WP-02/WP-04 intactas).
- `pilots/<slug>/`: 6 pilotos con `design_output.json`, `g5_check.json`, `pilot_report.md` y `wp13_ledger.jsonl` (verificados Python/Rust), más `cancer_kras_spotcheck.json` y `masld_pnpla3_oligo_library.json`.
- `pilots_wp13_index.json`, `handoff_cierre.json` (`craftbio-contract/1.0`) y [`CLOSURE.md`](CLOSURE.md) (cierre maestro del plan WP-01..WP-13).
