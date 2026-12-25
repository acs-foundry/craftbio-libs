# WP-12 — Estructura de ARN, complejos y membranas (`craftbio-struct`)

Capa in silico de validación estructural descriptiva para ARN, péptidos, complejos proteína–ácido nucleico y proxies de interacción con membranas/endosomas dentro del ámbito autorizado WP-01 (**diabetes, MASLD y cáncer**; 47 dianas humanas en `schemas/pnt/v1/human_target_allowlist.json`).

> **Invariante de honestidad Gate G5:** toda estructura, accesibilidad, complejo o proxy de membrana emitido por WP-12 lleva `evidence_type="predicted"` (o `"computed"` / `"assumption"` donde corresponda) y **NUNCA `"measured"`**. Gate G5 **nunca** emite `pass` incondicional en silico ni promueve un `conditional_pass`/`fail` de G4/G6/G8/G9 a `pass`. Solo descriptores/PNT: sin compras, síntesis, envíos ni ejecución experimental.

## Uso del CLI `craftbio-struct`

```bash
# 1. Inventario verificado de capacidades estructurales y huecos reales
craftbio-struct capabilities

# 2. Validación geométrica en motivos de referencia (horquilla UUCG + G4 sintético)
craftbio-struct rna-3d --sequence GGGCUUCGGCCC --target FGF21 --indication MASLD --reference-check

# 3. Descriptor 3D coarse-grained (PDB + sobre craftbio-contract/1.0)
craftbio-struct rna-3d --sequence GGGCUUCGGCCC --target FGF21 --indication MASLD --modality mrna_linear --out-pdb /tmp/uucg.pdb

# 4. Accesibilidad por sitio (DeltaG_open exacto Turner-2004 + SASA 3D + GRCh38 SNP/splice/miRNA)
craftbio-struct accessibility --sequence CCAGAAGAUCACCUGCUCCA --target PNPLA3 --indication MASLD --modality sirna_galnac

# 5. Modelo de complejo + dinámica GNM + stub explícito Boltz-2/Chai-1
craftbio-struct complex --sequence CCAGAAGATCACCTGCTCCA --target PNPLA3 --indication MASLD --modality somatic_crispr_cas9

# 6. Proxy de membrana endosomal LNP (Henderson-Hasselbalch exacto + índice H_II no calibrado)
craftbio-struct membrane --target FGF21 --indication MASLD --modality mrna_linear --ionizable-lipid SM-102 --np-ratio 6.0

# 7. Reevaluación reproducible de los 5 pilotos (47 candidatos), ledgers SHA-256 y handoff WP-13
craftbio-struct run-pilots --probe-biomolcraft

# 8. Inspección del handoff nativo craftbio-contract/1.0 hacia WP-13
craftbio-struct handoff
```

## Estructura de salidas (`structure/wp12/`)

- `structural_capabilities_matrix.json` / `.md`: matriz real verificada por ejecución de `BiomolCraft`, `DockCraft`, `ChemCraft`, `craftbio_rna`, `craftbio_struct` y herramientas ausentes.
- `reference_motifs_validation.json`: autocomprobación sobre `GGGCUUCGGCCC` (UUCG) y `GGGUAGGGUAGGGUAGGG` (G4).
- `pilots/<pilot>/`: para cada uno de los 5 pilotos (`peptide_glp1r_diabetes`, `nucleic_pnpla3_masld`, `mrna_fgf21_masld`, `somatic_editing_pnpla3_masld`, `aptamer_vegfa_diabetes`):
  - `structural_assessment.json` (`craftbio-contract/1.0`)
  - `complex_models.json` (`craftbio-contract/1.0`)
  - `accessibility_map.csv`
  - `membrane_proxy.json` (`craftbio-contract/1.0`)
  - `g5_report.md`
  - `g5_summary.json` (`craftbio-contract/1.0`)
  - `wp12_ledger.jsonl` (verificado en Python y Rust `craftbio-pnt ledger verify`)
- `pilots_wp12_index.json` y `handoff_wp13.json` (sobres nativos `craftbio-contract/1.0` verificados con `craftbio-pnt validate --schema ContractEnvelope`).
- `METHODS_AND_LIMITATIONS.md`: ecuaciones, supuestos, fuentes, licencias y tabla de límites.
- `biomolcraft_dockcraft_extension_proposal.md`: propuesta documentada (no aplicada) de mejoras para `BiomolCraft` y `DockCraft`.

## Siguiente paso (WP-13)

`handoff_wp13.json` transfiere los hashes de los 5 pilotos, los huecos estructurales confirmados y la agenda de **WP-13 (Ampliación de modalidades)**: fichas de diseño y benchmarks WP-02 anti-leakage dedicados para circRNA/saRNA avanzados, aptámeros, casetes AAV gobernados, edición ARN ADAR/Cas13, péptidos conjugados y bibliotecas combinatorias bajo `craftbio-contract/1.0`.
