# Paquete CMC y Gate G8 (WP-08) — `aptamer_vegfa_diabetes`

- **Diana / Indicación:** `VEGFA` / `diabetes`
- **Decisión de campaña Gate G8:** **`conditional_pass`** (`pass=0`, `conditional_pass=3`, `fail=3` / `6`)
- **Guardrails activos:** `purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`, `ComplianceGate=allowed`, CoA=`pending_measurement`.
- **Ledger WP-01:** `g8_ledger.jsonl` (`verified=True`, `entries=14`, `negatives=6`, `gates=7`, `chain=1bd2bb19f14e992115666c5021f2db873435c3ea1aadf297af0e98076290b5e9`)

| Candidato | Modalidad | G6→G8 | Ruta seleccionada | Rend. (%) | Demanda bruta 100p (g/a) | Presupuesto base est. (USD, supuesto) | Proveedor genérico |
| :--- | :--- | :---: | :--- | ---: | ---: | ---: | :--- |
| `APT-VEGFA-SL-FULL-01` | `aptamer` | `fail` → **fail** | `phosphoramidite_oligo` | 18.81 | 831.7437 | $745,776 | `Oligo_Phosphoramidite_CDMO` |
| `APT-VEGFA-SL-TRUNC-02` | `aptamer` | `conditional_pass` → **conditional_pass** | `phosphoramidite_oligo` | 27.05 | 578.1744 | $603,778 | `Oligo_Phosphoramidite_CDMO` |
| `APT-VEGFA-SL-STAB-03` | `aptamer` | `conditional_pass` → **conditional_pass** | `phosphoramidite_oligo` | 27.05 | 578.1744 | $603,778 | `Oligo_Phosphoramidite_CDMO` |
| `APT-VEGFA-G4-04` | `aptamer` | `conditional_pass` → **conditional_pass** | `phosphoramidite_oligo` | 24.95 | 626.8369 | $631,028 | `Oligo_Phosphoramidite_CDMO` |
| `APT-VEGFA-NEG-UNMOD-UNFOLDED` | `aptamer` | `fail` → **fail** | `phosphoramidite_oligo` | 25.98 | 602.0142 | $617,128 | `Oligo_Phosphoramidite_CDMO` |
| `CASS-VEGFA-LNP_CPG_DEPLETED_PDNA` | `plasmid_dna_vector` | `fail` → **fail** | `governed_vector_production` | 42.68 | 76.3795 | $537,769 | `IVT_mRNA_LNP_CDMO` |
