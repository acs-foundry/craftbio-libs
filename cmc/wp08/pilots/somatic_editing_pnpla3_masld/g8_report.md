# Paquete CMC y Gate G8 (WP-08) — `somatic_editing_pnpla3_masld`

- **Diana / Indicación:** `PNPLA3` / `MASLD`
- **Decisión de campaña Gate G8:** **`conditional_pass`** (`pass=0`, `conditional_pass=8`, `fail=1` / `9`)
- **Guardrails activos:** `purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`, `ComplianceGate=allowed`, CoA=`pending_measurement`.
- **Ledger WP-01:** `g8_ledger.jsonl` (`verified=True`, `entries=20`, `negatives=2`, `gates=10`, `chain=b153da0b7b5830b3a190e8cae6fcaed87accb8b8906a191491c7e43cdaee2cab`)

| Candidato | Modalidad | G6→G8 | Ruta seleccionada | Rend. (%) | Demanda bruta 100p (g/a) | Presupuesto base est. (USD, supuesto) | Proveedor genérico |
| :--- | :--- | :---: | :--- | ---: | ---: | ---: | :--- |
| `EDIT-PNPLA3-CAS9-FE-01` | `somatic_crispr_cas9` | `conditional_pass` → **conditional_pass** | `ivt_rna_plus_lnp_formulation` | 32.65 | 13.0586 | $835,647 | `IVT_mRNA_LNP_CDMO` |
| `EDIT-PNPLA3-BE-01` | `somatic_base_editing` | `conditional_pass` → **conditional_pass** | `ivt_rna_plus_lnp_formulation` | 32.65 | 13.0586 | $835,647 | `IVT_mRNA_LNP_CDMO` |
| `EDIT-PNPLA3-PE-01` | `somatic_prime_editing` | `conditional_pass` → **conditional_pass** | `ivt_rna_plus_lnp_formulation` | 32.65 | 13.0586 | $835,647 | `IVT_mRNA_LNP_CDMO` |
| `EDIT-PNPLA3-CAS9-FE-02` | `somatic_crispr_cas9` | `conditional_pass` → **conditional_pass** | `ivt_rna_plus_lnp_formulation` | 32.65 | 13.0586 | $835,647 | `IVT_mRNA_LNP_CDMO` |
| `EDIT-PNPLA3-BE-02` | `somatic_base_editing` | `conditional_pass` → **conditional_pass** | `ivt_rna_plus_lnp_formulation` | 32.65 | 13.0586 | $835,647 | `IVT_mRNA_LNP_CDMO` |
| `EDIT-PNPLA3-PE-02` | `somatic_prime_editing` | `conditional_pass` → **conditional_pass** | `ivt_rna_plus_lnp_formulation` | 32.65 | 13.0586 | $835,647 | `IVT_mRNA_LNP_CDMO` |
| `EDIT-PNPLA3-NEG-OFFTARGET-BYSTANDER` | `somatic_crispr_cas9` | `fail` → **fail** | `ivt_rna_plus_lnp_formulation` | 32.65 | 13.0586 | $835,647 | `IVT_mRNA_LNP_CDMO` |
| `OLIGO-PNPLA3-SIRNA_GALNAC-01` | `sirna_galnac` | `conditional_pass` → **conditional_pass** | `phosphoramidite_oligo` | 30.44 | 200.0618 | $404,038 | `Oligo_Phosphoramidite_CDMO` |
| `OLIGO-PNPLA3-ASO_GAPMER-01` | `aso_gapmer` | `conditional_pass` → **conditional_pass** | `phosphoramidite_oligo` | 39.35 | 1325.0125 | $783,503 | `Oligo_Phosphoramidite_CDMO` |
