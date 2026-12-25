# Paquete CMC y Gate G8 (WP-08) — `mrna_fgf21_masld`

- **Diana / Indicación:** `FGF21` / `MASLD`
- **Decisión de campaña Gate G8:** **`conditional_pass`** (`pass=0`, `conditional_pass=3`, `fail=1` / `4`)
- **Guardrails activos:** `purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`, `ComplianceGate=allowed`, CoA=`pending_measurement`.
- **Ledger WP-01:** `g8_ledger.jsonl` (`verified=True`, `entries=10`, `negatives=2`, `gates=5`, `chain=da09b6134c4a70d2d1d7994c40dc6bcfe0c5b1645e438ec04b4e11883b72e729`)

| Candidato | Modalidad | G6→G8 | Ruta seleccionada | Rend. (%) | Demanda bruta 100p (g/a) | Presupuesto base est. (USD, supuesto) | Proveedor genérico |
| :--- | :--- | :---: | :--- | ---: | ---: | ---: | :--- |
| `RNA-FGF21-MRNA-CAP1-M1PSI` | `mrna_linear` | `conditional_pass` → **conditional_pass** | `ivt_rna_plus_lnp_formulation` | 32.65 | 111.8021 | $989,678 | `IVT_mRNA_LNP_CDMO` |
| `RNA-FGF21-CIRCRNA-PIE-IRES` | `circrna` | `conditional_pass` → **conditional_pass** | `ivt_rna_plus_lnp_formulation` | 17.81 | 204.9705 | $1,235,641 | `IVT_mRNA_LNP_CDMO` |
| `RNA-FGF21-SARNA-SUBGENOMIC` | `sarna` | `conditional_pass` → **conditional_pass** | `ivt_rna_plus_lnp_formulation` | 19.48 | 187.3306 | $1,189,071 | `IVT_mRNA_LNP_CDMO` |
| `RNA-FGF21-MRNA-NEG-UNCAPPED` | `mrna_linear` | `fail` → **fail** | `ivt_rna_plus_lnp_formulation` | 32.65 | 111.8021 | $989,678 | `IVT_mRNA_LNP_CDMO` |
