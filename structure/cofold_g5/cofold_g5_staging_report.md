# Gate G5 — Paquetes de Co-Folding 3D (`Boltz-2` / `Chai-1`) para `fw compute` / Colab L4 y GPU RTX Local

> **Estado auditable (`synthetic_pilot=False`):** Empaquetados **`16` complejos biológicos reales** (`15` `Boltz-2` MIT + `1` consenso independiente `Chai-1` Apache-2.0) en formato **`craft-compute/1.0`** listos para `fw compute submit --target colab-l4`, cuaderno Colab (`structure/cofold_g5/CraftBio_GateG5_Boltz2_Chai1_Colab.ipynb`) o ejecución local en tu **NVIDIA RTX 4080 (12 GB)**. **0 coordenadas 3D simuladas; 0 `pass` incondicionales.**

## 1. Complejos Biológicos Reales Empaquetados (Receptores Extraídos de Ensembl GRCh38)

| Bundle ID | Motor | Diana / Ind. | Rol estructural | Entidades (cadenas) | Comando `fw compute` |
|---|---|---|---|---|---|
| `G5-PNPLA3-POS12-I148M-BOLTZ2` | `boltz` | `PNPLA3` / `MASLD` | `pathogenic_i148m_matched` | `A:protein(859), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-I148M-BOLTZ2` |
| `G5-PNPLA3-POS12-WTCTRL-BOLTZ2` | `boltz` | `PNPLA3` / `MASLD` | `wt_ile148_mismatch_negative_control` | `A:protein(859), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-WTCTRL-BOLTZ2` |
| `G5-PNPLA3-POS06-I148M-BOLTZ2` | `boltz` | `PNPLA3` / `MASLD` | `pathogenic_i148m_seed_matched` | `A:protein(859), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS06-I148M-BOLTZ2` |
| `G5-PNPLA3-POS12-I148M-CHAI1` | `chai` | `PNPLA3` / `MASLD` | `cross_engine_consensus_chai1` | `A:protein(859), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-I148M-CHAI1` |
| `G5-GLP1R-SEMAGLUTIDE-BOLTZ2` | `boltz` | `GLP1R` / `diabetes` | `clinical_peptide_positive_benchmark` | `A:protein(406), B:protein(31)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-GLP1R-SEMAGLUTIDE-BOLTZ2` |
| `G5-VEGFA-PEGAPTANIB-BOLTZ2` | `boltz` | `VEGFA` / `diabetes` | `clinical_aptamer_positive_benchmark` | `A:protein(165), B:protein(165), R:rna(27)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-VEGFA-PEGAPTANIB-BOLTZ2` |
| `G5-PNPLA3-POS12-I148M-MIDPIWI-BOLTZ2` | `boltz` | `PNPLA3` / `MASLD` | `pathogenic_i148m_matched_midpiwi_12gb` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-I148M-MIDPIWI-BOLTZ2` |
| `G5-PNPLA3-POS12-WTCTRL-MIDPIWI-BOLTZ2` | `boltz` | `PNPLA3` / `MASLD` | `wt_ile148_mismatch_negative_control` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-WTCTRL-MIDPIWI-BOLTZ2` |
| `G5-KRAS-G12D-P15-MUT-MIDPIWI-BOLTZ2` | `boltz` | `KRAS` / `cancer` | `pathogenic_kras_g12d_matched_midpiwi_12gb` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-KRAS-G12D-P15-MUT-MIDPIWI-BOLTZ2` |
| `G5-KRAS-G12D-P15-WTCTRL-MIDPIWI-BOLTZ2` | `boltz` | `KRAS` / `cancer` | `wt_kras_gly12_mismatch_negative_control` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-KRAS-G12D-P15-WTCTRL-MIDPIWI-BOLTZ2` |
| `G5-KRAS-G12V-P16-MUT-MIDPIWI-BOLTZ2` | `boltz` | `KRAS` / `cancer` | `pathogenic_kras_g12v_matched_midpiwi_12gb` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-KRAS-G12V-P16-MUT-MIDPIWI-BOLTZ2` |
| `G5-KRAS-G12V-P16-WTCTRL-MIDPIWI-BOLTZ2` | `boltz` | `KRAS` / `cancer` | `wt_kras_gly12_mismatch_negative_control` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-KRAS-G12V-P16-WTCTRL-MIDPIWI-BOLTZ2` |
| `G5-KRAS-G12D-P10-MM13C-MUT-MIDPIWI-BOLTZ2` | `boltz` | `KRAS` / `cancer` | `pathogenic_kras_g12d_central_slicer_pos10_midpiwi` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-KRAS-G12D-P10-MM13C-MUT-MIDPIWI-BOLTZ2` |
| `G5-KRAS-G12D-P10-MM13C-WTCTRL-MIDPIWI-BOLTZ2` | `boltz` | `KRAS` / `cancer` | `wt_kras_gly12_central_slicer_mismatch_negative_control` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-KRAS-G12D-P10-MM13C-WTCTRL-MIDPIWI-BOLTZ2` |
| `G5-KRAS-G12V-P11-5U-MUT-MIDPIWI-BOLTZ2` | `boltz` | `KRAS` / `cancer` | `pathogenic_kras_g12v_central_slicer_pos11_midpiwi` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-KRAS-G12V-P11-5U-MUT-MIDPIWI-BOLTZ2` |
| `G5-KRAS-G12V-P11-5U-WTCTRL-MIDPIWI-BOLTZ2` | `boltz` | `KRAS` / `cancer` | `wt_kras_gly12_central_slicer_mismatch_negative_control` | `A:protein(420), R:rna(21), T:rna(21), M:ion(1), N:ion(1)` | `fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-KRAS-G12V-P11-5U-WTCTRL-MIDPIWI-BOLTZ2` |

## 2. Cómo Ejecutar e Ingerir Resultados en Gate G5 (Colab L4 o Local RTX 4080)

1. **Opción A — Vía `fw compute` en Google Colab L4 (24 GB, recomendado para AGO2 859 aa + ARN, verificado en vivo con `--dry-run`):**
   ```bash
   # Vista previa sin subir ficheros:
   fw compute submit --target colab-l4 --dry-run craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-I148M-BOLTZ2
   # Envío real tras aprobación explícita:
   fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-I148M-BOLTZ2
   fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-WTCTRL-BOLTZ2
   ```
2. **Opción B — Cuaderno Colab directo:** abrir `structure/cofold_g5/CraftBio_GateG5_Boltz2_Chai1_Colab.ipynb` en Google Colab con acelerador GPU L4/T4 y descargar `craftbio_g5_cofold_outputs.tar.gz`.
3. **Opción C — Local en tu RTX 4080 (12 GB):** ejecutar `python3 structure/cofold_g5/bundles/<BUNDLE_ID>/run_cofold.py` (instala `boltz` en un `.boltz_venv` local aislado y usa `--no_kernels` si falta cuEquivariance).
4. **Ingesta verificada SHA-256 en Gate G5:** pasar la carpeta `outputs/` a `craftbio_struct.cofold_bundles.ingest_cofold_g5_result(...)`, que comprueba cada SHA-256, audita `ipTM >= 0.65`, `pTM >= 0.70`, `pLDDT >= 75.0`, choques inter-cadena `< 2.0 Å` y `delta_ipTM(I148M - WT)`, y emite `GateDecision G5` (`conditional_pass` o `fail`, nunca `pass` incondicional).

## 3. Limitaciones Explícitas
- Bundles are staged offline (`execution_status='staged_ready_for_gpu_submission'`); zero fabricated 3D coordinates or synthetic confidence scores are generated here.
- Even after GPU execution on Colab L4 / local RTX 4080 and SHA-256 ingestion, Boltz-2/Chai-1 outputs remain `evidence_type='predicted'` and `calibration_status='uncalibrated_pending_wp02'` (Gate G5 capped at `conditional_pass`; Gate G7 experimental validation remains mandatory).
- Semaglutide is modeled as its canonical 31-aa peptide backbone (Aib2 and Lys26 C18-diacid acylation omitted from canonical protein sequence; lipidated binding effects are not captured by standard Boltz-2 protein-only co-folding).
- Pegaptanib is modeled as unmodified canonical 27-nt RNA (2'-F / 2'-OMe / 40 kDa PEG modifications are represented at the sequence level only).
