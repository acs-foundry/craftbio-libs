# WP-04 — Módulo de Developability y Seguridad Específico por Modalidad (`craftbio-develop`)

> **Ámbito estricto:** Terapéuticas humanas *in silico* para **`diabetes`**, **`MASLD`** y **`cancer`** (péptidos y ácidos nucleicos). Solo descriptores/PNT; sin ejecución experimental, compras ni envíos. Reutiliza la allowlist y ledger SHA-256 de WP-01, `craftbio-bench` de WP-02 y los pilotos/shortlists de WP-03. Ver decisiones de diseño en [`ADR-0002-developability-safety-contract.md`](ADR-0002-developability-safety-contract.md).

## 1. Matriz de endpoints y estado de calibración

| Endpoint ID | Modalidad | Motor | Estado de calibración | Métricas `craftbio-bench` (anti-leakage) | Política de abstención / límites |
| :--- | :--- | :--- | :---: | :--- | :--- |
| `pep_proteolytic_stability` | Péptido | `calibrated_model` (`GeneCraft` + calibración) | `calibrated_wp02` | `ECE=0.078, Brier=0.029, F1=0.94, AUC=1.00, Cov=100%` | Abstiene si fallo de build o `len > 45 aa` |
| `pep_bro5_permeability` | Péptido | `calibrated_model` (`GeneCraft` + Platt) | `calibrated_wp02` | `ECE=0.130` (antes 0.196), `Brier=0.044` (antes 0.100), `F1=0.88, AUC=0.986, Cov=88.2%` | Abstiene si `MW > 2500 Da`; SC marcado `flag` |
| `pep_renal_albumin_tmdd_pk` | Péptido | `deterministic_rule` (`assumption`) | `uncalibrated_pending_wp02` | Sin dataset humano calibrado (`pendiente`) | Reglas biofísicas filtración/albúmina/TMDD; `AdmetCraft` QSAR excluido |
| `pep_aggregation_formulation` | Péptido | `deterministic_rule` (`GeneCraft`) | `uncalibrated_pending_wp02` | Sin dataset DLS/ThT (`pendiente`) | GRAVY/pI/carga/liabilidades; `SeqCraft` solubilidad excluido |
| `pep_hemolysis_risk` | Péptido | `calibrated_model` (índice catiónico-anfipático) | `calibrated_wp02` | `ECE=0.056, Brier=0.005, F1=1.00, AUC=1.00, Cov=100%` | Abstiene si build falla o `len > 45 aa` |
| `pep_mhc2_hla_drb1` | Péptido | `calibrated_model` (port literal TepitoPe 8 alelos de `BiomolCraft`) | `calibrated_wp02` | `ECE=0.231, Brier=0.223, Prec=0.62, Rec=1.00, F1=0.76, AUC=0.694, Cov=100%` | Abstiene OOD si `< 9 aa`; `borderline` si D-aa/NMe/cíclico |
| `pep_mhc1_immunogenicity` | Péptido | `not_evaluated` | `not_evaluated` | Sin cifras inventadas (`no_evaluable`) | Siempre `not_evaluated` + `abstain=True`; bloquea `pass` incondicional G4 |
| `nuc_innate_immunogenicity` | Ác. nucleicos | `calibrated_model` (`BiomolCraft` + 6 sensores: TLR7/8, TLR9 CpG, RIG-I, PKR, OAS, dsRNA) | `calibrated_wp02` | `ECE=0.070, Brier=0.008, F1=1.00, AUC=1.00, Cov=93.8%` | Abstiene OOD si `len > 320 nt`; escala 2D propia (no Turner-2004) |
| `nuc_serum_stability_chemistry` | Ác. nucleicos | `calibrated_model` (sensible a 2'-OMe, 2'-F, 2'-MOE/LNA, PS, m1Ψ, circRNA y extremos) | `calibrated_wp02` | `ECE=0.091, Brier=0.025, F1=0.93, AUC=1.00, Cov=73.3%` | Abstiene si falta descriptor químico |
| `nuc_grch38_offtarget_specificity` | Ác. nucleicos | `deterministic_rule` (índice invertido 7-mer + Hamming) | `conditional_wp02` | Prototipo medido: 47 genes humanos, `build=0.89 ms`, `44.5k q/s` | `full_grch38_verified=False` salvo montar FASTA GRCh38 completo (`--grch38-fasta`) |
| `nuc_somatic_editing_safety` | Edición somática | `calibrated_model` (bystander nt4–8, indel/microhomología, translocación, poly-T) | `calibrated_wp02` | `ECE=0.163, Brier=0.042, F1=1.00, AUC=1.00, Cov=100%` | Exige `somatic_only=True` (`// SCOPE-GUARD:`); `not_applicable` en no-editores |
| `nuc_genotoxicity_reactogenicity` | Ác. nucleicos | `deterministic_rule` (`assumption`) | `uncalibrated_pending_wp02` | Reglas de clase (`pendiente`) | Marca criterio de entrega LNP/vector como `pending_wp06` |

**Exclusiones duras testeadas (`ExcludedModelError`):** `admetcraft_qsar_peptide` y `seqcraft_solubility_peptide` bloqueados en péptidos por fallo confirmado en WP-02.

---

## 2. Comandos CLI reproducibles (`craftbio-develop`)

```bash
export PYTHONPATH=/home/acs/Projects/dev/data/craftbio-libs/python

# 1. Consultar registro de endpoints y exclusiones WP-02
python3 -m craftbio_develop registry

# 2. Medir rendimiento real del índice invertido 7-mer (panel de 47 genes o FASTA GRCh38 completo)
python3 -m craftbio_develop index-benchmark
python3 -m craftbio_develop index-benchmark --fasta /ruta/a/Homo_sapiens.GRCh38.cdna.all.fa.gz

# 3. Calibración de los 7 tracks WP-04 en craftbio-bench (WP-02)
python3 -m craftbio_bench verify-datasets --manifest developability/wp04/datasets/manifest.json
python3 -m craftbio_bench run \
  --config developability/wp04/configs/wp04_calibration_bench.json \
  --out-dir developability/wp04/calibration

# 4. Evaluar candidatos WP-03, emitir GateDecision G4 y ledger WP-01 SHA-256
python3 -m craftbio_develop gate \
  --candidates discovery/wp03/pilots/peptide_glp1r_diabetes/candidates_wp01.json \
  --out-dir developability/wp04/pilots/peptide_glp1r_diabetes

python3 -m craftbio_develop gate \
  --candidates discovery/wp03/pilots/nucleic_pnpla3_masld/candidates_wp01.json \
  --out-dir developability/wp04/pilots/nucleic_pnpla3_masld

# 5. Verificación cruzada Python y Rust de los ledgers G4
./target/debug/craftbio-pnt ledger verify developability/wp04/pilots/peptide_glp1r_diabetes/g4_ledger.jsonl
./target/debug/craftbio-pnt ledger verify developability/wp04/pilots/nucleic_pnpla3_masld/g4_ledger.jsonl
```

---

## 3. Datasets WP-04 (versión `1.0.0`, splits anti-leakage `zero_leakage_verified=true`)

| Dataset | n | Split (cal/test) | Licencia | SHA-256 |
| :--- | :---: | :---: | :--- | :--- |
| `wp04_peptide_serum_stability_v1.jsonl` | 26 | 10 / 16 (scaffold + 3-mer) | MIT/Apache-2.0 + CC-BY-4.0/Public-Domain | `5702460cd1dda4d3adde383df24975b8cc1fafe25184ebb377d7ce288ebc1f30` |
| `wp04_peptide_hemolysis_v1.jsonl` | 26 | 9 / 17 (scaffold + 3-mer) | MIT/Apache-2.0 + CC-BY-4.0/Public-Domain | `1d4849f28238c299ed1dbdf8f0929d2fce51836276a7e839269db90c3fcb41d3` |
| `wp04_iedb_mhc2_peptides_v1.jsonl` | 26 | 9 / 17 (scaffold + 3-mer) | MIT/Apache-2.0 + CC0-1.0/CC-BY-4.0 | `6e1da4a74187328aa77463a9fef6a9a6f18d987b94ef78710955c2a4ff8d46bc` |
| `wp04_nucleic_innate_immunity_v1.jsonl` | 24 | 8 / 16 (gen + seed 7-mer) | MIT/Apache-2.0 + CC-BY-4.0 | `b8e912c6d5df4b37feb01d040d720b89cf5fccc20a70d7a16668fb20fa07a121` |
| `wp04_nucleic_serum_stability_v1.jsonl` | 24 | 9 / 15 (gen + seed 7-mer) | MIT/Apache-2.0 + CC-BY-4.0 | `b4b5b7d518d81a219c80a5dfabf7c2a8d18f359c7931d7449e87bc5aa44f2154` |
| `wp04_somatic_editing_safety_v1.jsonl` | 22 | 8 / 14 (gen + seed 7-mer) | MIT/Apache-2.0 + Public-Domain | `be2fd693636e01c5a6ea315c48d06ce17f6e46903e5da9dbf387304854c6ed2b` |
| `grch38_human_panel_47genes_v1.fasta` | 47 genes | Referencia off-target | MIT/Apache-2.0 + Public-Domain | `e7bfc9a4d649d0f319e5640a2a9de13000d3b5255fde2f20801a4270ec848d95` |

---

## 4. Limitaciones y siguiente paso (WP-05)

- **Limitaciones explícitas:**
  - `pep_mhc1_immunogenicity` es `not_evaluated` por ausencia de pesos locales NetMHCpan/MHCflurry.
  - El escaneo off-target por defecto corre sobre el prototipo indexado de 47 genes humanos (no el transcriptoma/genoma GRCh38 completo de ~200k transcritos / 3.1 Gb); montar el FASTA completo vía `--grch38-fasta` activa `full_grch38_verified=True`.
  - `pep_renal_albumin_tmdd_pk`, `pep_aggregation_formulation` y `nuc_genotoxicity_reactogenicity` son reglas/supuestos sin calibración experimental (`uncalibrated_pending_wp02`).
  - Los criterios de entrega/formulación se marcan `pending_wp06` sin simular resultados de LNP/GalNAc/AAV.
  - Los datasets v1 de WP-04 (`n=22..26`) combinan referencias públicas con controles sintéticos marcados; sirven para validar la infraestructura conformal y las reglas, pero deberán ampliarse con descargas completas de IEDB/DBAASP/CycPeptMPDB/Huesken/CHANGE-seq cuando se habilite ingesta masiva.
- **Siguiente paso (WP-05 — Diseño de ARN, edición somática y aptámeros):**
  1. Optimización completa de constructos mRNA/circRNA/saRNA (CDS/codones/CAI, UTR 5'/3', Kozak/IRES, capping, poly(A), minimización de dsRNA y plegado Turner-2004 real).
  2. Diseño químico posicional de siRNA/ASO/miRNA (patrones 2'-OMe/2'-F/2'-MOE/LNA/PS con restricciones de actividad RISC/RNase H1).
  3. Diseño fino de edición somática (base editing con ventana óptima anti-bystander, prime editing PBS/RTT y edición sinónima PAM-disrupting) y aptámeros estructurados, alimentando directamente el Gate G4 de WP-04.
