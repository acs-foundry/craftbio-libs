# Informe de línea base WP-02 — `wp02-baseline-2026-12-25`

- **Fecha UTC:** `2026-12-25T11:00:00Z` · **Semilla:** `20261225` · **Bootstrap:** `400`
- **Manifest datasets SHA-256:** `dec92ba0c0b3d5505d69912942e62d122230e9a44353eda9eb0aa74fe992c670`
- **Ledger WP-01:** `baseline_ledger.jsonl` (`verified=True`, `entries=27`, `negative_results=6`, `gate_decisions=9`, `final_chain_sha256=cdb6a0fd4b119c50536cb7182e285b3f3247256cbdc6e2b6b7b4fa3d92f3da1c`)

> **Nota de honestidad (`ℹ️ HONESTY`):** Todos los splits son estrictamente anti-leakage (clusters por scaffold/k-mer o gen/seed; `zero_leakage_verified=true`). Los resultados negativos y fallos de dominio de aplicabilidad se conservan en el ledger sin maquillaje. Lo no evaluable se declara explícitamente al final sin cifras inventadas.

## 1. Tracks de clasificación binaria (calibración, cobertura, abstención, AD y enriquecimiento)

| Track | App | Modalidad | n (cal/test) | ECE | Brier (IC95) | Prec / Rec / F1 | ROC AUC | Top-k EF | Cobertura % (conformal) | Abstención nativa | AD (In/Bdr/OOD/Undec %) | Gate G10 |
| :--- | :--- | :--- | :---: | ---: | :---: | :---: | ---: | ---: | ---: | ---: | :---: | :---: |
| `genecraft_peptide_proteolysis` | GeneCraft | `peptide` | 11/17 | 0.017 | 0.003 `[0.0, 0.006025]` | 1.00/1.00/1.00 | 1.0 | 1.7 | 100.0% (harness) | 0.00 | 0/0/0/100 | **conditional_pass** |
| `genecraft_peptide_bro5` | GeneCraft | `peptide` | 11/17 | 0.196 | 0.100 `[0.055959, 0.14806]` | 0.89/1.00/0.94 | 0.986111 | 2.125 | 94.1% (harness) | 0.00 | 0/0/0/100 | **conditional_pass** |
| `seqcraft_peptide_solubility` | SeqCraft | `peptide` | 11/17 | 0.335 | 0.245 `[0.147765, 0.345159]` | 0.40/0.57/0.47 | 0.685714 | 1.942857 | 100.0% (harness) | 0.00 | 0/0/0/100 | **fail** |
| `admetcraft_peptide_domain_shift` | AdmetCraft | `peptide` | 11/17 | 0.237 | 0.278 `[0.225487, 0.327394]` | 0.50/1.00/0.67 | 0.375 | 0.425 | 100.0% (nativa) | 1.00 | 0/41/59/0 | **fail** |
| `biomolcraft_sirna_aso_triage` | BiomolCraft | `sirna_aso` | 8/16 | 0.099 | 0.117 `[0.031425, 0.230637]` | 0.80/1.00/0.89 | 0.90625 | 1.6 | 93.8% (harness) | 0.00 | 0/0/0/100 | **conditional_pass** |
| `seqcraft_local_offtarget` | SeqCraft | `sirna_aso_crispr` | 10/14 | 0.000 | 0.000 `[0.0, 0.0]` | 1.00/1.00/1.00 | 1.0 | 1.75 | 100.0% (harness) | 0.00 | 100/0/0/0 | **conditional_pass** |
| `seqcraft_somatic_guides` | SeqCraft | `somatic_crispr` | 8/12 | 0.044 | 0.006 `[0.001408, 0.014167]` | 1.00/1.00/1.00 | 1.0 | 2.0 | 100.0% (harness) | 0.00 | 0/0/0/100 | **conditional_pass** |
| `biomolcraft_mrna_leader_audit` | BiomolCraft | `mrna` | 8/12 | 0.039 | 0.007 `[0.0, 0.018178]` | 1.00/1.00/1.00 | 1.0 | 2.0 | 100.0% (harness) | 0.00 | 100/0/0/0 | **conditional_pass** |

## 2. Tracks de regresión (auditoría de transferencia molécula pequeña → péptidos)

| Track | App | Modalidad | n (cal/test) | MAE (IC95) | RMSE (IC95) | Spearman ρ | Cobertura IC90 % | Abstención OOD | AD (In/Bdr/OOD %) | Gate G10 |
| :--- | :--- | :--- | :---: | :---: | :---: | ---: | ---: | ---: | :---: | :---: |
| `admetcraft_peptide_halflife_reg` | AdmetCraft | `peptide` | 4/8 | 1.029 `[0.55625, 1.57875]` | 1.270 `[0.818458, 1.671342]` | -0.142857 | 50.0% | 0.00 | 38/62/0 | **fail** |

## 3. Capacidades declaradas NO evaluables / pendientes (sin cifras inventadas)

| App | Modalidad | Endpoint | Estado | Motivo explícito / hueco |
| :--- | :--- | :--- | :---: | :--- |
| GeneCraft | `peptide` | `target_binding_affinity` | `no_evaluable` | No peptide-target affinity or potency predictor implemented (deferred to WP-03/WP-04) |
| SeqCraft | `sirna_aso` | `knockdown_potency` | `no_evaluable` | Explicitly emits descriptors only with no potency/efficacy claim; seed_offtarget_hits always 0 |
| SeqCraft | `somatic_prime_editing` | `editing_efficiency_and_bystanders` | `no_evaluable` | Descriptor assembly only; no prime-editing efficacy/specificity model (WP-05) |
| BiomolCraft | `peptide` | `mhc_ii_immunogenicity` | `no_evaluable` | HLA-DRB1 TepitoPe module exists in bio-develop but is only wired for 3D antibody PDBs, not peptide sequence CLI input (WP-04) |
| BiomolCraft | `lnp_delivery` | `encapsulation_size_pdi_tropism` | `no_evaluable` | Fixed stoichiometric recipe template only; no predictive LNP formulation/tropism model (WP-06) |
| DockCraft | `peptide` | `protein_peptide_cofold_and_binding` | `no_evaluable` | Requires external Boltz-2/Chai-1 weights not installed in offline local environment; native Vina/HYDE is small-molecule only |
| PathCraft | `target_modality_triage` | `human_target_tractability_and_safety` | `pendiente` | Operates at human target/pathway level rather than candidate sequence level; target-modality benchmark deferred to WP-03/WP-11 |
| omics-analyst | `experimental_validation` | `wetlab_statistical_analysis` | `no_evaluable` | Downstream wet-lab/clinical statistical engine; not an in silico sequence predictor |
