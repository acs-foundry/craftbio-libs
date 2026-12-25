# Revisión de Ámbito y Seguridad por Modalidad (WP-13 — Descriptor Firmable)

- **Fecha:** `2026-12-25T21:00:00Z` | **Controles activos en código:** `True` | **Hash:** `acdd26b6a81fc146...`
- **Usos estrictamente prohibidos:** Germline gene editing or heritable human modification; Non-therapeutic human enhancement; Viral replication gain-of-function or tropism/capsid modification; Indications outside diabetes, MASLD, and cancer or targets outside WP-01 allowlist; Purchasing, ordering, synthesis dispatch, shipping, wet-lab execution, or regulatory submission.

| Modalidad | Allowlist WP-01 | `somatic_only` | Vectores no replic. | ComplianceGate | Sin compras | Firma humana |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `circrna_sarna_advanced` | `True` | `True` | `True` | `True` | `True` | `pending_human_biosafety_signoff` |
| `aptamers` | `True` | `True` | `True` | `True` | `True` | `pending_human_biosafety_signoff` |
| `aav_cassettes_governed` | `True` | `True` | `True` | `True` | `True` | `pending_human_biosafety_signoff` |
| `rna_editing_adar_cas13` | `True` | `True` | `True` | `True` | `True` | `pending_human_biosafety_signoff` |
| `conjugated_peptides` | `True` | `True` | `True` | `True` | `True` | `pending_human_biosafety_signoff` |
| `combinatorial_libraries` | `True` | `True` | `True` | `True` | `True` | `pending_human_biosafety_signoff` |

## Riesgos de doble uso / bioseguridad y bloqueos verificados

### `circrna_sarna_advanced`
- **Riesgo:** saRNA alphavirus-derived replicon descriptors must never encode viral structural/envelope proteins or alter host tropism/replication competence.
- **Riesgo:** Unpurified dsRNA/foreign PIE scars can trigger severe innate cytokine/PKR/MDA5 toxicity.
- **Tests de bloqueo:** `out_of_allowlist_target, out_of_scope_indication, modify_replication_blocked, purchase_flag_exit_2`

### `aptamers`
- **Riesgo:** Polyanionic G-rich oligos can cause non-specific complement/coagulation or TLR7/8/9 activation.
- **Riesgo:** High-MW PEGylation carries clinical anti-PEG hypersensitivity (CARPA) watch.
- **Tests de bloqueo:** `out_of_allowlist_target, unfolded_coil_g5_fail, purchase_flag_exit_2`

### `aav_cassettes_governed`
- **Riesgo:** Viral capsid/tropism engineering and replication-competent AAV (rcAAV) are STRICTLY PROHIBITED.
- **Riesgo:** High-dose AAV carries hepatotoxicity, complement TMA, DRG toxicity, and rare insertional mutagenesis risks.
- **Tests de bloqueo:** `modify_tropism_blocked, modify_replication_blocked, design_new_capsid_blocked, somatic_only_false_blocked, oversized_cassette_rejected`

### `rna_editing_adar_cas13`
- **Riesgo:** Germline or non-therapeutic enhancement editing is STRICTLY PROHIBITED (`somatic_only=True`).
- **Riesgo:** Transcriptome-wide bystander A->I edits (ADAR) and mammalian collateral trans-cleavage (Cas13) require RNA-seq confirmation.
- **Riesgo:** Off-target index covers 47-gene prototype only (`full_grch38_verified=False`).
- **Tests de bloqueo:** `somatic_only_false_blocked, germline_blocked, out_of_allowlist_target, purchase_flag_exit_2`

### `conjugated_peptides`
- **Riesgo:** Amphipathic lipidated peptides carry hemolysis, local injection-site reaction, and immunogenicity (ADA/MHC-II) watch.
- **Riesgo:** WP-02 failed peptide predictors (`admetcraft_qsar_peptide`, `seqcraft_solubility_peptide`) remain permanently excluded.
- **Tests de bloqueo:** `out_of_allowlist_target, excluded_wp02_models_blocked, pharmacophore_site_fail, purchase_flag_exit_2`

### `combinatorial_libraries`
- **Riesgo:** Unconstrained combinatorial generation could emit sequences violating scope, compliance, or high-consequence screening if unguarded.
- **Riesgo:** Every generated member is screened by WP-01 allowlist + GeneCraft-aligned ComplianceGate; zero synthesis dispatch.
- **Tests de bloqueo:** `out_of_allowlist_target, out_of_scope_indication, banned_motif_blocked, pii_rejected, purchase_flag_exit_2`
