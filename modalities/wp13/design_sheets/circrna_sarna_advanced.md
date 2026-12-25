# Ficha de Diseño WP-13 — `circrna_sarna_advanced`

**Advanced Circular RNA (circRNA) & Self-Amplifying RNA (saRNA)**
- **Extiende (sin duplicar):** `craftbio_rna.mrna_designer, craftbio_develop.nucleic_endpoints, craftbio_struct.rna_3d`
- **Estado de calibración:** `uncalibrated_pending_wp02` | **Hash:** `660586b6dd7bbc9c...`

## 1. Encaje terapéutico en el ámbito (diabetes / MASLD / cáncer)
- **Diabetes:** Durable endocrine hormone/secreted factor expression (e.g. INS, FGF21, GLP1R-axis modulators) with reduced dosing frequency.
- **MASLD:** Sustained hepatic protein replacement (e.g. FGF21, ADIPOQ) via LNP delivery without genome integration.
- **Cáncer:** Transient somatic tumor-suppressor restoration (e.g. TP53) or local immunomodulatory protein expression.

## 2. Subtipos cubiertos
- circRNA_PIE_anabaena (permuted intron-exon with flanking homology arms)
- circRNA_scarless_ligase_or_cleaved_intron (reduced foreign exon-scar innate activation)
- circRNA_IRES_variants (CVB3, HRV-B3, EMCV-compact cap-independent translation)
- saRNA_cis_replicon_descriptor (therapeutic expression descriptor ONLY; no tropism/replication gain-of-function)
- saRNA_trans_amplifying_descriptor (split replicase + GOI descriptor minimizing single-strand length)

## 3. Reglas de diseño y restricciones
- Exact protein back-translation verified on every optimized human CDS (`translate_rna(cds) == protein`).
- Compare PIE vs scarless circularization junction lengths (scar <= 10 nt preferred to reduce RIG-I/PKR sensing).
- Select IRES variant minimizing stem-occluded AUG while preserving canonical IRES domain folding.
- Minimize TLR7/8 motifs (`UGUGU`, `GUCCUUCAA`), homopolymers (>=5 nt), cryptic splice motifs, and long dsRNA stems (>=12 bp).
- saRNA replicon architecture strictly constrained to documented therapeutic expression descriptors (`modify_replication=False`, `modify_tropism=False`).

## 4. Motores reutilizados, AD e incertidumbre
- **Motores:** `craftbio_rna.mrna_designer, craftbio_rna.turner2004, craftbio_develop.nucleic_endpoints, craftbio_struct.gate_g5, craftbio_cmc.guardrails`
- **AD:** Full-length 3D abstains >320 nt (windowed <=120 nt proxy); m1Psi/m6A circularization kinetics not parameterized in Turner-2004.
- **Política de abstención:** Abstain on full-length 3D (>320 nt) and cap Gate G5 at conditional_pass pending experimental translation & RNase R validation.

## 5. Controles de seguridad y ámbito
- WP-01 47-target human allowlist (diabetes/MASLD/cancer only).
- ComplianceGate sequence screening + zero purchasing/IVT ordering.
- Strict prohibition on viral replication gain-of-function or tropism engineering in saRNA descriptors.

## 6. Handoff Entrega / PK-PD / CMC
- **WP-06 Entrega:** Hepatic or tumor-targeted LNP (SM-102/ALC-0315/DOPE; N/P 6.0); higher saRNA cargo length (>5 kb) increases microfluidic shear risk.
- **WP-07 PK/PD:** Extended intracellular mRNA persistence (circRNA exonuclease resistance) vs cytosolic dsRNA innate clearance (saRNA).
- **WP-08 CMC:** IVT + circularization efficiency (HPLC/RNase R), dsRNA removal (cellulose/RP-HPLC), integrity CE, endotoxin <5 EU/kg (all pending_measurement).

## 7. Limitaciones y plan de validación experimental (Gate G7)
- *Límite:* No experimental circularization yield, IRES translation potency, or innate IFN-beta response calibrated in WP-02.
- *Límite:* Pseudoknot/tertiary IRES folding and modified-nucleoside DeltaG not modeled.
- *Plan G7:* G7-1: RNase R resistance & capillary electrophoresis circularity confirmation.
- *Plan G7:* G7-2: Primary human hepatocyte secreted protein ELISA/LC-MS time-course (72-168 h) + IFN-beta/ISG15 qPCR panel.
