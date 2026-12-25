# Ficha de Diseño WP-13 — `combinatorial_libraries`

**Diversity- & Novelty-Controlled Combinatorial Libraries (Peptides & Oligonucleotides)**
- **Extiende (sin duplicar):** `craftbio_discover.generators, craftbio_cmc.guardrails`
- **Estado de calibración:** `uncalibrated_pending_wp02` | **Hash:** `766d4e3f17bac0c2...`

## 1. Encaje terapéutico en el ámbito (diabetes / MASLD / cáncer)
- **Diabetes:** Focused SAR libraries around incretin/receptor scaffolds (GLP1R/GIPR) or VEGFA aptamer loops with novelty/diversity guarantees.
- **MASLD:** Combinatorial siRNA/ASO chemical-pattern & sequence-variant libraries for PNPLA3/HSD17B13/PCSK9.
- **Cáncer:** Targeted peptide/aptamer/oligo optimization libraries restricted strictly to WP-01 cancer targets.

## 2. Subtipos cubiertos
- peptide_positional_combinatorial_library (variable positions + canonical/Aib/D-aa chemistry alphabet)
- oligo_sequence_and_chemistry_combinatorial_library (variable sequence positions + 2'-OMe/2'-F/PS pattern variants)

## 3. Reglas de diseño y restricciones
- Exact theoretical sequence-space size computed (`prod(|alphabet_i|)`, `evidence_type='computed'`).
- Deterministic seeded sampling (`seed`) with explicit intra-library diversity (mean pairwise 3-mer Jaccard distance) and novelty against WP-03 catalogs.
- Mandatory WP-01 allowlist enforcement + `ComplianceGate` (`run_compliance_and_sequence_screen`) on EVERY sampled member; rejected members preserved in discard log.
- Descriptor-only space exploration: strictly prohibits automated library synthesis orders or vendor checkout.

## 4. Motores reutilizados, AD e incertidumbre
- **Motores:** `craftbio_discover.generators, craftbio_discover.scope, craftbio_cmc.guardrails, craftbio_bench.splits`
- **AD:** Combinatorial space cardinality, Jaccard diversity, and catalog novelty are exact (`computed`); downstream biological hit-rate is `uncalibrated_pending_wp02`.
- **Política de abstención:** Reject libraries with out-of-scope targets, empty alphabets, or ComplianceGate blocks; never predict wet screening hit rate without labeled data.

## 5. Controles de seguridad y ámbito
- WP-01 allowlist required up front; every generated member screened through GeneCraft-aligned ComplianceGate.
- Zero vendor library ordering, zero synthesis dispatch (`purchasing_enabled=false`).

## 6. Handoff Entrega / PK-PD / CMC
- **WP-06 Entrega:** Routes filtered shortlist members into modality-specific WP-06 delivery descriptors.
- **WP-07 PK/PD:** Downstream shortlist only (not full combinatorial library).
- **WP-08 CMC:** Descriptor-only library sizing; no synthesis quotes or parallel-synthesizer execution.

## 7. Limitaciones y plan de validación experimental (Gate G7)
- *Límite:* Activity ML ranking remains blocked pending labeled assay datasets (WP-03/WP-10 invariant).
- *Límite:* Combinatorial diversity is sequence k-mer based; 3D conformational diversity is not computed across full pools.
- *Plan G7:* G7-1: Tiered shortlist selection (<=10 diverse top members) via WP-10 VOI prior to any external screening proposal.
- *Plan G7:* G7-2: Primary biochemical binding/knockdown assay with matched negative controls to unlock Round-2 calibrated ML.
