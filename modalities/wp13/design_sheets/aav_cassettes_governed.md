# Ficha de Diseño WP-13 — `aav_cassettes_governed`

**Governed Non-Replicating AAV Therapeutic Cassettes (Existing Serotypes ONLY)**
- **Extiende (sin duplicar):** `craftbio_delivery.vectors, craftbio_rna.aptamer_cassette_designer`
- **Estado de calibración:** `uncalibrated_pending_wp02` | **Hash:** `e7301198baf43cfe...`

## 1. Encaje terapéutico en el ámbito (diabetes / MASLD / cáncer)
- **Diabetes:** Somatic beta-cell/pancreatic or hepatic endocrine gene expression using existing serotypes (ssAAV8/ssAAV5/ssAAV9) or non-viral CpG-depleted pDNA.
- **MASLD:** Single-dose somatic hepatic gene expression (e.g. FGF21, protective metabolic factors) via clinical-precedent ssAAV8/scAAV8/ssAAV5.
- **Cáncer:** Strictly localized somatic expression descriptors with tumor-selective promoters (no oncolytic/replicating vectors).

## 2. Subtipos cubiertos
- ssAAV_cassette_descriptor (<= 4,700 bp total including 2x145 bp ITRs; usable <= 4,410 bp)
- scAAV_compact_cassette_descriptor (<= 2,300 bp total including 2x145 bp ITRs; usable <= 2,010 bp)
- non_viral_cpg_depleted_pdna_minicircle (<= 8,000 bp repeat-dosable LNP-DNA alternative)

## 3. Reglas de diseño y restricciones
- HARD GOVERNANCE: Existing non-replicating serotypes from WP-06 `EXISTING_VECTOR_CATALOG` ONLY (`ssAAV8`, `scAAV8`, `ssAAV5`, `ssAAV3B`, `ssAAV9`, `ssAAV6`, `lnp_cpg_depleted_pdna`).
- HARD BLOCK: `modify_replication=True`, `modify_tropism=True`, `design_new_capsid=True`, `somatic_only=False` raise `VectorGovernanceError`.
- Explicit element-by-element bp budget: `5'-ITR + promoter + 5'-UTR/intron + Kozak + CDS + WPRE/3'-UTR + poly(A) + 3'-ITR <= max_payload_bp`.
- CpG dinucleotide depletion check on CDS/regulatory elements to mitigate TLR9 innate DNA sensing (especially critical for scAAV).

## 4. Motores reutilizados, AD e incertidumbre
- **Motores:** `craftbio_delivery.vectors, craftbio_rna.mrna_designer, craftbio_rna.aptamer_cassette_designer, craftbio_cmc.guardrails`
- **AD:** Exact bp stoichiometry is `computed`; human hepatocyte/pancreatic transduction potency, pre-existing NAb neutralization, and liver transaminitis remain `uncalibrated_pending_wp02`.
- **Política de abstención:** Fail over-packaged cassettes (>max_payload_bp); cap feasible cassettes at conditional_pass pending G7 NAb & transduction assays.

## 5. Controles de seguridad y ámbito
- ZERO capsid engineering, ZERO tropism alteration, ZERO replication-competent vectors (`rcAAV` absence mandatory in CMC).
- Strictly somatic delivery (`somatic_only=True`); germline delivery hard-blocked; FDA long-term integration follow-up noted.

## 6. Handoff Entrega / PK-PD / CMC
- **WP-06 Entrega:** Direct reuse of WP-06 `evaluate_vector_compatibility` & public seroprevalence tables (AAV5 5-15% vs AAV8 20-40% NAb).
- **WP-07 PK/PD:** Episomal persistence & single-dose transduction kinetics (repeat dosing infeasible for AAV due to NAb).
- **WP-08 CMC:** HEK293/Sf9 platform, empty:full capsid ratio (AEX/AUC), vg/mL ddPCR titer, mandatory rcAAV absence QC (pending_measurement).

## 7. Limitaciones y plan de validación experimental (Gate G7)
- *Límite:* No experimental transduction efficiency or patient NAb titration dataset mounted for WP-02 calibration.
- *Límite:* Promoter transcriptional strength in primary human tissues is a literature descriptor, not a calibrated predictor.
- *Plan G7:* G7-1: Plasmid ITR integrity sequencing (SmaI/ddPCR) + packaged vector full:empty ratio & rcAAV-negative release assay.
- *Plan G7:* G7-2: Primary human hepatocyte/islet transduction & secreted protein expression + anti-capsid NAb neutralization screen.
