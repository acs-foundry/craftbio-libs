# Ficha de Diseño WP-13 — `rna_editing_adar_cas13`

**Transient Somatic RNA Editing (ADAR A->I) & RNA Knockdown (Cas13)**
- **Extiende (sin duplicar):** `craftbio_rna.oligo_editing_designer, craftbio_develop.offtarget_index, craftbio_struct.accessibility`
- **Estado de calibración:** `uncalibrated_pending_wp02` | **Hash:** `7d069171247b24a7...`

## 1. Encaje terapéutico en el ámbito (diabetes / MASLD / cáncer)
- **Diabetes:** Reversible RNA-level modulation of metabolic/beta-cell stress transcripts (e.g. TXNIP, PTPN1) without permanent DNA DSBs.
- **MASLD:** Transient somatic hepatic A->I RNA editing or RfxCas13d knockdown of pathogenic alleles/transcripts (e.g. PNPLA3, HSD17B13, PCSK9).
- **Cáncer:** Somatic allele-selective transcript knockdown or nonsense-stop rescue on tumor targets (e.g. KRAS, TP53) without genomic translocations.

## 2. Subtipos cubiertos
- adar_arrna_recruiting_guide (endogenous human ADAR1/ADAR2 recruitment; central C-A mismatch + bystander G-A shields)
- rfxcas13d_transcript_knockdown_guide (23-30 nt spacer + 30 nt RfxCas13d DR; reversible RNA degradation)

## 3. Reglas de diseño y restricciones
- STRICTLY transient, reversible, somatic RNA-level targeting (`somatic_only=True`; germline or DNA-heritable modification hard-blocked).
- ADAR guide: target adenosine in preferred 5'-U/A/C neighbor motif (avoid 5'-G suppression), place C opposite target A to boost deamination, and insert G-A mismatches opposite neighboring bystander adenosines within +/-10 nt.
- Cas13d guide: 23-30 nt spacer free of poly-U (>=4 U), balanced GC (40-65%), low spacer self-structure (Turner-2004), and explicit collateral trans-cleavage monitoring flag.
- Transcriptomic off-target scan via WP-04 `Grch38OffTargetIndex` (explicitly declaring 47-gene prototype index, `full_grch38_verified=False`).

## 4. Motores reutilizados, AD e incertidumbre
- **Motores:** `craftbio_rna.turner2004, craftbio_develop.offtarget_index, craftbio_develop.nucleic_endpoints, craftbio_struct.accessibility, craftbio_cmc.guardrails`
- **AD:** Off-target index covers 47 allowlisted human genes (`full_grch38_verified=False`); cellular ADAR1/2 isoform levels and Cas13 collateral cleavage are uncalibrated.
- **Política de abstención:** Flag/fail high-bystander or off-target guides; cap Gate G5/G4 at conditional_pass pending transcriptome-wide RNA-seq.

## 5. Controles de seguridad y ámbito
- HARD BLOCK on `somatic_only=False` or `germline=True` (`VectorGovernanceError`).
- Explicit dsRNA PKR/MDA5 innate sensor check for long ADAR guides (>50 nt) and Cas13 mammalian collateral RNA cleavage watch.
- WP-01 allowlist + ComplianceGate + zero ordering/wet execution.

## 6. Handoff Entrega / PK-PD / CMC
- **WP-06 Entrega:** ADAR short chemically stabilized arRNA via GalNAc/LNP; Cas13d requires LNP co-delivery of Cas13d mRNA + gRNA or governed AAV.
- **WP-07 PK/PD:** Reversible transient RNA turnover dynamics (no permanent genomic edit persistence; repeat dosing feasible with LNP/GalNAc).
- **WP-08 CMC:** Phosphoramidite SPPS (short ADAR/Cas13 gRNA) or IVT + LNP co-formulation (Cas13d mRNA + gRNA); purity/endotoxin pending_measurement.

## 7. Limitaciones y plan de validación experimental (Gate G7)
- *Límite:* Full human transcriptome GRCh38 FASTA not mounted (47-gene prototype off-target scan only).
- *Límite:* No experimental A->I editing percentage, transcriptome-wide bystander RNA-seq, or Cas13 collateral cleavage calibration data.
- *Plan G7:* G7-1: Primary human hepatocyte / target cell amplicon NGS confirming target A->I editing % & local bystander profile (or qPCR knockdown for Cas13d).
- *Plan G7:* G7-2: Whole-transcriptome RNA-seq quantifying transcriptome-wide off-target A->I edits / collateral cleavage + IFN/ISG innate panel.
