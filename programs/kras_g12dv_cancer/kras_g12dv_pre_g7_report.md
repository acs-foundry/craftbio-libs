# Programa Terapéutico Real Pre-G7: `KRAS` G12D (`c.35G>A`) y G12V (`c.35G>T`) en Cáncer (Tumores Sólidos)

> **Resumen auditable (`synthetic_pilot=False`):** Extraídos `30` transcritos humanos reales de `KRAS` (`ENSG00000133703.16`, `KRAS4B` MANE Select `ENST00000311936.8` y `KRAS4A` `ENST00000256078.10`, `19` isoformas codificantes con exón 2 codón 12 `GGT`). Cribadas **`58` propuestas** (`29` G12D + `29` G12V) frente a los **`465,769` transcritos humanos Ensembl GRCh38**: detectadas `40` colisiones con parálogos/pseudogenes (`HRAS`/`NRAS`/`KRASP1`) y seleccionados **`4` leads con `0` off-targets `<=2mm`** (`0` `pass` incondicionales; entrega tumoral extrahepática y Gate G7 obligatorios).

## 1. Leads Seleccionados (0 Off-Targets en 465 769 Transcritos GRCh38, 0 Colisiones `HRAS`/`NRAS`/`KRASP1`)

| Lead ID | Alelo | Modalidad | Pos SNP | Score empírico (`B3`/`B4`) | $\Delta\Delta G_{\text{WT}-\text{mut}}$ (kcal/mol) | G4 | G6 | $t_{1/2}$ PBPK (h) | CMC / Compliance |
|---|---|---|---:|---:|---:|---|---|---:|---|
| `KRAS-G12D-SIRNA-P15-NAT` | `G12D` | `sirna` | `15` | `0.858` | `+0.56` | `conditional_pass` | `conditional_pass` | `8.3` | `phosphoramidite_oligo` / `True` |
| `KRAS-G12D-SIRNA-P14-5U` | `G12D` | `sirna` | `14` | `0.853` | `+0.56` | `conditional_pass` | `conditional_pass` | `8.3` | `phosphoramidite_oligo` / `True` |
| `KRAS-G12V-SIRNA-P16-5U` | `G12V` | `sirna` | `16` | `0.873` | `+4.93` | `conditional_pass` | `conditional_pass` | `8.3` | `phosphoramidite_oligo` / `True` |
| `KRAS-G12V-SIRNA-P15-NAT` | `G12V` | `sirna` | `15` | `0.858` | `+4.93` | `conditional_pass` | `conditional_pass` | `8.3` | `phosphoramidite_oligo` / `True` |

## 2. Descartes Reales Preservados (Parálogos `HRAS`/`NRAS`/`KRASP1` y Off-Targets GRCh38)

| Propuesta descartada | Alelo | Modalidad | Hits GRCh38 `<=2mm` | Parálogos / Pseudogén | Motivo |
|---|---|---|---:|---|---|
| `KRAS-G12D-ASO-P09` | `G12D` | `aso_gapmer` | `54` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 54 GRCh38 off-target hits <=2mm |
| `KRAS-G12D-SIRNA-P09-NAT` | `G12D` | `sirna` | `54` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 54 GRCh38 off-target hits <=2mm |
| `KRAS-G12V-ASO-P11` | `G12V` | `aso_gapmer` | `42` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 42 GRCh38 off-target hits <=2mm |
| `KRAS-G12V-ASO-P12` | `G12V` | `aso_gapmer` | `42` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 42 GRCh38 off-target hits <=2mm |
| `KRAS-G12V-SIRNA-P11-NAT` | `G12V` | `sirna` | `42` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 42 GRCh38 off-target hits <=2mm |
| `KRAS-G12V-SIRNA-P12-NAT` | `G12V` | `sirna` | `42` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 42 GRCh38 off-target hits <=2mm |
| `KRAS-G12V-ASO-P10` | `G12V` | `aso_gapmer` | `26` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 26 GRCh38 off-target hits <=2mm |
| `KRAS-G12V-SIRNA-P10-NAT` | `G12V` | `sirna` | `26` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 26 GRCh38 off-target hits <=2mm |
| `KRAS-G12D-ASO-P12` | `G12D` | `aso_gapmer` | `19` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 19 GRCh38 off-target hits <=2mm |
| `KRAS-G12D-SIRNA-P12-NAT` | `G12D` | `sirna` | `19` | `KRASP1` | Paralog/pseudogene collision (KRASP1) and/or 19 GRCh38 off-target hits <=2mm |

## 3. Paisaje Clínico y FTO Preliminar (`ClinicalTrials.gov v2`: 57 ensayos únicos; Riesgo FTO: `HIGH`)

> **DISCLAIMER (NOT LEGAL, REGULATORY, OR INVESTMENT ADVICE): This WP-09 artifact is an in silico technical program-decision descriptor citing public regulatory guidelines, public patent records, and public clinical/scientific literature. It does NOT constitute legal advice, a formal patent attorney freedom-to-operate (FTO) or patentability opinion, binding regulatory advice from FDA/EMA/ICH, nor investment advice. No regulatory submission, commercial purchase, synthesis, or wet-lab execution is authorized or performed. Independent qualified patent counsel, regulatory affairs specialists, and experimental validation (Gate G7) are mandatory prior to any clinical, IP, or capital commitment.**

- Estado FTO: `unclear_requires_patent_counsel_sequence_search`
- Allele-specific KRAS G12D siRNA / exosome & polymer-depot estates (MD Anderson / Codiak iExosomes NCT03608631, Silenseed siG12D-LODER NCT01676259).
- KRAS pan/mutant ASO & mRNA vaccine estates (Ionis/AstraZeneca AZD4785, Moderna/Merck mRNA-5671/V941, Elicio ELI-002).
- Competitive clinical landscape includes small-molecule non-covalent G12D / pan-RAS(ON) inhibitors (MRTX1133, RMC-6236/daraxonrasib, RMC-9805) — nucleic leads must justify differentiation via durable degradation/resistance-mutation coverage.
- Extrahepatic ionizable LNP / lipophilic tumor-delivery composition-of-matter patents require independent FTO clearance.

## 4. Plan Mínimo Gate G7 Oncológico (4 Niveles, Descriptor-Only)

- **`Tier-1_Allele_Selective_mRNA_KD`**: Allele-specific ddPCR / RT-qPCR (KRAS G12D/G12V vs WT KRAS + HRAS/NRAS paralog mRNA) at 0.1–100 nM — *Go:* Mutant KRAS KD >=70% at <=10 nM AND WT/mutant IC50 selectivity >=10x AND <15% HRAS/NRAS perturbation | *Kill:* Mutant KD <50% or WT/mutant selectivity <3x or HRAS/NRAS cross-silencing >=30%
- **`Tier-2_Pathway_Suppression_and_Viability`**: pERK1/2 (Thr202/Tyr204), pAKT Western/AlphaLISA + 3D spheroid CellTiter-Glo viability in mutant vs BxPC-3 WT — *Go:* pERK suppression >=65% + selective growth inhibition in G12D/G12V spheroids vs BxPC-3 WT | *Kill:* Non-selective cytotoxicity in BxPC-3 WT at active concentrations
- **`Tier-3_Innate_Immune_and_Tumor_LNP_Transfection`**: Human PBMC IFN-alpha/IL-6/TNF-alpha cytokine panel + extrahepatic LNP/lipophilic uptake & serum stability (50% human serum 48h) — *Go:* <2x baseline PBMC cytokines + >=80% intact oligo at 48h + verifiable intracellular tumor-cell uptake | *Kill:* TLR7/8/9 cytokine storm (>5x control) or rapid degradation (<50% at 24h)
- **`Tier-4_In_Vivo_Tumor_Biodistribution_and_PD`**: Orthotopic/xenograft PDAC (AsPC-1/Capan-2) tumor-vs-liver biodistribution + intratumoral KRAS/pERK PD (3Rs compliant) — *Go:* Intratumoral mutant KRAS KD >=50% with tolerable hepatic/hematologic safety margin | *Kill:* Predominant (>95%) liver sequestration with <20% intratumoral target engagement (extrahepatic LNP bottleneck)

## 5. Limitaciones Explícitas
- Extrahepatic solid-tumor LNP/ASO penetration (overcoming >90% hepatic sequestration in desmoplastic PDAC stroma) is the dominant translational risk and is NOT solved in silico.
- Allele-specific discrimination margin (ddG_WT - ddG_mut) is a modified nearest-neighbor thermodynamic proxy (`uncalibrated_pending_wp02`); true cellular G12D/G12V vs WT IC50 ratio must be measured in Gate G7.
- All Gate G4 and G6 verdicts are strictly capped at `conditional_pass` or `fail` (0 unconditional `pass`); FTO status is `HIGH` / `unclear_requires_patent_counsel_sequence_search`.
