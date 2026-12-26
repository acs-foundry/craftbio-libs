# Programa Terapéutico Real Pre-G7 — GalNAc-siRNA Alelo-Específico `PNPLA3` I148M (`rs738409`) en MASLD

> **Resumen ejecutivo auditable (`synthetic_pilot=False`):** Primer paquete real de selección de candidatos de grado decisorio sobre la secuencia humana **Ensembl GRCh38 MANE Select `ENST00000216180.8`** (`ENSG00000100344.13`, `481 aa`, exón 3 `rs738409` codón 148 `ATC [Ile148] → ATG [Met148]`, conservado en `10` isoformas codificantes de `29` transcritos). Se cribaron **`30` propuestas** contra los **`465,769` transcritos humanos** (`1,276,790,359` pb, `full_grch38_verified=True`), obteniendo **`14` secuencias con 0 off-targets `<=2mm`** y seleccionando **`5` leads finales** (`3` alelo-específicos I148M + `2` comparadores pan-`PNPLA3`). **`0` `pass` incondicionales.**

## 1. Biología Humana Verificada (Ensembl GRCh38)
- **Gen / Transcrito MANE:** `PNPLA3` (`HGNC:18590`, `ENSG00000100344.13`) → `ENST00000216180.8` (`481 aa`).
- **Flanco exón 3 WT (`Ile148`):** `GTCGTGGATGCCTTGGTATGTTCCTGCTTC[ATC]CCCTTCTACAGTGGCCTTATCCCTCCTTCC`
- **Flanco exón 3 Patogénico (`I148M`, `rs738409 c.444C>G`):** `GTCGTGGATGCCTTGGTATGTTCCTGCTTC[ATG]CCCTTCTACAGTGGCCTTATCCCTCCTTCC`

## 2. Shortlist Final Pre-G7 (`5` Leads: `3` Alelo-Específicos I148M + `2` Comparadores Pan-PNPLA3)

| ID Candidato | Familia / Posición SNP | Guía antisentido 5'→3' (21 nt) | Off-targets GRCh38 (465k) | Huesken B3 Prob (Kd CI90) | $\Delta G_{\text{I148M}}$ ESC+ | $\Delta\Delta G_{\text{WT}-\text{I148M}}$ | Asim. RISC | G4 / G6 | CMC / Compliance |
|---|---|---|---:|---|---:|---:|---:|---|---|
| `PNPLA3-I148M-POS06-5U` | pos 6 (seed_discrimination_pos6_7) | `UAGGGCAUGAAGCAGGAACAU` | **`0`** | **`0.785`** (`0.63` `[0.42,0.83]`) | `-37.99` | **`+7.13`** | `+0.98` | `conditional_pass` / `conditional_pass` | `phosphoramidite_oligo` / `True` |
| `PNPLA3-I148M-POS12-5U` | pos 12 (flanking_pos) | `UUGUAGAAGGGCAUGAAGCAG` | **`0`** | **`0.878`** (`0.67` `[0.47,0.88]`) | `-36.91` | **`+7.13`** | `+2.03` | `conditional_pass` / `conditional_pass` | `phosphoramidite_oligo` / `True` |
| `PNPLA3-I148M-POS07-5U` | pos 7 (seed_discrimination_pos6_7) | `UAAGGGCAUGAAGCAGGAACA` | **`0`** | **`0.703`** (`0.59` `[0.39,0.79]`) | `-36.18` | **`+7.13`** | `+3.83` | `conditional_pass` / `conditional_pass` | `phosphoramidite_oligo` / `True` |
| `PAN-GRCH38-PNPLA3-SIRNA-02` | pan-isoforma | `UGAAGCAGGAACAUACCAAGU` | **`0`** | **`0.722`** (`0.59` `[0.39,0.79]`) | `-35.64` | **`+0.00`** | `+0.91` | `conditional_pass` / `conditional_pass` | `phosphoramidite_oligo` / `True` |
| `PAN-GRCH38-PNPLA3-SIRNA-01` | pan-isoforma | `UCUGAAGGAAGGAGGGAUAAU` | **`0`** | **`0.565`** (`0.54` `[0.34,0.74]`) | `-38.21` | **`+0.00`** | `-1.76` | `conditional_pass` / `conditional_pass` | `phosphoramidite_oligo` / `True` |

### Química Posicional ESC+ Propuesta (Descriptor PNT, sin síntesis)
- **`PNPLA3-I148M-POS06-5U`:** guía `5VP-mU*-fA*-mG-mG-mG-fC-mA-mU-mG-mA-mA-mG-mC-fA-mG-fG-mA-mA-mC*-mA*-mU` · pasajera 19-nt `5'-GUUCCUGCUUCAUGCCCUA-3'-L96-GalNAc`.
- **`PNPLA3-I148M-POS12-5U`:** guía `5VP-mU*-fU*-mG-mU-mA-fG-mA-mA-mG-mG-mG-mC-mA-fU-mG-fA-mA-mG-mC*-mA*-mG` · pasajera 19-nt `5'-GCUUCAUGCCCUUCUACAA-3'-L96-GalNAc`.
- **`PNPLA3-I148M-POS07-5U`:** guía `5VP-mU*-fA*-mA-mG-mG-fG-mC-mA-mU-mG-mA-mA-mG-fC-mA-fG-mG-mA-mA*-mC*-mA` · pasajera 19-nt `5'-UUCCUGCUUCAUGCCCUUA-3'-L96-GalNAc`.
- **`PAN-GRCH38-PNPLA3-SIRNA-02`:** guía `5VP-mU*-fG*-mA-mA-mG-fC-mA-mG-mG-mA-mA-mC-mA-fU-mA-fC-mC-mA-mA*-mG*-mU` · pasajera 19-nt `5'-UUGGUAUGUUCCUGCUUCA-3'-L96-GalNAc`.
- **`PAN-GRCH38-PNPLA3-SIRNA-01`:** guía `5VP-mU*-fC*-mU-mG-mA-fA-mG-mG-mA-mA-mG-mG-mA-fG-mG-fG-mA-mU-mA*-mA*-mU` · pasajera 19-nt `5'-UAUCCCUCCUUCCUUCAGA-3'-L96-GalNAc`.

## 3. Paisaje Competitivo y FTO Preliminar en Vivo (ClinicalTrials.gov v2 + EuropePMC)

> **Estado FTO:** `unclear_requires_patent_counsel_sequence_search` (**Riesgo: `HIGH`**) — DISCLAIMER (NOT LEGAL, REGULATORY, OR INVESTMENT ADVICE): This WP-09 artifact is an in silico technical program-decision descriptor citing public regulatory guidelines, public patent records, and public clinical/scientific literature. It does NOT constitute legal advice, a formal patent attorney freedom-to-operate (FTO) or patentability opinion, binding regulatory advice from FDA/EMA/ICH, nor investment advice. No regulatory submission, commercial purchase, synthesis, or wet-lab execution is authorized or performed. Independent qualified patent counsel, regulatory affairs specialists, and experimental validation (Gate G7) are mandatory prior to any clinical, IP, or capital commitment.

| NCT ID | Patrocinador | Fase | Estado | Intervención | Título |
|---|---|---|---|---|---|
| `NCT07527910` | Regeneron Pharmaceuticals | `PHASE2` | `RECRUITING` | `ALN-PNP, Tirzepatide` | A Phase 2a Study of ALN-PNP With and Without a GLP1R Agonist in Adult Patients With H |
| `NCT05648214` | Regeneron Pharmaceuticals | `PHASE1,PHASE2` | `ACTIVE_NOT_RECRUITING` | `ALN-PNP, Placebo (PB)` | A Trial to Learn if ALN-PNP is Safe and Well Tolerated in Healthy Adults and Adult Pa |
| `NCT05395481` | Eli Lilly and Company | `PHASE1` | `COMPLETED` | `LY3849891, Placebo` | A Single-Ascending and Repeated Dose Study of LY3849891 in Participants With Metaboli |
| `NCT06024408` | Regeneron Pharmaceuticals | `PHASE1` | `COMPLETED` | `ALN-PNP, Placebo` | A Trial to Learn if Receiving ALN-PNP siRNA is Safe and Well Tolerated, and How it Wo |
| `NCT05809934` | AstraZeneca | `PHASE2` | `COMPLETED` | `AZD2693, Placebo` | A Study to Evaluate AZD2693 in Participants Who Are Carriers of the PNPLA3 148M Risk  |
| `NCT04483947` | AstraZeneca | `PHASE1` | `COMPLETED` | `AZD2693, Placebo` | A Study to Assess Safety, Tolerability, PK and PD of AZD2693 in Non-alcoholic Steatoh |

- **Literatura EuropePMC en vivo (`PNPLA3 I148M` + oligo/GalNAc):** `290` publicaciones (ej. `PMID:42653643` y `PMID:40899091` modelo ratón knock-in humano I148M 2025).
- **Patentes base EuropePMC (`SRC:PAT`):** `WO2010028110, US2010056384` + estates industriales activos (`ALN-PNP`, `ARO-PNPLA3/JNJ-75220795`, `AZD2693`, `LY3849891`, ligando GalNAc-L96 y patrón ESC+).

## 4. Plan Mínimo de Validación Húmeda Gate G7 (Ordenado por VOI / Coste)

| Nivel | Ensayo Gate G7 | Criterio GO | Criterio de Falsación / STOP |
|---:|---|---|---|
| **1** | Primary Human Hepatocyte (I148M/I148M vs WT/WT vs Heterozygous I148M/WT) Free-Uptake GalNAc Dose-Response RT-qPCR | I148M IC50 <= 1.0 nM AND max knockdown >= 75% AND allele selectivity >= 10x (for allele-specific leads) AND viability >= 85% at 100 nM | Discard any lead with I148M IC50 > 5 nM OR selectivity < 5x (allele-specific) OR viability < 75% |
| **2** | Human Serum Nuclease Stability (24h & 72h LC-MS intact strand %) + UV Optical Melting (Tm I148M vs WT) | >= 80% intact antisense at 24h AND measured delta-Tm(I148M - WT) >= +4.0 C | Discard or re-pattern 2'-OMe/2'-F/PS if < 50% intact at 24h |
| **3** | Fresh Human PBMC Innate Immunogenicity Cytokine Panel (IFN-alpha, TNF-alpha, IL-6, IP-10) | < 2-fold induction over vehicle across all 4 cytokines up to 100 nM | Hard stop if >= 3-fold IFN-alpha or TNF-alpha induction in >= 2/3 donors |
| **4** | Unbiased Primary Human Hepatocyte RNA-Seq Transcriptomic Off-Target Audit (Top 2 Leads Only) | <= 5 downregulated off-target transcripts at 10x IC50, zero essential hepatocyte/oncogene hits | Hold or redesign seed GNA/2'-OMe position-7 chemistry if > 15 seed-mediated off-targets appear |

## 5. Descartados Preservados como Evidencia Negativa (`n=25`)

- Se preservan en el ledger SHA-256 los `25` candidatos descartados (incluyendo colisiones off-target reales en los 465 769 transcritos humanos, motivos TLR7/8, GC extremo o homopolímeros).

## 6. Limitaciones Explícitas
- All 5 shortlisted leads are strictly `conditional_pass` in G4 and G6 (0 unconditional passes): cellular ESC+ potency, I148M/WT allele selectivity, serum stability, PBMC safety, and RNA-seq seed off-targets MUST be measured at Gate G7.
- Preliminary FTO status is `unclear_requires_patent_counsel_sequence_search` (HIGH FTO risk across active ALN-PNP, ARO-PNPLA3, AZD2693, LY3849891, and GalNAc-L96/ESC+ patent estates); independent patent counsel review is mandatory prior to synthesis or commercialization.
- Huesken B3 empirical calibration (ROC AUC=0.8074) was trained on unmodified cellular siRNAs; ESC+ 2'-OMe/2'-F/5'-VP shifts and Ago2 mismatch kinetics are modeled via uncalibrated_pending_wp02 biophysical increments.
- Strictly in silico descriptor/PNT package: zero purchasing, synthesis orders, shipments, or wet-lab execution performed.
