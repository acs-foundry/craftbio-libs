# Ficha de Diseño WP-13 — `conjugated_peptides`

**Positionally Conjugated Therapeutic Peptides (Lipid, GalNAc & Antibody-Peptide Conjugates)**
- **Extiende (sin duplicar):** `craftbio_delivery.conjugates, craftbio_develop.peptide_endpoints, craftbio_struct.membranes`
- **Estado de calibración:** `uncalibrated_pending_wp02` | **Hash:** `470f9373b3a47609...`

## 1. Encaje terapéutico en el ámbito (diabetes / MASLD / cáncer)
- **Diabetes:** Half-life-extended incretin/agonist peptides (e.g. GLP1R/GIPR/GCGR C18/C16 albumin-binding lipopeptides for QW SC dosing).
- **MASLD:** Hepatocyte-targeted dual-agonist / anti-fibrotic peptide-GalNAc or C18 lipopeptide conjugates.
- **Cáncer:** Tumor-targeted peptide-drug/antibody-peptide conjugates (e.g. site-specific Thiomab/GlycoConnect).

## 2. Subtipos cubiertos
- lipopeptide_albumin_binder (C18 diacid / C16 palmitoyl + gammaGlu-2xOEG spacer)
- peptide_galnac_hepatic_conjugate (trivalent L96 GalNAc for ASGPR hepatocyte routing)
- antibody_peptide_conjugate_descriptor (site-specific Thiomab / GlycoConnect DAR=2)

## 3. Reglas de diseño y restricciones
- Positional conjugation site audit: preserve pharmacophore activation core (e.g. residues 1-9 for class-B GPCR incretins; placing bulky moiety inside positions 1-9 triggers hard steric-clash failure).
- Select linker chemistry (`cleavable`: Val-Cit-PAB/GGFG/SPDB vs `non_cleavable`: gammaGlu-2xOEG/SMCC) matched to extracellular vs intracellular mechanism.
- Audit HLA-DRB1 MHC-II immunogenicity (BiomolCraft TepitoPe parity wrapper) and Eisenberg amphipathicity/hemolysis coherence (WP-04/WP-12).
- HARD EXCLUSION preserved: AdmetCraft small-molecule QSAR and SeqCraft linear solubility remain permanently blocked on peptides (WP-02 FAIL); AdmetCraft permitted ONLY on MW<=900 Da linker/lipid fragments via WP-11 adapter.

## 4. Motores reutilizados, AD e incertidumbre
- **Motores:** `craftbio_delivery.conjugates, craftbio_develop.peptide_endpoints, craftbio_interop.adapters, craftbio_struct.membranes, craftbio_cmc.guardrails`
- **AD:** Canonical AA backbone <=45 aa; non-canonical monomers & acyl chains place 3D/TepitoPe in borderline AD; peptide MHC-I remains `not_evaluated`.
- **Política de abstención:** Fail pharmacophore-blocking attachment sites; cap Gate G4/G5 at conditional_pass pending SPR/HSA binding & LC-MS serum stability.

## 5. Controles de seguridad y ámbito
- WP-01 allowlist + ComplianceGate + WP-02 hard exclusion of AdmetCraft/SeqCraft on peptides.
- Zero synthesis, peptide ordering, or wet conjugation protocols.

## 6. Handoff Entrega / PK-PD / CMC
- **WP-06 Entrega:** Reuses WP-06 `assess_conjugate_delivery` (albumin binding, aggregation, ASGPR uptake).
- **WP-07 PK/PD:** Reversible HSA binding extending SC t1/2 from minutes to days (WP-07 PBPK t1/2 calibrated MAE 0.321 log10(h), n=12; EC50/ADA uncalibrated).
- **WP-08 CMC:** Fmoc SPPS + orthogonal Lys(ivDde)/Cys conjugation; RP-HPLC purity, TFA counterion, SEC aggregation, site-mapping HRMS (pending_measurement).

## 7. Limitaciones y plan de validación experimental (Gate G7)
- *Límite:* No experimental receptor EC50 shift by conjugation site or HSA equilibrium dialysis dataset mounted for WP-02.
- *Límite:* Peptide MHC-I remains `not_evaluated`.
- *Plan G7:* G7-1: Receptor functional cAMP/signaling EC50 +/- human serum albumin (shift assay) + site-of-conjugation LC-MS/MS.
- *Plan G7:* G7-2: Human plasma proteolytic t1/2 + RBC hemolysis + SEC-MALS aggregation at target SC concentration.
