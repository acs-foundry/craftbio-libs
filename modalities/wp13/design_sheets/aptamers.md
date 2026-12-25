# Ficha de Diseño WP-13 — `aptamers`

**Structured Nucleic Acid Aptamers (SELEX Libraries, Truncation, G4 & Stabilization)**
- **Extiende (sin duplicar):** `craftbio_rna.aptamer_cassette_designer, craftbio_struct.rna_3d, craftbio_struct.accessibility`
- **Estado de calibración:** `uncalibrated_pending_wp02` | **Hash:** `9f2449466d25c8a1...`

## 1. Encaje terapéutico en el ámbito (diabetes / MASLD / cáncer)
- **Diabetes:** Extracellular blockade of soluble/surface targets (e.g. VEGFA in diabetic retinopathy/nephropathy, glucagon/GIPR modulation).
- **MASLD:** Extracellular profibrotic/inflammatory ligand neutralization (e.g. TGFB1, CCL2, PCSK9).
- **Cáncer:** High-affinity extracellular receptor/cytokine antagonism or targeted conjugate ligand (e.g. EGFR, VEGFA, PD-L1).

## 2. Subtipos cubiertos
- initial_selex_library_N30_N40 (seeded diversity-controlled pools)
- stem_loop_rational_truncation (<=30 nt SPPS-friendly minimal motif)
- parallel_g_quadruplex_aptamer (K+-stabilized G4 core + flanking stem)
- stabilized_2F_2OMe_3invdT_PEG40k (nuclease- and renal-clearance-protected descriptor)

## 3. Reglas de diseño y restricciones
- Pre-organized secondary fold (Turner-2004 MFE <= -4.0 kcal/mol) or canonical G4 motif required (unfolded coils rejected at G5).
- Rational truncation preserves apical recognition loop while trimming flanking primer arms for phosphoramidite yield.
- Nuclease stabilization via 2'-F pyrimidines, 2'-OMe purines, terminal PS, and 3'-inverted dT; renal shielding via 5'-PEG40k descriptor.
- Heuristic non-specific polyanion/G-tract cross-reactivity watch flag; binding affinity ALWAYS labeled `predicted` / `uncalibrated_pending_wp02`.

## 4. Motores reutilizados, AD e incertidumbre
- **Motores:** `craftbio_rna.aptamer_cassette_designer, craftbio_rna.turner2004, craftbio_develop.nucleic_endpoints, craftbio_struct.rna_3d, craftbio_struct.accessibility`
- **AD:** 2D Turner-2004 & CG 3D do not parameterize K+/Mg2+ G4 ion coordination, 2'-F/2'-OMe sugar pucker, or protein-aptamer Kd.
- **Política de abstención:** Tag all affinity scores `uncalibrated_pending_wp02`; external Boltz-2/Chai-1 co-folding stays explicit `is_stub=True`.

## 5. Controles de seguridad y ámbito
- WP-01 allowlist + ComplianceGate; extracellular target only unless coupled to validated delivery.
- Flag TLR7/8/9 activation and anti-PEG hypersensitivity risk; zero synthesis orders.

## 6. Handoff Entrega / PK-PD / CMC
- **WP-06 Entrega:** 5'-PEG40k conjugate (pegaptanib/avacincaptad class) avoiding rapid renal filtration of 8-14 kDa oligos.
- **WP-07 PK/PD:** Extracellular TMDD + PEG-shielded clearance (t1/2 calibrated class in WP-07; target Kd uncalibrated).
- **WP-08 CMC:** Phosphoramidite SPPS + post-synthetic PEGylation; full-length IP-RP-HPLC purity, G4 CD fold QC (pending_measurement).

## 7. Limitaciones y plan de validación experimental (Gate G7)
- *Límite:* No experimental SELEX enrichment or SPR/BLI Kd dataset mounted for WP-02 affinity calibration.
- *Límite:* 3D aptamer-protein complex docking unavailable locally (co-fold stub only).
- *Plan G7:* G7-1: Circular dichroism (CD) & UV thermal melt (Tm) +/- K+/Mg2+ confirming stem-loop/G4 fold.
- *Plan G7:* G7-2: SPR/BLI Kd against recombinant human target protein + scrambled-sequence specificity control + human serum nuclease t1/2.
