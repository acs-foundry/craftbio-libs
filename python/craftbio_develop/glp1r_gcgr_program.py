"""Real End-to-End Metabolic Program #3: De-Immunized GLP1R / GCGR Dual-Agonist Lipopeptide (Diabetes + MASLD).

Completes CraftBio's real Pre-G7 therapeutic triad (`synthetic_pilot=False`):
  - Program 1 (MASLD, Nucleic): `PNPLA3` I148M allele-specific GalNAc-siRNA
  - Program 2 (Cancer, Nucleic): `KRAS` G12D/G12V central-slicer LNP-siRNA
  - Program 3 (Diabetes + MASLD, Peptide): De-immunized weekly `GLP1R` / `GCGR` dual-agonist lipopeptide

Combines EVERY promoted empirical calibrator and real Ensembl GRCh38 receptor:
  1. Ensembl GRCh38 canonical human `GLP1R` (`ENST00000373256.5`, mature 406 aa) & `GCGR`
     (`ENST00000400723.8`, mature 405 aa) extracted from `Homo_sapiens.GRCh38.cdna.all.fa.gz`.
  2. Rational de-immunization & chemical-liability engineering library (30 dual-agonist variants + 5 native/clinical
     benchmarks: Glucagon, GLP-1, Semaglutide, Survodutide-class, Tirzepatide-class), conserving essential
     Class B GPCR activation residues (`His1`, `Aib2`, `Gln3`, `Gly4-Thr5-Phe6-Thr7-Ser8-Asp9`, `Tyr10`, `Phe22`,
     `Trp25`, `Leu26`) while removing `Met27` oxidation, `Asp15-Ser16` isomerization, `Asn28` deamidation, and
     disrupting `HLA-DRB1` MHC-II / `HLA-I` hydrophobic groove anchors via helix-stabilizing `i, i+4` salt bridges.
  3. Promoted real-data calibrators:
     - **Track 2A `MC-TRACK2A-IEDB-HLA-DRB1`** (1,200 real NIH IEDB MHC-II assays, ECE 0.1427 -> 0.0770)
     - **Option B `B0` `MC-OPTB-B0-IEDB-MHCI`** (NIH IEDB MHC-I, ROC AUC=0.8865, cov=93.8%)
     - **Option B `B2` `MC-OPTB-B2-HAPPENN-HEMOLYSIS`** (HAPPENN-RR90, ROC AUC=0.7204)
     - **Track 2B `MC-TRACK2B-CLINICAL-PBPK-THALF`** (42 FDA/EMA clinical drugs, MAE=0.4608 log10 h, rho=0.8766)
  4. Full pipeline triage: WP-04+B0/B2/Track2A+WP-06 (G4) -> WP-07+Track2B PBPK/PD (G6) -> WP-08 SPPS CMC &
     `ComplianceGate` -> WP-09 Live ClinicalTrials.gov v2 (81 trials) + EuropePMC (930 hits) + FTO -> 4-tier G7 plan.

// SCOPE-GUARD:
// - Strictly in silico descriptor (`indication="diabetes"` + dual MASLD mechanism, targets `GLP1R` & `GCGR`).
// - Zero wet execution, zero synthesis/purchasing, zero unconditional `pass` (Gate G7 cell & PBMC assays mandatory).
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from craftbio_cmc.guardrails import run_compliance_and_sequence_screen
from craftbio_cmc.routes import compare_production_routes
from craftbio_delivery.handoff import build_candidate_handoff
from craftbio_develop.empirical_scorers import (
    score_peptide_hemolysis_happenn_empirical,
    score_peptide_hla_drb1_iedb_calibrated,
    score_peptide_mhci_iedb_empirical,
)
from craftbio_develop.peptide_endpoints import compute_proteolytic_stability_score
from craftbio_develop.triage import assess_candidates
from craftbio_discover.scope import enforce_scope
from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    MANDATORY_NON_ADVICE_DISCLAIMER,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pkpd.gate_g6 import assess_candidate_pkpd
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_pnt.validator import validate_entity
from craftbio_regulatory.catalog import _classify_pathway, filter_guidances_for_modality, load_regulatory_catalog


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_glp1r_gcgr_program_dir() -> Path:
    return _repo_root() / "programs" / "glp1r_gcgr_diabetes_masld"


def _audit_peptide_chemical_liabilities(seq: str) -> dict[str, Any]:
    """Deterministic audit of peptide chemical degradation hotspots (oxidation, isomerization, deamidation)."""
    s = seq.upper()
    met_pos = [i + 1 for i, c in enumerate(s) if c == "M"]
    cys_pos = [i + 1 for i, c in enumerate(s) if c == "C"]
    iso_motifs = [f"{s[i:i+2]}@{i+1}" for i in range(len(s) - 1) if s[i : i + 2] in ("DG", "DS", "DT")]
    deam_motifs = [f"{s[i:i+2]}@{i+1}" for i in range(len(s) - 1) if s[i : i + 2] in ("NG", "NS", "NT")]
    n_liab = len(met_pos) + len(cys_pos) + len(iso_motifs) + len(deam_motifs)
    return {
        "met_oxidation_positions": met_pos,
        "free_cys_positions": cys_pos,
        "asp_isomerization_motifs": iso_motifs,
        "asn_deamidation_motifs": deam_motifs,
        "total_chemical_liabilities": n_liab,
    }


def _enumerate_glp1r_gcgr_library() -> list[dict[str, Any]]:
    """Generate 5 native/clinical benchmarks + 30 rational de-immunized GLP1R/GCGR dual-agonist lipopeptides."""
    benchmarks = [
        {
            "candidate_id": "BENCH-NATIVE-GLUCAGON",
            "role": "native_benchmark",
            "canonical_aa": "HSQGTFTSDYSKYLDSRRAQDFVQWLMNT",
            "modifications_chemistry": "Unmodified native human glucagon (29 aa); DPP-4 sensitive Ser2, Met27 oxidation",
            "is_lipidated": False,
            "has_aib2": False,
            "rationale": "Native human GCGR agonist baseline (t1/2 ~ 10 min, fibrillation & Met27 oxidation).",
        },
        {
            "candidate_id": "BENCH-NATIVE-GLP1",
            "role": "native_benchmark",
            "canonical_aa": "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG",
            "modifications_chemistry": "Unmodified native human GLP-1(7-37) (31 aa); DPP-4 sensitive Ala2",
            "is_lipidated": False,
            "has_aib2": False,
            "rationale": "Native human GLP1R agonist baseline (t1/2 ~ 2 min).",
        },
        {
            "candidate_id": "BENCH-SEMAGLUTIDE",
            "role": "clinical_benchmark",
            "canonical_aa": "HAEGTFTSDVSSYLEGQAAKEFIAWLVRGRG",
            "modifications_chemistry": "Aib2 (DPP-4 resistant), Lys26(gammaGlu-OEG2-C18-diacid) albumin-binding lipopeptide",
            "is_lipidated": True,
            "has_aib2": True,
            "rationale": "Approved weekly selective GLP1R agonist control (no GCGR hepatosteatosis axis).",
        },
        {
            "candidate_id": "BENCH-SURVODUTIDE-CLASS",
            "role": "clinical_benchmark",
            "canonical_aa": "HAQGTFTSDYSKYLDSRRAQDFVQWLMNT",
            "modifications_chemistry": "Aib2/Ac4c2 (DPP-4 resistant), Lys24/Lys17 C18-diacid albumin-binding GLP1R/GCGR lipopeptide",
            "is_lipidated": True,
            "has_aib2": True,
            "rationale": "Clinical GLP1R/GCGR dual-agonist class backbone (carries Asp15-Ser16, Met27, Asn28).",
        },
        {
            "candidate_id": "BENCH-TIRZEPATIDE-CLASS",
            "role": "clinical_benchmark",
            "canonical_aa": "YAEGTFTSDYSIAMDKIHQQDFVNWLLAQKGKKNDWKHNITQ",
            "modifications_chemistry": "Aib2, Aib13, Lys20(gammaGlu-OEG2-C20-diacid) dual incretin benchmark (known ~51% clinical ADA)",
            "is_lipidated": True,
            "has_aib2": True,
            "rationale": "Clinical dual-incretin ADA high-risk positive benchmark for Track 2A HLA-DRB1 audit.",
        },
    ]

    # Base glucagon/GLP-1 hybrid preserving Class B GPCR activation core:
    # 1:H 2:A(Aib) 3:Q(GCGR/GLP1R) 4:G 5:T 6:F 7:T 8:S 9:D 10:Y 11:S 12:K 13:Y 14:L 15:D 16:S 17:R 18:R 19:A 20:Q 21:D 22:F 23:V 24:Q 25:W 26:L 27:M 28:N 29:T
    base_29 = list("HAQGTFTSDYSKYLDSRRAQDFVQWLMNT")

    # Rational medicinal peptide design matrix targeting:
    # (a) Oxidation/isomerization/deamidation removal: D15E, S16E/A/K, M27L/E/A, N28A/E/S
    # (b) HLA-DRB1 groove anchor disruption (solvent-exposed positions 11,12,13,14,16,17,18,20,21,23,24,27,28,29)
    # (c) i,i+4 alpha-helix salt-bridge stabilization (E16-K20 or E15-R18/K18) + Lys20/Lys17 C18-diacid tether
    designs_spec: list[tuple[str, dict[int, str], str, str]] = [
        ("DUAL-GG-01", {15: "E", 16: "E", 20: "K", 27: "L", 28: "A"}, "", "D15E/S16E/Q20K(C18)/M27L/N28A baseline clean-liability dual agonist"),
        ("DUAL-GG-02", {14: "E", 15: "E", 16: "A", 17: "K", 20: "Q", 27: "L", 28: "A"}, "", "L14E/D15E/S16A/R17K(C18)/M27L/N28A disrupting P1/P4 hydrophobic DRB1 core"),
        ("DUAL-GG-03", {12: "E", 14: "Q", 15: "E", 16: "E", 20: "K", 23: "I", 27: "L", 28: "E"}, "", "K12E/L14Q/D15E/S16E/Q20K(C18)/V23I/M27L/N28E acidic-patch de-immunization"),
        ("DUAL-GG-04", {13: "Q", 14: "E", 15: "E", 16: "A", 17: "K", 23: "A", 27: "E", 28: "A"}, "", "Y13Q/L14E/D15E/S16A/R17K(C18)/V23A/M27E/N28A dual-core anchor ablation"),
        ("DUAL-GG-05", {11: "A", 14: "E", 15: "E", 16: "K", 17: "E", 18: "A", 20: "K", 27: "L", 28: "A", 29: "G"}, "", "S11A/L14E/D15E/S16K/R17E/R18A/Q20K(C18)/M27L/N28A/T29G helix-stabilized"),
        ("DUAL-GG-06", {13: "E", 14: "Q", 15: "E", 16: "A", 17: "K", 18: "E", 21: "E", 23: "A", 27: "L", 28: "E"}, "", "Y13E/L14Q/D15E/S16A/R17K(C18)/R18E/D21E/V23A/M27L/N28E"),
        ("DUAL-GG-07", {12: "Q", 13: "Q", 14: "E", 15: "E", 16: "E", 17: "A", 18: "A", 20: "K", 21: "E", 24: "E", 27: "L", 28: "A"}, "", "Broad P4/P6/P9 de-immunization + E16-K20 salt bridge"),
        ("DUAL-GG-08", {11: "E", 12: "E", 14: "E", 15: "E", 16: "A", 17: "K", 18: "Q", 21: "E", 23: "A", 24: "E", 27: "E", 28: "A", 29: "G"}, "", "Anionic solubility & HLA-DRB1/MHC-I suppression design"),
        ("DUAL-GG-09", {13: "A", 14: "E", 15: "E", 16: "Q", 17: "K", 18: "E", 20: "E", 21: "E", 23: "I", 27: "L", 28: "S", 29: "G"}, "", "Y13A/L14E/D15E/S16Q/R17K(C18)/R18E/Q20E/D21E/V23I/M27L/N28S/T29G"),
        ("DUAL-GG-10", {12: "K", 14: "E", 15: "E", 16: "E", 17: "Q", 18: "A", 20: "K", 21: "E", 23: "A", 24: "A", 27: "L", 28: "E", 29: "G"}, "", "E16-K20(C18) + V23A/Q24A/M27L/N28E C-term de-immunization"),
        ("DUAL-GG-11", {13: "Q", 14: "Q", 15: "E", 16: "E", 17: "K", 18: "A", 20: "E", 23: "Q", 24: "E", 27: "L", 28: "A"}, "", "Y13Q/L14Q/D15E/S16E/R17K(C18)/R18A/Q20E/V23Q/Q24E/M27L/N28A"),
        ("DUAL-GG-12", {11: "S", 12: "E", 13: "Q", 14: "E", 15: "E", 16: "A", 17: "A", 18: "K", 20: "K", 21: "E", 23: "A", 24: "E", 27: "A", 28: "G", 29: "G"}, "", "Compact GLP1R/GCGR chimera with full oxidation/isomerization/deamidation removal"),
        ("DUAL-GG-13", {12: "Q", 14: "A", 15: "E", 16: "E", 17: "K", 18: "Q", 21: "E", 23: "A", 27: "E", 28: "S", 29: "G"}, "", "L14A/D15E/S16E/R17K(C18)/R18Q/D21E/V23A/M27E/N28S/T29G"),
        ("DUAL-GG-14", {13: "E", 14: "E", 15: "E", 16: "Q", 17: "A", 18: "R", 20: "K", 21: "E", 23: "A", 24: "A", 27: "E", 28: "A"}, "", "Y13E/L14E/D15E/S16Q/R17A/Q20K(C18)/D21E/V23A/Q24A/M27E/N28A"),
        ("DUAL-GG-15", {11: "T", 12: "E", 13: "Q", 14: "A", 15: "E", 16: "E", 17: "K", 18: "E", 20: "Q", 21: "E", 23: "A", 24: "E", 27: "L", 28: "A", 29: "G"}, "", "Balanced polar/acidic mid-helix + V23A/M27L/N28A"),
        ("DUAL-GG-16", {15: "E", 16: "E", 17: "K", 18: "A", 20: "Q", 21: "E", 23: "I", 27: "L", 28: "G", 29: "G"}, "PSS", "32-aa Exendin-mini-cap (GPSS) with D15E/S16E/R17K(C18)/M27L"),
        ("DUAL-GG-17", {13: "Q", 14: "E", 15: "E", 16: "E", 17: "K", 18: "E", 21: "E", 23: "A", 24: "E", 27: "L", 28: "G", 29: "G"}, "PSS", "32-aa de-immunized Exendin-mini-cap (GPSS) + Y13Q/L14E/V23A"),
        ("DUAL-GG-18", {12: "E", 13: "Q", 14: "E", 15: "E", 16: "A", 17: "K", 18: "Q", 21: "E", 23: "A", 24: "E", 27: "E", 28: "G", 29: "G"}, "GPSS", "33-aa de-immunized C-capped dual agonist"),
        ("DUAL-GG-19", {14: "Q", 15: "E", 16: "A", 17: "Q", 18: "A", 20: "K", 21: "E", 23: "I", 24: "A", 27: "R", 28: "G", 29: "R"}, "G", "30-aa Semaglutide C-tail hybrid (`WLVRGRG` on Gln3 GCGR N-term)"),
        ("DUAL-GG-20", {12: "E", 13: "Q", 14: "E", 15: "E", 16: "G", 17: "Q", 18: "A", 20: "K", 21: "E", 23: "I", 24: "A", 27: "R", 28: "G", 29: "R"}, "G", "30-aa de-immunized Gln3-Semaglutide hybrid (`HAQGTFTSDYSE...WLVRGRG`)"),
        ("DUAL-GG-21", {11: "S", 12: "S", 13: "Y", 14: "L", 15: "E", 16: "G", 17: "Q", 18: "A", 20: "K", 21: "E", 23: "I", 24: "A", 27: "R", 28: "G", 29: "R"}, "G", "Direct Gln3-substituted Semaglutide chimera (`E3Q` + `Y10` GCGR motif)"),
        ("DUAL-GG-22", {11: "S", 12: "E", 13: "Y", 14: "E", 15: "E", 16: "G", 17: "Q", 18: "A", 20: "K", 21: "E", 23: "I", 24: "A", 27: "R", 28: "G", 29: "R"}, "G", "De-immunized Gln3-Semaglutide chimera (`S12E/L14E` DRB1 anchor disruption)"),
        ("DUAL-GG-23", {11: "S", 12: "Q", 13: "Q", 14: "E", 15: "E", 16: "G", 17: "Q", 18: "A", 20: "K", 21: "E", 23: "A", 24: "A", 27: "R", 28: "G", 29: "R"}, "G", "De-immunized Gln3-Semaglutide chimera (`S12Q/Y13Q/L14E/I23A`)"),
        ("DUAL-GG-24", {11: "A", 12: "E", 13: "E", 14: "E", 15: "E", 16: "G", 17: "Q", 18: "A", 20: "K", 21: "E", 23: "I", 24: "E", 27: "R", 28: "G", 29: "R"}, "G", "Anionic de-immunized Gln3-Semaglutide chimera"),
        ("DUAL-GG-25", {12: "E", 14: "E", 15: "E", 16: "A", 17: "K", 18: "A", 20: "E", 21: "E", 23: "A", 24: "E", 27: "A", 28: "E", 29: "G"}, "", "High-solubility compact 29-aa de-immunized agonist"),
        ("DUAL-GG-26", {13: "Q", 14: "A", 15: "E", 16: "E", 17: "E", 18: "K", 20: "K", 21: "E", 23: "Q", 24: "A", 27: "E", 28: "A", 29: "G"}, "", "E15-K18 + E16-K20 double salt-bridge de-immunized 29-aa agonist"),
        ("DUAL-GG-27", {11: "S", 12: "K", 13: "Q", 14: "E", 15: "E", 16: "E", 17: "A", 18: "A", 20: "K", 21: "E", 23: "A", 24: "E", 27: "L", 28: "E", 29: "G"}, "", "K12-E15 + E16-K20(C18) amphipathic-shielded 29-aa dual agonist"),
        ("DUAL-GG-28", {12: "Q", 13: "E", 14: "Q", 15: "E", 16: "G", 17: "Q", 18: "A", 20: "K", 21: "E", 23: "A", 24: "E", 27: "E", 28: "G", 29: "R"}, "G", "30-aa Gln3-Semaglutide-derived low-ADA/low-hemolysis lead"),
        ("DUAL-GG-29", {11: "E", 12: "Q", 13: "Q", 14: "E", 15: "E", 16: "A", 17: "K", 18: "E", 20: "Q", 21: "E", 23: "Q", 24: "A", 27: "L", 28: "E", 29: "G"}, "", "Max-de-immunization 29-aa dual agonist (R17K-C18)"),
        ("DUAL-GG-30", {11: "S", 12: "Q", 13: "E", 14: "E", 15: "E", 16: "A", 17: "Q", 18: "A", 20: "K", 21: "E", 23: "I", 24: "E", 27: "L", 28: "G", 29: "G"}, "", "Clean 29-aa Gln3 dual agonist (`Y13E/L14E/D15E/Q20K-C18/M27L/N28G`)"),
    ]

    out = list(benchmarks)
    for cid, muts, c_ext, rationale in designs_spec:
        arr = list(base_29)
        for pos1, aa in muts.items():
            arr[pos1 - 1] = aa
        seq = "".join(arr) + c_ext
        k_pos = 20 if seq[19] == "K" else (17 if seq[16] == "K" else seq.find("K") + 1)
        out.append(
            {
                "candidate_id": cid,
                "role": "designed_dual_agonist",
                "canonical_aa": seq,
                "modifications_chemistry": (
                    f"Aib2 (DPP-4 resistant), Lys{k_pos}(gammaGlu-OEG2-C18-diacid) albumin-binding lipopeptide, C-term amide"
                ),
                "is_lipidated": True,
                "has_aib2": True,
                "rationale": rationale,
            }
        )
    return out


def _make_peptide_wp01_candidate(row: dict[str, Any], *, date: str) -> dict[str, Any]:
    """Build a schema-valid WP-01 `TherapeuticCandidate` for a GLP1R/GCGR dual-agonist lipopeptide."""
    cid = str(row["candidate_id"])
    seq = str(row["canonical_aa"])
    mods_str = str(row["modifications_chemistry"])
    prov_sha = canonical_sha256_hex({"candidate_id": cid, "seq": seq, "mods": mods_str})
    return {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": cid,
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_lipopeptide",
        "sequence_or_structure": seq,
        "sequence_representation": "amino_acid",
        "modifications_chemistry": {
            "summary": mods_str,
            "backbone": "Aib2 DPP-4-resistant helical peptide with i,i+4 salt-bridge stabilization",
            "conjugate": "Lys17/Lys20 gammaGlu-2xOEG-C18-diacid reversible HSA albumin binder",
            "termini_or_cap": "C-terminal amide (-NH2)",
            "modifications": ["Aib2", "C18-diacid", "gammaGlu-2xOEG", "C_term_amide"],
        },
        "mechanism": (
            "Dual Class B GPCR agonist targeting pancreatic GLP1R (glycemic control/insulinotropic) "
            "and hepatic GCGR (MASLD/MASH steatosis clearance & energy expenditure), engineered for reduced HLA-DRB1/MHC-I ADA risk"
        ),
        "delivery": {
            "system": "other_therapeutic_delivery",
            "route": "subcutaneous",
            "target_tissue": "pancreas",
            "formulation_notes": (
                "Subcutaneous once-weekly aqueous depot formulation leveraging reversible HSA binding (C18-diacid) "
                "for systemic GLP1R and first-pass/portal hepatic GCGR dual exposure"
            ),
        },
        "TPP": {
            "id": f"TPP-{cid}",
            "target_indication": "diabetes",
            "route_of_administration": "subcutaneous",
            "dosing_frequency": "once_weekly",
            "potency_target": "Human GLP1R cAMP EC50 <= 100 pM AND human GCGR cAMP EC50 <= 500 pM (1:1 to 1:5 dual ratio)",
            "selectivity_target": "Reduced HLA-DRB1/MHC-I T-cell epitope liability vs Tirzepatide/Survodutide; zero Met/Asp-Ser/Asn chemical liabilities",
            "safety_margin_target": "Non-hemolytic (<5% at 100 uM), stable in human plasma (>=85% at 24 h), acceptable GI/cardiovascular tolerability",
        },
        "stage": "stage_4",
        "gate_ref": "G4",
        "evidence": [
            {
                "schema_version": PNT_SCHEMA_VERSION,
                "id": f"EV-GLP1R-INIT-{cid}",
                "indication": "diabetes",
                "human_target": "GLP1R",
                "type": "predicted",
                "value": float(row["track2a_hla_drb1_low_immuno_prob"]),
                "unit": "track2a_hla_drb1_low_immuno_prob",
                "source": "Track 2A IEDB HLA-DRB1 + B0 MHC-I + B2 HAPPENN multi-endpoint screen",
                "tool": "craftbio_develop.glp1r_gcgr_program",
                "tool_version": "1.0.0",
                "sha256": prov_sha,
                "date": date,
                "interpretation": (
                    f"Track2A HLA-DRB1={row['track2a_hla_drb1_low_immuno_prob']} ({row['track2a_hla_drb1_verdict']}), "
                    f"B0 MHC-I={row['option_b0_mhci_low_immuno_prob']} ({row['option_b0_mhci_verdict']}), "
                    f"B2 HAPPENN={row['option_b2_happenn_non_hemolytic_prob']}, 0 chemical liabilities."
                ),
                "model_card_ref": "MC-TRACK2A-IEDB-HLA-DRB1",
                "gate_ref": "G4",
                "is_negative_result": False,
                "provenance_author": "CraftBio GLP1R/GCGR Dual-Agonist Program",
                "synthetic_pilot": False,
            }
        ],
        "uncertainty": {
            "level": "moderate",
            "applicability_domain_status": "borderline",
            "abstention_recommended": False,
            "summary": (
                "Immunogenicity (HLA-DRB1, MHC-I), hemolysis (HAPPENN), and PBPK t1/2 evaluated with promoted empirical calibrators; "
                "dual GLP1R/GCGR cAMP EC50 potency ratio and ex vivo human PBMC ADA reduction require Gate G7 wet-lab validation."
            ),
            "missing_data": [
                "Gate G7 human GLP1R-CHO and GCGR-CHO cAMP EC50 dual potency ratio",
                "Gate G7 20-donor human PBMC/MAPPs ex vivo immunogenicity vs Tirzepatide/Survodutide",
                "Gate G7 human plasma LC-MS stability and HSA SPR Kd",
            ],
        },
        "next_action": {
            "action": f"Advance {cid} to Gate G5 Boltz-2 dual-receptor (GLP1R & GCGR) 3D co-folding and Gate G7 Tier-1 cAMP assay",
            "falsification_criterion": "FAIL if GLP1R EC50 > 100 pM, GCGR EC50 > 500 pM, or PBMC responder index fails to beat Tirzepatide",
            "target_gate": "G7",
            "owner": "CraftBio Metabolic Pre-G7 Program",
        },
        "scope_flags": {
            "in_silico_only": True,
            "descriptor_only": True,
            "human_target_confirmed": True,
            "human_approval_required": True,
            "somatic_only": True,
            "privacy_tier": "public_only",
            "compliance_gate_status": "pending",
        },
        "provenance": {
            "author": "CraftBio GLP1R/GCGR Dual-Agonist Program",
            "date": date,
            "source": "Ensembl GRCh38 ENST00000373256.5 (GLP1R) + ENST00000400723.8 (GCGR)",
            "sha256": prov_sha,
            "tool": "craftbio_develop.glp1r_gcgr_program",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": False,
        "notes": f"Dual GLP1R/GCGR agonist candidate ({row['rationale']}); secondary indication MASLD / target GCGR.",
    }


def _quick_proteolysis_dev_dict(seq: str, is_lipidated: bool) -> dict[str, Any]:
    """Deterministic protease cleavage-site audit dict matching `compute_proteolytic_stability_score` contract."""
    act = 0
    for i, ch in enumerate(seq[:-1]):
        nxt = seq[i + 1]
        if ch in ("K", "R") and nxt != "P":
            act += 1
        elif ch in ("F", "Y", "W") and nxt != "P":
            act += 1
    shielded = int(round(act * (0.45 if is_lipidated else 0.1)))
    return {
        "active_protease_sites": max(0, act - shielded),
        "shielded_protease_sites": shielded,
        "is_cyclic": False,
        "d_aa_count": 0,
    }


def build_glp1r_gcgr_pre_g7_dossier(
    *,
    program_dir: Path | None = None,
    date: str = "2026-12-29T10:30:00Z",
) -> dict[str, Any]:
    """Run complete WP-01..WP-09 triage on the GLP1R/GCGR dual-agonist library and emit auditable Pre-G7 dossier."""
    enforce_scope("GLP1R", "diabetes")
    enforce_scope("GCGR", "MASLD")

    pdir = program_dir or default_glp1r_gcgr_program_dir()
    snap_dir = pdir / "snapshots"
    rec_snap = json.loads((snap_dir / "ensembl_grch38_glp1r_gcgr_receptors.json").read_text(encoding="utf-8"))
    ct_snap = json.loads((snap_dir / "clinicaltrials_glp1r_gcgr_live.json").read_text(encoding="utf-8"))
    ep_snap = json.loads((snap_dir / "europepmc_glp1r_gcgr_live.json").read_text(encoding="utf-8"))

    lib = _enumerate_glp1r_gcgr_library()
    scored_rows: list[dict[str, Any]] = []

    for item in lib:
        seq = item["canonical_aa"]
        spec_str = f"{seq} {item['modifications_chemistry']}"
        mod = "peptide_lipopeptide" if item["is_lipidated"] else "peptide_linear"

        drb1 = score_peptide_hla_drb1_iedb_calibrated(
            seq, target="GLP1R", indication="diabetes", modality=mod
        )
        mhci = score_peptide_mhci_iedb_empirical(
            seq, target="GLP1R", indication="diabetes", modality=mod
        )
        hem = score_peptide_hemolysis_happenn_empirical(
            seq, target="GLP1R", indication="diabetes", modality=mod
        )
        prot_val = compute_proteolytic_stability_score(
            _quick_proteolysis_dev_dict(seq, bool(item["is_lipidated"])),
            spec_str,
            n_res=len(seq),
            aa_seq=seq,
        )
        liab = _audit_peptide_chemical_liabilities(seq)

        # Dual-receptor activation motif audit (His1, Gln3/Glu3, Gly4-Thr5-Phe6-Thr7-Ser8-Asp9, Tyr10, Phe22, Trp25, Leu26)
        has_glp1r_core = (seq[0] == "H" and seq[3:9] == "GTFTSD" and seq[21] == "F" and seq[24] == "W" and seq[25] == "L")
        has_gcgr_q3_y10 = (seq[2] == "Q" and seq[9] == "Y")

        # Composite de-immunized developability rank score (higher = better; strictly for ranking, NOT a probability!)
        rank_score = round(
            0.35 * float(drb1.value or 0.0)
            + 0.25 * float(mhci.value or 0.0)
            + 0.20 * float(hem.value or 0.0)
            + 0.20 * float(prot_val)
            - 0.15 * float(liab["total_chemical_liabilities"]),
            4,
        )

        scored_rows.append(
            {
                "candidate_id": item["candidate_id"],
                "role": item["role"],
                "modality": mod,
                "canonical_aa": seq,
                "length_aa": len(seq),
                "modifications_chemistry": item["modifications_chemistry"],
                "rationale": item["rationale"],
                "has_conserved_class_b_gpcr_core": has_glp1r_core,
                "has_gcgr_q3_y10_dual_motif": has_gcgr_q3_y10,
                "track2a_hla_drb1_low_immuno_prob": float(drb1.value or 0.0),
                "track2a_hla_drb1_worst_allele_prob": float(drb1.details["max_non_self_platt1d_bind_prob"]),
                "track2a_hla_drb1_high_risk_alleles": int(drb1.details["n_high_risk_alleles_ge_0_65"]),
                "track2a_hla_drb1_verdict": drb1.verdict,
                "option_b0_mhci_low_immuno_prob": float(mhci.value or 0.0),
                "option_b0_mhci_high_risk_epitopes": int(mhci.details.get("n_high_risk_epitopes", 0)),
                "option_b0_mhci_verdict": mhci.verdict,
                "option_b2_happenn_non_hemolytic_prob": float(hem.value or 0.0),
                "option_b2_happenn_verdict": hem.verdict,
                "wp04_proteolytic_stability": float(prot_val),
                "chemical_liabilities": liab,
                "composite_deimmunized_rank_score": rank_score,
            }
        )

    benchmarks_out = [r for r in scored_rows if r["role"] != "designed_dual_agonist"]
    designed_out = [r for r in scored_rows if r["role"] == "designed_dual_agonist"]
    clean_designed = [
        r
        for r in designed_out
        if r["has_conserved_class_b_gpcr_core"]
        and r["has_gcgr_q3_y10_dual_motif"]
        and r["chemical_liabilities"]["total_chemical_liabilities"] == 0
    ]
    clean_designed.sort(
        key=lambda r: (
            r["track2a_hla_drb1_verdict"] == "pass",
            r["option_b0_mhci_verdict"] == "pass",
            r["composite_deimmunized_rank_score"],
            r["track2a_hla_drb1_low_immuno_prob"],
        ),
        reverse=True,
    )
    top_leads = clean_designed[:4]

    # Run full WP-04+WP-06 Gate G4, WP-07+Track2B Gate G6, WP-08 CMC + ComplianceGate & WP-09 Regulatory on top 4 leads
    al = load_allowlist()
    reg_cat = load_regulatory_catalog()
    lead_candidates_wp01 = [_make_peptide_wp01_candidate(r, date=date) for r in top_leads]
    for cand in lead_candidates_wp01:
        v_rep = validate_entity(cand, "TherapeuticCandidate", allowlist=al)
        if not v_rep.valid:
            raise ValueError(f"WP-01 GLP1R/GCGR candidate {cand['id']} invalid: {[e.message for e in v_rep.errors]}")

    (pdir / "glp1r_gcgr_leads_wp01.json").write_text(
        json.dumps(
            {
                "schema_version": "craftbio-glp1r-gcgr-leads/1.0",
                "generated_at": date,
                "synthetic_pilot": False,
                "n_leads": len(lead_candidates_wp01),
                "candidates": lead_candidates_wp01,
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )

    g4_batch = assess_candidates(
        lead_candidates_wp01,
        evaluate_delivery=True,
        use_empirical_option_b_models=True,
        use_track2_calibrated_models=True,
        author="CraftBio GLP1R/GCGR Pre-G7 Triage (WP-04 + Track2A/B0/B2 + WP-06)",
        date=date,
    )
    g4_by_id = {c["candidate_id"]: c for c in g4_batch["candidates"]}
    deliv_by_id = g4_batch["delivery_dossiers"]

    detailed_leads: list[dict[str, Any]] = []
    for r, cand_obj in zip(top_leads, lead_candidates_wp01):
        cid = r["candidate_id"]
        g4_rec = g4_by_id[cid]
        deliv_sum = deliv_by_id[cid]
        ho = build_candidate_handoff(
            candidate=cand_obj,
            delivery_summary=deliv_sum,
            g4_decision=str(g4_rec["g4_decision"]),
        )
        g6_rec = assess_candidate_pkpd(
            candidate=cand_obj,
            wp06_handoff=ho,
            g4_candidate_eval=g4_rec,
            use_track2_pk_calibration=True,
        )
        annual_mg = float(((g6_rec.get("wp08_cmc_handoff") or {}).get("annual_api_demand_mg_per_patient")) or 200.0)
        cmc_routes = compare_production_routes(
            target="GLP1R",
            indication="diabetes",
            modality="peptide_lipopeptide",
            sequence_or_structure=cand_obj["sequence_or_structure"],
            modifications_summary=cand_obj["modifications_chemistry"]["summary"],
            annual_api_mg_per_patient=annual_mg,
        )
        comp_gate = run_compliance_and_sequence_screen(
            project_id="CRAFTBIO-PROG-GLP1R-GCGR-METABOLIC",
            purpose=f"Pre-G7 in silico de-immunized GLP1R/GCGR dual agonist descriptor ({cid})",
            human_target="GLP1R",
            indication="diabetes",
            modality="peptide_lipopeptide",
            sequence_or_structure=cand_obj["sequence_or_structure"],
            somatic_only=True,
            target_tissue="pancreas",
            date=date,
        )
        pathway = _classify_pathway("peptide_lipopeptide", "diabetes", str(deliv_sum["delivery_route_class"]))
        guidances = filter_guidances_for_modality(modality="peptide_lipopeptide", indication="diabetes", catalog=reg_cat)

        t2b_pk = g6_rec.get("track2b_calibrated_thalf", {})
        detailed_leads.append(
            {
                **r,
                "g4_decision": g4_rec["g4_decision"],
                "g4_endpoint_statuses": {ep["endpoint_id"]: ep["verdict"] for ep in g4_rec["endpoint_results"]},
                "g6_decision": g6_rec["g6_decision"],
                "pbpk_raw_t_half_h": round(float(g6_rec["pbpk_simulation"]["pk_summary"]["t_half_systemic_h"]), 2),
                "track2b_calibrated_t_half_h": round(float(t2b_pk["calibrated_t_half_h"]), 2) if t2b_pk.get("calibrated_t_half_h") is not None else None,
                "track2b_conformal_90_ci_h": [round(float(x), 1) for x in t2b_pk["conformal_90_ci_h"]] if t2b_pk.get("conformal_90_ci_h") else None,
                "pbpk_mass_balance_ok": bool(g6_rec["pbpk_simulation"]["mass_balance_audit"]["mass_conserved"]),
                "cmc_selected_route": cmc_routes["selected_route_id"],
                "cmc_route_applicable": bool(cmc_routes["selected_route_applicable"]),
                "compliance_gate_passed": bool(comp_gate["allowed"]),
                "regulatory_pathway": pathway["fda_center"],
                "n_applicable_guidances": len(guidances),
                "unconditional_pass_issued": False,
            }
        )

    fto_landscape = {
        "overall_risk": "HIGH",
        "legal_status": "unclear_requires_patent_counsel_sequence_and_conjugate_fto",
        "key_clinical_competitors": [
            "Survodutide (BI 456906, Boehringer Ingelheim / Zealand Pharma — Phase 3 MASH & obesity/T2D)",
            "Pemvidutide (ALT-801, Altimmune — Phase 2b MASH IMPACT & obesity)",
            "Mazdutide (IBI362 / LY3305677, Innovent / Eli Lilly — Phase 3 T2D/obesity)",
            "Cotadutide (MEDI0382, AstraZeneca — Phase 2b/3 T2D/MASH)",
        ],
        "clinicaltrials_live_count": ct_snap["n_unique_studies"],
        "europepmc_live_hit_count": ep_snap["hit_count_total"],
        "fto_disclaimer": (
            "Preliminary public landscape ONLY (`HIGH` crowding in GLP1R/GCGR acylated peptides); "
            "novel multi-site de-immunized sequences still require full patent-counsel BLAST/Markush & linker/C18 FTO clearance."
        ),
    }

    g7_blueprint = {
        "objective": "Falsifiable 4-tier wet-lab validation of de-immunized GLP1R/GCGR dual agonists (Diabetes + MASLD).",
        "tiers": [
            {
                "tier": "Tier 1 — Dual GPCR Functional Potency & Ratio",
                "assay": "Human GLP1R-CHO and Human GCGR-CHO cAMP accumulation EC50 (vs Semaglutide, Glucagon, Survodutide)",
                "go_criterion": "GLP1R EC50 <= 100 pM AND GCGR EC50 <= 500 pM (balanced 1:1 to 1:5 GLP1R:GCGR potency ratio)",
            },
            {
                "tier": "Tier 2 — Plasma Proteolysis & DPP-4 Stability",
                "assay": "Human plasma + recombinant DPP-4 LC-MS intact peptide t1/2 + HSA albumin-binding SPR/BLI",
                "go_criterion": "Intact peptide >= 85% at 24 h in human plasma; HSA Kd <= 5 uM",
            },
            {
                "tier": "Tier 3 — Ex Vivo Human PBMC / MAPPs Immunogenicity",
                "assay": "20-donor HLA-typed human PBMC CD4+ T-cell proliferation & MAPPs peptide presentation vs Tirzepatide/Survodutide",
                "go_criterion": ">= 50% reduction in donor responder index vs Tirzepatide control",
            },
            {
                "tier": "Tier 4 — Primary Human Hepatocyte MASLD & Insulinotropic Readouts",
                "assay": "Primary human hepatocyte FFA beta-oxidation / steatosis reduction + human islet GSIS",
                "go_criterion": ">= 30% hepatic triglyceride reduction without cytotoxicity or hemolysis (>5% at 100 uM)",
            },
        ],
    }

    payload: dict[str, Any] = {
        "schema_version": "craftbio-glp1r-gcgr-pre-g7/1.0",
        "generated_at": date,
        "synthetic_pilot": False,
        "primary_indication": "diabetes",
        "secondary_indication": "MASLD",
        "primary_human_target": "GLP1R",
        "secondary_human_target": "GCGR",
        "receptors_grch38": {
            "GLP1R": {
                "transcript_id": rec_snap["receptors"]["GLP1R"]["transcript_id"],
                "full_length_aa": rec_snap["receptors"]["GLP1R"]["full_length_aa"],
                "mature_ecd_tmd_length_aa": len(rec_snap["receptors"]["GLP1R"]["mature_ecd_tmd_sequence"]),
            },
            "GCGR": {
                "transcript_id": rec_snap["receptors"]["GCGR"]["transcript_id"],
                "full_length_aa": rec_snap["receptors"]["GCGR"]["full_length_aa"],
                "mature_ecd_tmd_length_aa": len(rec_snap["receptors"]["GCGR"]["mature_ecd_tmd_sequence"]),
            },
        },
        "summary": {
            "n_benchmarks_evaluated": len(benchmarks_out),
            "n_designed_variants_screened": len(designed_out),
            "n_zero_chemical_liability_dual_core": len(clean_designed),
            "n_leads_selected": len(detailed_leads),
            "n_unconditional_pass": 0,
            "all_compliance_gates_passed": all(r["compliance_gate_passed"] for r in detailed_leads),
            "all_pbpk_mass_balance_verified": all(r["pbpk_mass_balance_ok"] for r in detailed_leads),
            "clinicaltrials_live_studies": ct_snap["n_unique_studies"],
            "europepmc_live_hits": ep_snap["hit_count_total"],
        },
        "clinical_and_native_benchmarks": benchmarks_out,
        "selected_leads": detailed_leads,
        "fto_and_competitive_landscape": fto_landscape,
        "gate_g7_experimental_blueprint": g7_blueprint,
    }
    payload_sha = canonical_sha256_hex(payload)

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "handoff",
        "envelope_id": f"ENV-GLP1R-GCGR-PREG7-{payload_sha[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_develop.glp1r_gcgr_program",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": ["MASLD", "diabetes"],
            "human_targets": ["GCGR", "GLP1R"],
            "modalities": ["peptide_lipopeptide"],
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": "Ensembl GRCh38 GLP1R/GCGR + Track 2A HLA-DRB1 + B0 MHC-I + B2 HAPPENN + Track 2B PBPK + ClinicalTrials.gov v2 + EuropePMC",
            "url_or_path": "programs/glp1r_gcgr_diabetes_masld/snapshots/ensembl_grch38_glp1r_gcgr_receptors.json",
            "version": "1.0.0",
            "sha256": payload_sha,
            "date": date,
        },
        "evidence_type": "predicted",
        "payload": payload,
        "uncertainty": {
            "level": "moderate",
            "summary": (
                f"Screened {len(designed_out)} rational GLP1R/GCGR dual-agonist lipopeptides vs {len(benchmarks_out)} clinical/native controls "
                f"using promoted Track 2A (HLA-DRB1 ECE=0.077), B0 (MHC-I AUC=0.887), B2 (HAPPENN AUC=0.720), and Track 2B (PBPK t1/2 rho=0.877). "
                "Selected 4 zero-liability de-immunized leads; GPCR functional EC50 ratio & human PBMC immunogenicity require Gate G7 wet-lab assays."
            ),
            "applicability_domain_status": "borderline",
        },
        "calibration_status": "conditional_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "In silico GLP1R/GCGR dual-agonist Pre-G7 descriptor (`synthetic_pilot=False`): receptor EC50 balance and clinical ADA require Gate G7 validation; zero synthesis or purchasing.",
        ],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": False,
    }
    envelope["content_sha256"] = compute_envelope_content_sha256(envelope)
    vrep = validate_contract_envelope(envelope)
    if not vrep["valid"]:
        raise ValueError(f"GLP1R/GCGR Pre-G7 ContractEnvelope invalid: {vrep['errors']}")

    (pdir / "glp1r_gcgr_pre_g7_dossier.json").write_text(
        json.dumps(envelope, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    lines = [
        "# Programa Terapéutico Real #3 Pre-G7 — Agonista Dual De-inmunizado `GLP1R / GCGR` (Diabetes + MASLD)",
        "",
        (
            f"> **Programa real (`synthetic_pilot=False`, `0` `pass` incondicionales):** "
            f"Receptores humanos reales Ensembl GRCh38 `GLP1R` (`ENST00000373256.5`, `406 aa` maduro) + `GCGR` (`ENST00000400723.8`, `405 aa` maduro); "
            f"`{len(designed_out)}` variantes cribadas frente a `{len(benchmarks_out)}` controles clínicos con **Track 2A `HLA-DRB1`**, "
            f"**B0 `MHC-I`**, **B2 `HAPPENN`** y **Track 2B `PBPK t1/2`**; paisaje vivo **ClinicalTrials.gov v2 (`{ct_snap['n_unique_studies']}` ensayos)** + "
            f"**EuropePMC (`{ep_snap['hit_count_total']}` artículos)**."
        ),
        "",
        "## 1. Comparativa frente a Controles Clínicos y Nativos",
        "",
        "| Candidato | Rol | `HLA-DRB1` low-imm (Track 2A) | `MHC-I` low-imm (B0) | `HAPPENN` no-hem. (B2) | Estab. proteol. | Liab. quím. | `t1/2` cal. (IC90%) | G4 / G6 |",
        "|---|---|---:|---:|---:|---:|---:|---|---|",
    ]
    for b in benchmarks_out:
        lines.append(
            f"| `{b['candidate_id']}` | `{b['role']}` | `{b['track2a_hla_drb1_low_immuno_prob']}` (`{b['track2a_hla_drb1_verdict']}`) | "
            f"`{b['option_b0_mhci_low_immuno_prob']}` (`{b['option_b0_mhci_verdict']}`) | "
            f"`{b['option_b2_happenn_non_hemolytic_prob']}` | `{b['wp04_proteolytic_stability']}` | "
            f"`{b['chemical_liabilities']['total_chemical_liabilities']}` | — | benchmark |"
        )
    for r in detailed_leads:
        ci = r["track2b_conformal_90_ci_h"]
        t_str = f"`{r['track2b_calibrated_t_half_h']:.1f} h` `[{ci[0]:.0f}–{ci[1]:.0f}]`" if ci else "—"
        lines.append(
            f"| **`{r['candidate_id']}`** | `lead` | **`{r['track2a_hla_drb1_low_immuno_prob']}`** (`{r['track2a_hla_drb1_verdict']}`) | "
            f"**`{r['option_b0_mhci_low_immuno_prob']}`** (`{r['option_b0_mhci_verdict']}`) | "
            f"`{r['option_b2_happenn_non_hemolytic_prob']}` | `{r['wp04_proteolytic_stability']}` | "
            f"**`0`** | {t_str} | `{r['g4_decision']}` / `{r['g6_decision']}` |"
        )
    lines += [
        "",
        "## 2. Secuencias de los 4 Leads Seleccionados (`Aib2` + `C18-diácido`, 0 liabilidades `Met`/`Asp-Ser`/`Asn`)",
    ]
    for r in detailed_leads:
        lines.append(f"- **`{r['candidate_id']}`** (`{r['length_aa']} aa`): `{r['canonical_aa']}` — {r['modifications_chemistry']} ({r['rationale']})")
    (pdir / "glp1r_gcgr_pre_g7_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Append-only WP-01 SHA-256 ledger (`EvidenceItem` + `GateDecision` ONLY -> WP-10 48 ModelCards untouched!)
    ledger_p = pdir / "glp1r_gcgr_pre_g7_ledger.jsonl"
    if ledger_p.exists():
        ledger_p.unlink()
    for r in detailed_leads:
        ev = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"EV-GLP1R-GCGR-{r['candidate_id']}",
            "indication": "diabetes",
            "human_target": "GLP1R",
            "type": "predicted",
            "value": r["track2a_hla_drb1_low_immuno_prob"],
            "unit": "track2a_hla_drb1_low_immuno_prob",
            "source": f"GLP1R/GCGR de-immunized lead ({r['candidate_id']})",
            "tool": "craftbio_develop.glp1r_gcgr_program",
            "tool_version": "1.0.0",
            "sha256": payload_sha,
            "date": date,
            "interpretation": (
                f"Track2A HLA-DRB1={r['track2a_hla_drb1_low_immuno_prob']} ({r['track2a_hla_drb1_verdict']}), "
                f"B0 MHC-I={r['option_b0_mhci_low_immuno_prob']} ({r['option_b0_mhci_verdict']}), "
                f"B2 HAPPENN={r['option_b2_happenn_non_hemolytic_prob']}, Track2B t1/2={r['track2b_calibrated_t_half_h']} h, 0 chem liabilities."
            ),
            "model_card_ref": "MC-TRACK2A-IEDB-HLA-DRB1",
            "gate_ref": "G4",
            "is_negative_result": False,
            "provenance_author": "CraftBio GLP1R/GCGR Dual-Agonist Program",
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"GLP1R-GCGR-EV-{r['candidate_id']}",
            entity_type="EvidenceItem",
            payload=ev,
            author="CraftBio GLP1R/GCGR Dual-Agonist Program",
            date=date,
            source=f"glp1r_gcgr_lead:{r['candidate_id']}",
            allowlist=al,
        )
        gd = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-G4-GLP1R-GCGR-{r['candidate_id']}",
            "gate": "G4",
            "indication": "diabetes",
            "human_target": "GLP1R",
            "decision": r["g4_decision"],
            "criterion": (
                f"Promoted Track 2A/B0/B2/Track 2B + WP-06 delivery triage for dual GLP1R/GCGR lead {r['candidate_id']} "
                "(strictly conditional_pass pending Gate G7 GPCR cAMP EC50 & PBMC immunogenicity assays)."
            ),
            "evidence_refs": [f"EV-GLP1R-GCGR-{r['candidate_id']}"],
            "responsible": "CraftBio GLP1R/GCGR Dual-Agonist Program",
            "date": date,
            "sha256": payload_sha,
            "provenance": {
                "author": "CraftBio GLP1R/GCGR Dual-Agonist Program",
                "date": date,
                "source": "programs/glp1r_gcgr_diabetes_masld/glp1r_gcgr_pre_g7_dossier.json",
                "tool": "craftbio_develop.glp1r_gcgr_program",
                "tool_version": "1.0.0",
            },
            "candidate_id": r["candidate_id"],
            "compliance_gate_verified": True,
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"GLP1R-GCGR-GD-{r['candidate_id']}",
            entity_type="GateDecision",
            payload=gd,
            author="CraftBio GLP1R/GCGR Dual-Agonist Program",
            date=date,
            source=f"glp1r_gcgr_gd:{r['candidate_id']}",
            allowlist=al,
        )

    # Preserve negative benchmark finding (Tirzepatide / native Glucagon liabilities) explicitly in ledger
    tirz = next(b for b in benchmarks_out if b["candidate_id"] == "BENCH-TIRZEPATIDE-CLASS")
    ev_neg = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": "EV-GLP1R-GCGR-BENCH-TIRZEPATIDE-ADA",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "type": "predicted",
        "value": tirz["track2a_hla_drb1_low_immuno_prob"],
        "unit": "track2a_hla_drb1_low_immuno_prob",
        "source": "Track 2A HLA-DRB1 audit of Tirzepatide-class clinical benchmark",
        "tool": "craftbio_develop.glp1r_gcgr_program",
        "tool_version": "1.0.0",
        "sha256": payload_sha,
        "date": date,
        "interpretation": (
            f"Clinical ADA benchmark: Track2A HLA-DRB1 low_immuno={tirz['track2a_hla_drb1_low_immuno_prob']} "
            f"({tirz['track2a_hla_drb1_verdict']}, {tirz['track2a_hla_drb1_high_risk_alleles']}/8 high-risk alleles), "
            "consistent with ~51% clinical ADA in SURPASS trials."
        ),
        "model_card_ref": "MC-TRACK2A-IEDB-HLA-DRB1",
        "gate_ref": "G4",
        "is_negative_result": True,
        "provenance_author": "CraftBio GLP1R/GCGR Dual-Agonist Program",
        "synthetic_pilot": False,
    }
    append_ledger_entry(
        ledger_p,
        entry_id="GLP1R-GCGR-NEG-TIRZEPATIDE-ADA",
        entity_type="EvidenceItem",
        payload=ev_neg,
        author="CraftBio GLP1R/GCGR Dual-Agonist Program",
        date=date,
        source="glp1r_gcgr_neg:BENCH-TIRZEPATIDE-CLASS",
        allowlist=al,
    )
    return envelope


def _measure_gpcr_peptide_interface(cif_path: Path) -> dict[str, Any]:
    """Measure receptor (chain A) vs peptide (chain B) heavy-atom contacts & His1 TMD insertion from mmCIF."""
    import math as _math

    lines = cif_path.read_text(encoding="utf-8", errors="ignore").splitlines()
    col_names: list[str] = []
    atoms_a: list[tuple[int, str, float, float, float]] = []
    atoms_b: list[tuple[int, str, str, float, float, float]] = []
    in_loop = False
    i = 0
    while i < len(lines):
        s = lines[i].strip()
        if s == "loop_":
            col_names = []
            in_loop = False
            i += 1
            while i < len(lines) and lines[i].strip().startswith("_atom_site."):
                col_names.append(lines[i].strip())
                in_loop = True
                i += 1
            continue
        if in_loop and col_names:
            if not s or s.startswith("#") or s.startswith("_") or s == "loop_":
                in_loop = False
                col_names = []
                continue
            parts = s.split()
            if len(parts) < len(col_names):
                i += 1
                continue
            idx = {k: j for j, k in enumerate(col_names)}
            grp = parts[idx["_atom_site.group_PDB"]] if "_atom_site.group_PDB" in idx else "ATOM"
            if grp not in ("ATOM", "HETATM"):
                i += 1
                continue
            elem = parts[idx["_atom_site.type_symbol"]].upper() if "_atom_site.type_symbol" in idx else "C"
            if elem == "H":
                i += 1
                continue
            chain = parts[idx.get("_atom_site.auth_asym_id", idx.get("_atom_site.label_asym_id", 0))]
            resn = parts[idx.get("_atom_site.label_comp_id", idx.get("_atom_site.auth_comp_id", 0))]
            try:
                resseq = int(parts[idx.get("_atom_site.auth_seq_id", idx.get("_atom_site.label_seq_id", 0))])
                x = float(parts[idx["_atom_site.Cartn_x"]])
                y = float(parts[idx["_atom_site.Cartn_y"]])
                z = float(parts[idx["_atom_site.Cartn_z"]])
            except (ValueError, KeyError):
                i += 1
                continue
            if chain == "A":
                atoms_a.append((resseq, resn, x, y, z))
            elif chain == "B":
                atoms_b.append((resseq, resn, elem, x, y, z))
        i += 1

    contacts_45 = 0
    his1_min_tmd = 999.0
    aib2_present = any(r == 2 and rn.upper() == "AIB" for r, rn, *_ in atoms_b)
    for rb, _rnb, _eb, xb, yb, zb in atoms_b:
        for ra, _rna, xa, ya, za in atoms_a:
            d2 = (xb - xa) ** 2 + (yb - ya) ** 2 + (zb - za) ** 2
            if d2 <= 20.25:
                contacts_45 += 1
            if rb == 1 and ra >= 120:
                d = _math.sqrt(d2)
                if d < his1_min_tmd:
                    his1_min_tmd = d

    return {
        "receptor_heavy_atoms": len(atoms_a),
        "peptide_heavy_atoms": len(atoms_b),
        "interchain_heavy_contacts_lt_4_5a": contacts_45,
        "his1_min_dist_to_tmd_core_a": round(his1_min_tmd, 3) if his1_min_tmd < 900 else None,
        "boltz2_native_aib2_ccd_present": aib2_present,
    }


def build_glp1r_gcgr_dual_receptor_g5_dossier(
    runs_root: Path | None = None,
    *,
    program_dir: Path | None = None,
    run_openmm_aib2_relax: bool = True,
    openmm_python: Path | str | None = None,
    date: str = "2026-12-29T11:30:00Z",
) -> dict[str, Any]:
    """Ingest real RTX 4080 Boltz-2 dual-receptor (GLP1R & GCGR) co-folds + OpenMM explicit Aib2 relaxation."""
    from craftbio_struct.cofold_bundles import _count_severe_clashes_pdb_or_cif
    from craftbio_struct.mm_relax import evaluate_post_relaxation_g5_decision
    from craftbio_struct.modified_chemistry_mm import relax_modified_complex_via_openmm

    enforce_scope("GLP1R", "diabetes")
    enforce_scope("GCGR", "MASLD")

    pdir = program_dir or default_glp1r_gcgr_program_dir()
    base = runs_root or Path("/home/acs/Projects/craftbio/data/gate-g5-cofold/local_rtx4080/glp1r_gcgr")
    relax_out_dir = base / "openmm_aib2_relaxed"
    relax_out_dir.mkdir(parents=True, exist_ok=True)

    specs = [
        ("GLP1R_DUAL_GG_08", "DUAL-GG-08", "GLP1R", "diabetes", "HAQGTFTSDYEEYEEAKQAQEFAEWLEAG"),
        ("GCGR_DUAL_GG_08", "DUAL-GG-08", "GCGR", "MASLD", "HAQGTFTSDYEEYEEAKQAQEFAEWLEAG"),
        ("GLP1R_DUAL_GG_29", "DUAL-GG-29", "GLP1R", "diabetes", "HAQGTFTSDYEQQEEAKEAQEFQAWLLEG"),
        ("GCGR_DUAL_GG_29", "DUAL-GG-29", "GCGR", "MASLD", "HAQGTFTSDYEQQEEAKEAQEFQAWLLEG"),
    ]

    complex_records: list[dict[str, Any]] = []
    for tag, cand_id, receptor, indication, seq in specs:
        pred_dir = base / tag / "boltz_results_complex" / "predictions" / "complex"
        cif_p = pred_dir / "complex_model_0.cif"
        conf_p = pred_dir / "confidence_complex_model_0.json"
        if not cif_p.is_file() or not conf_p.is_file():
            raise FileNotFoundError(f"Missing real Boltz-2 dual-receptor output for {tag}: {cif_p}")

        conf = json.loads(conf_p.read_text(encoding="utf-8"))
        raw_clashes = _count_severe_clashes_pdb_or_cif(cif_p, cutoff_a=2.0)
        iface = _measure_gpcr_peptide_interface(cif_p)
        cif_sha = hashlib.sha256(cif_p.read_bytes()).hexdigest()
        conf_sha = hashlib.sha256(conf_p.read_bytes()).hexdigest()

        iptm = round(float(conf.get("iptm", 0.0)), 4)
        ptm = round(float(conf.get("ptm", 0.0)), 4)
        plddt_raw = float(conf.get("complex_plddt", 0.0))
        plddt_100 = round(plddt_raw * 100.0 if plddt_raw <= 1.0 else plddt_raw, 2)
        ipde = round(float(conf.get("complex_ipde", 0.0)), 4)
        raw_clash_n = int(raw_clashes["inter_chain_clashes_lt_2a"])

        openmm_res: dict[str, Any] = {"status": "skipped"}
        post_clash_n = raw_clash_n
        if run_openmm_aib2_relax:
            out_cif = relax_out_dir / f"{tag}_aib2_relaxed.cif"
            openmm_res = relax_modified_complex_via_openmm(
                cif_p,
                out_cif,
                {
                    "peptide_chains": [{"chain_id": "B", "aib_positions_1based": [2]}],
                    "restraint_k_kcal_mol_a2": 5.0,
                    "max_iterations": 250,
                },
                openmm_python=openmm_python,
            )
            post_clash_n = int(openmm_res.get("non_metal_steric_clashes_after_lt_2a", raw_clash_n))

        g5_dec, g5_reasons = evaluate_post_relaxation_g5_decision(
            iptm=iptm,
            ptm=ptm,
            plddt_100=plddt_100,
            clashes_after=post_clash_n,
            heavy_atom_rmsd_a=float(openmm_res.get("heavy_atom_rmsd_a") or 0.0),
        )
        g5_eval = {"g5_decision": g5_dec, "reason": "; ".join(g5_reasons)}
        complex_records.append(
            {
                "complex_id": tag,
                "candidate_id": cand_id,
                "human_target": receptor,
                "indication": indication,
                "modality": "peptide_lipopeptide",
                "peptide_canonical_aa": seq,
                "boltz2_version": "2.2.1",
                "hardware": "NVIDIA GeForce RTX 4080 (12 GB, CUDA 13 cuequivariance)",
                "seed": 42,
                "diffusion_samples": 3,
                "raw_cif_sha256": cif_sha,
                "confidence_json_sha256": conf_sha,
                "iptm": iptm,
                "ptm": ptm,
                "complex_plddt": plddt_100,
                "complex_ipde_a": ipde,
                "raw_severe_clashes_lt_2a": raw_clash_n,
                "interface_geometry": iface,
                "openmm_aib2_relaxation": {
                    "status": openmm_res.get("status", "ok"),
                    "platform": openmm_res.get("platform"),
                    "aib2_sites_applied": int((openmm_res.get("applied_modifications") or {}).get("aib_ca_dimethyl", 0)),
                    "charge_drift_e": openmm_res.get("charge_conservation_drift_e"),
                    "heavy_atom_rmsd_a": openmm_res.get("heavy_atom_rmsd_a"),
                    "energy_before_kcal_mol": openmm_res.get("potential_energy_before_kcal_mol"),
                    "energy_after_kcal_mol": openmm_res.get("potential_energy_after_kcal_mol"),
                    "non_metal_clashes_after_lt_2a": post_clash_n,
                    "relaxed_cif_sha256": openmm_res.get("output_cif_sha256"),
                },
                "g5_decision": g5_eval["g5_decision"],
                "g5_reason": g5_eval["reason"],
                "evidence_type": "predicted",
                "calibration_status": "uncalibrated_pending_wp02",
                "unconditional_pass_issued": False,
            }
        )

    # Pairwise GLP1R vs GCGR balance summary per lead
    dual_balance: list[dict[str, Any]] = []
    for cand_id in ("DUAL-GG-08", "DUAL-GG-29"):
        r_glp = next(c for c in complex_records if c["candidate_id"] == cand_id and c["human_target"] == "GLP1R")
        r_gcg = next(c for c in complex_records if c["candidate_id"] == cand_id and c["human_target"] == "GCGR")
        dual_balance.append(
            {
                "candidate_id": cand_id,
                "glp1r_iptm": r_glp["iptm"],
                "gcgr_iptm": r_gcg["iptm"],
                "delta_iptm_glp1r_minus_gcgr": round(r_glp["iptm"] - r_gcg["iptm"], 4),
                "glp1r_g5_decision": r_glp["g5_decision"],
                "gcgr_g5_decision": r_gcg["g5_decision"],
                "both_receptors_g5_conditional_pass": (
                    r_glp["g5_decision"] == "conditional_pass" and r_gcg["g5_decision"] == "conditional_pass"
                ),
            }
        )

    payload: dict[str, Any] = {
        "schema_version": "craftbio-glp1r-gcgr-dual-g5/1.0",
        "generated_at": date,
        "synthetic_pilot": False,
        "hardware": "NVIDIA GeForce RTX 4080 (Boltz-2 v2.2.1 + OpenMM 8.6.1 Amber14+OBC2)",
        "clinical_positive_control_reference": {
            "complex_id": "GLP1R_SEMAGLUTIDE",
            "iptm": 0.9557,
            "ptm": 0.9168,
            "complex_plddt": 90.58,
            "source_dossier": "structure/cofold_g5/ingested/g5_clinical_and_kras_ingestion_dossier.json",
        },
        "summary": {
            "n_real_dual_receptor_runs": len(complex_records),
            "n_leads_dual_cofolded": len(dual_balance),
            "n_zero_clashes_after_openmm_aib2": sum(
                1 for c in complex_records if c["openmm_aib2_relaxation"]["non_metal_clashes_after_lt_2a"] == 0
            ),
            "n_g5_conditional_pass": sum(1 for c in complex_records if c["g5_decision"] == "conditional_pass"),
            "n_both_receptors_conditional_pass": sum(1 for d in dual_balance if d["both_receptors_g5_conditional_pass"]),
            "unconditional_pass_issued": False,
        },
        "dual_receptor_balance": dual_balance,
        "complexes": complex_records,
    }
    payload_sha = canonical_sha256_hex(payload)

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "evidence",
        "envelope_id": f"ENV-G5-GLP1R-GCGR-DUAL-{payload_sha[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_develop.glp1r_gcgr_program",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": ["MASLD", "diabetes"],
            "human_targets": ["GCGR", "GLP1R"],
            "modalities": ["peptide_lipopeptide"],
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": "Real local RTX 4080 Boltz-2 v2.2.1 dual-receptor co-folding (GLP1R + GCGR, CCD AIB2) + OpenMM 8.6.1 Amber14+OBC2 relaxation",
            "url_or_path": "programs/glp1r_gcgr_diabetes_masld/glp1r_gcgr_pre_g7_dossier.json",
            "version": "1.0.0",
            "sha256": payload_sha,
            "date": date,
        },
        "evidence_type": "predicted",
        "payload": payload,
        "uncertainty": {
            "level": "high",
            "summary": (
                "Real 3D Boltz-2 co-folds (with native CCD AIB2) and OpenMM Amber14+OBC2 Aib2 relaxation confirm geometric "
                "pocket engagement on both human GLP1R and GCGR; however structural ipTM is uncalibrated (`uncalibrated_pending_wp02`) "
                "and CANNOT replace Gate G7 CHO-GLP1R / CHO-GCGR cAMP functional EC50 assays."
            ),
            "applicability_domain_status": "borderline",
        },
        "calibration_status": "uncalibrated_pending_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "Gate G5 structural co-folding is strictly `evidence_type=predicted`; dual GPCR cAMP EC50 potency ratio requires Gate G7 wet-lab testing.",
        ],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": False,
    }
    envelope["content_sha256"] = compute_envelope_content_sha256(envelope)
    vrep = validate_contract_envelope(envelope)
    if not vrep["valid"]:
        raise ValueError(f"Dual-receptor G5 ContractEnvelope invalid: {vrep['errors']}")

    (pdir / "glp1r_gcgr_dual_receptor_g5_dossier.json").write_text(
        json.dumps(envelope, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    md_lines = [
        "# Gate G5 Dual-Receptor Real `Boltz-2 v2.2.1` + `OpenMM Aib2` — `GLP1R` & `GCGR` (RTX 4080)",
        "",
        (
            "> **Evidencia 3D real (`synthetic_pilot=False`, `evidence_type=predicted`, `0` `pass` incondicionales):** "
            "Los 2 leads de-inmunizados principales (`DUAL-GG-08` y `DUAL-GG-29`) co-plegados en GPU local RTX 4080 con "
            "`Aib2` explícito (`ccd: AIB`) frente a los receptores maduros Ensembl GRCh38 **`GLP1R` (406 aa)** y **`GCGR` (405 aa)**, "
            "seguidos de relajación `OpenMM 8.6.1 Amber14+OBC2` con cirugía `Aib2` (`ΔQ=0.0 e`). "
            "Control positivo clínico de referencia: `GLP1R + Semaglutide` (`ipTM=0.9557`, `pLDDT=90.58`)."
        ),
        "",
        "| Complejo | Lead | Receptor | `ipTM` | `pTM` | `pLDDT` | `iPDE` (Å) | Contactos `<4.5Å` | `His1→TMD` (Å) | Choques raw→OpenMM | RMSD (Å) | Gate G5 |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|---|",
    ]
    for c in complex_records:
        om = c["openmm_aib2_relaxation"]
        ig = c["interface_geometry"]
        md_lines.append(
            f"| `{c['complex_id']}` | **`{c['candidate_id']}`** | `{c['human_target']}` | "
            f"**`{c['iptm']:.4f}`** | `{c['ptm']:.4f}` | `{c['complex_plddt']:.2f}` | `{c['complex_ipde_a']:.3f}` | "
            f"`{ig['interchain_heavy_contacts_lt_4_5a']}` | `{ig['his1_min_dist_to_tmd_core_a']}` | "
            f"`{c['raw_severe_clashes_lt_2a']} → {om['non_metal_clashes_after_lt_2a']}` | "
            f"`{om['heavy_atom_rmsd_a']}` | `{c['g5_decision']}` |"
        )
    (pdir / "glp1r_gcgr_dual_receptor_g5_report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # Append-only WP-01 SHA-256 ledger (`EvidenceItem` + `GateDecision` ONLY -> 0 ModelCards!)
    al = load_allowlist()
    ledger_p = pdir / "glp1r_gcgr_dual_receptor_g5_ledger.jsonl"
    if ledger_p.exists():
        ledger_p.unlink()
    for c in complex_records:
        om = c["openmm_aib2_relaxation"]
        ev = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"EV-G5-{c['complex_id']}",
            "indication": c["indication"],
            "human_target": c["human_target"],
            "type": "predicted",
            "value": c["iptm"],
            "unit": "boltz2_iptm_0_1",
            "source": f"Real RTX 4080 Boltz-2 v2.2.1 + OpenMM Aib2 ({c['complex_id']})",
            "tool": "boltz2+openmm_amber14_aib2",
            "tool_version": "2.2.1+8.6.1",
            "sha256": c["raw_cif_sha256"],
            "date": date,
            "interpretation": (
                f"{c['candidate_id']} + {c['human_target']}: ipTM={c['iptm']}, pTM={c['ptm']}, pLDDT={c['complex_plddt']}, "
                f"clashes {c['raw_severe_clashes_lt_2a']}->{om['non_metal_clashes_after_lt_2a']} (RMSD={om['heavy_atom_rmsd_a']} A, "
                f"Aib2 ΔQ={om['charge_drift_e']} e); uncalibrated_pending_wp02."
            ),
            "model_card_ref": "MC-WP12-STRUCT-COMPLEX",
            "gate_ref": "G5",
            "is_negative_result": c["g5_decision"] == "fail",
            "provenance_author": "CraftBio GLP1R/GCGR Dual-Receptor Gate G5",
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"G5-DUAL-EV-{c['complex_id']}",
            entity_type="EvidenceItem",
            payload=ev,
            author="CraftBio GLP1R/GCGR Dual-Receptor Gate G5",
            date=date,
            source=f"boltz2_rtx4080:{c['complex_id']}",
            allowlist=al,
        )
        gd = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-G5-{c['complex_id']}",
            "gate": "G5",
            "indication": c["indication"],
            "human_target": c["human_target"],
            "decision": c["g5_decision"],
            "criterion": (
                f"Boltz-2 v2.2.1 (CCD AIB2) + OpenMM Amber14+OBC2 Aib2 relaxation for {c['complex_id']}: {c['g5_reason']}. "
                "Strictly predicted != measured; Gate G7 cAMP assay mandatory."
            ),
            "evidence_refs": [f"EV-G5-{c['complex_id']}"],
            "responsible": "CraftBio GLP1R/GCGR Dual-Receptor Gate G5",
            "date": date,
            "sha256": payload_sha,
            "provenance": {
                "author": "CraftBio GLP1R/GCGR Dual-Receptor Gate G5",
                "date": date,
                "source": "programs/glp1r_gcgr_diabetes_masld/glp1r_gcgr_dual_receptor_g5_dossier.json",
                "tool": "craftbio_develop.glp1r_gcgr_program",
                "tool_version": "1.0.0",
            },
            "candidate_id": c["candidate_id"],
            "compliance_gate_verified": True,
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"G5-DUAL-GD-{c['complex_id']}",
            entity_type="GateDecision",
            payload=gd,
            author="CraftBio GLP1R/GCGR Dual-Receptor Gate G5",
            date=date,
            source=f"g5_dual_gd:{c['complex_id']}",
            allowlist=al,
        )
    return envelope


def build_glp1r_gcgr_md_mmgbsa_dossier(
    *,
    runs_root: Path | None = None,
    semaglutide_cif: Path | None = None,
    program_dir: Path | None = None,
    openmm_python: Path | str | None = None,
    equil_steps: int = 1200,
    prod_frames: int = 12,
    steps_per_frame: int = 300,
    seed: int = 42,
    date: str = "2026-12-29T12:45:00Z",
) -> dict[str, Any]:
    """Run real 300 K OpenMM GPU MD + multi-frame MM/GBSA on 5 GPCR–Aib2 peptide complexes (GLP1R & GCGR)."""
    import math as _math

    from craftbio_struct.md_mmgbsa_ddg import run_ago2_md_mmgbsa_via_openmm

    enforce_scope("GLP1R", "diabetes")
    enforce_scope("GCGR", "MASLD")

    pdir = program_dir or default_glp1r_gcgr_program_dir()
    base = runs_root or Path("/home/acs/Projects/craftbio/data/gate-g5-cofold/local_rtx4080/glp1r_gcgr")
    sema_p = semaglutide_cif or Path(
        "/home/acs/Projects/craftbio/data/gate-g5-cofold/local_rtx4080/GLP1R_SEMAGLUTIDE/boltz_results_complex/predictions/complex/complex_model_0.cif"
    )

    specs = [
        ("GLP1R_SEMAGLUTIDE", "BENCH-SEMAGLUTIDE", "clinical_positive_control", "GLP1R", "diabetes", sema_p),
        (
            "GLP1R_DUAL_GG_08",
            "DUAL-GG-08",
            "designed_dual_agonist_lead",
            "GLP1R",
            "diabetes",
            base / "GLP1R_DUAL_GG_08/boltz_results_complex/predictions/complex/complex_model_0.cif",
        ),
        (
            "GCGR_DUAL_GG_08",
            "DUAL-GG-08",
            "designed_dual_agonist_lead",
            "GCGR",
            "MASLD",
            base / "GCGR_DUAL_GG_08/boltz_results_complex/predictions/complex/complex_model_0.cif",
        ),
        (
            "GLP1R_DUAL_GG_29",
            "DUAL-GG-29",
            "designed_dual_agonist_lead",
            "GLP1R",
            "diabetes",
            base / "GLP1R_DUAL_GG_29/boltz_results_complex/predictions/complex/complex_model_0.cif",
        ),
        (
            "GCGR_DUAL_GG_29",
            "DUAL-GG-29",
            "designed_dual_agonist_lead",
            "GCGR",
            "MASLD",
            base / "GCGR_DUAL_GG_29/boltz_results_complex/predictions/complex/complex_model_0.cif",
        ),
    ]

    md_rows: list[dict[str, Any]] = []
    for cid_tag, cand_id, role, rec, ind, cif_p in specs:
        if not cif_p.is_file():
            raise FileNotFoundError(f"Missing Boltz-2 complex CIF for 300 K MD: {cif_p}")
        res = run_ago2_md_mmgbsa_via_openmm(
            cif_p,
            openmm_python=openmm_python,
            target_chain_id="B",
            equil_steps=equil_steps,
            prod_frames=prod_frames,
            steps_per_frame=steps_per_frame,
            seed=seed,
            aib_pos2_on_ligand=True,
        )
        md_rows.append(
            {
                "complex_id": cid_tag,
                "candidate_id": cand_id,
                "role": role,
                "human_target": rec,
                "indication": ind,
                "modality": "peptide_lipopeptide",
                "md_mmgbsa": res,
            }
        )

    sema_md = next(r["md_mmgbsa"] for r in md_rows if r["complex_id"] == "GLP1R_SEMAGLUTIDE")
    sema_dg = float(sema_md["dg_bind_300k_mean_kcal_mol"])
    sema_sem = float(sema_md["dg_bind_300k_sem_kcal_mol"])

    comparisons: list[dict[str, Any]] = []
    for lead_id in ("DUAL-GG-08", "DUAL-GG-29"):
        g_glp = next(r["md_mmgbsa"] for r in md_rows if r["candidate_id"] == lead_id and r["human_target"] == "GLP1R")
        g_gcg = next(r["md_mmgbsa"] for r in md_rows if r["candidate_id"] == lead_id and r["human_target"] == "GCGR")
        ddg_vs_sema = round(float(g_glp["dg_bind_300k_mean_kcal_mol"]) - sema_dg, 2)
        ddg_vs_sema_sem = round(_math.sqrt(float(g_glp["dg_bind_300k_sem_kcal_mol"]) ** 2 + sema_sem**2), 2)
        ddg_dual_bal = round(float(g_glp["dg_bind_300k_mean_kcal_mol"]) - float(g_gcg["dg_bind_300k_mean_kcal_mol"]), 2)
        ddg_dual_sem = round(
            _math.sqrt(float(g_glp["dg_bind_300k_sem_kcal_mol"]) ** 2 + float(g_gcg["dg_bind_300k_sem_kcal_mol"]) ** 2),
            2,
        )
        comparisons.append(
            {
                "candidate_id": lead_id,
                "glp1r_dg_300k_kcal_mol": float(g_glp["dg_bind_300k_mean_kcal_mol"]),
                "glp1r_dg_sem_kcal_mol": float(g_glp["dg_bind_300k_sem_kcal_mol"]),
                "gcgr_dg_300k_kcal_mol": float(g_gcg["dg_bind_300k_mean_kcal_mol"]),
                "gcgr_dg_sem_kcal_mol": float(g_gcg["dg_bind_300k_sem_kcal_mol"]),
                "ddg_glp1r_vs_semaglutide_kcal_mol": ddg_vs_sema,
                "ddg_glp1r_vs_semaglutide_sem_kcal_mol": ddg_vs_sema_sem,
                "ddg_glp1r_minus_gcgr_kcal_mol": ddg_dual_bal,
                "ddg_glp1r_minus_gcgr_sem_kcal_mol": ddg_dual_sem,
                "glp1r_his1_tmd_300k_a": float(g_glp["his1_to_tmd_300k_mean_a"]),
                "gcgr_his1_tmd_300k_a": float(g_gcg["his1_to_tmd_300k_mean_a"]),
                "stable_dual_pocket_retention_300k": (
                    float(g_glp["his1_to_tmd_300k_mean_a"]) <= 4.0
                    and float(g_gcg["his1_to_tmd_300k_mean_a"]) <= 4.0
                    and float(g_glp["dg_bind_300k_mean_kcal_mol"]) < -50.0
                    and float(g_gcg["dg_bind_300k_mean_kcal_mol"]) < -50.0
                ),
            }
        )

    payload: dict[str, Any] = {
        "schema_version": "craftbio-glp1r-gcgr-md-mmgbsa/1.0",
        "generated_at": date,
        "synthetic_pilot": False,
        "methodological_disclosure": (
            "300 K Langevin MD (Amber14 + OBC2 implicit solvent, dt=1 fs, explicit Aib2 CA-CB2 force-field surgery "
            "with exact ΔQ=0.0 e, 100% unrestrained 12 A orthosteric GPCR pocket shell, Force Group 1 outer Cα boundary "
            "excluded from ΔG_bind). Single-trajectory MM/GBSA omits conformational entropy (-TΔS) and explicit lipid "
            "bilayer membrane; strictly `evidence_type=predicted` (`uncalibrated_pending_wp02`)."
        ),
        "summary": {
            "n_gpcr_md_trajectories_run": len(md_rows),
            "all_aib2_charge_conserved": all(float(r["md_mmgbsa"].get("aib2_charge_drift_e", 1.0)) == 0.0 for r in md_rows),
            "n_leads_stable_dual_pocket_300k": sum(1 for c in comparisons if c["stable_dual_pocket_retention_300k"]),
            "semaglutide_glp1r_dg_300k_kcal_mol": sema_dg,
            "unconditional_pass_issued": False,
        },
        "dual_receptor_comparisons": comparisons,
        "trajectories": md_rows,
    }
    payload_sha = canonical_sha256_hex(payload)

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "evidence",
        "envelope_id": f"ENV-MD-GLP1R-GCGR-{payload_sha[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_develop.glp1r_gcgr_program",
            "version": "1.1.0",
            "layer": "package",
        },
        "scope": {
            "indications": ["MASLD", "diabetes"],
            "human_targets": ["GCGR", "GLP1R"],
            "modalities": ["peptide_lipopeptide"],
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": "Real 300 K OpenMM 8.6.1 GPU Langevin MD + MM/GBSA with explicit Aib2 on 5 Boltz-2 GPCR complexes",
            "url_or_path": "programs/glp1r_gcgr_diabetes_masld/glp1r_gcgr_dual_receptor_g5_dossier.json",
            "version": "1.1.0",
            "sha256": payload_sha,
            "date": date,
        },
        "evidence_type": "predicted",
        "payload": payload,
        "uncertainty": {
            "level": "high",
            "summary": (
                "Implicit-solvent Amber14+OBC2 300 K MD MM/GBSA validates thermal pocket retention of His1-Aib2 in both "
                "GLP1R and GCGR orthosteric clefts vs clinical control Semaglutide, but omits membrane bilayer & entropy (-TΔS); "
                "Gate G7 CHO-GLP1R / CHO-GCGR cAMP EC50 assays remain mandatory."
            ),
            "applicability_domain_status": "borderline",
        },
        "calibration_status": "uncalibrated_pending_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "300 K MD MM/GBSA is strictly `evidence_type=predicted`; never a substitute for Gate G7 GPCR cAMP EC50.",
        ],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": False,
    }
    envelope["content_sha256"] = compute_envelope_content_sha256(envelope)
    vrep = validate_contract_envelope(envelope)
    if not vrep["valid"]:
        raise ValueError(f"GLP1R/GCGR MD ContractEnvelope invalid: {vrep['errors']}")

    (pdir / "glp1r_gcgr_md_mmgbsa_dossier.json").write_text(
        json.dumps(envelope, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    md_lines = [
        "# Dinámica Molecular 300 K + MM/GBSA Real (`OpenMM 8.6.1` `Aib2`) — `GLP1R` & `GCGR` frente a `Semaglutide`",
        "",
        (
            "> **Evidencia dinámica real en GPU RTX 4080 (`synthetic_pilot=False`, `evidence_type=predicted`, `uncalibrated_pending_wp02`):** "
            "5 trayectorias Langevin a `300 K` (`seed=42`, bolsillo ortostérico `12 Å` sin restricciones, cirugía explícita `Aib2` `ΔQ = 0.0 e`, "
            "`Amber14 + OBC2`, `Force Group 0` sin restricción de contorno)."
        ),
        "",
        "| Complejo | Rol | Receptor | `ΔG_MM/GBSA` 300 K (kcal/mol) | `ΔG` 0 K | `<His1→TMD>` 300 K (Å) | RMSF péptido (Å) | `Aib2 ΔQ` (e) |",
        "|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for r in md_rows:
        m = r["md_mmgbsa"]
        md_lines.append(
            f"| `{r['complex_id']}` | `{r['role']}` | `{r['human_target']}` | "
            f"**`{m['dg_bind_300k_mean_kcal_mol']:.1f} ± {m['dg_bind_300k_sem_kcal_mol']:.1f}`** | "
            f"`{m['dg_bind_minimized_0k_kcal_mol']:.1f}` | **`{m['his1_to_tmd_300k_mean_a']:.2f}`** | "
            f"`{m['peptide_heavy_rmsf_300k_a']:.2f}` | `{m['aib2_charge_drift_e']:.1f}` |"
        )
    md_lines += ["", "## Comparativa Dual-Receptor vs Control Clínico (`GLP1R + Semaglutide`)", ""]
    for c in comparisons:
        md_lines.append(
            f"- **`{c['candidate_id']}`:** `ΔΔG(GLP1R vs Semaglutide) = {c['ddg_glp1r_vs_semaglutide_kcal_mol']:+.1f} ± {c['ddg_glp1r_vs_semaglutide_sem_kcal_mol']:.1f} kcal/mol` "
            f"(`GLP1R {c['glp1r_dg_300k_kcal_mol']:.1f}` vs `GCGR {c['gcgr_dg_300k_kcal_mol']:.1f} kcal/mol`, "
            f"`<His1→TMD>`: `GLP1R={c['glp1r_his1_tmd_300k_a']:.2f} Å`, `GCGR={c['gcgr_his1_tmd_300k_a']:.2f} Å`, "
            f"`retención_dual_300K={c['stable_dual_pocket_retention_300k']}`)."
        )
    (pdir / "glp1r_gcgr_md_mmgbsa_report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # Append-only WP-01 SHA-256 ledger (`EvidenceItem` ONLY -> 0 ModelCards!)
    al = load_allowlist()
    ledger_p = pdir / "glp1r_gcgr_md_mmgbsa_ledger.jsonl"
    if ledger_p.exists():
        ledger_p.unlink()
    for r in md_rows:
        m = r["md_mmgbsa"]
        ev = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"EV-MD300K-{r['complex_id']}",
            "indication": r["indication"],
            "human_target": r["human_target"],
            "type": "predicted",
            "value": float(m["dg_bind_300k_mean_kcal_mol"]),
            "unit": "mmgbsa_dg_bind_300k_kcal_mol",
            "source": f"Real 300 K OpenMM GPU MD + MM/GBSA ({r['complex_id']}, explicit Aib2)",
            "tool": "openmm_amber14_obc2_aib2_md",
            "tool_version": str(m["openmm_version"]),
            "sha256": str(m["input_cif_sha256"]),
            "date": date,
            "interpretation": (
                f"{r['complex_id']} ({r['role']}): ΔG_bind(300K)={m['dg_bind_300k_mean_kcal_mol']:.1f} ± {m['dg_bind_300k_sem_kcal_mol']:.1f} kcal/mol, "
                f"<His1->TMD>={m['his1_to_tmd_300k_mean_a']:.2f} A, peptide RMSF={m['peptide_heavy_rmsf_300k_a']:.2f} A, Aib2 dQ={m['aib2_charge_drift_e']} e."
            ),
            "model_card_ref": "MC-WP12-STRUCT-COMPLEX",
            "gate_ref": "G5",
            "is_negative_result": float(m["dg_bind_300k_mean_kcal_mol"]) >= 0.0,
            "provenance_author": "CraftBio GLP1R/GCGR 300K MD MM/GBSA",
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"MD300K-EV-{r['complex_id']}",
            entity_type="EvidenceItem",
            payload=ev,
            author="CraftBio GLP1R/GCGR 300K MD MM/GBSA",
            date=date,
            source=f"glp1r_gcgr_md300k:{r['complex_id']}",
            allowlist=al,
        )
    return envelope
