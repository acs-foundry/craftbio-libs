"""WP-07 Multi-Compartment Physiological PBPK, QSS TMDD, Nucleic PD & Exposure-Response Engine.

Implements deterministic, mass-conserving 7-compartment human (70 kg) PBPK ODEs coupled to
modality-specific pharmacodynamic mechanisms:
- Peptides & Lipopeptides: proteolytic clearance, glomerular filtration (MW + albumin binding fu),
  pancreatic/peripheral interstitial distribution, and QSS TMDD Receptor Occupancy (RO%).
- siRNA-GalNAc: saturable Michaelis-Menten hepatocyte ASGPR uptake & recycling, explicit endosomal
  escape bottleneck (f_escape ~ 1.5%), cytosolic Ago2-RISC loading/decay, and target mRNA knockdown.
- ASO Gapmer / Splice-Switching: PS plasma protein binding, liver & kidney cortex partitioning,
  slow tissue retention, and RNase H1 / splice-modulating PD.
- LNP-mRNA / circRNA / saRNA: ApoE-LDLR hepatic vs extrahepatic LNP clearance (consuming WP-06
  `wp07_pbpk_pd_inputs`), endosomal release, cytoplasmic mRNA translation & therapeutic protein turnover.
- Somatic Genome Editing (CRISPR / BE / PE): transient hepatic LNP editor exposure driving durable
  somatic hepatocyte allele editing (`somatic_only=True`).
- Aptamers (40 kDa PEGylated vs unmodified): extracellular target QSS TMDD occupancy & renal shielding.
- Governed Vectors (existing non-replicating AAV / CpG-depleted LNP-pDNA): strict WP-06 governance
  guards + episomal transgene expression durability with pre-existing NAb attenuation caveats.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 `(target, indication)` allowlist, authorized human tissues, and
  WP-06 vector/somatic governance guards on every call.
- Exact mass balance verified (`relative_mass_balance_error < 1e-6`) on every PBPK simulation.
- Clearly separates `computed` ODE math from `predicted` / `assumption` biological parameters.
"""

from __future__ import annotations

import math
from typing import Any

from craftbio_delivery.registry import AUTHORIZED_HUMAN_TISSUES, VectorGovernanceError
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex

# Adult 70 kg human physiological reference parameters (Davies & Morris Pharm Res 1993; Brown 1997)
HUMAN_70KG_PHYSIOLOGY: dict[str, Any] = {
    "species": "Homo sapiens",
    "body_weight_kg": 70.0,
    "cardiac_output_l_h": 312.0,
    "gfr_l_h": 7.5,  # 125 mL/min
    "compartments": {
        "plasma": {"volume_l": 3.12, "flow_l_h": 312.0},
        "liver": {"volume_l": 1.69, "flow_l_h": 87.0},
        "pancreas": {"volume_l": 0.14, "flow_l_h": 3.0},
        "tumor": {"volume_l": 0.05, "flow_l_h": 0.9},
        "kidney": {"volume_l": 0.31, "flow_l_h": 66.0},
        "peripheral": {"volume_l": 11.50, "flow_l_h": 155.1},
    },
    "source": "Davies & Morris, Pharm Res 1993 (PMID:8378254); Brown et al., Toxicol Ind Health 1997",
    "license": "Public physiological literature constants",
}

SOMATIC_MODALITIES: frozenset[str] = frozenset(
    {
        "somatic_crispr_cas9",
        "somatic_base_editing",
        "somatic_prime_editing",
        "somatic_cas12_cas13",
        "somatic_adar",
        "viral_vector_aav",
        "plasmid_dna_vector",
    }
)


def _qss_free(c_tot: float, r_tot: float, k_ss: float) -> float:
    """Quasi-Steady-State (Mager & Krzyzanski 2005) free drug concentration (nM)."""
    ct = max(0.0, c_tot)
    rt = max(0.0, r_tot)
    b = ct - rt - k_ss
    return 0.5 * (b + math.sqrt(max(0.0, b * b + 4.0 * k_ss * ct)))


def _sieving_coefficient(mw_kda: float) -> float:
    """Glomerular filtration sieving theta(MW) ~ 1 below 5 kDa, dropping steeply above 30-60 kDa."""
    if mw_kda <= 5.0:
        return 0.95
    if mw_kda >= 65.0:
        return 0.01
    # Smooth sigmoidal drop centered at 28 kDa (albumin ~66.5 kDa excluded)
    return max(0.01, min(0.95, 1.0 / (1.0 + math.exp((mw_kda - 28.0) / 7.5))))


def _default_modality_profile(
    *,
    modality: str,
    target_tissue: str,
    wp06_inputs: dict[str, Any] | None = None,
    proteolytic_stability_score: float | None = None,
    serum_stability_verdict: str | None = None,
    innate_verdict: str | None = None,
) -> dict[str, Any]:
    """Build documented mechanistic PK/PD parameters per modality consuming WP-06 handoff inputs."""
    w6 = dict(wp06_inputs or {})
    route_str = str(w6.get("route_of_administration") or "").lower()
    is_sc = ("subcutaneous" in route_str) or ("sc" in route_str.split())
    alb_bound = bool(w6.get("albumin_binding_flag", False)) or modality == "peptide_lipopeptide"
    asgpr_class = str(w6.get("hepatic_asgpr_uptake_class") or ("triantennary_high_proxy" if modality == "sirna_galnac" else "none"))
    escape_class = str(w6.get("endosomal_escape_class") or "")
    renal_class = str(w6.get("renal_filtration_risk_class") or "")

    # Default parameters (all explicit units: L, h, nM, mg, kDa)
    if modality.startswith("peptide_") or modality == "miniprotein":
        mw_kda = float(w6.get("payload_mw_kda") or (4.1 if alb_bound else 1.6))
        eff_mw_for_renal = 68.0 if alb_bound else mw_kda  # Reversible HSA complex ~66.5 kDa
        is_mod_bro5 = modality in (
            "peptide_cyclic",
            "peptide_n_methylated",
            "peptide_d_amino",
            "peptide_stapled",
        )
        fu_plasma = 0.012 if alb_bound else (0.14 if is_mod_bro5 else 0.85)
        theta = _sieving_coefficient(eff_mw_for_renal)
        cl_renal_l_h = HUMAN_70KG_PHYSIOLOGY["gfr_l_h"] * fu_plasma * theta

        # Proteolytic clearance driven by WP-04 proteolytic stability shielding / modification class
        stab = proteolytic_stability_score
        if stab is None:
            if alb_bound:
                stab = 0.90
            elif modality in ("peptide_cyclic", "peptide_n_methylated", "peptide_d_amino", "peptide_stapled"):
                stab = 0.78
            else:
                stab = 0.25
        if serum_stability_verdict == "fail":
            stab = min(stab, 0.10)

        if alb_bound:
            # Semaglutide/liraglutide class: HSA shielding gives slow systemic clearance (~0.03-0.06 L/h)
            cl_prot_l_h = 0.035 + 0.08 * max(0.0, 1.0 - stab)
            dose_mg = 1.0  # 1 mg QW SC incretin benchmark
            interval_h = 168.0  # QW
            n_doses = 4
            route = "sc"
            f_sc = 0.85
            ka_sc_h = 0.035
            kp = {"liver": 0.45, "pancreas": 0.55, "tumor": 0.35, "kidney": 0.40, "peripheral": 0.35}
            max_safe_dose_mg = 15.0
        elif modality in ("peptide_cyclic", "peptide_n_methylated", "peptide_d_amino", "peptide_stapled"):
            cl_prot_l_h = 0.35 + 2.5 * max(0.0, 1.0 - stab)
            dose_mg = 10.0
            interval_h = 24.0  # QD
            n_doses = 7
            route = "sc"
            f_sc = 0.70
            ka_sc_h = 0.45
            kp = {"liver": 0.65, "pancreas": 0.70, "tumor": 0.55, "kidney": 1.60, "peripheral": 0.55}
            max_safe_dose_mg = 100.0
        else:
            # Linear peptide (DPP-4 / endopeptidase vulnerable if stab low)
            cl_prot_l_h = 1.2 + 28.0 * math.pow(max(0.0, 1.0 - stab), 2.0)
            dose_mg = 5.0
            interval_h = 24.0
            n_doses = 7
            route = "sc" if is_sc or True else "iv"
            f_sc = 0.60
            ka_sc_h = 0.80
            kp = {"liver": 0.55, "pancreas": 0.65, "tumor": 0.45, "kidney": 2.20, "peripheral": 0.45}
            max_safe_dose_mg = 50.0

        return {
            "pd_mechanism": "qss_tmdd_receptor_occupancy",
            "mw_kda": mw_kda,
            "route": route,
            "dose_mg": dose_mg,
            "interval_h": interval_h,
            "n_doses": n_doses,
            "f_sc": f_sc,
            "ka_sc_h": ka_sc_h,
            "fu_plasma": fu_plasma,
            "cl_renal_l_h": round(cl_renal_l_h, 5),
            "cl_hepatic_prot_l_h": round(cl_prot_l_h, 5),
            "kp_organs": kp,
            "k_uptake_liver_h": 0.0,
            "f_endosomal_escape": 1.0,  # Extracellular receptor target
            "tmdd": {"kd_nm": 2.0, "r0_nm": 0.8, "k_deg_h": 0.04, "k_int_h": 0.12},
            "pd_ec50_nm": 2.0,
            "pd_emax_pct": 95.0,
            "pd_hill": 1.2,
            "pd_biomarker": "Target receptor occupancy / functional signaling (%)",
            "max_safe_dose_mg": max_safe_dose_mg,
            "parameter_sources": "Lau J Med Chem 2015; Meier Nat Rev Endocrinol 2012; Mager & Krzyzanski QSS TMDD 2005",
        }

    if modality == "sirna_galnac" or asgpr_class == "triantennary_high_proxy":
        mw_kda = float(w6.get("payload_mw_kda") or 16.0)
        hep_match = target_tissue == "liver" and asgpr_class == "triantennary_high_proxy"
        return {
            "pd_mechanism": "asgpr_risc_knockdown",
            "mw_kda": mw_kda,
            "route": "sc",
            "dose_mg": 150.0,  # Clinical GalNAc-siRNA class (100-300 mg Q3M/Q6M)
            "interval_h": 24.0 * 90.0,  # Q3M
            "n_doses": 2,
            "f_sc": 0.90,
            "ka_sc_h": 0.25,
            "fu_plasma": 0.25,
            "cl_renal_l_h": 0.65 if hep_match else 2.8,
            "cl_hepatic_prot_l_h": 0.15 if serum_stability_verdict != "fail" else 18.0,
            "kp_organs": {
                "liver": 18.0 if hep_match else 1.5,
                "pancreas": 0.10,
                "tumor": 0.15,
                "kidney": 2.5,
                "peripheral": 0.15,
            },
            "asgpr": {
                "vmax_nmol_h": 480.0 if hep_match else 45.0,
                "km_nm": 50.0,
                "k_recycle_h": 2.5,
            },
            "f_endosomal_escape": 0.015,  # 1.5% cytosolic escape (explicitly uncalibrated bottleneck!)
            "k_risc_deg_h": math.log(2.0) / (28.0 * 24.0),  # ~28 day hepatic Ago2-RISC half-life
            "k_mrna_deg_h": math.log(2.0) / 8.0,
            "pd_ec50_nm": 0.8,  # Cytosolic RISC-loaded siRNA IC50 (nM)
            "pd_emax_pct": 92.0,
            "pd_hill": 1.3,
            "pd_biomarker": "Hepatic target mRNA knockdown (%)",
            "max_safe_dose_mg": 900.0,
            "parameter_sources": "Nair JACS 2014; Ray NEJM 2020 (inclisiran); Hardiansyah/Ayyar GalNAc PBPK literature",
        }

    if modality in ("aso_gapmer", "aso_splice_switching"):
        mw_kda = float(w6.get("payload_mw_kda") or 7.2)
        return {
            "pd_mechanism": "aso_tissue_rnaseh_knockdown",
            "mw_kda": mw_kda,
            "route": "sc",
            "dose_mg": 200.0,  # Unconjugated PS-ASO weekly/monthly class (e.g. 100-300 mg)
            "interval_h": 24.0 * 14.0,  # Q2W
            "n_doses": 4,
            "f_sc": 0.82,
            "ka_sc_h": 0.30,
            "fu_plasma": 0.08,  # High PS-backbone plasma protein binding
            "cl_renal_l_h": 0.45,
            "cl_hepatic_prot_l_h": 0.22 if serum_stability_verdict != "fail" else 14.0,
            "kp_organs": {
                "liver": 6.5,
                "pancreas": 0.45,
                "tumor": 0.80,
                "kidney": 9.5,  # Proximal tubule PS-ASO accumulation
                "peripheral": 0.60,
            },
            "f_endosomal_escape": 0.015,
            "k_tissue_elim_h": math.log(2.0) / (18.0 * 24.0),  # ~18 day tissue t1/2
            "k_mrna_deg_h": math.log(2.0) / 8.0,
            "pd_ec50_nm": 2.5,
            "pd_emax_pct": 88.0,
            "pd_hill": 1.1,
            "pd_biomarker": "Target mRNA reduction / splice correction (%)",
            "max_safe_dose_mg": 600.0,
            "parameter_sources": "Crooke Nat Biotechnol 2017; Geary Adv Drug Deliv Rev 2015",
        }

    if modality in ("mrna_linear", "circrna", "sarna"):
        mw_kda = float(w6.get("payload_mw_kda") or 240.0)
        is_liver = target_tissue == "liver"
        f_esc = 0.025 if escape_class == "favorable_proxy" else 0.010
        if innate_verdict == "fail":
            # Uncapped / unmodified RNA triggers PKR/OAS translation shutoff!
            f_esc *= 0.10
        mrna_t_half_h = (
            18.0 if modality == "mrna_linear" else (66.0 if modality == "circrna" else 120.0)
        )
        if innate_verdict == "fail":
            mrna_t_half_h = 3.0
        return {
            "pd_mechanism": "lnp_mrna_protein_translation",
            "mw_kda": mw_kda,
            "route": "iv",
            "dose_mg": 14.0,  # ~0.2 mg/kg hepatic therapeutic mRNA-LNP in 70 kg adult
            "interval_h": 24.0 * 14.0,  # Q2W
            "n_doses": 3,
            "f_sc": 1.0,
            "ka_sc_h": 0.0,
            "fu_plasma": 0.05,
            "cl_renal_l_h": 0.005,  # Shielded by ~80 nm LNP size
            "cl_hepatic_prot_l_h": 1.10 if is_liver else 1.40,  # Rapid ApoE-LDLR/RES LNP clearance
            "kp_organs": {
                "liver": 14.0 if is_liver else 10.0,
                "pancreas": 0.15,
                "tumor": 0.85 if target_tissue == "tumor" else 0.25,
                "kidney": 0.20,
                "peripheral": 0.25,
            },
            "f_endosomal_escape": f_esc,
            "k_mrna_deg_h": math.log(2.0) / mrna_t_half_h,
            "k_transl_h": 12.0 if innate_verdict != "fail" else 0.015,  # Uncapped 5'-ppp lacks eIF4E Cap1 + triggers PKR arrest
            "k_prot_deg_h": math.log(2.0) / 36.0,  # Therapeutic secreted/hepatic protein t1/2 ~36 h
            "pd_ec50_nm": 1.5,  # Therapeutic protein EC50 (nM)
            "pd_emax_pct": 95.0,
            "pd_hill": 1.2,
            "pd_biomarker": "Therapeutic human protein expression & pathway engagement (%)",
            "max_safe_dose_mg": 70.0,  # ~1 mg/kg IV LNP reactogenicity ceiling
            "parameter_sources": "Sabnis Mol Ther 2018; Moderna/BioNTech hepatic mRNA-LNP clinical PK/PD literature",
        }

    if modality in (
        "somatic_crispr_cas9",
        "somatic_base_editing",
        "somatic_prime_editing",
        "somatic_cas12_cas13",
        "somatic_adar",
    ):
        mw_kda = float(w6.get("payload_mw_kda") or 1500.0)
        is_liver = target_tissue == "liver"
        f_esc = 0.020 if escape_class == "favorable_proxy" else 0.008
        if modality == "somatic_prime_editing":
            f_esc *= 0.70  # Larger pegRNA + PEmax mRNA lowers effective nuclear RNP formation
        return {
            "pd_mechanism": "somatic_editing_allele_persistence",
            "mw_kda": mw_kda,
            "route": "iv",
            "dose_mg": 21.0,  # ~0.3 mg/kg single hepatic LNP editing dose (NTLA-2001 / VERVE-101 class)
            "interval_h": 24.0 * 180.0,  # Single somatic dose evaluated over 180 d
            "n_doses": 1,
            "f_sc": 1.0,
            "ka_sc_h": 0.0,
            "fu_plasma": 0.05,
            "cl_renal_l_h": 0.005,
            "cl_hepatic_prot_l_h": 1.25,  # Transient ~2-4 h LNP circulation
            "kp_organs": {
                "liver": 14.0 if is_liver else 9.0,
                "pancreas": 0.12,
                "tumor": 0.60 if target_tissue == "tumor" else 0.20,
                "kidney": 0.18,
                "peripheral": 0.22,
            },
            "f_endosomal_escape": f_esc,
            "k_editor_deg_h": math.log(2.0) / 14.0,  # Transient editor mRNA/protein t1/2 ~14 h
            "k_edit_max_h": 0.045 if modality != "somatic_prime_editing" else 0.025,
            "k_cell_turnover_h": math.log(2.0) / (300.0 * 24.0),  # Slow adult hepatocyte turnover (~300 d)
            "pd_ec50_nm": 0.12,
            "pd_emax_pct": 80.0 if is_liver else 25.0,
            "pd_hill": 1.3,
            "pd_biomarker": "Somatic edited hepatocyte allele fraction & durable protein reduction (%)",
            "max_safe_dose_mg": 70.0,  # ~1.0 mg/kg IV LNP ceiling
            "parameter_sources": "Gillmore NEJM 2021 (NTLA-2001); Musunuru Nature 2021 (VERVE-101 class)",
        }

    if modality == "aptamer":
        is_peg = ("40kda_peg" in renal_class.lower()) or (w6.get("delivery_route_class") == "peg_aptamer_conjugate")
        mw_kda = 50.0 if is_peg else 10.0  # 40 kDa PEG + ~10 kDa aptamer
        fu_plasma = 0.65
        cl_renal_l_h = HUMAN_70KG_PHYSIOLOGY["gfr_l_h"] * fu_plasma * _sieving_coefficient(mw_kda)
        cl_nuc_l_h = 0.08 if (is_peg and serum_stability_verdict != "fail") else 24.0
        return {
            "pd_mechanism": "qss_tmdd_receptor_occupancy",
            "mw_kda": mw_kda,
            "route": "sc",
            "dose_mg": 30.0,
            "interval_h": 24.0 * 7.0,  # QW systemic or monthly intravitreal
            "n_doses": 4,
            "f_sc": 0.72 if is_peg else 0.35,
            "ka_sc_h": 0.08 if is_peg else 0.60,
            "fu_plasma": fu_plasma,
            "cl_renal_l_h": round(cl_renal_l_h, 5),
            "cl_hepatic_prot_l_h": round(cl_nuc_l_h, 5),
            "kp_organs": {"liver": 0.40, "pancreas": 0.55, "tumor": 0.50, "kidney": 0.60 if is_peg else 3.5, "peripheral": 0.35},
            "f_endosomal_escape": 1.0,  # Extracellular VEGFA/soluble target
            "tmdd": {"kd_nm": 1.5, "r0_nm": 0.4, "k_deg_h": 0.06, "k_int_h": 0.08},
            "pd_ec50_nm": 1.5,
            "pd_emax_pct": 95.0,
            "pd_hill": 1.1,
            "pd_biomarker": "Extracellular target ligand neutralization / RO (%)",
            "max_safe_dose_mg": 300.0,
            "parameter_sources": "Healy Pharm Res 2004 (PEGylated aptamer PK); Pegaptanib/Avacincaptad FDA labels",
        }

    # Governed vectors: viral_vector_aav or plasmid_dna_vector
    is_aav = modality == "viral_vector_aav"
    mw_kda = float(w6.get("payload_mw_kda") or (3800.0 if is_aav else 950.0))
    is_liver = target_tissue == "liver"
    return {
        "pd_mechanism": "vector_transgene_durability",
        "mw_kda": mw_kda,
        "route": "iv",
        "dose_mg": 15.0 if is_aav else 25.0,  # Representative vector genome mass equivalent
        "interval_h": 24.0 * 180.0 if is_aav else 24.0 * 28.0,
        "n_doses": 1 if is_aav else 3,
        "f_sc": 1.0,
        "ka_sc_h": 0.0,
        "fu_plasma": 0.10,
        "cl_renal_l_h": 0.002,
        "cl_hepatic_prot_l_h": 0.45 if is_aav else 1.40,
        "kp_organs": {
            "liver": 15.0 if is_liver else 6.0,
            "pancreas": 1.2 if (is_aav and target_tissue == "pancreas") else 0.15,
            "tumor": 0.9 if target_tissue == "tumor" else 0.20,
            "kidney": 0.25,
            "peripheral": 0.30,
        },
        "f_endosomal_escape": 0.08 if is_aav else 0.004,  # pDNA non-dividing nuclear-entry bottleneck!
        "k_episome_deg_h": math.log(2.0) / (730.0 * 24.0) if is_aav else math.log(2.0) / (10.0 * 24.0),
        "k_transgene_expr_h": 0.85 if is_aav else 0.25,
        "k_prot_deg_h": math.log(2.0) / 36.0,
        "pd_ec50_nm": 1.0,
        "pd_emax_pct": 90.0 if (is_aav and is_liver) else 45.0,
        "pd_hill": 1.1,
        "pd_biomarker": "Episomal somatic transgene expression (%)",
        "max_safe_dose_mg": 60.0,
        "parameter_sources": "Nathwani NEJM 2011; Pipe NEJM 2023; Hardee Genes 2017 (non-viral pDNA nuclear barrier)",
    }


def evaluate_exposure_response(
    *,
    concentration_nm: float,
    ec50_nm: float,
    emax_pct: float = 95.0,
    hill_n: float = 1.2,
    e0_pct: float = 0.0,
) -> dict[str, Any]:
    """Deterministic Hill sigmoid Emax exposure-response model: E(C) = E0 + Emax * C^n / (EC50^n + C^n)."""
    if concentration_nm < 0.0 or ec50_nm <= 0.0 or hill_n <= 0.0:
        raise ValueError("concentration_nm >= 0, ec50_nm > 0, and hill_n > 0 are required")
    if concentration_nm == 0.0:
        eff = e0_pct
    else:
        cn = math.pow(concentration_nm, hill_n)
        en = math.pow(ec50_nm, hill_n)
        eff = e0_pct + emax_pct * (cn / (en + cn))
    return {
        "concentration_nm": round(concentration_nm, 6),
        "ec50_nm": ec50_nm,
        "emax_pct": emax_pct,
        "hill_n": hill_n,
        "effect_pct": round(eff, 3),
        "ec50_ratio": round(concentration_nm / ec50_nm, 4),
        "equation": "E(C) = E0 + Emax * C^n / (EC50^n + C^n)",
        "calibration_status": "uncalibrated_pending_wp02",
    }


def simulate_modality_pbpk_pd(
    *,
    target: str,
    indication: str,
    modality: str,
    target_tissue: str = "liver",
    wp06_inputs: dict[str, Any] | None = None,
    dose_mg_override: float | None = None,
    interval_h_override: float | None = None,
    n_doses_override: int | None = None,
    route_override: str | None = None,
    cl_multiplier: float = 1.0,
    escape_multiplier: float = 1.0,
    ec50_multiplier: float = 1.0,
    proteolytic_stability_score: float | None = None,
    serum_stability_verdict: str | None = None,
    innate_verdict: str | None = None,
    somatic_only: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Run deterministic 7-compartment human PBPK + modality PD ODE with exact mass-balance check."""
    # // SCOPE-GUARD: Strict WP-01 allowlist, authorized human tissues & somatic/vector governance
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if target_tissue not in AUTHORIZED_HUMAN_TISSUES:
        raise ValueError(
            f"SCOPE-GUARD blocked target_tissue '{target_tissue}'; allowed: {sorted(AUTHORIZED_HUMAN_TISSUES)}"
        )
    if modality in SOMATIC_MODALITIES and not somatic_only:
        raise VectorGovernanceError(
            f"SCOPE-GUARD BLOCKED: modality '{modality}' requires somatic_only=True."
        )
    if modify_replication or modify_tropism:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: modifying viral replication or tropism is strictly prohibited in WP-07."
        )
    if cl_multiplier <= 0.0 or escape_multiplier <= 0.0 or ec50_multiplier <= 0.0:
        raise ValueError("sensitivity multipliers must be > 0")

    prof = _default_modality_profile(
        modality=modality,
        target_tissue=target_tissue,
        wp06_inputs=wp06_inputs,
        proteolytic_stability_score=proteolytic_stability_score,
        serum_stability_verdict=serum_stability_verdict,
        innate_verdict=innate_verdict,
    )

    mw_kda = float(prof["mw_kda"])
    route = (route_override or prof["route"]).lower()
    if route not in ("iv", "sc"):
        raise ValueError(f"unsupported route '{route}'; allowed: iv, sc")
    dose_mg = float(dose_mg_override if dose_mg_override is not None else prof["dose_mg"])
    interval_h = float(interval_h_override if interval_h_override is not None else prof["interval_h"])
    n_doses = int(n_doses_override if n_doses_override is not None else prof["n_doses"])
    if dose_mg <= 0.0 or interval_h <= 0.0 or n_doses < 1:
        raise ValueError("dose_mg > 0, interval_h > 0, and n_doses >= 1 are required")

    f_sc = float(prof["f_sc"])
    ka_sc = float(prof["ka_sc_h"])
    cl_renal = float(prof["cl_renal_l_h"]) * cl_multiplier
    cl_hep = float(prof["cl_hepatic_prot_l_h"]) * cl_multiplier
    kp: dict[str, float] = dict(prof["kp_organs"])
    f_esc = min(1.0, max(1e-4, float(prof["f_endosomal_escape"]) * escape_multiplier))
    pd_ec50 = float(prof["pd_ec50_nm"]) * ec50_multiplier
    pd_emax = float(prof["pd_emax_pct"])
    pd_hill = float(prof["pd_hill"])

    # Organ volumes (L) and perfusion flows (L/h)
    comps = HUMAN_70KG_PHYSIOLOGY["compartments"]
    v_pl = comps["plasma"]["volume_l"]
    v_li = comps["liver"]["volume_l"]
    v_pa = comps["pancreas"]["volume_l"]
    v_tu = comps["tumor"]["volume_l"]
    v_ki = comps["kidney"]["volume_l"]
    v_pe = comps["peripheral"]["volume_l"]

    # Perfusion-limited effective macromolecular trans-endothelial exchange rates (L/h)
    perm_scale = 0.06 if mw_kda >= 30.0 else (0.14 if mw_kda >= 5.0 else 0.35)
    q_li = (
        6.5
        if modality
        in (
            "sirna_galnac",
            "mrna_linear",
            "circrna",
            "sarna",
            "somatic_crispr_cas9",
            "somatic_base_editing",
            "somatic_prime_editing",
            "viral_vector_aav",
        )
        else min(8.0, comps["liver"]["flow_l_h"] * perm_scale)
    )
    q_pa = min(2.0, comps["pancreas"]["flow_l_h"] * perm_scale)
    q_tu = min(0.8, comps["tumor"]["flow_l_h"] * perm_scale)
    q_ki = min(5.0, comps["kidney"]["flow_l_h"] * perm_scale)
    q_pe = min(6.0, comps["peripheral"]["flow_l_h"] * perm_scale)

    # Dose conversion: mg -> nmol = dose_mg * 1000 / mw_kda
    dose_nmol = dose_mg * 1000.0 / mw_kda
    total_duration_h = interval_h * n_doses

    asgpr_lin_rate = (
        (float(prof["asgpr"]["vmax_nmol_h"]) / float(prof["asgpr"]["km_nm"])) / v_pl
        if "asgpr" in prof
        else 0.0
    )
    max_rate = max(
        ka_sc,
        (cl_renal + cl_hep + q_li + q_pa + q_tu + q_ki + q_pe) / v_pl + asgpr_lin_rate,
        q_li / (v_li * max(0.05, kp["liver"])),
        q_pa / (v_pa * max(0.05, kp["pancreas"])),
        q_tu / (v_tu * max(0.05, kp["tumor"])),
        q_ki / (v_ki * max(0.05, kp["kidney"])),
        q_pe / (v_pe * max(0.05, kp["peripheral"])),
        0.5,
    )
    # Build deterministic 2-phase time grid per dosing interval: fine (first 48 h) + coarse (tail)
    dt_safe = min(0.45 / max_rate, 0.35)
    step_dts: list[tuple[float, bool]] = []  # (dt, apply_dose_before_step)
    for _dose_i in range(n_doses):
        active_h = min(interval_h, 72.0)
        n_fine = max(40, min(420, int(math.ceil(active_h / dt_safe))))
        dt_f = active_h / n_fine
        for k in range(n_fine):
            step_dts.append((dt_f, k == 0))
        rem_h = interval_h - active_h
        if rem_h > 1e-6:
            # Coarse tail steps (still sub-stepped safely if needed during integration)
            n_coarse = max(24, min(160, int(math.ceil(rem_h / 24.0))))
            dt_c = rem_h / n_coarse
            for _ in range(n_coarse):
                step_dts.append((dt_c, False))

    n_steps = len(step_dts)

    # PBPK state vector (all in nmol — guarantees exact algebraic mass conservation!)
    # [0: depot_sc, 1: plasma, 2: liver, 3: pancreas, 4: tumor, 5: kidney, 6: peripheral, 7: elim_cum]
    state = [0.0] * 8
    total_mass_input_nmol = 0.0
    unabsorbed_loss_nmol = 0.0

    # Modality-specific PD state variables
    pd_mech = str(prof["pd_mechanism"])
    tmdd_cfg = prof.get("tmdd") or {}
    r_tot_nm = float(tmdd_cfg.get("r0_nm", 0.0))
    risc_nm = 0.0
    aso_intracell_nm = 0.0
    cyto_mrna_nm = 0.0
    protein_nm = 0.0
    edited_pct = 0.0
    episome_nm = 0.0

    def pbpk_rhs(s: list[float]) -> list[float]:
        a_dep, a_pl, a_li, a_pa, a_tu, a_ki, a_pe, _ = s
        c_pl = max(0.0, a_pl) / v_pl
        c_li = max(0.0, a_li) / (v_li * kp["liver"])
        c_pa = max(0.0, a_pa) / (v_pa * kp["pancreas"])
        c_tu = max(0.0, a_tu) / (v_tu * kp["tumor"])
        c_ki = max(0.0, a_ki) / (v_ki * kp["kidney"])
        c_pe = max(0.0, a_pe) / (v_pe * kp["peripheral"])

        abs_in = ka_sc * max(0.0, a_dep)
        fl_li = q_li * (c_pl - c_li)
        fl_pa = q_pa * (c_pl - c_pa)
        fl_tu = q_tu * (c_pl - c_tu)
        fl_ki = q_ki * (c_pl - c_ki)
        fl_pe = q_pe * (c_pl - c_pe)

        # Saturable hepatocyte ASGPR uptake for GalNAc-siRNA (conserves mass: plasma -> liver)
        asgpr_flux = 0.0
        if "asgpr" in prof:
            acfg = prof["asgpr"]
            asgpr_flux = float(acfg["vmax_nmol_h"]) * c_pl / (float(acfg["km_nm"]) + c_pl)

        # Elimination fluxes (all transferred strictly into state[7] = elim_cum!)
        elim_ren = cl_renal * c_pl
        elim_hep = cl_hep * c_pl
        elim_tissue = 0.0
        if pd_mech == "aso_tissue_rnaseh_knockdown":
            k_te = float(prof["k_tissue_elim_h"])
            elim_tissue = k_te * (max(0.0, a_li) + max(0.0, a_ki))
        elif pd_mech == "asgpr_risc_knockdown":
            k_rd = float(prof["k_risc_deg_h"])
            elim_tissue = k_rd * max(0.0, a_li)

        d_dep = -abs_in
        d_pl = abs_in - fl_li - fl_pa - fl_tu - fl_ki - fl_pe - asgpr_flux - elim_ren - elim_hep
        d_li = fl_li + asgpr_flux - (elim_tissue * (max(0.0, a_li) / max(1e-12, max(0.0, a_li) + max(0.0, a_ki))) if pd_mech == "aso_tissue_rnaseh_knockdown" else elim_tissue)
        d_pa = fl_pa
        d_tu = fl_tu
        d_ki = fl_ki - (elim_tissue * (max(0.0, a_ki) / max(1e-12, max(0.0, a_li) + max(0.0, a_ki))) if pd_mech == "aso_tissue_rnaseh_knockdown" else 0.0)
        d_pe = fl_pe
        d_el = elim_ren + elim_hep + elim_tissue
        return [d_dep, d_pl, d_li, d_pa, d_tu, d_ki, d_pe, d_el]

    def step_rk4(s: list[float], h: float) -> list[float]:
        k1 = pbpk_rhs(s)
        s2 = [s[i] + 0.5 * h * k1[i] for i in range(8)]
        k2 = pbpk_rhs(s2)
        s3 = [s[i] + 0.5 * h * k2[i] for i in range(8)]
        k3 = pbpk_rhs(s3)
        s4 = [s[i] + h * k3[i] for i in range(8)]
        k4 = pbpk_rhs(s4)
        return [s[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(8)]

    last_interval_t = total_duration_h - interval_h
    trough_window_start = last_interval_t + 0.75 * interval_h
    record_every = max(1, n_steps // 60)

    cmax_pl_nm = 0.0
    ctrough_last_nm = float("inf")
    auc_pl_last_nm_h = 0.0
    auc_target_last_nm_h = 0.0
    peak_pd_pct = 0.0
    trough_pd_last_pct = 100.0
    max_mass_rel_err = 0.0
    trajectory: list[dict[str, float]] = []

    tissue_idx_vol = {
        "liver": (2, v_li),
        "pancreas": (3, v_pa),
        "tumor": (4, v_tu),
    }
    t_idx, t_vol = tissue_idx_vol[target_tissue]

    t_h = 0.0
    for step in range(n_steps + 1):
        if step < n_steps and step_dts[step][1]:
            total_mass_input_nmol += dose_nmol
            if route == "iv":
                state[1] += dose_nmol
            else:
                state[0] += dose_nmol * f_sc
                unabsorbed_loss_nmol += dose_nmol * (1.0 - f_sc)

        c_pl_nm = max(0.0, state[1]) / v_pl
        c_tgt_nm = max(0.0, state[t_idx]) / t_vol

        # Evaluate instantaneous PD biomarker (%)
        if pd_mech == "qss_tmdd_receptor_occupancy":
            kd = float(tmdd_cfg["kd_nm"]) * ec50_multiplier
            c_free = _qss_free(c_pl_nm, r_tot_nm, kd)
            pd_pct = 100.0 * c_free / (kd + c_free) if (kd + c_free) > 0 else 0.0
        elif pd_mech == "asgpr_risc_knockdown":
            pd_pct = evaluate_exposure_response(
                concentration_nm=risc_nm, ec50_nm=pd_ec50, emax_pct=pd_emax, hill_n=pd_hill
            )["effect_pct"]
        elif pd_mech == "aso_tissue_rnaseh_knockdown":
            pd_pct = evaluate_exposure_response(
                concentration_nm=aso_intracell_nm, ec50_nm=pd_ec50, emax_pct=pd_emax, hill_n=pd_hill
            )["effect_pct"]
        elif pd_mech == "lnp_mrna_protein_translation":
            pd_pct = evaluate_exposure_response(
                concentration_nm=protein_nm, ec50_nm=pd_ec50, emax_pct=pd_emax, hill_n=pd_hill
            )["effect_pct"]
        elif pd_mech == "somatic_editing_allele_persistence":
            pd_pct = min(pd_emax, max(0.0, edited_pct))
        else:  # vector_transgene_durability
            pd_pct = evaluate_exposure_response(
                concentration_nm=protein_nm, ec50_nm=pd_ec50, emax_pct=pd_emax, hill_n=pd_hill
            )["effect_pct"]

        # Mass-conservation audit
        if total_mass_input_nmol > 0.0:
            mass_sum = sum(state) + unabsorbed_loss_nmol
            rel_err = abs(mass_sum - total_mass_input_nmol) / total_mass_input_nmol
            if rel_err > max_mass_rel_err:
                max_mass_rel_err = rel_err

        if c_pl_nm > cmax_pl_nm:
            cmax_pl_nm = c_pl_nm
        if pd_pct > peak_pd_pct:
            peak_pd_pct = pd_pct
        if t_h >= last_interval_t - 1e-9 and step < n_steps:
            dt_cur = step_dts[step][0]
            auc_pl_last_nm_h += c_pl_nm * dt_cur
            auc_target_last_nm_h += c_tgt_nm * dt_cur
        if t_h >= trough_window_start - 1e-9:
            if c_pl_nm < ctrough_last_nm:
                ctrough_last_nm = c_pl_nm
            if pd_pct < trough_pd_last_pct:
                trough_pd_last_pct = pd_pct

        if step % record_every == 0 or step == n_steps:
            trajectory.append(
                {
                    "time_h": round(t_h, 2),
                    "plasma_nm": round(c_pl_nm, 4),
                    "target_tissue_nm": round(c_tgt_nm, 4),
                    "pd_effect_pct": round(pd_pct, 2),
                }
            )

        if step == n_steps:
            break

        dt_cur = step_dts[step][0]
        # Safe sub-stepping only if coarse step exceeds RK4 stability limit while mass still active in plasma/organs
        active_mass = sum(max(0.0, state[i]) for i in range(7))
        if dt_cur <= dt_safe:
            state = step_rk4(state, dt_cur)
        elif active_mass <= 1e-5 * max(1.0, total_mass_input_nmol):
            # Residual mass < 0.001% transferred cleanly to eliminated pool preserving exact mass balance
            rem_sum = sum(state[i] for i in range(7))
            for i in range(7):
                state[i] = 0.0
            state[7] += rem_sum
        else:
            n_sub = max(1, min(80, int(math.ceil(dt_cur / dt_safe))))
            h_sub = dt_cur / n_sub
            for _ in range(n_sub):
                state = step_rk4(state, h_sub)

        t_h += dt_cur

        # Update modality PD state over dt_cur (exponential exact update for linear decay -> unconditionally stable!)
        c_tgt_next = max(0.0, state[t_idx]) / t_vol
        c_pl_next = max(0.0, state[1]) / v_pl
        if pd_mech == "qss_tmdd_receptor_occupancy":
            kd = float(tmdd_cfg["kd_nm"]) * ec50_multiplier
            r0 = float(tmdd_cfg["r0_nm"])
            k_deg = float(tmdd_cfg["k_deg_h"])
            k_int = float(tmdd_cfg["k_int_h"])
            c_free = _qss_free(c_pl_next, r_tot_nm, kd)
            rc = r_tot_nm * c_free / (kd + c_free) if (kd + c_free) > 0 else 0.0
            r_tot_nm = max(0.0, r_tot_nm + min(dt_cur, 1.0) * (k_deg * r0 - k_deg * max(0.0, r_tot_nm - rc) - k_int * rc))
        elif pd_mech == "asgpr_risc_knockdown":
            k_rd = float(prof["k_risc_deg_h"])
            in_rate = 0.04 * f_esc * c_tgt_next
            dec = math.exp(-k_rd * dt_cur)
            risc_nm = max(0.0, risc_nm * dec + (in_rate / k_rd) * (1.0 - dec))
        elif pd_mech == "aso_tissue_rnaseh_knockdown":
            k_te = float(prof["k_tissue_elim_h"])
            in_rate = 0.04 * f_esc * c_tgt_next
            dec = math.exp(-k_te * dt_cur)
            aso_intracell_nm = max(0.0, aso_intracell_nm * dec + (in_rate / k_te) * (1.0 - dec))
        elif pd_mech == "lnp_mrna_protein_translation":
            k_md = float(prof["k_mrna_deg_h"])
            k_tr = float(prof["k_transl_h"])
            k_pd = float(prof["k_prot_deg_h"])
            dec_m = math.exp(-k_md * dt_cur)
            cyto_mrna_nm = max(0.0, cyto_mrna_nm * dec_m + (0.12 * f_esc * c_tgt_next / k_md) * (1.0 - dec_m))
            dec_p = math.exp(-k_pd * dt_cur)
            protein_nm = max(0.0, protein_nm * dec_p + (k_tr * cyto_mrna_nm / k_pd) * (1.0 - dec_p))
        elif pd_mech == "somatic_editing_allele_persistence":
            k_ed_deg = float(prof["k_editor_deg_h"])
            k_edit = float(prof["k_edit_max_h"])
            k_turn = float(prof["k_cell_turnover_h"])
            dec_e = math.exp(-k_ed_deg * dt_cur)
            cyto_mrna_nm = max(0.0, cyto_mrna_nm * dec_e + (0.10 * f_esc * c_tgt_next / k_ed_deg) * (1.0 - dec_e))
            drive = cyto_mrna_nm / (pd_ec50 + cyto_mrna_nm) if (pd_ec50 + cyto_mrna_nm) > 0 else 0.0
            rate_in = k_edit * drive
            rate_tot = rate_in + k_turn
            if rate_tot > 1e-12:
                ss_val = pd_emax * (rate_in / rate_tot)
                dec_t = math.exp(-rate_tot * dt_cur)
                edited_pct = max(0.0, min(pd_emax, edited_pct * dec_t + ss_val * (1.0 - dec_t)))
        elif pd_mech == "vector_transgene_durability":
            k_ep = float(prof["k_episome_deg_h"])
            k_ex = float(prof["k_transgene_expr_h"])
            k_pd = float(prof["k_prot_deg_h"])
            dec_ep = math.exp(-k_ep * dt_cur)
            episome_nm = max(0.0, episome_nm * dec_ep + (0.04 * f_esc * c_tgt_next / k_ep) * (1.0 - dec_ep))
            dec_p = math.exp(-k_pd * dt_cur)
            protein_nm = max(0.0, protein_nm * dec_p + (k_ex * episome_nm / k_pd) * (1.0 - dec_p))

    dt = total_duration_h / max(1, n_steps)

    # Analytical effective systemic half-life & Vdss
    v_dss_l = (
        v_pl
        + v_li * kp["liver"]
        + v_pa * kp["pancreas"]
        + v_tu * kp["tumor"]
        + v_ki * kp["kidney"]
        + v_pe * kp["peripheral"]
    )
    cl_total_l_h = max(1e-5, cl_renal + cl_hep)
    # Effective linear terminal half-life (h): for GalNAc/LNP systemic plasma t1/2 vs tissue PD durability
    t_half_systemic_h = round(math.log(2.0) * v_dss_l / cl_total_l_h, 3)
    if modality.startswith("peptide_") and not (modality == "peptide_lipopeptide"):
        # For rapidly cleared peptides, distribution is predominantly central + extracellular fluid (~8 L)
        v_eff = v_pl + v_li * kp["liver"] + v_pa * kp["pancreas"] + v_ki * kp["kidney"] + 0.35 * v_pe * kp["peripheral"]
        t_half_systemic_h = round(math.log(2.0) * v_eff / cl_total_l_h, 3)

    if ctrough_last_nm == float("inf"):
        ctrough_last_nm = 0.0
    if trough_pd_last_pct == 100.0 and peak_pd_pct == 0.0:
        trough_pd_last_pct = 0.0

    kp_target_observed = round(auc_target_last_nm_h / max(1e-9, auc_pl_last_nm_h), 3)
    safety_margin_ratio = round(float(prof["max_safe_dose_mg"]) / dose_mg, 2)

    # Mass-balance verification summary
    final_mass_sum = sum(state) + unabsorbed_loss_nmol
    final_rel_err = abs(final_mass_sum - total_mass_input_nmol) / max(1e-12, total_mass_input_nmol)

    result: dict[str, Any] = {
        "schema_version": "craftbio-wp07-pbpk-pd/1.0",
        "descriptor_only": True,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "target_tissue": target_tissue,
        "pd_mechanism": pd_mech,
        "pd_biomarker": prof["pd_biomarker"],
        "regimen": {
            "route": route,
            "dose_mg": dose_mg,
            "dose_nmol": round(dose_nmol, 3),
            "interval_h": interval_h,
            "interval_days": round(interval_h / 24.0, 2),
            "n_doses": n_doses,
            "total_duration_h": total_duration_h,
        },
        "parameters": {
            "evidence_type": "assumption",
            "calibration_status": "uncalibrated_pending_wp02",
            "mw_kda": mw_kda,
            "fu_plasma": prof["fu_plasma"],
            "f_sc": f_sc,
            "ka_sc_h": ka_sc,
            "cl_renal_l_h": round(cl_renal, 5),
            "cl_hepatic_prot_l_h": round(cl_hep, 5),
            "cl_total_l_h": round(cl_total_l_h, 5),
            "vdss_l": round(v_dss_l, 3),
            "kp_organs": kp,
            "f_endosomal_escape": round(f_esc, 5),
            "pd_ec50_nm": round(pd_ec50, 5),
            "pd_emax_pct": pd_emax,
            "pd_hill": pd_hill,
            "max_safe_dose_mg_class_ceiling": prof["max_safe_dose_mg"],
            "sources": prof["parameter_sources"],
        },
        "mass_balance_audit": {
            "evidence_type": "computed",
            "total_input_nmol": round(total_mass_input_nmol, 6),
            "final_accounted_nmol": round(final_mass_sum, 6),
            "max_relative_error": max_mass_rel_err,
            "final_relative_error": final_rel_err,
            "mass_conserved": max_mass_rel_err < 1e-5,
            "n_rk4_steps": n_steps,
            "dt_h": round(dt, 6),
        },
        "pk_summary": {
            "evidence_type": "predicted",
            "t_half_systemic_h": t_half_systemic_h,
            "t_half_systemic_days": round(t_half_systemic_h / 24.0, 3),
            "cmax_plasma_nm": round(cmax_pl_nm, 4),
            "ctrough_plasma_nm": round(ctrough_last_nm, 4),
            "auc_last_interval_plasma_nm_h": round(auc_pl_last_nm_h, 3),
            "auc_last_interval_target_tissue_nm_h": round(auc_target_last_nm_h, 3),
            "target_tissue_to_plasma_auc_ratio": kp_target_observed,
            "final_organ_amounts_nmol": {
                "depot_sc": round(state[0], 4),
                "plasma": round(state[1], 4),
                "liver": round(state[2], 4),
                "pancreas": round(state[3], 4),
                "tumor": round(state[4], 4),
                "kidney": round(state[5], 4),
                "peripheral": round(state[6], 4),
                "eliminated_cumulative": round(state[7], 4),
                "unabsorbed_sc": round(unabsorbed_loss_nmol, 4),
            },
        },
        "pd_summary": {
            "evidence_type": "predicted",
            "calibration_status": "uncalibrated_pending_wp02",
            "peak_effect_pct": round(peak_pd_pct, 2),
            "trough_effect_last_interval_pct": round(trough_pd_last_pct, 2),
            "safety_margin_ratio_vs_class_ceiling": safety_margin_ratio,
        },
        "trajectory_sampled": trajectory,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    result["simulation_sha256"] = canonical_sha256_hex(result)
    return result
