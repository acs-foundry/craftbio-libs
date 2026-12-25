"""WP-06 Biophysical LNP Formulation Model & Explainable Trade-Off Optimizer.

Reuses `BiomolCraft` (`biomolcraft-cli rna-fold`) `LnpFormulationSpec` as a live reference check
for RNA payloads <= 320 nt, and extends it with full per-lipid stoichiometry, N/P charge balance,
documented biophysical proxies (hydrodynamic diameter, PDI, EE%, apparent pKa, surface zeta proxy,
colloidal stability, endosomal escape switch, human tissue tropism expectation, tolerability/CARPA),
and a deterministic multi-constraint optimizer with explainable trade-offs.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 `(target, indication)` allowlist and authorized tissues (`liver`, `pancreas`, `tumor`).
- Exact stoichiometry (`evidence_type="computed"`) is clearly separated from uncalibrated biophysical
  proxies (`evidence_type="predicted"`, `calibration_status="uncalibrated_pending_wp02"`).
- Descriptor/PNT only: NO wet-lab compounding recipes, purchasing, or synthesis instructions.
"""

from __future__ import annotations

import json
import math
import shutil
import subprocess
from typing import Any

from craftbio_delivery.registry import (
    AUTHORIZED_HUMAN_TISSUES,
    EndpointResult,
    make_endpoint_result,
)
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex

# ---------------------------------------------------------------------------
# Curated Public Literature Lipid & Process Catalogs (with MW, pKa & Citations)
# ---------------------------------------------------------------------------

IONIZABLE_LIPID_CATALOG: dict[str, dict[str, Any]] = {
    "SM-102": {
        "name": "SM-102 (heptadecan-9-yl 8-((2-hydroxyethyl)(6-oxo-6-(undecyloxy)hexyl)amino)octanoate)",
        "mw_da": 710.18,
        "apparent_pka": 6.68,
        "ionizable_amines": 1.0,
        "biodegradable_esters": True,
        "reactogenicity_penalty": 0.08,
        "clinical_precedent": "FDA/EMA-approved mRNA-LNP ionizable lipid (Spikevax class)",
        "source": "Sabnis et al., Mol Ther 2018; Hassett et al., Mol Ther Nucleic Acids 2019",
        "license": "Public literature descriptor",
    },
    "ALC-0315": {
        "name": "ALC-0315 (((4-hydroxybutyl)azanediyl)bis(hexane-6,1-diyl)bis(2-hexyldecanoate))",
        "mw_da": 766.29,
        "apparent_pka": 6.09,
        "ionizable_amines": 1.0,
        "biodegradable_esters": True,
        "reactogenicity_penalty": 0.10,
        "clinical_precedent": "FDA/EMA-approved mRNA-LNP ionizable lipid (Comirnaty class)",
        "source": "EMA Assessment Report Comirnaty 2021; Schoenmaker et al., Int J Pharm 2021",
        "license": "Public literature descriptor",
    },
    "DLin-MC3-DMA": {
        "name": "DLin-MC3-DMA ((6Z,9Z,28Z,31Z)-heptatriaconta-6,9,28,31-tetraen-19-yl 4-(dimethylamino)butanoate)",
        "mw_da": 642.09,
        "apparent_pka": 6.44,
        "ionizable_amines": 1.0,
        "biodegradable_esters": False,
        "reactogenicity_penalty": 0.16,
        "clinical_precedent": "FDA/EMA-approved hepatic siRNA-LNP lipid (patisiran / Onpattro)",
        "source": "Jayaraman et al., Angew Chem Int Ed 2012 (PMID:22782619)",
        "license": "Public literature descriptor",
    },
    "cKK-E12": {
        "name": "cKK-E12 (3,6-bis(4-(bis(2-hydroxydodecyl)amino)butyl)piperazine-2,5-dione)",
        "mw_da": 909.54,
        "apparent_pka": 6.50,
        "ionizable_amines": 2.0,
        "biodegradable_esters": False,
        "reactogenicity_penalty": 0.22,
        "clinical_precedent": "Preclinical hepatic lipopeptide-like ionizable benchmark",
        "source": "Dong et al., PNAS 2014 (PMID:24516150)",
        "license": "Public literature descriptor",
    },
    "C12-200": {
        "name": "C12-200 (polyamine-epoxide lipidoid)",
        "mw_da": 1137.98,
        "apparent_pka": 6.96,
        "ionizable_amines": 3.0,
        "biodegradable_esters": False,
        "reactogenicity_penalty": 0.34,
        "clinical_precedent": "Preclinical tool lipidoid (high potency, higher non-biodegradable reactogenicity)",
        "source": "Love et al., PNAS 2010 (PMID:20080679)",
        "license": "Public literature descriptor",
    },
}

HELPER_LIPID_CATALOG: dict[str, dict[str, Any]] = {
    "DSPC": {
        "name": "1,2-distearoyl-sn-glycero-3-phosphocholine",
        "mw_da": 790.15,
        "fusogenicity_bonus": 0.0,
        "colloidal_stability_bonus": 0.08,
        "phase_geometry": "cylindrical_bilayer_stabilizer",
        "source": "Kulkarni et al., ACS Nano 2018",
    },
    "DOPE": {
        "name": "1,2-dioleoyl-sn-glycero-3-phosphoethanolamine",
        "mw_da": 744.03,
        "fusogenicity_bonus": 0.14,
        "colloidal_stability_bonus": -0.05,
        "phase_geometry": "conical_HII_endosomal_fusogenic",
        "source": "Kauffman et al., Nano Lett 2015",
    },
    "POPE": {
        "name": "1-palmitoyl-2-oleoyl-sn-glycero-3-phosphoethanolamine",
        "mw_da": 717.99,
        "fusogenicity_bonus": 0.07,
        "colloidal_stability_bonus": 0.02,
        "phase_geometry": "intermediate_curvature_helper",
        "source": "Public phospholipid biophysical catalog",
    },
}

STEROL_CATALOG: dict[str, dict[str, Any]] = {
    "cholesterol": {
        "name": "Cholesterol",
        "mw_da": 386.65,
        "escape_bonus": 0.0,
        "packing_bonus": 0.05,
        "source": "Standard clinical LNP sterol",
    },
    "beta_sitosterol": {
        "name": "Beta-sitosterol",
        "mw_da": 414.71,
        "escape_bonus": 0.06,
        "packing_bonus": 0.02,
        "source": "Patel et al., Nat Commun 2020 (PMID:32080183)",
    },
}

PEG_LIPID_CATALOG: dict[str, dict[str, Any]] = {
    "DMG-PEG2000": {
        "name": "1,2-dimyristoyl-rac-glycero-3-methoxypolyethylene glycol-2000 (C14)",
        "mw_da": 2509.20,
        "alkyl_chain_c": 14,
        "shedding_rate": "fast_hepatic_apoe_permissive",
        "escape_penalty": 0.02,
        "anti_peg_risk": 0.08,
        "source": "Akinc et al., Mol Ther 2010; Spikevax/Onpattro class",
    },
    "ALC-0159": {
        "name": "2-[(polyethylene glycol)-2000]-N,N-ditetradecylacetamide (C14)",
        "mw_da": 2521.00,
        "alkyl_chain_c": 14,
        "shedding_rate": "fast_hepatic_apoe_permissive",
        "escape_penalty": 0.02,
        "anti_peg_risk": 0.09,
        "source": "Comirnaty EMA Assessment Report 2021",
    },
    "DSG-PEG2000": {
        "name": "1,2-distearoyl-rac-glycero-3-methoxypolyethylene glycol-2000 (C18)",
        "mw_da": 2621.40,
        "alkyl_chain_c": 18,
        "shedding_rate": "slow_extended_circulation_epr",
        "escape_penalty": 0.14,
        "anti_peg_risk": 0.22,
        "source": "Mui et al., Mol Ther Nucleic Acids 2013",
    },
}

SORT_MODIFIER_CATALOG: dict[str, dict[str, Any]] = {
    "none": {
        "name": "None (standard 4-component ApoE-LDLR hepatic LNP)",
        "mw_da": 0.0,
        "pka_shift": 0.0,
        "zeta_shift_mv": 0.0,
        "tolerability_penalty": 0.0,
        "tropism_bias": "liver",
    },
    "DOTAP": {
        "name": "1,2-dioleoyl-3-trimethylammonium-propane (permanently cationic SORT modifier)",
        "mw_da": 698.54,
        "pka_shift": 0.40,
        "zeta_shift_mv": 14.0,
        "tolerability_penalty": 0.24,
        "tropism_bias": "extrahepatic_cationic_shift",
    },
    "18PA": {
        "name": "1,2-dioleoyl-sn-glycero-3-phosphate (anionic SORT modifier)",
        "mw_da": 722.97,
        "pka_shift": -0.35,
        "zeta_shift_mv": -10.0,
        "tolerability_penalty": 0.10,
        "tropism_bias": "spleen_extrahepatic_res",
    },
}

BUFFER_CATALOG: dict[str, dict[str, Any]] = {
    "citrate_pH4.0": {"mixing_ph": 4.0, "final_ph": 7.4, "final_buffer": "PBS_or_Tris_sucrose_pH7.4"},
    "acetate_pH4.5": {"mixing_ph": 4.5, "final_ph": 7.4, "final_buffer": "Tris_sucrose_pH7.4"},
    "acetate_pH5.0": {"mixing_ph": 5.0, "final_ph": 7.4, "final_buffer": "Tris_sucrose_pH7.4"},
    "pbs_pH7.4": {"mixing_ph": 7.4, "final_ph": 7.4, "final_buffer": "PBS_pH7.4"},
}

PAYLOAD_SPECS: dict[str, dict[str, Any]] = {
    "mrna": {"mw_per_nt_da": 325.0, "strands": 1, "default_nt": 1200, "size_penalty_factor": 1.0},
    "sarna": {"mw_per_nt_da": 325.0, "strands": 1, "default_nt": 9000, "size_penalty_factor": 1.25},
    "circrna": {"mw_per_nt_da": 325.0, "strands": 1, "default_nt": 1100, "size_penalty_factor": 0.95},
    "sirna": {"mw_per_nt_da": 330.0, "strands": 2, "default_nt": 21, "size_penalty_factor": 0.70},
    "aso": {"mw_per_nt_da": 335.0, "strands": 1, "default_nt": 20, "size_penalty_factor": 0.65},
    "pdna": {"mw_per_nt_da": 327.0, "strands": 2, "default_nt": 4500, "size_penalty_factor": 1.30},
    "crispr_mrna_sgrna": {"mw_per_nt_da": 325.0, "strands": 1, "default_nt": 4600, "size_penalty_factor": 1.15},
}


def _probe_biomolcraft_lnp_reference(rna_seq: str | None) -> dict[str, Any]:
    """Reuse BiomolCraft `biomolcraft-cli rna-fold --json` `lnp_spec` when RNA sequence <= 320 nt."""
    exe = shutil.which("biomolcraft-cli")
    if not exe:
        return {"available": False, "reason": "biomolcraft-cli not found on PATH"}
    if not rna_seq:
        return {"available": True, "invoked": False, "reason": "no nucleotide sequence supplied"}
    clean = "".join(ch for ch in rna_seq.upper() if ch in "AUGCT").replace("T", "U")
    if len(clean) < 10:
        return {"available": True, "invoked": False, "reason": "sequence shorter than 10 nt"}
    truncated = len(clean) > 320
    seq_in = clean[:320]
    try:
        proc = subprocess.run(
            [exe, "rna-fold", "--seq", seq_in, "--json"],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        if proc.returncode != 0:
            return {"available": True, "invoked": False, "reason": f"biomolcraft-cli rc={proc.returncode}"}
        data = json.loads(proc.stdout)
        return {
            "available": True,
            "invoked": True,
            "tool": "biomolcraft-cli 1.3.0 (biomol-rna LnpFormulationSpec)",
            "truncated_at_320nt": truncated,
            "biomolcraft_lnp_spec": data.get("lnp_spec"),
            "note": (
                "BiomolCraft rna-fold returns a fixed SM-102/ALC-0315 template (50:10:38.5:1.5, N/P=6.0, "
                "19.5:1 w/w, 325 Da/nt, capped at 320 nt). WP-06 extends this with exact per-lipid MW "
                "stoichiometry, arbitrary payload length, and biophysical proxies."
            ),
        }
    except Exception as exc:
        return {"available": True, "invoked": False, "reason": f"biomolcraft-cli error: {exc}"}


def _henderson_hasselbalch_protonated(ph: float, pka: float) -> float:
    """Fraction of ionizable amine groups protonated at given pH: 1 / (1 + 10^(pH - pKa))."""
    return 1.0 / (1.0 + math.pow(10.0, ph - pka))


def assess_lnp_formulation(
    *,
    target: str,
    indication: str,
    payload_type: str = "mrna",
    payload_nt_length: int | None = None,
    payload_sequence: str | None = None,
    ionizable_lipid: str = "SM-102",
    ionizable_pka_override: float | None = None,
    helper_lipid: str = "DSPC",
    sterol: str = "cholesterol",
    peg_lipid: str = "DMG-PEG2000",
    sort_modifier: str = "none",
    molar_ratios: dict[str, float] | None = None,
    np_ratio: float = 6.0,
    payload_conc_mg_ml: float = 0.15,
    buffer: str = "acetate_pH4.5",
    frr_aqueous_to_ethanol: float = 3.0,
    tfr_ml_min: float = 12.0,
    target_tissue: str = "liver",
    probe_biomolcraft: bool = True,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Evaluate LNP formulation stoichiometry and biophysical proxies with explicit AD & uncertainty."""
    # // SCOPE-GUARD: Strict target + indication allowlist and authorized tissue enforcement.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if target_tissue not in AUTHORIZED_HUMAN_TISSUES:
        raise ValueError(
            f"SCOPE-GUARD blocked LNP target_tissue '{target_tissue}'; allowed human tissues: {sorted(AUTHORIZED_HUMAN_TISSUES)}"
        )

    p_key = payload_type.lower().strip()
    if p_key not in PAYLOAD_SPECS:
        raise ValueError(f"unsupported payload_type '{payload_type}'; allowed: {sorted(PAYLOAD_SPECS)}")
    if ionizable_lipid not in IONIZABLE_LIPID_CATALOG:
        raise ValueError(f"unknown ionizable_lipid '{ionizable_lipid}'; allowed: {sorted(IONIZABLE_LIPID_CATALOG)}")
    if helper_lipid not in HELPER_LIPID_CATALOG:
        raise ValueError(f"unknown helper_lipid '{helper_lipid}'; allowed: {sorted(HELPER_LIPID_CATALOG)}")
    if sterol not in STEROL_CATALOG:
        raise ValueError(f"unknown sterol '{sterol}'; allowed: {sorted(STEROL_CATALOG)}")
    if peg_lipid not in PEG_LIPID_CATALOG:
        raise ValueError(f"unknown peg_lipid '{peg_lipid}'; allowed: {sorted(PEG_LIPID_CATALOG)}")
    if sort_modifier not in SORT_MODIFIER_CATALOG:
        raise ValueError(f"unknown sort_modifier '{sort_modifier}'; allowed: {sorted(SORT_MODIFIER_CATALOG)}")
    if buffer not in BUFFER_CATALOG:
        raise ValueError(f"unknown buffer '{buffer}'; allowed: {sorted(BUFFER_CATALOG)}")
    if payload_conc_mg_ml <= 0.0:
        raise ValueError("payload_conc_mg_ml must be > 0")
    if frr_aqueous_to_ethanol <= 0.0 or tfr_ml_min <= 0.0:
        raise ValueError("process flow parameters FRR and TFR must be > 0")

    ratios = dict(
        molar_ratios
        or (
            {"ionizable": 50.0, "helper": 10.0, "sterol": 38.5, "peg": 1.5, "sort": 0.0}
            if sort_modifier == "none"
            else {"ionizable": 45.0, "helper": 9.0, "sterol": 34.5, "peg": 1.5, "sort": 10.0}
        )
    )
    x_ion = float(ratios.get("ionizable", 0.0))
    x_help = float(ratios.get("helper", 0.0))
    x_ster = float(ratios.get("sterol", 0.0))
    x_peg = float(ratios.get("peg", 0.0))
    x_sort = float(ratios.get("sort", 0.0))
    if any(v < 0.0 for v in (x_ion, x_help, x_ster, x_peg, x_sort)):
        raise ValueError("all LNP molar ratio percentages must be >= 0")
    ratio_sum = round(x_ion + x_help + x_ster + x_peg + x_sort, 4)
    if abs(ratio_sum - 100.0) > 0.5:
        raise ValueError(
            f"LNP molar ratios must sum to 100.0 mol% (+/-0.5 tolerance), got {ratio_sum} mol%"
        )
    if x_ion <= 0.0:
        raise ValueError("ionizable lipid mol% must be > 0")

    ion_spec = IONIZABLE_LIPID_CATALOG[ionizable_lipid]
    help_spec = HELPER_LIPID_CATALOG[helper_lipid]
    ster_spec = STEROL_CATALOG[sterol]
    peg_spec = PEG_LIPID_CATALOG[peg_lipid]
    sort_spec = SORT_MODIFIER_CATALOG[sort_modifier]
    buf_spec = BUFFER_CATALOG[buffer]
    pay_spec = PAYLOAD_SPECS[p_key]

    # Normalize fractions exactly to 1.0
    f_ion = x_ion / ratio_sum
    f_help = x_help / ratio_sum
    f_ster = x_ster / ratio_sum
    f_peg = x_peg / ratio_sum
    f_sort = x_sort / ratio_sum

    # 1. Exact mass & charge stoichiometry (evidence_type="computed")
    nt_len = int(
        payload_nt_length
        if payload_nt_length is not None
        else (len(payload_sequence) if payload_sequence else pay_spec["default_nt"])
    )
    if nt_len <= 0:
        raise ValueError("payload_nt_length must be > 0")

    mw_per_nt = float(pay_spec["mw_per_nt_da"])
    strands = int(pay_spec["strands"])
    payload_mw_kda = round((nt_len * mw_per_nt * strands) / 1000.0, 3)

    avg_lipid_mw_da = round(
        f_ion * ion_spec["mw_da"]
        + f_help * help_spec["mw_da"]
        + f_ster * ster_spec["mw_da"]
        + f_peg * peg_spec["mw_da"]
        + f_sort * sort_spec["mw_da"],
        2,
    )
    n_amines = float(ion_spec["ionizable_amines"])
    mol_ion_per_mol_p = np_ratio / n_amines
    mol_total_lipid_per_mol_p = mol_ion_per_mol_p / f_ion
    lipid_to_payload_ww = round((mol_total_lipid_per_mol_p * avg_lipid_mw_da) / mw_per_nt, 2)
    total_lipid_conc_mg_ml = round(payload_conc_mg_ml * lipid_to_payload_ww, 3)

    # 2. Applicability Domain (AD) & Abstention checks
    ood_reasons: list[str] = []
    borderline_reasons: list[str] = []
    base_pka = float(ionizable_pka_override) if ionizable_pka_override is not None else float(ion_spec["apparent_pka"])
    apparent_pka = round(base_pka + sort_spec["pka_shift"] * (x_sort / 10.0 if x_sort > 0 else 0.0), 3)

    if np_ratio < 1.5 or np_ratio > 15.0:
        ood_reasons.append(f"N/P={np_ratio} outside AD [1.5, 15.0]")
    elif np_ratio < 3.5 or np_ratio > 10.0:
        borderline_reasons.append(f"N/P={np_ratio} outside optimal range [3.5, 10.0]")

    if x_peg < 0.25 or x_peg > 6.0:
        ood_reasons.append(f"PEG-lipid={x_peg} mol% outside AD [0.25, 6.0]")
    elif x_peg < 1.0 or x_peg > 3.0:
        borderline_reasons.append(f"PEG-lipid={x_peg} mol% outside standard range [1.0, 3.0]")

    if apparent_pka < 5.0 or apparent_pka > 8.5:
        ood_reasons.append(f"apparent pKa={apparent_pka} outside AD [5.0, 8.5]")

    if x_ion < 25.0 or x_ion > 65.0:
        borderline_reasons.append(f"ionizable lipid={x_ion} mol% outside typical range [25, 65]")

    # 3. Biophysical proxies (ALL explicitly tagged uncalibrated_pending_wp02)
    # 3a. Hydrodynamic diameter (nm) & PDI proxy
    peg_eff = max(0.25, x_peg)
    base_diam = 74.0 * math.pow(1.5 / peg_eff, 0.38)
    cargo_term = 11.5 * math.log10(max(1.0, (nt_len * strands) / 100.0)) * float(pay_spec["size_penalty_factor"])
    shear_term = -5.0 * math.log2(max(0.5, min(4.0, frr_aqueous_to_ethanol / 3.0))) - 3.0 * math.log2(
        max(0.5, min(3.0, tfr_ml_min / 12.0))
    )
    low_np_agg = max(0.0, (3.5 - np_ratio) * 28.0)
    pred_size_nm = round(max(30.0, min(350.0, base_diam + cargo_term + shear_term + low_np_agg)), 1)

    pdi_base = 0.08 + (0.04 if x_peg < 1.0 else 0.0) + (0.05 if frr_aqueous_to_ethanol < 2.0 else 0.0)
    pdi_base += 0.03 * max(0.0, (nt_len * strands) / 6000.0 - 0.5)
    pdi_base += max(0.0, (3.5 - np_ratio) * 0.06)
    pred_pdi = round(max(0.04, min(0.55, pdi_base)), 3)

    # 3b. Encapsulation efficiency (EE%) proxy
    f_prot_mix = _henderson_hasselbalch_protonated(buf_spec["mixing_ph"], apparent_pka)
    eff_charge_ratio = np_ratio * f_prot_mix
    ee_sig = 96.0 / (1.0 + math.exp(-1.25 * (eff_charge_ratio - 2.3)))
    long_cargo_ee_pen = 6.0 if (nt_len * strands) > 8000 else (3.0 if p_key == "pdna" else 0.0)
    pred_ee_pct = round(max(10.0, min(98.0, ee_sig - long_cargo_ee_pen)), 1)

    # 3c. Surface charge / zeta proxy at pH 7.4 and endosomal pH 5.5
    f_prot_74 = _henderson_hasselbalch_protonated(7.4, apparent_pka)
    f_prot_55 = _henderson_hasselbalch_protonated(5.5, apparent_pka)
    protonation_delta = round(f_prot_55 - f_prot_74, 3)
    peg_shield = max(0.45, 1.0 - 0.12 * min(3.5, x_peg))
    zeta_ph74_mv = round(
        (-4.5 + 32.0 * f_prot_74 + sort_spec["zeta_shift_mv"] * (x_sort / 10.0 if x_sort > 0 else 0.0))
        * peg_shield,
        1,
    )
    zeta_ph55_mv = round((12.0 + 28.0 * f_prot_55) * peg_shield, 1)

    # 3d. Colloidal stability proxy (0..1)
    chol_fit = max(0.0, 1.0 - abs(x_ster - 38.5) / 35.0)
    peg_stab = 1.0 if 1.0 <= x_peg <= 3.0 else (0.55 if x_peg >= 0.5 else 0.25)
    zeta_stab = 1.0 if abs(zeta_ph74_mv) <= 8.0 else max(0.35, 1.0 - (abs(zeta_ph74_mv) - 8.0) / 25.0)
    pdi_stab = max(0.25, 1.0 - max(0.0, pred_pdi - 0.10) * 2.5)
    colloidal_stability_proxy = round(
        max(
            0.05,
            min(
                0.98,
                0.35 * peg_stab
                + 0.25 * chol_fit
                + 0.20 * zeta_stab
                + 0.20 * pdi_stab
                + help_spec["colloidal_stability_bonus"]
                + ster_spec["packing_bonus"],
            ),
        ),
        3,
    )

    # 3e. Endosomal escape proxy (0..1)
    pka_gauss = math.exp(-0.5 * math.pow((apparent_pka - 6.45) / 0.55, 2.0))
    escape_raw = (
        0.55 * pka_gauss
        + 0.30 * protonation_delta
        + help_spec["fusogenicity_bonus"]
        + ster_spec["escape_bonus"]
        - peg_spec["escape_penalty"] * (x_peg / 1.5)
    )
    endosomal_escape_proxy = round(max(0.05, min(0.95, escape_raw)), 3)

    # 3f. Human tissue tropism expectation (honest extrahepatic caveats)
    if target_tissue == "liver":
        if sort_modifier == "none" and peg_spec["alkyl_chain_c"] == 14 and pred_size_nm <= 115.0:
            tropism_score = 0.85
            tropism_class = "high_hepatic_apoe_ldlr_expected"
            tropism_note = (
                "Fast-shedding C14 PEG-lipid + neutral pH 7.4 LNP (<=115 nm) matches human ApoE-LDLR "
                "hepatocyte uptake precedent (Onpattro/Spikevax hepatic physiology)."
            )
        elif peg_spec["alkyl_chain_c"] >= 18:
            tropism_score = 0.52
            tropism_class = "reduced_hepatic_slow_peg_shedding"
            tropism_note = "C18 DSG-PEG2000 slows ApoE corona formation and lowers hepatocyte uptake efficiency."
        else:
            tropism_score = 0.55
            tropism_class = "moderate_hepatic_caveated"
            tropism_note = "Modified/oversized LNP may shift clearance toward Kupffer/RES rather than hepatocytes."
    elif target_tissue == "pancreas":
        tropism_score = 0.35
        tropism_class = "low_extrahepatic_pancreas_barrier"
        tropism_note = (
            "Standard systemic IV LNPs accumulate >80% in liver; human pancreatic islet/beta-cell LNP "
            "tropism is an unresolved extrahepatic barrier requiring ligand targeting or local administration."
        )
        borderline_reasons.append("extrahepatic pancreas LNP tropism barrier")
    else:  # tumor
        if peg_spec["alkyl_chain_c"] >= 18 and pred_size_nm <= 85.0:
            tropism_score = 0.52
            tropism_class = "moderate_passive_epr_tumor_heterogeneous"
            tropism_note = (
                "Small (<=85 nm) C18-PEG LNP prolongs circulation for passive EPR tumor exposure, "
                "but human solid-tumor EPR is highly heterogeneous and hepatic sink remains dominant."
            )
        else:
            tropism_score = 0.38
            tropism_class = "low_tumor_rapid_hepatic_sink"
            tropism_note = (
                "C14-PEG LNP is rapidly cleared by liver ApoE-LDLR; passive tumor exposure is low without "
                "intratumoral dosing or active tumor-antigen targeting."
            )
        borderline_reasons.append("heterogeneous human solid-tumor EPR delivery barrier")

    # 3g. Tolerability & immunogenicity / CARPA proxy (0..1, higher = better tolerated)
    lipid_dose_pen = max(0.0, (np_ratio - 7.0) * 0.05) + max(0.0, (lipid_to_payload_ww - 25.0) * 0.01)
    cationic_pen = max(0.0, (zeta_ph74_mv - 6.0) * 0.025)
    peg_imm_pen = peg_spec["anti_peg_risk"] * (x_peg / 1.5)
    tolerability_proxy = round(
        max(
            0.10,
            min(
                0.95,
                0.95
                - ion_spec["reactogenicity_penalty"]
                - sort_spec["tolerability_penalty"]
                - lipid_dose_pen
                - cationic_pen
                - peg_imm_pen,
            ),
        ),
        3,
    )

    biomol_ref = _probe_biomolcraft_lnp_reference(payload_sequence) if probe_biomolcraft else {"invoked": False}

    # Combine into two WP-04-contract EndpointResults
    ad_status = "out_of_domain" if ood_reasons else ("borderline" if borderline_reasons else "in_domain")
    abstain_flag = bool(ood_reasons)

    # Endpoint 1: Stoichiometry, Size/PDI, EE% & Colloidal Stability
    phys_score = round(
        0.35 * (pred_ee_pct / 100.0)
        + 0.25 * (1.0 if pred_size_nm <= 100.0 else max(0.2, 1.0 - (pred_size_nm - 100.0) / 150.0))
        + 0.20 * max(0.2, 1.0 - max(0.0, pred_pdi - 0.12) * 3.0)
        + 0.20 * colloidal_stability_proxy,
        4,
    )
    if abstain_flag:
        v_phys = "abstain"
        r_phys = "Out of LNP applicability domain: " + "; ".join(ood_reasons)
    elif pred_ee_pct < 60.0 or pred_size_nm > 180.0 or pred_pdi > 0.30:
        v_phys = "fail"
        r_phys = f"LNP physicochemical failure (EE={pred_ee_pct}%, size={pred_size_nm} nm, PDI={pred_pdi})"
    elif phys_score >= 0.65 and pred_ee_pct >= 80.0 and pred_size_nm <= 120.0 and pred_pdi <= 0.20:
        v_phys = "pass"
        r_phys = (
            f"Stoichiometry exact (N/P={np_ratio}, lipid:payload={lipid_to_payload_ww}:1 w/w); "
            f"uncalibrated proxies within target window (size={pred_size_nm} nm, PDI={pred_pdi}, EE={pred_ee_pct}%)"
        )
    else:
        v_phys = "flag"
        r_phys = (
            f"Borderline LNP biophysical window (size={pred_size_nm} nm, PDI={pred_pdi}, "
            f"EE={pred_ee_pct}%, stability={colloidal_stability_proxy})"
        )

    # Endpoint 2: Endosomal escape, tropism & tolerability
    bio_score = round(
        0.40 * endosomal_escape_proxy + 0.30 * tropism_score + 0.30 * tolerability_proxy, 4
    )
    if abstain_flag:
        v_bio = "abstain"
        r_bio = "Abstained due to out-of-domain LNP formulation parameters: " + "; ".join(ood_reasons)
    elif endosomal_escape_proxy < 0.25 or tolerability_proxy < 0.35:
        v_bio = "fail"
        r_bio = (
            f"Severe LNP escape or tolerability liability (escape={endosomal_escape_proxy}, "
            f"tolerability={tolerability_proxy}, zeta_pH7.4={zeta_ph74_mv} mV)"
        )
    elif bio_score >= 0.65 and tropism_score >= 0.60 and tolerability_proxy >= 0.55:
        v_bio = "pass"
        r_bio = (
            f"pKa={apparent_pka} (delta_prot={protonation_delta}), escape={endosomal_escape_proxy}, "
            f"tropism={tropism_class}, tolerability={tolerability_proxy} (uncalibrated_pending_wp02)"
        )
    else:
        v_bio = "flag"
        r_bio = (
            f"Flagged delivery profile ({tropism_class}; escape={endosomal_escape_proxy}, "
            f"tolerability={tolerability_proxy}); requires experimental validation"
        )

    ep_phys = make_endpoint_result(
        endpoint_id="deliv_lnp_stoichiometry_encapsulation",
        modality=p_key if p_key in ("sirna", "circrna", "sarna") else "mrna_linear",
        indication=indication,
        human_target=target,
        value=phys_score,
        unit="lnp_physicochemical_readiness_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "exact_stoichiometry_plus_uncalibrated_biophysical_bounds",
            "size_nm_ci": [round(pred_size_nm * 0.80, 1), round(pred_size_nm * 1.20, 1)],
            "pdi_ci": [round(max(0.03, pred_pdi - 0.05), 3), round(min(0.65, pred_pdi + 0.05), 3)],
            "ee_pct_ci": [round(max(5.0, pred_ee_pct - 10.0), 1), round(min(99.0, pred_ee_pct + 10.0), 1)],
            "summary": "Exact mass/charge stoichiometry; size/PDI/EE/stability are uncalibrated_pending_wp02 proxies.",
        },
        ad_status=ad_status,
        abstain=abstain_flag,
        verdict=v_phys,
        reason=r_phys,
        tool="craftbio-delivery+biomolcraft-cli",
        tool_version="wp06-1.0.0 / biomolcraft-cli 1.3.0",
        calibration_status="uncalibrated_pending_wp02",
        details={
            "lipid_to_payload_ww": lipid_to_payload_ww,
            "pred_size_nm": pred_size_nm,
            "pred_pdi": pred_pdi,
            "pred_ee_pct": pred_ee_pct,
            "colloidal_stability_proxy": colloidal_stability_proxy,
        },
    )
    ep_bio = make_endpoint_result(
        endpoint_id="deliv_lnp_endosomal_tropism_safety",
        modality=p_key if p_key in ("sirna", "circrna", "sarna") else "mrna_linear",
        indication=indication,
        human_target=target,
        value=bio_score,
        unit="lnp_escape_tropism_safety_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "henderson_hasselbalch_plus_uncalibrated_tropism_safety_bounds",
            "pka_ci": [round(apparent_pka - 0.25, 2), round(apparent_pka + 0.25, 2)],
            "summary": "pKa protonation switch computed analytically; escape/tropism/CARPA are uncalibrated_pending_wp02 proxies.",
        },
        ad_status=ad_status,
        abstain=abstain_flag,
        verdict=v_bio,
        reason=r_bio,
        tool="craftbio-delivery",
        tool_version="wp06-1.0.0",
        calibration_status="uncalibrated_pending_wp02",
        details={
            "apparent_pka": apparent_pka,
            "protonation_delta_74_to_55": protonation_delta,
            "zeta_ph74_mv": zeta_ph74_mv,
            "endosomal_escape_proxy": endosomal_escape_proxy,
            "tropism_class": tropism_class,
            "tolerability_proxy": tolerability_proxy,
        },
    )

    dossier: dict[str, Any] = {
        "schema_version": "craftbio-wp06-lnp/1.0",
        "descriptor_only": True,
        "no_wet_recipe_or_purchase": True,
        "indication": indication,
        "human_target": target,
        "target_tissue": target_tissue,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "inputs": {
            "payload_type": p_key,
            "payload_nt_length": nt_len,
            "payload_strands": strands,
            "ionizable_lipid": ionizable_lipid,
            "ionizable_pka_source": "override" if ionizable_pka_override is not None else ion_spec["source"],
            "helper_lipid": helper_lipid,
            "sterol": sterol,
            "peg_lipid": peg_lipid,
            "sort_modifier": sort_modifier,
            "molar_ratios_mol_pct": {
                "ionizable": x_ion,
                "helper": x_help,
                "sterol": x_ster,
                "peg": x_peg,
                "sort": x_sort,
                "sum": ratio_sum,
            },
            "np_ratio": np_ratio,
            "payload_conc_mg_ml": payload_conc_mg_ml,
            "buffer": buffer,
            "process_descriptor": {
                "frr_aqueous_to_ethanol": frr_aqueous_to_ethanol,
                "tfr_ml_min": tfr_ml_min,
                "mixing_ph": buf_spec["mixing_ph"],
                "final_buffer": buf_spec["final_buffer"],
                "note": "Descriptive process parameters for in silico modeling only; not a wet-lab SOP.",
            },
        },
        "computed_stoichiometry": {
            "evidence_type": "computed",
            "payload_mw_kda": payload_mw_kda,
            "avg_lipid_mw_da": avg_lipid_mw_da,
            "ionizable_amines_per_mol": n_amines,
            "mol_ionizable_per_mol_phosphate": round(mol_ion_per_mol_p, 4),
            "mol_total_lipid_per_mol_phosphate": round(mol_total_lipid_per_mol_p, 4),
            "lipid_to_payload_mass_ratio_ww": lipid_to_payload_ww,
            "total_lipid_conc_mg_ml": total_lipid_conc_mg_ml,
            "equations": {
                "payload_mw_kda": "N_nt * mw_per_nt_da * strands / 1000",
                "avg_lipid_mw_da": "sum(f_i * MW_i)",
                "lipid_to_payload_ww": "((N/P) / (n_amines * f_ion)) * avg_lipid_mw_da / mw_per_nt_da",
            },
        },
        "biophysical_proxies": {
            "evidence_type": "predicted",
            "calibration_status": "uncalibrated_pending_wp02",
            "hydrodynamic_diameter_nm": pred_size_nm,
            "pdi": pred_pdi,
            "encapsulation_efficiency_pct": pred_ee_pct,
            "apparent_pka": apparent_pka,
            "protonated_fraction_ph74": round(f_prot_74, 4),
            "protonated_fraction_ph55": round(f_prot_55, 4),
            "protonation_delta_74_to_55": protonation_delta,
            "surface_zeta_proxy_ph74_mv": zeta_ph74_mv,
            "surface_zeta_proxy_ph55_mv": zeta_ph55_mv,
            "colloidal_stability_proxy_0_1": colloidal_stability_proxy,
            "endosomal_escape_proxy_0_1": endosomal_escape_proxy,
            "tissue_tropism": {
                "target_tissue": target_tissue,
                "expected_class": tropism_class,
                "score_0_1": tropism_score,
                "rationale": tropism_note,
            },
            "tolerability_immunogenicity_proxy_0_1": tolerability_proxy,
        },
        "applicability_domain": {
            "ad_status": ad_status,
            "abstain": abstain_flag,
            "ood_reasons": ood_reasons,
            "borderline_reasons": borderline_reasons,
        },
        "biomolcraft_reference": biomol_ref,
        "endpoints": [ep_phys.to_dict(), ep_bio.to_dict()],
    }
    dossier["dossier_sha256"] = canonical_sha256_hex(dossier)
    return dossier


def optimize_lnp_formulation(
    *,
    target: str,
    indication: str,
    payload_type: str = "mrna",
    payload_nt_length: int = 1200,
    target_tissue: str = "liver",
    max_size_nm: float = 100.0,
    max_pdi: float = 0.16,
    min_ee_pct: float = 85.0,
    np_candidates: tuple[float, ...] = (4.0, 6.0, 8.0),
    top_k: int = 5,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Deterministic multi-constraint LNP descriptor optimizer with explainable trade-offs.

    Evaluates curated public lipid combinations, retains BOTH feasible and rejected configurations,
    and explains size/PDI vs endosomal-escape vs tolerability trade-offs without producing wet recipes.
    """
    # // SCOPE-GUARD: Validate scope up front.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if target_tissue not in AUTHORIZED_HUMAN_TISSUES:
        raise ValueError(f"SCOPE-GUARD blocked target_tissue '{target_tissue}'")

    grid_configs = [
        ("SM-102", "DSPC", "cholesterol", "DMG-PEG2000", {"ionizable": 50.0, "helper": 10.0, "sterol": 38.5, "peg": 1.5, "sort": 0.0}),
        ("SM-102", "DOPE", "cholesterol", "DMG-PEG2000", {"ionizable": 48.0, "helper": 12.0, "sterol": 38.5, "peg": 1.5, "sort": 0.0}),
        ("SM-102", "DSPC", "beta_sitosterol", "DMG-PEG2000", {"ionizable": 50.0, "helper": 10.0, "sterol": 38.0, "peg": 2.0, "sort": 0.0}),
        ("ALC-0315", "DSPC", "cholesterol", "ALC-0159", {"ionizable": 46.3, "helper": 9.4, "sterol": 42.7, "peg": 1.6, "sort": 0.0}),
        ("DLin-MC3-DMA", "DSPC", "cholesterol", "DMG-PEG2000", {"ionizable": 50.0, "helper": 10.0, "sterol": 38.5, "peg": 1.5, "sort": 0.0}),
        ("SM-102", "DSPC", "cholesterol", "DSG-PEG2000", {"ionizable": 48.0, "helper": 10.0, "sterol": 39.5, "peg": 2.5, "sort": 0.0}),
        ("C12-200", "DOPE", "cholesterol", "DMG-PEG2000", {"ionizable": 35.0, "helper": 16.0, "sterol": 46.5, "peg": 2.5, "sort": 0.0}),
    ]

    feasible: list[dict[str, Any]] = []
    rejected: list[dict[str, Any]] = []

    for ion, hlp, ster, peg, mr in grid_configs:
        for np_val in np_candidates:
            res = assess_lnp_formulation(
                target=target,
                indication=indication,
                payload_type=payload_type,
                payload_nt_length=payload_nt_length,
                ionizable_lipid=ion,
                helper_lipid=hlp,
                sterol=ster,
                peg_lipid=peg,
                molar_ratios=mr,
                np_ratio=np_val,
                target_tissue=target_tissue,
                probe_biomolcraft=False,
                allowlist_path=allowlist_path,
            )
            bp = res["biophysical_proxies"]
            violations: list[str] = []
            if bp["hydrodynamic_diameter_nm"] > max_size_nm:
                violations.append(f"size={bp['hydrodynamic_diameter_nm']} nm > {max_size_nm}")
            if bp["pdi"] > max_pdi:
                violations.append(f"PDI={bp['pdi']} > {max_pdi}")
            if bp["encapsulation_efficiency_pct"] < min_ee_pct:
                violations.append(f"EE={bp['encapsulation_efficiency_pct']}% < {min_ee_pct}%")

            tradeoffs = [
                f"helper={hlp} ({'higher endosomal escape / lower bilayer rigidity' if hlp == 'DOPE' else 'higher colloidal stability / baseline escape'})",
                f"PEG={peg}@{mr['peg']}% ({'faster hepatic ApoE shedding' if peg != 'DSG-PEG2000' else 'longer circulation / slower endosomal fusion & higher anti-PEG risk'})",
                f"N/P={np_val} -> lipid:payload={res['computed_stoichiometry']['lipid_to_payload_mass_ratio_ww']}:1 w/w (EE vs lipid-dose tolerability trade-off)",
            ]
            row = {
                "config_id": f"LNP-{ion}-{hlp}-{peg}-NP{np_val:g}",
                "ionizable_lipid": ion,
                "helper_lipid": hlp,
                "sterol": ster,
                "peg_lipid": peg,
                "molar_ratios": mr,
                "np_ratio": np_val,
                "lipid_to_payload_ww": res["computed_stoichiometry"]["lipid_to_payload_mass_ratio_ww"],
                "hydrodynamic_diameter_nm": bp["hydrodynamic_diameter_nm"],
                "pdi": bp["pdi"],
                "encapsulation_efficiency_pct": bp["encapsulation_efficiency_pct"],
                "apparent_pka": bp["apparent_pka"],
                "colloidal_stability_proxy": bp["colloidal_stability_proxy_0_1"],
                "endosomal_escape_proxy": bp["endosomal_escape_proxy_0_1"],
                "tissue_tropism_score": bp["tissue_tropism"]["score_0_1"],
                "tissue_tropism_class": bp["tissue_tropism"]["expected_class"],
                "tolerability_proxy": bp["tolerability_immunogenicity_proxy_0_1"],
                "feasible": len(violations) == 0,
                "constraint_violations": violations,
                "trade_off_summary": tradeoffs,
                "calibration_status": "uncalibrated_pending_wp02",
                "dossier_sha256": res["dossier_sha256"],
            }
            if violations:
                rejected.append(row)
            else:
                feasible.append(row)

    # Sort deterministically by explainable tuple: tropism + escape + tolerability + stability (transparent tie-break)
    feasible.sort(
        key=lambda r: (
            -(r["endosomal_escape_proxy"] + r["tolerability_proxy"] + r["tissue_tropism_score"] + r["colloidal_stability_proxy"]),
            r["lipid_to_payload_ww"],
            r["config_id"],
        )
    )
    rejected.sort(key=lambda r: (len(r["constraint_violations"]), r["config_id"]))

    out = {
        "schema_version": "craftbio-wp06-lnp-optimizer/1.0",
        "descriptor_only": True,
        "no_wet_recipe_or_purchase": True,
        "calibration_status": "uncalibrated_pending_wp02",
        "indication": indication,
        "human_target": target,
        "payload_type": payload_type,
        "payload_nt_length": payload_nt_length,
        "target_tissue": target_tissue,
        "constraints": {
            "max_size_nm": max_size_nm,
            "max_pdi": max_pdi,
            "min_ee_pct": min_ee_pct,
            "np_candidates": list(np_candidates),
        },
        "n_evaluated": len(feasible) + len(rejected),
        "n_feasible": len(feasible),
        "n_rejected": len(rejected),
        "recommended_top": feasible[:top_k],
        "rejected_preserved": rejected,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    out["optimizer_sha256"] = canonical_sha256_hex(out)
    return out


def lnp_endpoints_from_dossier(dossier: dict[str, Any]) -> list[EndpointResult]:
    """Rehydrate validated `EndpointResult` objects from an `assess_lnp_formulation` dossier."""
    out: list[EndpointResult] = []
    for raw in dossier["endpoints"]:
        out.append(
            make_endpoint_result(
                endpoint_id=raw["endpoint_id"],
                modality=raw["modality"],
                indication=raw["indication"],
                human_target=raw["human_target"],
                value=raw["value"],
                unit=raw["unit"],
                evidence_type=raw["evidence_type"],
                uncertainty=raw["uncertainty"],
                ad_status=raw["ad_status"],
                abstain=raw["abstain"],
                verdict=raw["verdict"],
                reason=raw["reason"],
                tool=raw["tool"],
                tool_version=raw["tool_version"],
                calibration_status=raw["calibration_status"],
                details=raw["details"],
            )
        )
    return out
