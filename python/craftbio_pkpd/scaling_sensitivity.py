"""WP-07 Interspecies Allometric/PBPK Scaling, Species Selection & Sensitivity/Uncertainty Analysis.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 `(target, indication)` allowlist on every call.
- Deterministic OAT sensitivity & parametric uncertainty bounds (`[P5, P50, P95]`).
- Explicitly documents modality-specific species divergence (e.g. human-only mRNA/siRNA/CRISPR
  sequence homology, human FcRn/HSA affinity for lipopeptides, primate LNP complement/CARPA, and
  human hepatocyte AAV3B tropism).
"""

from __future__ import annotations

import math
from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_pkpd.pbpk import simulate_modality_pbpk_pd
from craftbio_pnt.canonical import canonical_sha256_hex

# Multi-species physiological parameters (Davies & Morris, Pharm Res 1993)
SPECIES_PHYSIOLOGY: dict[str, dict[str, Any]] = {
    "mouse": {
        "weight_kg": 0.025,
        "plasma_vol_l": 0.0011,
        "liver_vol_l": 0.0014,
        "liver_flow_l_h": 0.108,
        "gfr_l_h": 0.017,
        "source": "Davies & Morris Pharm Res 1993",
    },
    "rat": {
        "weight_kg": 0.25,
        "plasma_vol_l": 0.0078,
        "liver_vol_l": 0.010,
        "liver_flow_l_h": 0.828,
        "gfr_l_h": 0.078,
        "source": "Davies & Morris Pharm Res 1993",
    },
    "cynomolgus_monkey": {
        "weight_kg": 3.5,
        "plasma_vol_l": 0.157,
        "liver_vol_l": 0.110,
        "liver_flow_l_h": 13.0,
        "gfr_l_h": 0.437,
        "source": "Davies & Morris Pharm Res 1993",
    },
    "human": {
        "weight_kg": 70.0,
        "plasma_vol_l": 3.12,
        "liver_vol_l": 1.69,
        "liver_flow_l_h": 87.0,
        "gfr_l_h": 7.50,
        "source": "Davies & Morris Pharm Res 1993",
    },
}


def _modality_allometric_profile(modality: str) -> dict[str, Any]:
    if modality == "peptide_lipopeptide":
        return {
            "cl_exp": 0.78,
            "vd_exp": 0.96,
            "preferred_species": "cynomolgus_monkey",
            "secondary_species": "rat",
            "translation_score": 0.74,
            "caveats": [
                "Human serum albumin (HSA) binding affinity & FcRn recycling of C16/C18 lipopeptides diverge in mouse; NHP provides best human t1/2 scaling.",
                "GLP1R/GIPR pancreatic pharmacology requires species cross-reactivity confirmation.",
            ],
        }
    if modality.startswith("peptide_") or modality == "miniprotein":
        return {
            "cl_exp": 0.75,
            "vd_exp": 0.95,
            "preferred_species": "rat",
            "secondary_species": "cynomolgus_monkey",
            "translation_score": 0.70,
            "caveats": [
                "Species-specific plasma peptidases (e.g. rodent vs human DPP-4/NEP) can shift clearance; verify stability in human plasma ex vivo.",
            ],
        }
    if modality in ("sirna_galnac", "sirna", "aso_gapmer", "aso_splice_switching"):
        return {
            "cl_exp": 0.85,
            "vd_exp": 0.95,
            "preferred_species": "cynomolgus_monkey",
            "secondary_species": "humanized_mouse_or_primary_human_hepatocytes",
            "translation_score": 0.62,
            "caveats": [
                "Sequence-specific human target mRNA (e.g. PNPLA3 I148M) often lacks rodent homology; NHP or primary human hepatocytes required for PD scaling.",
                "Hepatocyte ASGPR density scales roughly with liver mass (~W^0.85); mouse over-predicts GalNAc potency by ~2-5x vs human.",
            ],
        }
    if modality in ("mrna_linear", "circrna", "sarna", "somatic_crispr_cas9", "somatic_base_editing", "somatic_prime_editing", "somatic_cas12_cas13", "somatic_adar"):
        return {
            "cl_exp": 0.88,
            "vd_exp": 0.98,
            "preferred_species": "cynomolgus_monkey",
            "secondary_species": "humanized_liver_mouse_FRG",
            "translation_score": 0.56,
            "caveats": [
                "Mouse LNP hepatic potency and innate TLR/complement (CARPA) sensitivity diverge markedly from NHP/human; NHP required for dose & safety scaling.",
                "Somatic genome editors require human-sequence conservation (or humanized locus / primary human hepatocytes) to assess on-/off-target editing.",
            ],
        }
    if modality == "aptamer":
        return {
            "cl_exp": 0.78,
            "vd_exp": 0.96,
            "preferred_species": "cynomolgus_monkey",
            "secondary_species": "rat",
            "translation_score": 0.68,
            "caveats": [
                "Confirm cross-species binding affinity (SPR/BLI) against rodent/NHP target ortholog before preclinical PK/PD.",
            ],
        }
    # Governed vectors (AAV / pDNA)
    return {
        "cl_exp": 0.90,
        "vd_exp": 1.00,
        "preferred_species": "cynomolgus_monkey",
        "secondary_species": "humanized_liver_mouse_FRG",
        "translation_score": 0.52,
        "caveats": [
            "AAV serotype hepatocyte tropism (especially AAV3B/AAV8) and pre-existing NAb differ strongly between mouse and human; NHP + FRG humanized-liver mouse required.",
            "Vector dosing scales by body weight (vg/kg) with strict hepatotoxicity/DRG dose ceilings in NHP.",
        ],
    }


def scale_interspecies_pk(
    *,
    target: str,
    indication: str,
    modality: str,
    human_cl_l_h: float,
    human_vd_l: float,
    human_dose_mg: float,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Scale human PBPK parameters to preclinical species (and back-project) with exponent uncertainty."""
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if human_cl_l_h <= 0.0 or human_vd_l <= 0.0 or human_dose_mg <= 0.0:
        raise ValueError("human_cl_l_h, human_vd_l, and human_dose_mg must be > 0")

    prof = _modality_allometric_profile(modality)
    b_cl = float(prof["cl_exp"])
    b_vd = float(prof["vd_exp"])
    w_h = SPECIES_PHYSIOLOGY["human"]["weight_kg"]
    human_dose_mg_kg = human_dose_mg / w_h

    species_table: dict[str, dict[str, Any]] = {}
    for sp, phys in SPECIES_PHYSIOLOGY.items():
        w = float(phys["weight_kg"])
        ratio = w / w_h
        cl_sp = human_cl_l_h * math.pow(ratio, b_cl)
        cl_lo = human_cl_l_h * math.pow(ratio, b_cl + 0.10)  # Exponent sensitivity +/-0.10
        cl_hi = human_cl_l_h * math.pow(ratio, max(0.55, b_cl - 0.10))
        vd_sp = human_vd_l * math.pow(ratio, b_vd)
        t_half_sp = math.log(2.0) * vd_sp / cl_sp
        # AUC-matched equivalent dose (mg) = human_dose_mg * (CL_sp / CL_human)
        eq_dose_mg = human_dose_mg * (cl_sp / human_cl_l_h)
        eq_dose_mg_kg = eq_dose_mg / w
        species_table[sp] = {
            "body_weight_kg": w,
            "predicted_cl_l_h": round(cl_sp, 5),
            "predicted_cl_uncertainty_range_l_h": [round(min(cl_lo, cl_hi), 5), round(max(cl_lo, cl_hi), 5)],
            "predicted_vd_l": round(vd_sp, 4),
            "predicted_t_half_h": round(t_half_sp, 3),
            "auc_matched_dose_mg": round(eq_dose_mg, 4),
            "auc_matched_dose_mg_kg": round(eq_dose_mg_kg, 4),
        }

    out = {
        "schema_version": "craftbio-wp07-interspecies-scaling/1.0",
        "descriptor_only": True,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "allometric_exponents": {
            "cl_exponent": b_cl,
            "cl_exponent_uncertainty": "+/- 0.10",
            "vd_exponent": b_vd,
            "equations": {
                "cl_species": "CL_human * (W_species / 70)^b_CL",
                "vd_species": "Vd_human * (W_species / 70)^b_Vd",
                "auc_matched_dose_mg": "Dose_human * (CL_species / CL_human)",
            },
        },
        "human_reference": {
            "body_weight_kg": w_h,
            "dose_mg": human_dose_mg,
            "dose_mg_kg": round(human_dose_mg_kg, 4),
            "cl_l_h": human_cl_l_h,
            "vd_l": human_vd_l,
        },
        "recommended_preclinical_species": {
            "primary": prof["preferred_species"],
            "secondary": prof["secondary_species"],
            "translation_confidence_0_1": prof["translation_score"],
            "caveats": prof["caveats"],
        },
        "species_projections": species_table,
        "calibration_status": "uncalibrated_pending_wp02",
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    out["scaling_sha256"] = canonical_sha256_hex(out)
    return out


def run_sensitivity_and_uncertainty(
    *,
    target: str,
    indication: str,
    modality: str,
    target_tissue: str = "liver",
    wp06_inputs: dict[str, Any] | None = None,
    proteolytic_stability_score: float | None = None,
    serum_stability_verdict: str | None = None,
    innate_verdict: str | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Deterministic one-at-a-time (OAT) parameter sensitivity & 90% uncertainty envelope."""
    base = simulate_modality_pbpk_pd(
        target=target,
        indication=indication,
        modality=modality,
        target_tissue=target_tissue,
        wp06_inputs=wp06_inputs,
        proteolytic_stability_score=proteolytic_stability_score,
        serum_stability_verdict=serum_stability_verdict,
        innate_verdict=innate_verdict,
        allowlist_path=allowlist_path,
    )
    base_pd = float(base["pd_summary"]["trough_effect_last_interval_pct"])
    base_auc = float(base["pk_summary"]["auc_last_interval_plasma_nm_h"])
    base_thalf = float(base["pk_summary"]["t_half_systemic_h"])

    perturbations: list[tuple[str, dict[str, float], dict[str, float]]] = [
        ("clearance_CL", {"cl_multiplier": 0.5}, {"cl_multiplier": 2.0}),
        ("endosomal_escape_f_esc", {"escape_multiplier": 0.5}, {"escape_multiplier": 2.0}),
        ("potency_EC50_IC50", {"ec50_multiplier": 0.5}, {"ec50_multiplier": 2.0}),
    ]

    oat_rows: list[dict[str, Any]] = []
    all_trough_pd = [base_pd]
    all_auc = [base_auc]
    all_thalf = [base_thalf]

    for pname, lo_kw, hi_kw in perturbations:
        r_lo = simulate_modality_pbpk_pd(
            target=target,
            indication=indication,
            modality=modality,
            target_tissue=target_tissue,
            wp06_inputs=wp06_inputs,
            proteolytic_stability_score=proteolytic_stability_score,
            serum_stability_verdict=serum_stability_verdict,
            innate_verdict=innate_verdict,
            allowlist_path=allowlist_path,
            **lo_kw,
        )
        r_hi = simulate_modality_pbpk_pd(
            target=target,
            indication=indication,
            modality=modality,
            target_tissue=target_tissue,
            wp06_inputs=wp06_inputs,
            proteolytic_stability_score=proteolytic_stability_score,
            serum_stability_verdict=serum_stability_verdict,
            innate_verdict=innate_verdict,
            allowlist_path=allowlist_path,
            **hi_kw,
        )
        pd_lo = float(r_lo["pd_summary"]["trough_effect_last_interval_pct"])
        pd_hi = float(r_hi["pd_summary"]["trough_effect_last_interval_pct"])
        auc_lo = float(r_lo["pk_summary"]["auc_last_interval_plasma_nm_h"])
        auc_hi = float(r_hi["pk_summary"]["auc_last_interval_plasma_nm_h"])
        th_lo = float(r_lo["pk_summary"]["t_half_systemic_h"])
        th_hi = float(r_hi["pk_summary"]["t_half_systemic_h"])

        all_trough_pd.extend([pd_lo, pd_hi])
        all_auc.extend([auc_lo, auc_hi])
        all_thalf.extend([th_lo, th_hi])

        oat_rows.append(
            {
                "parameter": pname,
                "perturbation": "0.5x to 2.0x nominal",
                "trough_pd_pct_range": [round(min(pd_lo, pd_hi), 2), round(max(pd_lo, pd_hi), 2)],
                "trough_pd_swing_pp": round(abs(pd_hi - pd_lo), 2),
                "plasma_auc_range_nm_h": [round(min(auc_lo, auc_hi), 3), round(max(auc_lo, auc_hi), 3)],
                "t_half_h_range": [round(min(th_lo, th_hi), 3), round(max(th_lo, th_hi), 3)],
            }
        )

    # Worst-case & best-case joint corners (deterministic bounding box for 90% uncertainty envelope)
    r_worst = simulate_modality_pbpk_pd(
        target=target,
        indication=indication,
        modality=modality,
        target_tissue=target_tissue,
        wp06_inputs=wp06_inputs,
        cl_multiplier=1.6,
        escape_multiplier=0.5,
        ec50_multiplier=2.0,
        proteolytic_stability_score=proteolytic_stability_score,
        serum_stability_verdict=serum_stability_verdict,
        innate_verdict=innate_verdict,
        allowlist_path=allowlist_path,
    )
    r_best = simulate_modality_pbpk_pd(
        target=target,
        indication=indication,
        modality=modality,
        target_tissue=target_tissue,
        wp06_inputs=wp06_inputs,
        cl_multiplier=0.6,
        escape_multiplier=1.8,
        ec50_multiplier=0.5,
        proteolytic_stability_score=proteolytic_stability_score,
        serum_stability_verdict=serum_stability_verdict,
        innate_verdict=innate_verdict,
        allowlist_path=allowlist_path,
    )

    oat_rows.sort(key=lambda r: (-float(r["trough_pd_swing_pp"]), r["parameter"]))

    out = {
        "schema_version": "craftbio-wp07-sensitivity/1.0",
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "target_tissue": target_tissue,
        "nominal": {
            "t_half_h": base_thalf,
            "plasma_auc_nm_h": base_auc,
            "trough_pd_pct": base_pd,
        },
        "uncertainty_envelope_p5_p50_p95": {
            "t_half_h": [
                round(min(all_thalf + [r_worst["pk_summary"]["t_half_systemic_h"]]), 3),
                base_thalf,
                round(max(all_thalf + [r_best["pk_summary"]["t_half_systemic_h"]]), 3),
            ],
            "plasma_auc_nm_h": [
                round(min(all_auc + [r_worst["pk_summary"]["auc_last_interval_plasma_nm_h"]]), 3),
                base_auc,
                round(max(all_auc + [r_best["pk_summary"]["auc_last_interval_plasma_nm_h"]]), 3),
            ],
            "trough_pd_pct": [
                round(min(all_trough_pd + [r_worst["pd_summary"]["trough_effect_last_interval_pct"]]), 2),
                base_pd,
                round(max(all_trough_pd + [r_best["pd_summary"]["trough_effect_last_interval_pct"]]), 2),
            ],
        },
        "top_sensitivity_driver": oat_rows[0]["parameter"],
        "oat_sensitivity": oat_rows,
        "calibration_status": "uncalibrated_pending_wp02",
    }
    out["sensitivity_sha256"] = canonical_sha256_hex(out)
    return out
