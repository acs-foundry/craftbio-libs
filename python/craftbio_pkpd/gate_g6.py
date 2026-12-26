"""WP-07 Gate G6 Evaluator, WP-06 Handoff Consumer, Dose/PK/PD Dossier & WP-08/WP-04/WP-06 Handoff.

Invariants:
- // SCOPE-GUARD: Validates every candidate against WP-01 allowlist & schema.
- Consumes `delivery/wp06/pilots/<slug>/handoff_wp07_wp08.json` (`wp07_pbpk_pd_inputs`) directly.
- Preserves honesty of Gate G6: ANY upstream G4 failure or WP-07 hard PK/PD failure yields `fail`;
  ANY `uncalibrated_pending_wp02` delivery or PD proxy, `borderline`/`out_of_domain` AD, or
  `flag`/`abstain` STRICTLY prevents unconditional `pass` (caps at `conditional_pass`).
- Emits verifiable WP-01 SHA-256 append-only ledger (`g6_pkpd_ledger.jsonl`) preserving every
  negative/discarded candidate (`is_negative_result=True`) and `GateDecision` G6 record.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from craftbio_delivery.triage_integration import EXISTING_PILOTS_MANIFEST
from craftbio_discover.scope import enforce_scope
from craftbio_pkpd.admet_adapter import (
    CURATED_COMPONENT_SMILES,
    evaluate_small_mol_component_admet,
)
from craftbio_pkpd.calibration import (
    predict_pbpk_thalf_track2_calibrated,
    run_wp07_pk_calibration,
)
from craftbio_pkpd.pbpk import simulate_modality_pbpk_pd
from craftbio_pkpd.registry import EndpointResult, make_endpoint_result, validate_endpoint_result
from craftbio_pkpd.scaling_sensitivity import (
    run_sensitivity_and_uncertainty,
    scale_interspecies_pk,
)
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_pnt.validator import validate_entity


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _extract_upstream_wp04_wp06(
    g4_cand: dict[str, Any] | None,
) -> dict[str, Any]:
    """Extract stability, innate immunity, MHC-II, and delivery criterion from WP-06/WP-04 G4."""
    if not g4_cand:
        return {
            "g4_decision": "unknown",
            "delivery_criterion": "pending_wp06",
            "proteolytic_score": None,
            "stability_verdict": None,
            "innate_verdict": None,
            "mhc2_verdict": None,
            "mhc1_not_evaluated": False,
        }
    eps = {ep["endpoint_id"]: ep for ep in (g4_cand.get("endpoint_results") or [])}
    prot_ep = eps.get("pep_proteolytic_stability")
    nuc_stab = eps.get("nuc_serum_stability_chemistry")
    inn_ep = eps.get("nuc_innate_immunogenicity")
    mhc2_ep = eps.get("pep_mhc2_hla_drb1")
    mhc1_ep = eps.get("pep_mhc1_immunogenicity")
    return {
        "g4_decision": str(g4_cand.get("g4_decision") or "unknown"),
        "delivery_criterion": str(g4_cand.get("delivery_criterion") or "pending_wp06"),
        "proteolytic_score": (
            float(prot_ep["value"]) if (prot_ep and isinstance(prot_ep.get("value"), (int, float))) else None
        ),
        "stability_verdict": (
            str(prot_ep["verdict"]) if prot_ep else (str(nuc_stab["verdict"]) if nuc_stab else None)
        ),
        "innate_verdict": str(inn_ep["verdict"]) if inn_ep else None,
        "mhc2_verdict": str(mhc2_ep["verdict"]) if mhc2_ep else None,
        "mhc1_not_evaluated": bool(mhc1_ep and mhc1_ep.get("verdict") == "not_evaluated"),
    }


def _select_small_mol_component_for_admet(
    modality: str, delivery_route_class: str
) -> tuple[str, dict[str, str]] | None:
    """Select an eligible small-molecule lipid/linker component ONLY (never parent peptide PK)."""
    if delivery_route_class in ("lnp_formulation", "lnp_plus_governed_pdna_vector"):
        return "SM102_biodegradable_ester_head", CURATED_COMPONENT_SMILES["SM102_biodegradable_ester_head"]
    if delivery_route_class == "galnac_conjugate":
        return "C6_aminohexyl_linker", CURATED_COMPONENT_SMILES["C6_aminohexyl_linker"]
    if delivery_route_class == "lipid_conjugate":
        return "C18_octadecanedioic_acid", CURATED_COMPONENT_SMILES["C18_octadecanedioic_acid"]
    return None


def assess_candidate_pkpd(
    *,
    candidate: dict[str, Any],
    wp06_handoff: dict[str, Any] | None = None,
    g4_candidate_eval: dict[str, Any] | None = None,
    allowlist_path: Any = None,
    probe_admetcraft_component: bool = True,
    use_track2_pk_calibration: bool = False,
) -> dict[str, Any]:
    """Run complete WP-07 PBPK/TMDD/PD, scaling, sensitivity, AdmetCraft component & G6 triage for 1 candidate."""
    cid = str(candidate["id"])
    target = str(candidate["human_target"])
    indication = str(candidate["indication"])
    modality = str(candidate["modality"])
    enforce_scope(target, indication, allowlist_path=allowlist_path)

    up = _extract_upstream_wp04_wp06(g4_candidate_eval)
    w6_inputs = dict((wp06_handoff or {}).get("wp07_pbpk_pd_inputs") or {})
    deliv_route = str((wp06_handoff or {}).get("delivery_route_class") or w6_inputs.get("delivery_route_class") or "unspecified")
    deliv_crit = str((wp06_handoff or {}).get("delivery_criterion") or up["delivery_criterion"])
    target_tissue = str(
        w6_inputs.get("target_tissue")
        or ("liver" if indication == "MASLD" else ("tumor" if indication == "cancer" else "pancreas"))
    )

    sim = simulate_modality_pbpk_pd(
        target=target,
        indication=indication,
        modality=modality,
        target_tissue=target_tissue,
        wp06_inputs=w6_inputs,
        proteolytic_stability_score=up["proteolytic_score"],
        serum_stability_verdict=up["stability_verdict"],
        innate_verdict=up["innate_verdict"],
        allowlist_path=allowlist_path,
    )
    sens = run_sensitivity_and_uncertainty(
        target=target,
        indication=indication,
        modality=modality,
        target_tissue=target_tissue,
        wp06_inputs=w6_inputs,
        proteolytic_stability_score=up["proteolytic_score"],
        serum_stability_verdict=up["stability_verdict"],
        innate_verdict=up["innate_verdict"],
        allowlist_path=allowlist_path,
    )
    scaling = scale_interspecies_pk(
        target=target,
        indication=indication,
        modality=modality,
        human_cl_l_h=float(sim["parameters"]["cl_total_l_h"]),
        human_vd_l=float(sim["parameters"]["vdss_l"]),
        human_dose_mg=float(sim["regimen"]["dose_mg"]),
        allowlist_path=allowlist_path,
    )

    # Scoped AdmetCraft check ONLY on small-molecule lipid/linker component (NEVER peptide PK!)
    admet_comp: dict[str, Any] | None = None
    if probe_admetcraft_component:
        comp_sel = _select_small_mol_component_for_admet(modality, deliv_route)
        if comp_sel is not None:
            cname, cmeta = comp_sel
            admet_comp = evaluate_small_mol_component_admet(
                component_name=cname,
                smiles=cmeta["smiles"],
                component_role=cmeta["role"],
                parent_modality=modality,
            )

    pk = sim["pk_summary"]
    pd = sim["pd_summary"]
    mb = sim["mass_balance_audit"]
    env = sens["uncertainty_envelope_p5_p50_p95"]

    # ---- Build 5 WP-04-contract EndpointResults ----
    # 1. Systemic PBPK Exposure & Mass Balance
    th_h = float(pk["t_half_systemic_h"])
    kp_tgt = float(pk["target_tissue_to_plasma_auc_ratio"])
    if not mb["mass_conserved"]:
        v_pk, r_pk, sc_pk = "fail", f"PBPK mass-balance error {mb['max_relative_error']:.2e}", 0.0
    elif th_h < 0.35 or (up["stability_verdict"] == "fail" and deliv_route not in ("lnp_formulation",)):
        v_pk = "fail"
        sc_pk = 0.20
        r_pk = f"Rapid clearance/instability (predicted t1/2={th_h} h; upstream stability={up['stability_verdict']})"
    elif th_h < 2.0 or kp_tgt < 0.25:
        v_pk = "flag"
        sc_pk = 0.55
        r_pk = f"Short systemic t1/2 ({th_h} h) or low target-tissue partition (Kp_{target_tissue}={kp_tgt}; extrahepatic barrier)"
    else:
        v_pk = "pass"
        sc_pk = 0.78
        r_pk = f"Mass conserved (err={mb['max_relative_error']:.1e}); predicted t1/2={th_h} h, Kp_{target_tissue}={kp_tgt} (conditional calibration; WP-06 inputs uncalibrated)"

    ep_pbpk = make_endpoint_result(
        endpoint_id="pkpd_systemic_pk_pbpk",
        modality=modality,
        indication=indication,
        human_target=target,
        value=sc_pk,
        unit="pk_exposure_readiness_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "rk4_mass_balance_plus_oat_uncertainty_envelope",
            "t_half_h_p5_p50_p95": env["t_half_h"],
            "plasma_auc_p5_p50_p95": env["plasma_auc_nm_h"],
            "summary": "ODE mass balance exact (<1e-6); t1/2 benchmarked conditionally on small literature cohort, WP-06 inputs uncalibrated_pending_wp02.",
        },
        ad_status="in_domain" if kp_tgt >= 0.25 else "borderline",
        abstain=False,
        verdict=v_pk,
        reason=r_pk,
        tool="craftbio-pkpd",
        tool_version="wp07-1.0.0",
        calibration_status="conditional_wp02" if deliv_crit != "pending_wp06" else "uncalibrated_pending_wp02",
        details={
            "t_half_systemic_h": th_h,
            "cmax_plasma_nm": pk["cmax_plasma_nm"],
            "ctrough_plasma_nm": pk["ctrough_plasma_nm"],
            "kp_target_tissue": kp_tgt,
            "mass_balance_max_rel_err": mb["max_relative_error"],
        },
    )

    # 2. TMDD / Nucleic PD Durability
    peak_pd = float(pd["peak_effect_pct"])
    trough_pd = float(pd["trough_effect_last_interval_pct"])
    if peak_pd < 15.0:
        v_pd, sc_pd = "fail", round(peak_pd / 100.0, 3)
        r_pd = f"Insufficient pharmacodynamic engagement (peak={peak_pd}%, trough={trough_pd}%; mechanism={sim['pd_mechanism']})"
    elif trough_pd < 35.0:
        v_pd, sc_pd = "flag", round(max(0.40, (0.5 * peak_pd + 0.5 * trough_pd) / 100.0), 3)
        r_pd = f"Sub-optimal trough PD durability (peak={peak_pd}%, trough={trough_pd}%; uncalibrated_pending_wp02)"
    else:
        v_pd, sc_pd = "pass", round(min(0.92, (0.4 * peak_pd + 0.6 * trough_pd) / 100.0), 3)
        r_pd = f"Mechanistic PD sustained (peak={peak_pd}%, trough={trough_pd}%, mech={sim['pd_mechanism']}; uncalibrated_pending_wp02)"

    ep_tmdd = make_endpoint_result(
        endpoint_id="pkpd_tmdd_and_duration",
        modality=modality,
        indication=indication,
        human_target=target,
        value=sc_pd,
        unit="pd_duration_readiness_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "oat_sensitivity_envelope_uncalibrated",
            "trough_pd_pct_p5_p50_p95": env["trough_pd_pct"],
            "top_driver": sens["top_sensitivity_driver"],
            "summary": "Cellular EC50/IC50, endosomal escape f_esc, and target turnover are uncalibrated_pending_wp02 assumptions.",
        },
        ad_status="borderline",
        abstain=False,
        verdict=v_pd,
        reason=r_pd,
        tool="craftbio-pkpd",
        tool_version="wp07-1.0.0",
        calibration_status="uncalibrated_pending_wp02",
        details={
            "pd_mechanism": sim["pd_mechanism"],
            "peak_effect_pct": peak_pd,
            "trough_effect_pct": trough_pd,
            "top_sensitivity_driver": sens["top_sensitivity_driver"],
        },
    )

    # 3. Exposure-Response & Therapeutic Margin
    margin = float(pd["safety_margin_ratio_vs_class_ceiling"])
    if peak_pd < 15.0 or margin < 1.5:
        v_er, sc_er = "fail", 0.25
        r_er = f"Inadequate exposure-response or therapeutic margin (peak={peak_pd}%, margin={margin}x vs class ceiling)"
    elif trough_pd < 45.0 or margin < 4.0:
        v_er, sc_er = "flag", 0.56
        r_er = f"Narrow projected window or trough engagement (trough={trough_pd}%, margin={margin}x; uncalibrated_pending_wp02)"
    else:
        v_er, sc_er = "pass", 0.76
        r_er = f"Projected regimen ({sim['regimen']['dose_mg']} mg {sim['regimen']['route'].upper()} q{sim['regimen']['interval_days']}d) achieves trough={trough_pd}% with {margin}x class margin (uncalibrated_pending_wp02)"

    ep_er = make_endpoint_result(
        endpoint_id="pkpd_exposure_response_margin",
        modality=modality,
        indication=indication,
        human_target=target,
        value=sc_er,
        unit="exposure_margin_readiness_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "hill_emax_propagated_uncertainty",
            "trough_pd_pct_p5_p50_p95": env["trough_pd_pct"],
            "summary": "Class-level dose ceiling is NOT a GLP NOAEL; requires 4PL potency & tox assays (uncalibrated_pending_wp02).",
        },
        ad_status="borderline",
        abstain=False,
        verdict=v_er,
        reason=r_er,
        tool="craftbio-pkpd",
        tool_version="wp07-1.0.0",
        calibration_status="uncalibrated_pending_wp02",
        details={
            "dose_mg": sim["regimen"]["dose_mg"],
            "route": sim["regimen"]["route"],
            "interval_days": sim["regimen"]["interval_days"],
            "safety_margin_ratio": margin,
        },
    )

    # 4. Interspecies Scaling
    t_conf = float(scaling["recommended_preclinical_species"]["translation_confidence_0_1"])
    v_sc = "pass" if t_conf >= 0.65 else "flag"
    ep_scale = make_endpoint_result(
        endpoint_id="pkpd_interspecies_scaling",
        modality=modality,
        indication=indication,
        human_target=target,
        value=t_conf,
        unit="translation_confidence_0_1",
        evidence_type="assumption",
        uncertainty={
            "method": "allometric_exponent_range_pm_0.10",
            "cl_exponent": scaling["allometric_exponents"]["cl_exponent"],
            "summary": "Allometric scaling assumes preserved receptor/sequence pharmacology; species divergence caveats apply.",
        },
        ad_status="in_domain" if t_conf >= 0.65 else "borderline",
        abstain=False,
        verdict=v_sc,
        reason=(
            f"Primary preclinical species={scaling['recommended_preclinical_species']['primary']} "
            f"(b_CL={scaling['allometric_exponents']['cl_exponent']}); "
            + scaling["recommended_preclinical_species"]["caveats"][0]
        ),
        tool="craftbio-pkpd",
        tool_version="wp07-1.0.0",
        calibration_status="uncalibrated_pending_wp02",
        details={
            "primary_species": scaling["recommended_preclinical_species"]["primary"],
            "secondary_species": scaling["recommended_preclinical_species"]["secondary"],
            "cl_exponent": scaling["allometric_exponents"]["cl_exponent"],
        },
    )

    # 5. Immunogenicity Impact on PK
    imm_notes: list[str] = []
    if up["innate_verdict"] == "fail":
        v_imm, sc_imm = "fail", 0.20
        imm_notes.append("Upstream WP-04 innate immunity FAIL (RIG-I/TLR7/8/PKR) drives cytokine clearance & translation shutoff.")
    else:
        sc_imm = 0.78
        if up["mhc2_verdict"] in ("flag", "fail"):
            sc_imm -= 0.22
            imm_notes.append("WP-04 HLA-DRB1 MHC-II epitope flag increases ADA-mediated accelerated clearance risk.")
        if up["mhc1_not_evaluated"]:
            sc_imm -= 0.08
            imm_notes.append("Peptide MHC-I remains not_evaluated offline.")
        if deliv_route in ("lnp_formulation", "lnp_plus_governed_pdna_vector"):
            sc_imm -= 0.12
            imm_notes.append("Repeat-dose LNP carries anti-PEG ABC / complement (CARPA) PK attenuation risk.")
        if modality == "viral_vector_aav":
            sc_imm -= 0.25
            imm_notes.append("Pre-existing anti-AAV NAb prevents redosing and attenuates hepatocyte transduction.")
        v_imm = "pass" if (sc_imm >= 0.65 and not imm_notes) else "flag"
        if not imm_notes:
            imm_notes.append("No hard upstream immunogenicity triggers; clinical ADA/NAb incidence remains uncalibrated.")

    ep_imm = make_endpoint_result(
        endpoint_id="pkpd_immunogenicity_pk_impact",
        modality=modality,
        indication=indication,
        human_target=target,
        value=round(sc_imm, 3),
        unit="immuno_pk_resilience_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "coupled_wp04_wp06_immunogenicity_risk_propagation",
            "summary": "Clinical ADA/anti-PEG/NAb titers cannot be calibrated offline (uncalibrated_pending_wp02).",
        },
        ad_status="borderline",
        abstain=False,
        verdict=v_imm,
        reason="; ".join(imm_notes),
        tool="craftbio-pkpd",
        tool_version="wp07-1.0.0",
        calibration_status="uncalibrated_pending_wp02",
        details={
            "upstream_innate_verdict": up["innate_verdict"],
            "upstream_mhc2_verdict": up["mhc2_verdict"],
            "upstream_mhc1_not_evaluated": up["mhc1_not_evaluated"],
        },
    )

    pkpd_endpoints = [ep_pbpk, ep_tmdd, ep_er, ep_scale, ep_imm]
    for ep in pkpd_endpoints:
        validate_endpoint_result(ep)

    # ---- Honest Gate G6 Decision (NEVER force pass if uncalibrated/pending_wp06/flagged) ----
    by_verdict: dict[str, list[str]] = {
        "pass": [],
        "flag": [],
        "fail": [],
        "abstain": [],
        "not_evaluated": [],
        "not_applicable": [],
    }
    uncal_eps: list[str] = []
    for ep in pkpd_endpoints:
        by_verdict[ep.verdict].append(ep.endpoint_id)
        if ep.calibration_status in ("uncalibrated_pending_wp02", "conditional_wp02", "not_evaluated"):
            uncal_eps.append(ep.endpoint_id)

    g6_reasons: list[str] = []
    if up["g4_decision"] == "fail" or deliv_crit == "wp06_fail" or by_verdict["fail"]:
        g6_decision = "fail"
        if up["g4_decision"] == "fail":
            g6_reasons.append("Inherited hard failure from upstream WP-04/WP-06 Gate G4 (fail)")
        if deliv_crit == "wp06_fail":
            g6_reasons.append("Upstream WP-06 delivery failure (wp06_fail)")
        if by_verdict["fail"]:
            g6_reasons.append(f"Hard WP-07 PK/PD failure on endpoint(s): {', '.join(by_verdict['fail'])}")
    else:
        blockers: list[str] = []
        if deliv_crit != "wp06_pass":
            blockers.append(f"upstream delivery_criterion={deliv_crit}")
        if by_verdict["flag"]:
            blockers.append(f"flagged PK/PD endpoints ({', '.join(by_verdict['flag'])})")
        if by_verdict["abstain"]:
            blockers.append(f"abstained PK/PD endpoints ({', '.join(by_verdict['abstain'])})")
        if uncal_eps:
            blockers.append(f"uncalibrated/conditional PK/PD endpoints ({', '.join(sorted(set(uncal_eps)))})")
        if blockers:
            g6_decision = "conditional_pass"
            g6_reasons.append(
                "Zero hard G4/G6 failures, but unconditional G6 pass blocked by: " + "; ".join(blockers)
            )
        else:
            g6_decision = "pass"
            g6_reasons.append("All G4, WP-06 delivery, and WP-07 PK/PD endpoints calibrated and passed.")

    # ---- Structured Dose/PK/PD Validation Plan + Handoff to WP-08 & Feedback to WP-04/WP-06 ----
    doses_per_year = max(1.0, round(365.0 / max(1.0, float(sim["regimen"]["interval_days"])), 2))
    annual_mg_per_patient = round(float(sim["regimen"]["dose_mg"]) * doses_per_year, 2)
    validation_plan = [
        f"Measure human plasma/serum stability t1/2 (LC-MS) & protein binding fu; target t1/2 >= {max(1.0, round(th_h * 0.5, 1))} h.",
        f"Run primary human target-cell 4PL potency assay ({sim['pd_biomarker']}; omics-analyst la_dose_response) to replace assumed EC50/IC50={sim['parameters']['pd_ec50_nm']} nM.",
        f"Execute single- and repeat-dose PK/PD study in {scaling['recommended_preclinical_species']['primary']} (NCA via omics-analyst la_pk_nca; anonymized local tables only).",
        f"Verify top sensitivity driver ({sens['top_sensitivity_driver']}) and tissue distribution ratio Kp_{target_tissue}={kp_tgt}.",
    ]
    falsification_triggers_wp04_wp06 = [
        f"Revoke WP-04/WP-06 conditional_pass if measured human serum t1/2 falls >5x below predicted ({th_h} h).",
        f"Revoke WP-06 delivery choice ({deliv_route}) if measured cellular endosomal escape or target-tissue Kp falls >3x below model assumption.",
        "Revoke G6 conditional_pass if preclinical tox NOAEL yields safety margin <3x vs projected human clinical dose.",
    ]

    wp08_handoff = {
        "schema_version": "craftbio-wp07-to-wp08-cmc-handoff/1.0",
        "descriptor_only": True,
        "no_purchasing_or_wet_execution": True,
        "candidate_id": cid,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "g6_decision": g6_decision,
        "projected_clinical_regimen": sim["regimen"],
        "projected_annual_api_mg_per_patient": annual_mg_per_patient,
        "sc_injection_volume_note": (
            f"Projected SC dose {sim['regimen']['dose_mg']} mg requires concentration >= {round(sim['regimen']['dose_mg'] / 1.5, 2)} mg/mL for <=1.5 mL single injection."
            if sim["regimen"]["route"] == "sc"
            else f"IV administration ({sim['regimen']['dose_mg']} mg); sterile dilution & stability in infusion bag required."
        ),
        "pk_stability_requirements": {
            "target_plasma_t_half_h": th_h,
            "target_tissue": target_tissue,
            "delivery_route_class": deliv_route,
            "repeat_dosing_feasible": bool(w6_inputs.get("repeat_dosing_feasible", True)),
        },
        "feedback_to_wp04_wp06_falsification_triggers": falsification_triggers_wp04_wp06,
        "calibration_status": "uncalibrated_pending_wp02",
    }
    wp08_handoff["handoff_sha256"] = canonical_sha256_hex(wp08_handoff)

    dossier: dict[str, Any] = {
        "schema_version": "craftbio-wp07-candidate-pkpd-dossier/1.0",
        "descriptor_only": True,
        "candidate_id": cid,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "target_tissue": target_tissue,
        "upstream_g4_decision": up["g4_decision"],
        "upstream_delivery_criterion": deliv_crit,
        "upstream_wp06_handoff_sha256": (wp06_handoff or {}).get("handoff_sha256"),
        "g6_decision": g6_decision,
        "g6_reasons": g6_reasons,
        "counts": {k: len(v) for k, v in by_verdict.items()},
        "endpoints_by_verdict": by_verdict,
        "uncalibrated_or_conditional_endpoints": sorted(set(uncal_eps)),
        "endpoint_results": [ep.to_dict() for ep in pkpd_endpoints],
        "pbpk_simulation": sim,
        "sensitivity_and_uncertainty": sens,
        "interspecies_scaling": scaling,
        "admetcraft_small_mol_component_check": admet_comp,
        "experimental_validation_plan": validation_plan,
        "wp08_cmc_handoff": wp08_handoff,
    }
    if use_track2_pk_calibration:
        alb_flag = bool(w6_inputs.get("albumin_binding_flag", False)) or modality == "peptide_lipopeptide"
        dossier["track2b_calibrated_thalf"] = predict_pbpk_thalf_track2_calibrated(
            raw_t_half_h=th_h,
            modality=modality,
            albumin_binding_flag=alb_flag,
        )
    dossier["dossier_sha256"] = canonical_sha256_hex(dossier)
    return dossier


def run_pilot_wp07_g6(
    *,
    pilot_slug: str,
    candidates_path: Path,
    wp06_handoff_path: Path | None,
    wp06_g4_assessment_path: Path | None,
    out_dir: Path,
    allowlist_path: Any = None,
    date: str = "2026-12-25T14:15:00Z",
) -> dict[str, Any]:
    """Run WP-07 PK/PD & Gate G6 over a pilot, consuming its WP-06 handoff and emitting SHA-256 ledger."""
    al = load_allowlist(allowlist_path)
    candidates = json.loads(candidates_path.read_text(encoding="utf-8"))
    for c in candidates:
        enforce_scope(c.get("human_target"), c.get("indication"), allowlist_path=allowlist_path)
        val = validate_entity(c, "TherapeuticCandidate", allowlist=al)
        if not val.valid:
            raise ValueError(f"invalid WP-01 candidate '{c.get('id')}': {val.errors}")

    ho_by_id: dict[str, dict[str, Any]] = {}
    if wp06_handoff_path and wp06_handoff_path.is_file():
        ho_bundle = json.loads(wp06_handoff_path.read_text(encoding="utf-8"))
        ho_by_id = {h["candidate_id"]: h for h in (ho_bundle.get("handoffs") or [])}

    g4_by_id: dict[str, dict[str, Any]] = {}
    if wp06_g4_assessment_path and wp06_g4_assessment_path.is_file():
        g4_doc = json.loads(wp06_g4_assessment_path.read_text(encoding="utf-8"))
        g4_by_id = {c["candidate_id"]: c for c in (g4_doc.get("candidates") or [])}

    dossiers: list[dict[str, Any]] = []
    for c in candidates:
        cid = c["id"]
        dossiers.append(
            assess_candidate_pkpd(
                candidate=c,
                wp06_handoff=ho_by_id.get(cid),
                g4_candidate_eval=g4_by_id.get(cid),
                allowlist_path=allowlist_path,
            )
        )

    n_pass = sum(1 for d in dossiers if d["g6_decision"] == "pass")
    n_cond = sum(1 for d in dossiers if d["g6_decision"] == "conditional_pass")
    n_fail = sum(1 for d in dossiers if d["g6_decision"] == "fail")
    camp_dec = (
        "pass"
        if (n_pass > 0 and n_fail == 0 and n_cond == 0)
        else ("conditional_pass" if (n_pass + n_cond) > 0 else "fail")
    )

    out_dir.mkdir(parents=True, exist_ok=True)

    # Emit WP-01 SHA-256 ledger (ModelCard + EvidenceItems + GateDecisions G6)
    ledger_path = out_dir / "g6_pkpd_ledger.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()

    author = "CraftBio WP-07 PBPK/PD & Gate G6 Pipeline"
    primary_target = dossiers[0]["human_target"]
    primary_ind = dossiers[0]["indication"]
    modalities = sorted({d["modality"] for d in dossiers})
    mc_id = f"MC-WP07-PKPD-{pilot_slug.upper()}"

    mc_doc: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": mc_id,
        "engine": "CraftBio WP-07 7-Compartment Physiological PBPK + QSS TMDD + Nucleic PD + Interspecies Scaling",
        "version": "wp07-1.0.0 (consumes WP-06 handoff_wp07_wp08.json; AdmetCraft hard-excluded on peptides)",
        "dataset": {
            "name": "Davies & Morris 1993 physiology + WP-02 peptides_halflife_regression_v1 + WP-07 pk_modality_literature_anchors_v1",
            "version": "1.0.0",
            "source": "pkpd/wp07/calibration/baseline_pk_calibration.json",
            "data_tier": "synthetic",
            "split_strategy": "scaffold_and_kmer_jaccard_cluster (t1/2 only; PD/escape/EC50 uncalibrated_pending_wp02)",
        },
        "applicability_domain": {
            "modalities": modalities,
            "indications": sorted({d["indication"] for d in dossiers}),
            "human_targets": sorted({d["human_target"] for d in dossiers}),
            "description": "Mechanistic human 70 kg PBPK/PD/TMDD consuming WP-06 delivery inputs; exposure-response and delivery proxies remain uncalibrated_pending_wp02.",
            "out_of_domain_policy": "abstain",
        },
        "calibration_coverage": {
            "calibrated": False,
            "method": "Terminal t1/2 conditionally evaluated in craftbio-bench on small literature cohorts (n=12..14); EC50/IC50, endosomal escape, tissue Kp and ADA are uncalibrated_pending_wp02 -> blocks unconditional G6 pass.",
            "coverage_pct": None,
            "ece": None,
            "abstention_rate": 0.0,
            "benchmark_ref": "pkpd/wp07/calibration/baseline_pk_calibration.json",
        },
        "limits": [
            "Consumes WP-06 delivery proxies marked uncalibrated_pending_wp02 -> never forces unconditional G6 pass.",
            "AdmetCraft QSAR is hard-excluded on peptides (WP-02 FAIL) and restricted solely to small-molecule lipid/linker fragments inside AD.",
            "Candidate-specific EC50/IC50, endosomal escape fraction (<1-5%), tissue Kp, and clinical ADA/NAb require experimental validation (G7 / omics-analyst la_pk_nca & la_dose_response).",
            "Descriptor/PNT only: zero purchasing, clinical dosing prescription, or wet-lab execution.",
        ],
        "gate_ref": "G6",
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp07_g6_pkpd:{pilot_slug}",
            "sha256": "0" * 64,
            "tool": "craftbio-pkpd",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
    }
    mc_doc["provenance"]["sha256"] = canonical_sha256_hex(
        {k: v for k, v in mc_doc.items() if k != "provenance"}
    )
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP07-MC-{pilot_slug.upper()}",
        entity_type="ModelCard",
        payload=mc_doc,
        author=author,
        date=date,
        source=f"wp07_g6_pkpd:{pilot_slug}",
        allowlist=al,
    )

    ev_refs: list[str] = []
    for d in dossiers:
        cid = d["candidate_id"]
        g6_dec = d["g6_decision"]
        is_neg = g6_dec == "fail"
        ev_id = f"EV-WP07-G6-{cid}"
        ev_refs.append(ev_id)
        pk = d["pbpk_simulation"]["pk_summary"]
        pd = d["pbpk_simulation"]["pd_summary"]

        ev_item = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": ev_id,
            "indication": d["indication"],
            "human_target": d["human_target"],
            "type": "predicted",
            "value": g6_dec,
            "unit": "g6_pkpd_verdict",
            "source": f"wp07_g6_pkpd:{pilot_slug}:{cid}",
            "tool": "craftbio-pkpd",
            "tool_version": "1.0.0",
            "sha256": d["dossier_sha256"],
            "date": date,
            "interpretation": (
                f"G6={g6_dec} (upstream G4={d['upstream_g4_decision']}, delivery={d['upstream_delivery_criterion']}); "
                f"t1/2={pk['t_half_systemic_h']}h, Kp_{d['target_tissue']}={pk['target_tissue_to_plasma_auc_ratio']}, "
                f"peak_PD={pd['peak_effect_pct']}%, trough_PD={pd['trough_effect_last_interval_pct']}%; "
                f"{'; '.join(d['g6_reasons'])}"
            ),
            "model_card_ref": mc_id,
            "gate_ref": "G6",
            "is_negative_result": is_neg,
            "provenance_author": author,
            "uncertainty_note": f"trough_PD_P5_P50_P95={d['sensitivity_and_uncertainty']['uncertainty_envelope_p5_p50_p95']['trough_pd_pct']}; uncalibrated={d['uncalibrated_or_conditional_endpoints']}",
            "synthetic_pilot": True,
        }
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP07-EV-{cid}",
            entity_type="EvidenceItem",
            payload=ev_item,
            author=author,
            date=date,
            source=f"wp07_g6_pkpd:{pilot_slug}:{cid}",
            allowlist=al,
        )

        gd_cand: dict[str, Any] = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-WP07-G6-{cid}",
            "gate": "G6",
            "decision": g6_dec,
            "criterion": (
                "PBPK mass-balance, modality PD/TMDD, exposure-response margin & interspecies translation evaluated "
                "consuming WP-06 handoff; hard G4/G6 failures yield fail, uncalibrated proxies block unconditional pass."
            ),
            "evidence_refs": [ev_id, mc_id],
            "responsible": "CraftBio Human PK/PD & Translational Lead",
            "date": date,
            "indication": d["indication"],
            "human_target": d["human_target"],
            "candidate_id": cid,
            "provenance": {
                "author": author,
                "date": date,
                "source": f"wp07_g6_pkpd:{pilot_slug}:{cid}",
                "tool": "craftbio-pkpd",
                "tool_version": "1.0.0",
            },
            "rationale": "; ".join(d["g6_reasons"]),
            "compliance_gate_verified": True,
            "synthetic_pilot": True,
        }
        gd_cand["sha256"] = canonical_sha256_hex(gd_cand)
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP07-GD-{cid}",
            entity_type="GateDecision",
            payload=gd_cand,
            author=author,
            date=date,
            source=f"wp07_g6_pkpd:{pilot_slug}:{cid}",
            allowlist=al,
        )

    gd_camp: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"GD-WP07-G6-CAMPAIGN-{pilot_slug.upper()}",
        "gate": "G6",
        "decision": camp_dec,
        "criterion": (
            "Campaign Gate G6 over WP-06 handoff candidates; preserves all G4/G6 failures and blocks "
            "unconditional pass while WP-06 delivery and WP-07 PD proxies remain uncalibrated_pending_wp02."
        ),
        "evidence_refs": ev_refs + [mc_id],
        "responsible": "CraftBio Human PK/PD & Translational Lead",
        "date": date,
        "indication": primary_ind,
        "human_target": primary_target,
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp07_g6_campaign:{pilot_slug}",
            "tool": "craftbio-pkpd",
            "tool_version": "1.0.0",
        },
        "rationale": (
            f"Pilot '{pilot_slug}' ({primary_target}/{primary_ind}): total={len(dossiers)}, "
            f"g6_pass={n_pass}, g6_conditional_pass={n_cond}, g6_fail={n_fail} (all negatives preserved)."
        ),
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }
    gd_camp["sha256"] = canonical_sha256_hex(gd_camp)
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP07-GD-CAMPAIGN-{pilot_slug.upper()}",
        entity_type="GateDecision",
        payload=gd_camp,
        author=author,
        date=date,
        source=f"wp07_g6_campaign:{pilot_slug}",
        allowlist=al,
    )

    ver = verify_ledger_file(ledger_path, allowlist=al)
    if not ver.valid:
        raise RuntimeError(f"WP-07 G6 ledger failed verification: {ver.errors}")

    ledger_info = {
        "path": ledger_path.name,
        "verified": ver.valid,
        "entries_checked": ver.entries_checked,
        "negative_results_preserved": ver.negative_results_preserved,
        "gate_decisions_preserved": ver.gate_decisions_preserved,
        "final_chain_sha256": ver.final_chain_sha256,
    }

    # Write candidate dossiers JSON, flat CSV matrix, WP-08 handoff JSON/MD, and Markdown PK/PD report
    (out_dir / "pkpd_dossiers.json").write_text(
        json.dumps(
            {
                "schema_version": "craftbio-wp07-pilot-dossiers/1.0",
                "pilot_slug": pilot_slug,
                "campaign_g6_decision": camp_dec,
                "counts": {"total": len(dossiers), "g6_pass": n_pass, "g6_conditional_pass": n_cond, "g6_fail": n_fail},
                "dossiers": dossiers,
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )

    csv_rows: list[dict[str, Any]] = []
    for d in dossiers:
        pk = d["pbpk_simulation"]["pk_summary"]
        pd = d["pbpk_simulation"]["pd_summary"]
        reg = d["pbpk_simulation"]["regimen"]
        csv_rows.append(
            {
                "candidate_id": d["candidate_id"],
                "modality": d["modality"],
                "target_tissue": d["target_tissue"],
                "upstream_g4": d["upstream_g4_decision"],
                "g6_decision": d["g6_decision"],
                "route": reg["route"],
                "dose_mg": reg["dose_mg"],
                "interval_days": reg["interval_days"],
                "t_half_h": pk["t_half_systemic_h"],
                "kp_target_tissue": pk["target_tissue_to_plasma_auc_ratio"],
                "peak_pd_pct": pd["peak_effect_pct"],
                "trough_pd_pct": pd["trough_effect_last_interval_pct"],
                "safety_margin_x": pd["safety_margin_ratio_vs_class_ceiling"],
                "top_driver": d["sensitivity_and_uncertainty"]["top_sensitivity_driver"],
                "primary_species": d["interspecies_scaling"]["recommended_preclinical_species"]["primary"],
                "mass_conserved": d["pbpk_simulation"]["mass_balance_audit"]["mass_conserved"],
            }
        )
    with (out_dir / "g6_pkpd_matrix.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        for row in csv_rows:
            w.writerow(row)

    wp08_bundle = {
        "schema_version": "craftbio-wp07-wp08-handoff-bundle/1.0",
        "descriptor_only": True,
        "no_purchasing_or_wet_execution": True,
        "pilot_slug": pilot_slug,
        "campaign_g6_decision": camp_dec,
        "n_candidates": len(dossiers),
        "handoffs": [d["wp08_cmc_handoff"] for d in dossiers],
    }
    wp08_bundle["bundle_sha256"] = canonical_sha256_hex(wp08_bundle)
    (out_dir / "handoff_wp08_cmc.json").write_text(
        json.dumps(wp08_bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # Render readable Markdown PK/PD & Gate G6 report
    md_lines = [
        f"# Ficha de Dosis, PBPK/PD y Gate G6 (WP-07) — `{pilot_slug}`",
        "",
        f"- **Diana / Indicación:** `{primary_target}` / `{primary_ind}`",
        f"- **Decisión de campaña Gate G6:** **`{camp_dec}`** (`pass={n_pass}`, `conditional_pass={n_cond}`, `fail={n_fail}` / `{len(dossiers)}`)",
        f"- **Ledger WP-01:** `{ledger_info['path']}` (`verified={ledger_info['verified']}`, `entries={ledger_info['entries_checked']}`, `negatives={ledger_info['negative_results_preserved']}`, `gates={ledger_info['gate_decisions_preserved']}`, `chain={ledger_info['final_chain_sha256']}`)",
        "- **Separación de evidencia:** conservación de masa ODE es `computed` (`<1e-6`); `t1/2` tiene calibración condicional en `craftbio-bench`; EC50/IC50, escape endosomal y proxies de entrega WP-06 permanecen `uncalibrated_pending_wp02` (bloquean `pass` incondicional).",
        "",
        "| Candidato | Modalidad | G4→G6 | Régimen | t1/2 (h) | Kp diana | PD pico / valle (%) | Margen | Especie | Driver sensibilidad |",
        "| :--- | :--- | :---: | :--- | ---: | ---: | :---: | ---: | :--- | :--- |",
    ]
    for r in csv_rows:
        md_lines.append(
            f"| `{r['candidate_id']}` | `{r['modality']}` | `{r['upstream_g4']}` → **{r['g6_decision']}** | `{r['dose_mg']} mg {r['route'].upper()} q{r['interval_days']}d` | {r['t_half_h']} | {r['kp_target_tissue']} | {r['peak_pd_pct']} / {r['trough_pd_pct']} | {r['safety_margin_x']}x | `{r['primary_species']}` | `{r['top_driver']}` |"
        )
    (out_dir / "pkpd_report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    summary: dict[str, Any] = {
        "schema_version": "craftbio-wp07-g6-summary/1.0",
        "pilot_slug": pilot_slug,
        "human_targets": sorted({d["human_target"] for d in dossiers}),
        "indications": sorted({d["indication"] for d in dossiers}),
        "campaign_g6_decision": camp_dec,
        "counts": {"total": len(dossiers), "g6_pass": n_pass, "g6_conditional_pass": n_cond, "g6_fail": n_fail},
        "handoff_wp08_sha256": wp08_bundle["bundle_sha256"],
        "ledger": ledger_info,
    }
    summary["summary_sha256"] = canonical_sha256_hex(summary)
    (out_dir / "g6_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return summary


def run_all_five_pilots_wp07(
    *,
    out_root: Path | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Run WP-07 calibration + Gate G6 PBPK/PD over all 5 pilots consuming their WP-06 handoffs."""
    root = _repo_root()
    cal = run_wp07_pk_calibration(allowlist_path=allowlist_path)
    target_root = out_root or (root / "pkpd" / "wp07" / "pilots")
    results: dict[str, Any] = {}
    for slug, cand_rel, _ in EXISTING_PILOTS_MANIFEST:
        wp06_dir = root / "delivery" / "wp06" / "pilots" / slug
        res = run_pilot_wp07_g6(
            pilot_slug=slug,
            candidates_path=root / cand_rel,
            wp06_handoff_path=wp06_dir / "handoff_wp07_wp08.json",
            wp06_g4_assessment_path=wp06_dir / "g4_with_delivery_assessment.json",
            out_dir=target_root / slug,
            allowlist_path=allowlist_path,
        )
        results[slug] = res

    index: dict[str, Any] = {
        "schema_version": "craftbio-wp07-pilots-index/1.0",
        "calibration_canonical_sha256": cal["calibration_canonical_sha256"],
        "pilots_evaluated": len(results),
        "pilots": results,
    }
    index["index_sha256"] = canonical_sha256_hex(index)
    target_root.mkdir(parents=True, exist_ok=True)
    (target_root / "pilots_g6_index.json").write_text(
        json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return index
