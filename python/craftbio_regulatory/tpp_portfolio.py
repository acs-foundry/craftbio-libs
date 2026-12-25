"""WP-09 Competitive TPP & Explainable Multi-Criteria Portfolio Comparison (No Opaque Single Score).

Operationalizes step 8 of `researchfw-translational-regulatory-strategy`:
- Builds structured Target Product Profiles (TPP) per pilot linking WP-04/06/07/08 findings,
  WP-07 falsification triggers, and cited public ClinicalTrials.gov / EuropePMC comparators.
- Compares portfolio pilots via transparent thresholded criteria (`pass | conditional | high_risk | pending_data`)
  and explicit sensitivity analysis (`base | optimista | pesimista`) with uncertainty notes.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.connectors import query_public_connector
from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    assert_wp09_invariants,
    enforce_wp09_scope_and_modality,
)

_SOC_DIFFERENTIATION_NOTES: dict[str, dict[str, Any]] = {
    "peptide_glp1r_diabetes": {
        "standard_of_care_benchmark": "Once-weekly SC semaglutide (Ozempic/Wegovy, SUSTAIN-1 NCT02054897) and dual GIP/GLP-1R tirzepatide (Mounjaro, SURPASS-1 NCT03954834); oral semaglutide (Rybelsus).",
        "differentiation_bar": "Very high commercial bar: QD cyclic peptide (PEP-GLP1R-012) is clinically uncompetitive vs QW semaglutide/tirzepatide; lipopeptide QW candidates (PEP-GLP1R-015/016, 17.9 g/a gross, $178k CMC est.) match QW dosing frequency but require differentiated efficacy/tolerability or dual-agonist/oral profile.",
        "differentiation_status": "high_risk",
        "key_clinical_comparators": ["NCT02054897", "NCT03954834", "NCT04822181", "NCT04166773"],
    },
    "nucleic_pnpla3_masld": {
        "standard_of_care_benchmark": "Oral daily resmetirom (Rezdiffra, FDA approved Mar 2024, MAESTRO-NASH NCT03900429) for broad MASH F2-F3; clinical PNPLA3 genetic precision competitors AZD2693 (GalNAc-ASO, FORTUNA Ph2b NCT05809934) and JNJ-75220795/ARO-PNPLA3 (GalNAc-siRNA, Ph1 NCT04844450).",
        "differentiation_bar": "Moderate-to-high bar in genetically enriched PNPLA3 I148M homozygous/carrier MASH: GalNAc-siRNA offers quarterly/monthly SC durability and low CMC burden ($404k est.), while LNP somatic editing offers potentially durable single-course intervention but higher IP/safety hurdle.",
        "differentiation_status": "conditional",
        "key_clinical_comparators": ["NCT03900429", "NCT05809934", "NCT04844450"],
    },
    "mrna_fgf21_masld": {
        "standard_of_care_benchmark": "Oral resmetirom (Rezdiffra, NCT03900429) plus late-stage Phase 3 protein biologics pegozafermin (ENLIGHTEN NCT06318169, QW/Q2W SC) and efruxifermin (SYNCHRONY NCT06215716, QW SC).",
        "differentiation_bar": "High bar: chronic repeat IV LNP-mRNA/circRNA/saRNA faces steep dosing-convenience, CARPA/anti-PEG tolerability, and CMC cost ($990k-$1.24M est.) hurdles versus QW/Q2W SC Fc-FGF21/glycoPEG-FGF21 proteins unless circRNA achieves multi-week durability at low LNP lipid load.",
        "differentiation_status": "high_risk",
        "key_clinical_comparators": ["NCT03900429", "NCT06318169", "NCT06215716"],
    },
    "somatic_editing_pnpla3_masld": {
        "standard_of_care_benchmark": "Rezdiffra (NCT03900429) + repeat-dose PNPLA3 GalNAc-ASO (AZD2693 NCT05809934) and GalNAc-siRNA (JNJ-75220795 NCT04844450).",
        "differentiation_bar": "Potentially transformative single-dose durable hepatic allele silencing/correction for homozygous PNPLA3 I148M MASH, but requires proving superior risk-benefit over reversible GalNAc-siRNA, solving multi-layer LNP+CRISPR/BE/PE IP, and passing FDA Jan 2024 Genome Editing safety/LTFU bar.",
        "differentiation_status": "conditional",
        "key_clinical_comparators": ["NCT03900429", "NCT05809934", "NCT04844450"],
    },
    "aptamer_vegfa_diabetes": {
        "standard_of_care_benchmark": "Intravitreal anti-VEGF/Ang-2 bispecific faricimab (Vabysmo, YOSEMITE NCT03622580, Q8W-Q16W) and aflibercept / Eylea HD (VIVID-DME NCT01331681, Q8W-Q16W).",
        "differentiation_bar": "Very high durability bar in diabetic macular edema (DME): historical pegaptanib (Macugen, VEGF165-only aptamer) was clinically superseded by pan-VEGF/Ang-2 biologics; truncated PEGylated aptamer must demonstrate pan-isoform potency, >=Q12W intravitreal durability, and clear safety/CMC edge.",
        "differentiation_status": "high_risk",
        "key_clinical_comparators": ["NCT03622580", "NCT01331681"],
    },
}


def build_competitive_tpp(
    *,
    pilot_slug: str,
    target: str,
    indication: str,
    lead_candidate: dict[str, Any],
    wp07_handoff: dict[str, Any] | None,
    wp08_summary: dict[str, Any] | None,
    fto_result: dict[str, Any],
    guidance_map: dict[str, Any],
    connector_mode: str = "offline_snapshot",
    clinical_snapshot_path: Path | None = None,
    allowlist_path: Any = None,
    consulted_at: str = "2026-12-25T16:00:00Z",
) -> dict[str, Any]:
    """Build structured competitive TPP sheet linked to WP-04/06/07/08 & public trial/literature snapshots."""
    modality = str(lead_candidate["modality"])
    scope_res = enforce_wp09_scope_and_modality(
        target=target, indication=indication, modality=modality, allowlist_path=allowlist_path
    )

    ct_resp = query_public_connector(
        connector_id="clinicaltrials_gov",
        query_terms=[target, indication],
        mode=connector_mode,
        snapshot_path=clinical_snapshot_path,
        consulted_at=consulted_at,
    )
    lit_resp = query_public_connector(
        connector_id="europepmc",
        query_terms=[target, indication],
        mode=connector_mode,
        snapshot_path=clinical_snapshot_path,
        consulted_at=consulted_at,
    )

    soc_meta = _SOC_DIFFERENTIATION_NOTES.get(
        pilot_slug,
        {
            "standard_of_care_benchmark": f"Public standard-of-care comparators for human {target} in {indication} (see cited ClinicalTrials.gov records).",
            "differentiation_bar": "Requires experimental validation of efficacy, durability, and CMC cost vs current clinical standard of care.",
            "differentiation_status": "conditional",
            "key_clinical_comparators": [r["record_id"] for r in ct_resp["records"][:3]],
        },
    )

    reg = (wp07_handoff or {}).get("projected_clinical_regimen") or {}
    falsif = list((wp07_handoff or {}).get("feedback_to_wp04_wp06_falsification_triggers") or [])
    budget_rng = (wp08_summary or {}).get("lead_budget_usd_range_estimate") or []

    tpp: dict[str, Any] = {
        "schema_version": "craftbio-wp09-competitive-tpp/1.0",
        "descriptor_only": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "pilot_slug": pilot_slug,
        "lead_candidate_id": lead_candidate["id"],
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "consulted_at": consulted_at,
        "tpp_attributes": {
            "target_population": (
                "Genetically stratified adult PNPLA3 I148M carrier/homozygous MASLD/MASH (F2-F3)"
                if target == "PNPLA3"
                else (
                    "Adult MASLD/MASH patients with moderate-to-advanced fibrosis (F2-F3)"
                    if indication == "MASLD"
                    else (
                        "Adult diabetic macular edema (DME) / diabetic retinopathy patients"
                        if target == "VEGFA"
                        else f"Adult {indication} patients targeting human {target}"
                    )
                )
            ),
            "projected_regimen_wp07": {
                "route": reg.get("route", "unspecified"),
                "dose_mg": reg.get("dose_mg"),
                "interval_days": reg.get("interval_days"),
                "annual_api_mg_per_patient": (wp07_handoff or {}).get("projected_annual_api_mg_per_patient"),
                "evidence_type": "predicted",
                "calibration_status": (wp07_handoff or {}).get("calibration_status", "uncalibrated_pending_wp02"),
            },
            "durability_profile": (
                "Potentially durable somatic hepatic edit (months-years; requires G7 & LTFU confirmation)"
                if modality.startswith("somatic_")
                else (
                    "Multi-week RISC hepatic silencing (monthly/quarterly SC projected)"
                    if modality == "sirna_galnac"
                    else f"Repeat dosing per WP-07 PK/PD projection (interval={reg.get('interval_days')} d; uncalibrated_pending_wp02)"
                )
            ),
            "standard_of_care_benchmark": soc_meta["standard_of_care_benchmark"],
            "competitive_advantage_and_bar": soc_meta["differentiation_bar"],
            "differentiation_status": soc_meta["differentiation_status"],
            "cmc_summary_wp08": {
                "lead_route_id": (wp08_summary or {}).get("lead_route_id"),
                "g8_decision": (wp08_summary or {}).get("campaign_g8_decision"),
                "budget_usd_min_base_high_assumption": budget_rng,
                "coa_status": "pending_measurement",
            },
            "ip_fto_summary_wp09": {
                "fto_risk_label": fto_result["fto_risk_label"],
                "matched_patent_families": [p["record_id"] for p in fto_result["matched_patent_families"]],
                "requires_patent_counsel": True,
            },
            "regulatory_pathway_summary_wp09": guidance_map["pathway_classification"],
            "wp07_falsification_triggers": falsif,
            "critical_missing_data_for_g7": [
                "Wet-lab potency (IC50/EC50), primary human hepatocyte/islet functional response, and target engagement.",
                "Measured human serum/plasma stability, endosomal escape / tissue Kp, and innate cytokine / ADA immunogenicity.",
                "Non-GMP feasibility synthesis batch replacing CoA pending_measurement and validating yield/impurity assumptions.",
                "Formal patent attorney FTO clearance (sequence & Markush) and FDA pre-IND / EMA Scientific Advice alignment.",
            ],
        },
        "public_clinical_comparators": {
            "connector_status": ct_resp["status"],
            "query_sha256": ct_resp["query_sha256"],
            "response_sha256": ct_resp["response_sha256"],
            "records": ct_resp["records"],
        },
        "public_literature_context": {
            "connector_status": lit_resp["status"],
            "query_sha256": lit_resp["query_sha256"],
            "response_sha256": lit_resp["response_sha256"],
            "records": lit_resp["records"],
        },
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    tpp["tpp_sha256"] = canonical_sha256_hex(tpp)
    assert_wp09_invariants(tpp)
    return tpp


def compare_portfolio_explainable(
    *,
    pilot_bundles: list[dict[str, Any]],
) -> dict[str, Any]:
    """Explainable multi-criteria portfolio comparison with base/optimista/pesimista sensitivity (NO opaque single score)."""
    rows: list[dict[str, Any]] = []
    for b in pilot_bundles:
        slug = b["pilot_slug"]
        tpp = b["tpp"]
        fto = b["fto"]
        gm = b["guidance_map"]
        wp08 = b["wp08_summary"]
        g9_dec = b["campaign_g9_decision"]

        budget_rng = wp08.get("lead_budget_usd_range_estimate") or [0.0, 0.0, 0.0]
        base_usd = float(budget_rng[1]) if len(budget_rng) >= 2 else 0.0
        min_usd = float(budget_rng[0]) if len(budget_rng) >= 1 else 0.0
        high_usd = float(budget_rng[2]) if len(budget_rng) >= 3 else 0.0

        diff_stat = tpp["tpp_attributes"]["differentiation_status"]
        fto_risk = fto["fto_risk_label"]
        still_pend = gm["pending_wp09_summary"]["still_pending"]

        # 6 transparent thresholded criteria (NEVER collapsed into an opaque scalar score)
        criteria = {
            "clinical_differentiation_vs_soc": {
                "status": diff_stat,
                "reason": tpp["tpp_attributes"]["competitive_advantage_and_bar"],
            },
            "pkpd_and_delivery_readiness": {
                "status": "pending_data",
                "reason": "WP-06 delivery proxies and WP-07 EC50/Kp/ADA remain uncalibrated_pending_wp02 (t1/2 calibrated on n=12-14); bound to WP-07 falsification triggers.",
            },
            "cmc_manufacturability_and_budget": {
                "status": "conditional" if base_usd <= 750000.0 else "high_risk",
                "reason": f"Route={wp08.get('lead_route_id')}, base_est=${base_usd:,.0f} USD (min=${min_usd:,.0f}, high=${high_usd:,.0f}; assumption, NOT quote); CoA=pending_measurement.",
            },
            "fto_ip_encumbrance": {
                "status": "high_risk" if fto_risk in ("high", "not_searched") else "conditional",
                "reason": f"Preliminary FTO risk='{fto_risk}' ({fto['n_public_patent_families_matched']} public patent families matched); formal patent counsel FTO mandatory.",
            },
            "regulatory_pathway_clarity": {
                "status": "conditional" if still_pend <= 1 else "high_risk",
                "reason": f"Applicable guidances={gm['applicable_guidances_count']}; pending_wp09 resolved_by_source={gm['pending_wp09_summary']['resolved_by_source']}, still_pending={still_pend}.",
            },
            "experimental_validation_gap_g7": {
                "status": "pending_data",
                "reason": "Gate G7 wet-lab potency, specificity, PK/PD, and non-GMP feasibility batch not yet executed.",
            },
        }

        # Deterministic scenario sensitivity (base | optimista | pesimista)
        if slug == "nucleic_pnpla3_masld":
            scenarios = {
                "base": {
                    "recommendation": "prioritize_galnac_sirna_for_g7_and_attorney_fto",
                    "assumptions": "GalNAc-siRNA track ($404k base CMC est.) avoids LNP+CRISPR stacking; requires attorney FTO on Alnylam US9290760 & PNPLA3 sequence patents.",
                },
                "optimista": {
                    "recommendation": "advance_galnac_sirna_and_evaluate_editing_backup",
                    "assumptions": "Min CMC budget ($280k-$585k), non-overlapping GalNAc chemistry viable, and G7 primary hepatocyte knockdown >=80% confirmed.",
                },
                "pesimista": {
                    "recommendation": "hold_pending_galnac_design_around_and_sequence_fto",
                    "assumptions": "Dense PNPLA3 siRNA/ASO sequence claims (AZD2693/ARO-PNPLA3) or high CMC cost ($1.46M LNP) block commercial differentiation without licensing.",
                },
            }
        elif slug == "peptide_glp1r_diabetes":
            scenarios = {
                "base": {
                    "recommendation": "pivot_lead_from_cyclic_qd_to_lipopeptide_qw_before_g7",
                    "assumptions": "Cyclic QD lead ($680k est.) loses on dosing convenience vs QW semaglutide/tirzepatide; lipopeptide QW ($178k est., 17.9 g/a) is CMC-superior but requires differentiation & US8129343 FTO review.",
                },
                "optimista": {
                    "recommendation": "advance_lipopeptide_qw_to_g7_targeting_post_2031_or_differentiated_tpp",
                    "assumptions": "Min SPPS cost ($116k lipopeptide), G7 potency/selectivity verified, and clean sequence/linker design-around outside US8129343.",
                },
                "pesimista": {
                    "recommendation": "deprioritize_monovalent_glp1r_vs_dual_triple_incretin_soc",
                    "assumptions": "Monovalent GLP1R peptide cannot clear Phase 3 bar set by tirzepatide/next-gen multi-agonists; high risk of commercial obsolescence.",
                },
            }
        elif slug == "somatic_editing_pnpla3_masld":
            scenarios = {
                "base": {
                    "recommendation": "conditional_g7_specificity_benchmark_after_ip_licensing_assessment",
                    "assumptions": "High multi-layer IP encumbrance (LNP + CRISPR/BE/PE US8697359/US10113163/US11447770) and FDA Jan 2024 Genome Editing off-target/LTFU bar; high upside if durable single-dose.",
                },
                "optimista": {
                    "recommendation": "advance_base_or_prime_editor_if_g7_shows_clean_genome_wide_specificity",
                    "assumptions": "Licenseable nuclease/LNP path secured, GUIDE-seq/CHANGE-seq confirms zero translocations/off-targets, and durable I148M correction outperforms repeat GalNAc-siRNA.",
                },
                "pesimista": {
                    "recommendation": "hold_editing_and_reallocate_to_reversible_pnpla3_galnac_sirna",
                    "assumptions": "Stacked royalties (LNP + editor) + $1.46M high CMC + FDA LTFU burden make irreversible editing unfavorable vs reversible GalNAc-siRNA.",
                },
            }
        elif slug == "mrna_fgf21_masld":
            scenarios = {
                "base": {
                    "recommendation": "design_around_cleancap_pie_and_test_circrna_durability_in_g7_before_scaleup",
                    "assumptions": "High CMC ($990k-$1.24M est.), chronic IV LNP tolerability risk, and strong protein competitors (pegozafermin/efruxifermin QW SC) create steep TPP bar; enzymatic capping/ligation design-around needed.",
                },
                "optimista": {
                    "recommendation": "advance_circrna_if_g7_demonstrates_multi_week_expression_at_low_lnp_dose",
                    "assumptions": "circRNA achieves Q2W-Q4W hepatic FGF21 secretion with low dsRNA/CARPA and non-PIE enzymatic circularization clears MIT/Orna WO2019118919.",
                },
                "pesimista": {
                    "recommendation": "deprioritize_iv_lnp_fgf21_mrna_vs_sc_fgf21_biologics",
                    "assumptions": "Short linear mRNA half-life, high LNP cost ($1.73M high), and repeat IV burden fail to beat SC pegozafermin/efruxifermin.",
                },
            }
        else:  # aptamer_vegfa_diabetes
            scenarios = {
                "base": {
                    "recommendation": "g7_pan_vegf_potency_and_vitreous_durability_gate_before_cmc_investment",
                    "assumptions": "Truncated 24-nt aptamer lowers oligo CMC ($604k base est.) and legacy US6051698 is expired, but DME SoC bar (faricimab/Eylea HD Q12W-Q16W) is very high and intravitreal endotoxin/particulate USP <789> limits are still_pending.",
                },
                "optimista": {
                    "recommendation": "advance_truncated_peg_aptamer_if_pan_vegf_and_q12w_depot_feasible",
                    "assumptions": "G7 confirms pan-VEGF-A neutralization (not VEGF165-only), clean sequence patentability, and sustained-release intravitreal durability.",
                },
                "pesimista": {
                    "recommendation": "deprioritize_monovalent_vegfa_aptamer_vs_bispecific_faricimab",
                    "assumptions": "VEGF165-restricted potency or Q4W-Q6W dosing repeats Macugen's clinical disadvantage vs Q12W-Q16W faricimab/aflibercept.",
                },
            }

        rows.append(
            {
                "pilot_slug": slug,
                "human_target": b["human_target"],
                "indication": b["indication"],
                "lead_candidate_id": b["lead_candidate_id"],
                "lead_modality": tpp["modality"],
                "campaign_g8_decision": wp08.get("campaign_g8_decision"),
                "campaign_g9_decision": g9_dec,
                "fto_risk_label": fto_risk,
                "pending_wp09_still_pending_count": still_pend,
                "cmc_budget_usd_min_base_high_assumption": budget_rng,
                "criteria": criteria,
                "sensitivity_scenarios": scenarios,
                "uncertainty_statement": (
                    "All portfolio rankings are qualitative, criterion-by-criterion descriptors subject to high uncertainty "
                    "until Gate G7 experimental validation, formal patent-attorney FTO, and FDA/EMA pre-IND feedback."
                ),
            }
        )

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp09-portfolio-comparison/1.0",
        "descriptor_only": True,
        "opaque_single_aggregate_score_used": False,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "n_pilots_compared": len(rows),
        "evaluation_criteria_legend": [
            "clinical_differentiation_vs_soc",
            "pkpd_and_delivery_readiness",
            "cmc_manufacturability_and_budget",
            "fto_ip_encumbrance",
            "regulatory_pathway_clarity",
            "experimental_validation_gap_g7",
        ],
        "pilots": rows,
        "cross_pilot_strategic_observations": [
            "PNPLA3/MASLD (GalNAc-siRNA track within nucleic_pnpla3_masld) currently presents the clearest near-term balance of genetic stratification, moderate CMC descriptor burden ($404k base est.), and reversible safety profile—pending formal GalNAc/sequence FTO and G7 validation.",
            "GLP1R/diabetes should internally re-rank lipopeptide QW candidates (PEP-GLP1R-015/016, $178k est.) ahead of cyclic QD (PEP-GLP1R-012, $680k est.) on dosing TPP and CMC mass, while evaluating dual-agonist differentiation before any wet-lab spend.",
            "Somatic editing (PNPLA3) and FGF21 mRNA/circRNA carry high platform IP stacking (LNP + CleanCap/PIE/CRISPR) and regulatory complexity (CBER Genome Editing / repeat IV LNP); both require explicit design-around/licensing review prior to G7 scale-up.",
            "VEGFA/diabetes aptamer benefits from legacy Macugen patent expiration (US6051698A) and truncated oligo yield, but faces the steepest clinical durability hurdle against Q12W-Q16W faricimab/Eylea HD.",
        ],
    }
    out["portfolio_sha256"] = canonical_sha256_hex(out)
    assert_wp09_invariants(out)
    return out
