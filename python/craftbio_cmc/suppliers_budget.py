"""WP-08 Non-Transactional Generic Supplier-Category Catalog & Campaign Budget Estimator.

Invariants:
- // SCOPE-GUARD: ZERO transactional fields (no vendor emails, accounts, shopping carts, checkout
  URLs, purchase orders, or live commercial quotes). Validated via `assert_non_transactional_descriptor`.
- All budget numbers are explicitly labeled `order_of_magnitude_in_silico_estimate_not_a_quote`
  with min/base/high ranges, currency (USD 2026), confidence tier, and explicit assumptions.
"""

from __future__ import annotations

from typing import Any

from craftbio_cmc.guardrails import assert_non_transactional_descriptor
from craftbio_pnt.canonical import canonical_sha256_hex

# // SCOPE-GUARD: Strictly generic capability categories (zero transactional/vendor-account fields)
SUPPLIER_CATEGORY_CATALOG: dict[str, dict[str, Any]] = {
    "SPPS_Peptide_CDMO": {
        "category_id": "SPPS_Peptide_CDMO",
        "capability": "GMP Fmoc solid-phase peptide synthesis (linear, cyclic, D-aa, N-Me, stapled, lipopeptides) + RP-HPLC + lyophilization",
        "supported_routes": ["spps_fmoc_peptide"],
        "scale_envelope": "10 g (preclinical tox) to 50 kg/year (commercial)",
        "typical_lead_time_weeks_assumption": [8, 18],
        "reference_cost_band_usd_2026_assumption": {"preclinical_non_gmp": [40_000, 150_000], "phase1_gmp": [250_000, 750_000]},
        "transactional_data_absent": True,
        "source": "Public peptide CDMO industry benchmarks (assumption; NOT a quotation)",
    },
    "Recombinant_Biologics_CDMO": {
        "category_id": "Recombinant_Biologics_CDMO",
        "capability": "GMP microbial/yeast/mammalian recombinant expression (E. coli, Pichia, CHO) + chromatography polishing",
        "supported_routes": ["recombinant_expression"],
        "scale_envelope": "50 L to 2000 L bioreactors",
        "typical_lead_time_weeks_assumption": [24, 48],
        "reference_cost_band_usd_2026_assumption": {"preclinical_non_gmp": [150_000, 350_000], "phase1_gmp": [800_000, 2_200_000]},
        "transactional_data_absent": True,
        "source": "Public bioprocess CDMO benchmarks (assumption; NOT a quotation)",
    },
    "Oligo_Phosphoramidite_CDMO": {
        "category_id": "Oligo_Phosphoramidite_CDMO",
        "capability": "GMP solid-phase phosphoramidite synthesis (2'-OMe, 2'-F, 2'-MOE, LNA, PS), GalNAc/PEG conjugation, duplex annealing & TFF",
        "supported_routes": ["phosphoramidite_oligo"],
        "scale_envelope": "5 g (preclinical) to 100 kg/year (commercial)",
        "typical_lead_time_weeks_assumption": [10, 22],
        "reference_cost_band_usd_2026_assumption": {"preclinical_non_gmp": [60_000, 220_000], "phase1_gmp": [400_000, 1_300_000]},
        "transactional_data_absent": True,
        "source": "Public oligonucleotide CDMO benchmarks (assumption; NOT a quotation)",
    },
    "IVT_mRNA_LNP_CDMO": {
        "category_id": "IVT_mRNA_LNP_CDMO",
        "capability": "GMP pDNA template, T7 IVT (Cap1/m1Psi/circRNA/saRNA), dsRNA HPLC removal, microfluidic LNP formulation & aseptic fill-finish",
        "supported_routes": ["ivt_rna_plus_lnp_formulation"],
        "scale_envelope": "1 g to 500 g RNA-LNP batches",
        "typical_lead_time_weeks_assumption": [14, 28],
        "reference_cost_band_usd_2026_assumption": {"preclinical_non_gmp": [120_000, 350_000], "phase1_gmp": [750_000, 2_400_000]},
        "transactional_data_absent": True,
        "source": "Public mRNA-LNP CDMO benchmarks (assumption; NOT a quotation)",
    },
    "AAV_Viral_Vector_CDMO": {
        "category_id": "AAV_Viral_Vector_CDMO",
        "capability": "GMP suspension HEK293 / Sf9 production of existing non-replicating AAV serotypes + AEX full-capsid enrichment + rcAAV release QC",
        "supported_routes": ["governed_vector_production"],
        "scale_envelope": "50 L to 2000 L suspension bioreactors",
        "typical_lead_time_weeks_assumption": [28, 52],
        "reference_cost_band_usd_2026_assumption": {"preclinical_non_gmp": [250_000, 600_000], "phase1_gmp": [1_500_000, 4_500_000]},
        "transactional_data_absent": True,
        "source": "Public AAV gene-therapy CDMO benchmarks (assumption; NOT a quotation)",
    },
    "GMP_Analytical_QC_CRO": {
        "category_id": "GMP_Analytical_QC_CRO",
        "capability": "Independent GMP analytical method development, qualification, CoA release (HRMS, HPLC/CGE, DLS, RiboGreen, LAL, sterility, stability)",
        "supported_routes": [
            "spps_fmoc_peptide",
            "recombinant_expression",
            "phosphoramidite_oligo",
            "ivt_rna_plus_lnp_formulation",
            "governed_vector_production",
        ],
        "scale_envelope": "Method dev, release & ICH stability chambers",
        "typical_lead_time_weeks_assumption": [6, 16],
        "reference_cost_band_usd_2026_assumption": {"preclinical_non_gmp": [40_000, 120_000], "phase1_gmp": [180_000, 550_000]},
        "transactional_data_absent": True,
        "source": "Public GMP analytical CRO benchmarks (assumption; NOT a quotation)",
    },
}


def list_supplier_categories(route_id: str | None = None) -> dict[str, Any]:
    """Return generic supplier capability catalog verified to contain ZERO transactional fields."""
    cats = [
        v
        for v in SUPPLIER_CATEGORY_CATALOG.values()
        if route_id is None or route_id in v["supported_routes"]
    ]
    cats.sort(key=lambda c: c["category_id"])
    payload = {
        "schema_version": "craftbio-wp08-supplier-catalog/1.0",
        "descriptor_only": True,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "transactional_data_absent": True,
        "n_categories": len(cats),
        "categories": cats,
    }
    assert_non_transactional_descriptor(payload)
    payload["catalog_sha256"] = canonical_sha256_hex(payload)
    return payload


def select_supplier_category_for_route(route_id: str, modality: str) -> dict[str, Any]:
    if route_id == "spps_fmoc_peptide":
        return dict(SUPPLIER_CATEGORY_CATALOG["SPPS_Peptide_CDMO"])
    if route_id == "recombinant_expression":
        return dict(SUPPLIER_CATEGORY_CATALOG["Recombinant_Biologics_CDMO"])
    if route_id == "phosphoramidite_oligo":
        return dict(SUPPLIER_CATEGORY_CATALOG["Oligo_Phosphoramidite_CDMO"])
    if route_id == "ivt_rna_plus_lnp_formulation":
        return dict(SUPPLIER_CATEGORY_CATALOG["IVT_mRNA_LNP_CDMO"])
    if modality == "viral_vector_aav":
        return dict(SUPPLIER_CATEGORY_CATALOG["AAV_Viral_Vector_CDMO"])
    return dict(SUPPLIER_CATEGORY_CATALOG["IVT_mRNA_LNP_CDMO"])


def estimate_campaign_budget(
    *,
    route_comparison: dict[str, Any],
    stage: str = "preclinical_tox_and_phase1_cmc",
) -> dict[str, Any]:
    """Produce min/base/high order-of-magnitude campaign budget descriptor (NOT a quote)."""
    selected = next(
        (r for r in route_comparison["routes_compared"] if r["route_id"] == route_comparison["selected_route_id"]),
        route_comparison["routes_compared"][0],
    )
    api_c = selected["cost_estimate_descriptor"]
    rid = selected["route_id"]
    sup = select_supplier_category_for_route(rid, route_comparison["modality"])

    # Breakdown multipliers (explicitly documented in silico assumptions)
    api_min, api_base, api_high = float(api_c["min_usd"]), float(api_c["base_usd"]), float(api_c["high_usd"])
    form_mult = 0.45 if rid in ("ivt_rna_plus_lnp_formulation", "governed_vector_production") else 0.25
    qc_mult = 0.35
    stab_mult = 0.18
    qa_tt_mult = 0.22

    def _build_scenario(api_val: float) -> dict[str, float]:
        form = round(api_val * form_mult, 0)
        qc = round(api_val * qc_mult, 0)
        stab = round(api_val * stab_mult, 0)
        qa_tt = round(api_val * qa_tt_mult, 0)
        tot = round(api_val + form + qc + stab + qa_tt, 0)
        return {
            "api_synthesis_or_upstream_usd": round(api_val, 0),
            "formulation_and_fill_finish_usd": form,
            "analytical_dev_and_qc_release_usd": qc,
            "stability_program_usd": stab,
            "qa_and_tech_transfer_usd": qa_tt,
            "total_usd": tot,
        }

    budget = {
        "schema_version": "craftbio-wp08-budget-estimate/1.0",
        "descriptor_only": True,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "order_of_magnitude_in_silico_estimate_not_a_quote": True,
        "calibration_status": "uncalibrated_pending_wp02",
        "confidence_level": "low_to_moderate_order_of_magnitude (+/- 50-80%)",
        "currency": "USD",
        "reference_year": 2026,
        "stage": stage,
        "indication": route_comparison["indication"],
        "human_target": route_comparison["human_target"],
        "modality": route_comparison["modality"],
        "selected_route_id": rid,
        "primary_supplier_category": sup["category_id"],
        "analytical_supplier_category": "GMP_Analytical_QC_CRO",
        "scenarios": {
            "min": _build_scenario(api_min),
            "base": _build_scenario(api_base),
            "high": _build_scenario(api_high),
        },
        "assumptions": [
            "All figures are in silico USD 2026 order-of-magnitude assumptions for planning only (NOT CDMO quotes).",
            "Assumes preclinical tox + 100-patient Phase-1 annual API cohort derived from WP-07 uncalibrated dosing projections.",
            "Excludes clinical trial operations, regulatory filing fees (WP-09), and commercial-scale PPQ validation.",
        ],
    }
    assert_non_transactional_descriptor(budget)
    budget["budget_sha256"] = canonical_sha256_hex(budget)
    return budget
