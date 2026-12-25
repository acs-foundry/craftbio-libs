"""WP-06 Tests: Biophysical LNP Model, Optimizer, Conjugates, AD/Abstention & Scope Guards."""

from __future__ import annotations

import pytest

from craftbio_delivery.conjugates import assess_conjugate_delivery
from craftbio_delivery.lnp import (
    assess_lnp_formulation,
    lnp_endpoints_from_dossier,
    optimize_lnp_formulation,
)
from craftbio_develop.registry import validate_endpoint_result
from craftbio_discover.scope import ScopeGuardError


def test_lnp_exact_stoichiometry_and_molar_ratio_validation() -> None:
    res = assess_lnp_formulation(
        target="FGF21",
        indication="MASLD",
        payload_type="mrna",
        payload_nt_length=1000,
        ionizable_lipid="SM-102",
        helper_lipid="DSPC",
        sterol="cholesterol",
        peg_lipid="DMG-PEG2000",
        molar_ratios={"ionizable": 50.0, "helper": 10.0, "sterol": 38.5, "peg": 1.5, "sort": 0.0},
        np_ratio=6.0,
        target_tissue="liver",
        probe_biomolcraft=False,
    )
    sto = res["computed_stoichiometry"]
    assert sto["evidence_type"] == "computed"
    assert sto["payload_mw_kda"] == pytest.approx(325.0, rel=1e-4)
    # 0.5*710.18 + 0.1*790.15 + 0.385*386.65 + 0.015*2509.20 = 620.60325
    assert sto["avg_lipid_mw_da"] == pytest.approx(620.6, abs=0.05)
    # lipid:RNA w/w = (6.0 / 0.5) * 620.6 / 325.0 = 22.91
    assert sto["lipid_to_payload_mass_ratio_ww"] == pytest.approx(22.91, abs=0.05)
    assert res["biophysical_proxies"]["calibration_status"] == "uncalibrated_pending_wp02"
    assert res["descriptor_only"] is True
    assert res["no_wet_recipe_or_purchase"] is True

    # Validate WP-04 contract on emitted EndpointResults
    eps = lnp_endpoints_from_dossier(res)
    assert len(eps) == 2
    for ep in eps:
        validate_endpoint_result(ep)
        assert ep.calibration_status == "uncalibrated_pending_wp02"

    # Reject molar ratios not summing to 100%
    with pytest.raises(ValueError, match="must sum to 100.0"):
        assess_lnp_formulation(
            target="FGF21",
            indication="MASLD",
            molar_ratios={"ionizable": 60.0, "helper": 10.0, "sterol": 38.5, "peg": 1.5, "sort": 0.0},
            probe_biomolcraft=False,
        )


def test_lnp_biophysical_sensitivity_and_biomolcraft_reuse() -> None:
    # Higher PEG% compresses diameter; low N/P degrades EE%; pH 7.4 mixing degrades EE%
    low_peg = assess_lnp_formulation(
        target="PNPLA3",
        indication="MASLD",
        payload_type="sirna",
        payload_sequence="AUGGAAUACUCUUGGUUACUU",
        molar_ratios={"ionizable": 50.0, "helper": 10.0, "sterol": 39.0, "peg": 1.0, "sort": 0.0},
        np_ratio=6.0,
        target_tissue="liver",
        probe_biomolcraft=True,
    )
    high_peg = assess_lnp_formulation(
        target="PNPLA3",
        indication="MASLD",
        payload_type="sirna",
        payload_nt_length=21,
        molar_ratios={"ionizable": 48.0, "helper": 10.0, "sterol": 39.0, "peg": 3.0, "sort": 0.0},
        np_ratio=6.0,
        target_tissue="liver",
        probe_biomolcraft=False,
    )
    assert high_peg["biophysical_proxies"]["hydrodynamic_diameter_nm"] < low_peg["biophysical_proxies"]["hydrodynamic_diameter_nm"]
    # BiomolCraft live probe succeeded (when biomolcraft-cli installed)
    if low_peg["biomolcraft_reference"].get("available"):
        assert low_peg["biomolcraft_reference"]["invoked"] is True
        assert low_peg["biomolcraft_reference"]["biomolcraft_lnp_spec"]["np_charge_ratio"] == 6.0

    # Neutral pH 7.4 mixing buffer prevents ionizable amine protonation -> low EE% -> fail
    neutral_mix = assess_lnp_formulation(
        target="FGF21",
        indication="MASLD",
        buffer="pbs_pH7.4",
        np_ratio=6.0,
        target_tissue="liver",
        probe_biomolcraft=False,
    )
    assert neutral_mix["biophysical_proxies"]["encapsulation_efficiency_pct"] < 50.0
    assert neutral_mix["endpoints"][0]["verdict"] == "fail"

    # Extrahepatic pancreas LNP is honestly flagged (not passed as hepatic ApoE-LDLR)
    panc = assess_lnp_formulation(
        target="INS",
        indication="diabetes",
        target_tissue="pancreas",
        probe_biomolcraft=False,
    )
    assert panc["biophysical_proxies"]["tissue_tropism"]["expected_class"] == "low_extrahepatic_pancreas_barrier"
    assert panc["endpoints"][1]["verdict"] == "flag"


def test_lnp_ad_abstention_and_deterministic_optimizer() -> None:
    ood = assess_lnp_formulation(
        target="FGF21",
        indication="MASLD",
        np_ratio=0.8,
        target_tissue="liver",
        probe_biomolcraft=False,
    )
    assert ood["applicability_domain"]["ad_status"] == "out_of_domain"
    assert ood["applicability_domain"]["abstain"] is True
    assert all(ep["verdict"] == "abstain" for ep in ood["endpoints"])

    opt1 = optimize_lnp_formulation(
        target="FGF21",
        indication="MASLD",
        payload_type="mrna",
        payload_nt_length=1000,
        target_tissue="liver",
        max_size_nm=95.0,
        max_pdi=0.15,
        min_ee_pct=85.0,
    )
    opt2 = optimize_lnp_formulation(
        target="FGF21",
        indication="MASLD",
        payload_type="mrna",
        payload_nt_length=1000,
        target_tissue="liver",
        max_size_nm=95.0,
        max_pdi=0.15,
        min_ee_pct=85.0,
    )
    assert opt1["optimizer_sha256"] == opt2["optimizer_sha256"]
    assert opt1["n_feasible"] >= 1
    assert opt1["calibration_status"] == "uncalibrated_pending_wp02"
    assert opt1["recommended_top"][0]["trade_off_summary"]


def test_conjugates_galnac_lipid_peptide_antibody_and_cargo_coupling() -> None:
    # Triantennary hepatic GalNAc passes mechanistic check (stays uncalibrated_pending_wp02)
    tri = assess_conjugate_delivery(
        target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        conjugate_class="galnac",
        target_tissue="liver",
        attachment_site="3_prime_sense",
        valency=3,
    )
    assert tri["endpoints"][0]["verdict"] == "pass"
    assert tri["endpoints"][0]["calibration_status"] == "uncalibrated_pending_wp02"

    # Monoantennary GalNAc fails avidity
    mono = assess_conjugate_delivery(
        target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        conjugate_class="galnac",
        target_tissue="liver",
        valency=1,
    )
    assert mono["endpoints"][0]["verdict"] == "fail"

    # 5'-guide attachment blocks Ago2 loading -> fail
    bad_site = assess_conjugate_delivery(
        target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        conjugate_class="galnac",
        target_tissue="liver",
        attachment_site="5_prime_guide",
        valency=3,
    )
    assert bad_site["endpoints"][0]["verdict"] == "fail"
    assert "Ago2" in bad_site["endpoints"][0]["reason"]

    # Extrahepatic pancreas GalNAc -> flagged tissue mismatch
    wrong_tissue = assess_conjugate_delivery(
        target="GLP1R",
        indication="diabetes",
        modality="sirna_galnac",
        conjugate_class="galnac",
        target_tissue="pancreas",
        valency=3,
    )
    assert wrong_tissue["endpoints"][0]["verdict"] == "flag"

    # Lipid-acylated GLP1R lipopeptide passes; unconjugated free peptide flags renal clearance
    lipo = assess_conjugate_delivery(
        target="GLP1R",
        indication="diabetes",
        modality="peptide_lipopeptide",
        conjugate_class="lipid",
        target_tissue="pancreas",
        lipid_moiety="C18_diacid_gammaGlu_OEG",
    )
    assert lipo["endpoints"][0]["verdict"] == "pass"

    free_pep = assess_conjugate_delivery(
        target="GLP1R",
        indication="diabetes",
        modality="peptide_linear",
        conjugate_class="unconjugated_reference",
        target_tissue="pancreas",
        cargo_mw_kda=1.5,
    )
    assert free_pep["endpoints"][0]["verdict"] == "flag"

    # Poly-Arg CPP >= 10 -> hard fail nephrotoxicity/hemolysis
    cpp_bad = assess_conjugate_delivery(
        target="KRAS",
        indication="cancer",
        modality="aso_gapmer",
        conjugate_class="peptide",
        target_tissue="tumor",
        cpp_arginine_count=12,
    )
    assert cpp_bad["endpoints"][0]["verdict"] == "fail"

    # Antibody AOC: site-specific vs random Lys & OAR abstention
    aoc_rand = assess_conjugate_delivery(
        target="KRAS",
        indication="cancer",
        modality="sirna",
        conjugate_class="antibody",
        target_tissue="tumor",
        antibody_site_strategy="random_lys",
        dar_or_oar=2.0,
    )
    assert aoc_rand["endpoints"][0]["verdict"] == "flag"

    aoc_ood = assess_conjugate_delivery(
        target="KRAS",
        indication="cancer",
        modality="sirna",
        conjugate_class="antibody",
        target_tissue="tumor",
        dar_or_oar=12.0,
    )
    assert aoc_ood["endpoints"][0]["verdict"] == "abstain"

    # WP-04 cargo stability coupling: unprotected cargo fails conjugate delivery
    unstable = assess_conjugate_delivery(
        target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        conjugate_class="galnac",
        target_tissue="liver",
        valency=3,
        cargo_serum_stability_verdict="fail",
    )
    assert unstable["endpoints"][0]["verdict"] == "fail"


def test_delivery_blocks_out_of_scope_targets_indications_and_tissues() -> None:
    with pytest.raises(ScopeGuardError):
        assess_lnp_formulation(target="UNKNOWN_GENE", indication="MASLD", probe_biomolcraft=False)
    with pytest.raises(ScopeGuardError):
        assess_conjugate_delivery(
            target="GLP1R", indication="cancer", modality="peptide_lipopeptide", conjugate_class="lipid"
        )
    with pytest.raises(ValueError, match="SCOPE-GUARD"):
        assess_lnp_formulation(target="FGF21", indication="MASLD", target_tissue="brain", probe_biomolcraft=False)
    with pytest.raises(ValueError, match="SCOPE-GUARD"):
        assess_conjugate_delivery(
            target="PNPLA3",
            indication="MASLD",
            modality="sirna_galnac",
            conjugate_class="galnac",
            target_tissue="germline",
        )
