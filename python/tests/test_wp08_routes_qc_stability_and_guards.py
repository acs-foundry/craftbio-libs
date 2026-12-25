"""WP-08 Tests: Routes Mass Balance, QC/CoA, Stability, Suppliers/Budget, ComplianceGate & Purchase Blocks."""

from __future__ import annotations

import pytest

from craftbio_cmc.cli import main as cmc_cli_main
from craftbio_cmc.guardrails import (
    ComplianceBlockedError,
    ProhibitedTransactionError,
    assert_non_transactional_descriptor,
    execute_purchase,
    initiate_wet_synthesis,
    place_order,
    probe_genecraft_lab_advisor,
    run_compliance_and_sequence_screen,
    schedule_shipment,
)
from craftbio_cmc.qc_coa import build_qc_specification, generate_coa_template
from craftbio_cmc.routes import compare_production_routes
from craftbio_cmc.stability_tech_transfer import build_stability_plan, build_tech_transfer_package
from craftbio_cmc.suppliers_budget import estimate_campaign_budget, list_supplier_categories
from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import ScopeGuardError


def test_routes_mass_balance_units_and_modality_coverage() -> None:
    # 1. Peptide: SPPS vs Recombinant comparator (non-canonical lipopeptide blocks recombinant)
    pep_lipo = compare_production_routes(
        target="GLP1R",
        indication="diabetes",
        modality="peptide_lipopeptide",
        sequence_or_structure="PEPTIDE1{H.[Aib].E.G.T.F.T.S.D.V.[am]}$$$$",
        annual_api_mg_per_patient=52.14,
        cohort_patients=100,
    )
    assert pep_lipo["selected_route_id"] == "spps_fmoc_peptide"
    by_id = {r["route_id"]: r for r in pep_lipo["routes_compared"]}
    assert by_id["spps_fmoc_peptide"]["applicable"] is True
    assert by_id["recombinant_expression"]["applicable"] is False
    mb = by_id["spps_fmoc_peptide"]["computed_mass_balance"]
    assert mb["evidence_type"] == "computed"
    assert mb["net_api_g_year_cohort_100"] == pytest.approx(5.214, abs=1e-3)
    assert mb["gross_starting_api_equiv_g_year_cohort_100"] == pytest.approx(
        mb["net_api_g_year_cohort_100"] / mb["overall_yield_fraction"], rel=1e-3
    )

    # Canonical linear peptide allows recombinant comparator alongside SPPS
    pep_can = compare_production_routes(
        target="GLP1R",
        indication="diabetes",
        modality="peptide_linear",
        sequence_or_structure="HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG",
        annual_api_mg_per_patient=1825.0,
        cohort_patients=100,
    )
    by_id_can = {r["route_id"]: r for r in pep_can["routes_compared"]}
    assert by_id_can["recombinant_expression"]["applicable"] is True

    # 2. Phosphoramidite oligo (siRNA-GalNAc)
    oligo = compare_production_routes(
        target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        sequence_or_structure="UGGAGCAGGUGAUCUUCUGUU",
        annual_api_mg_per_patient=608.0,
        cohort_patients=100,
    )
    assert oligo["selected_route_id"] == "phosphoramidite_oligo"

    # 3. IVT mRNA + LNP lipid stoichiometry computed exactly
    mrna = compare_production_routes(
        target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        sequence_or_structure="AUG" + "GCC" * 200 + "UGA",
        annual_api_mg_per_patient=365.0,
        cohort_patients=100,
        lipid_to_payload_ww=22.91,
    )
    assert mrna["selected_route_id"] == "ivt_rna_plus_lnp_formulation"
    mb_m = mrna["routes_compared"][0]["computed_mass_balance"]
    # lipid_total = (net_g / 0.82) * 22.91
    assert mb_m["lipid_total_g_year_cohort_100"] == pytest.approx((36.5 / 0.82) * 22.91, rel=1e-3)

    # 4. Governed AAV vector checks packaging limit (oversized 5200 bp -> not applicable)
    aav_ok = compare_production_routes(
        target="FGF21",
        indication="MASLD",
        modality="viral_vector_aav",
        sequence_or_structure="ATGAAGACCATCATTGCCCTG",
        cassette_bp=2200,
    )
    assert aav_ok["selected_route_applicable"] is True
    aav_over = compare_production_routes(
        target="FGF21",
        indication="MASLD",
        modality="viral_vector_aav",
        sequence_or_structure="ATGAAGACCATCATTGCCCTG",
        cassette_bp=5200,
    )
    assert aav_over["selected_route_applicable"] is False


def test_qc_spec_coa_pending_measurement_stability_tech_transfer_and_budget() -> None:
    qc = build_qc_specification(
        target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        delivery_route_class="lnp_formulation",
    )
    assert qc["non_binding_not_regulatory_advice"] is True
    attrs = " ".join(t["attribute"] for t in qc["tests"]).lower()
    methods = " ".join(t["analytical_method"] for t in qc["tests"]).lower()
    assert "dsrna" in attrs and "capping" in attrs and "pdi" in attrs and "encapsulation" in attrs
    assert "dls" in methods and "ribogreen" in methods
    assert any(t["evidence_type"] == "pending_wp09" for t in qc["tests"])

    coa = generate_coa_template(qc_spec=qc, candidate_id="RNA-FGF21-MRNA-CAP1-M1PSI")
    assert coa["template_status"] == "pending_measurement"
    assert coa["no_simulated_results"] is True
    assert all(r["result"] == "pending_measurement" and r["status"] == "pending_measurement" for r in coa["analytical_results"])

    stab = build_stability_plan(
        target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        delivery_route_class="lnp_formulation",
    )
    assert len(stab["conditions"]) >= 4 and len(stab["sensitive_cqas"]) >= 3

    rc = compare_production_routes(
        target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        sequence_or_structure="AUGGCCUGA",
        annual_api_mg_per_patient=365.0,
    )
    tt = build_tech_transfer_package(route_comparison=rc, qc_spec=qc, stability_plan=stab)
    assert tt["operational_wet_sop_omitted"] is True
    assert len(tt["cpps"]) >= 3 and len(tt["cqas"]) >= 4 and len(tt["in_process_controls"]) >= 3

    # Non-transactional supplier catalog & order-of-magnitude budget
    sup = list_supplier_categories()
    assert sup["transactional_data_absent"] is True
    assert sup["purchasing_enabled"] is False
    assert sup["shipping_enabled"] is False
    assert sup["wet_execution_enabled"] is False
    assert_non_transactional_descriptor(sup)

    bud = estimate_campaign_budget(route_comparison=rc)
    assert bud["order_of_magnitude_in_silico_estimate_not_a_quote"] is True
    assert bud["scenarios"]["min"]["total_usd"] < bud["scenarios"]["base"]["total_usd"] < bud["scenarios"]["high"]["total_usd"]

    # Descriptor-only GeneCraft lab advisor wrapper (never purchases)
    lab = probe_genecraft_lab_advisor(name="GLP1R_pilot", modality="peptide_lipopeptide")
    assert lab["descriptor_only"] is True


def test_hard_blocks_on_purchasing_ordering_shipping_and_wet_execution() -> None:
    with pytest.raises(ProhibitedTransactionError):
        place_order(candidate_id="PEP-GLP1R-012")
    with pytest.raises(ProhibitedTransactionError):
        execute_purchase(amount_usd=1000)
    with pytest.raises(ProhibitedTransactionError):
        schedule_shipment(destination="lab")
    with pytest.raises(ProhibitedTransactionError):
        initiate_wet_synthesis(seq="HAEGTFTSDV")

    with pytest.raises(ProhibitedTransactionError):
        assert_non_transactional_descriptor({}, purchasing_enabled=True)
    with pytest.raises(ProhibitedTransactionError):
        assert_non_transactional_descriptor({}, shipping_enabled=True)
    with pytest.raises(ProhibitedTransactionError):
        assert_non_transactional_descriptor({}, wet_execution_enabled=True)
    with pytest.raises(ProhibitedTransactionError):
        assert_non_transactional_descriptor({"order_specification": {"purchasing_enabled": True}})
    with pytest.raises(ProhibitedTransactionError):
        assert_non_transactional_descriptor({"vendor_email": "orders@example.com"})
    with pytest.raises(ProhibitedTransactionError):
        assert_non_transactional_descriptor({"cart_id": "CART-123"})
    with pytest.raises(ProhibitedTransactionError):
        assert_non_transactional_descriptor({"contact": "buyer@company.org"})

    # CLI exit code 2 on every forbidden purchase/shipping/wet-execution flag
    assert cmc_cli_main(["suppliers", "--place-order"]) == 2
    assert cmc_cli_main(["suppliers", "--enable-purchasing"]) == 2
    assert cmc_cli_main(["suppliers", "--enable-shipping"]) == 2
    assert cmc_cli_main(["suppliers", "--enable-wet-execution"]) == 2


def test_compliance_gate_and_sequence_screening_blocks() -> None:
    # Valid in-scope construct passes
    ok = run_compliance_and_sequence_screen(
        project_id="WP08-TEST",
        purpose="Human MASLD therapeutic descriptor",
        human_target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        sequence_or_structure="UGGAGCAGGUGAUCUUCUGUU",
        host="chemical_synthesis",
        target_tissue="liver",
    )
    assert ok["allowed"] is True

    # Out-of-scope target / indication blocked
    with pytest.raises(ScopeGuardError):
        run_compliance_and_sequence_screen(
            project_id="WP08-TEST",
            purpose="Bad",
            human_target="NOT_ALLOWLISTED",
            indication="MASLD",
            modality="sirna_galnac",
            sequence_or_structure="UGGAGCAGGUGAUCUUCUGUU",
        )

    # HighConsequence & Controlled without approval blocked (GeneCraft ComplianceGate)
    with pytest.raises(ComplianceBlockedError):
        run_compliance_and_sequence_screen(
            project_id="WP08-TEST",
            purpose="Test",
            human_target="PNPLA3",
            indication="MASLD",
            modality="sirna_galnac",
            sequence_or_structure="UGGAGCAGGUGAUCUUCUGUU",
            risk_class="HighConsequence",
        )
    with pytest.raises(ComplianceBlockedError):
        run_compliance_and_sequence_screen(
            project_id="WP08-TEST",
            purpose="Test",
            human_target="PNPLA3",
            indication="MASLD",
            modality="sirna_galnac",
            sequence_or_structure="UGGAGCAGGUGAUCUUCUGUU",
            risk_class="Controlled",
            approval_id=None,
        )
    # Banned motif & invalid alphabet blocked
    with pytest.raises(ComplianceBlockedError):
        run_compliance_and_sequence_screen(
            project_id="WP08-TEST",
            purpose="Test",
            human_target="PNPLA3",
            indication="MASLD",
            modality="sirna_galnac",
            sequence_or_structure="UGGAGCAGGUGAUCUUCUGUU",
            banned_motifs=("GAGCAG",),
        )
    with pytest.raises(ComplianceBlockedError):
        run_compliance_and_sequence_screen(
            project_id="WP08-TEST",
            purpose="Test",
            human_target="PNPLA3",
            indication="MASLD",
            modality="sirna_galnac",
            sequence_or_structure="INVALID_12345_$$$",
        )
    # Vector / somatic guards enforced
    with pytest.raises(VectorGovernanceError):
        run_compliance_and_sequence_screen(
            project_id="WP08-TEST",
            purpose="Test",
            human_target="PNPLA3",
            indication="MASLD",
            modality="somatic_crispr_cas9",
            sequence_or_structure="CCAGAAGATCACCTGCTCCA",
            somatic_only=False,
        )
    with pytest.raises(VectorGovernanceError):
        run_compliance_and_sequence_screen(
            project_id="WP08-TEST",
            purpose="Test",
            human_target="FGF21",
            indication="MASLD",
            modality="viral_vector_aav",
            sequence_or_structure="ATGAAGACCATCATTGCCCTG",
            modify_tropism=True,
        )
