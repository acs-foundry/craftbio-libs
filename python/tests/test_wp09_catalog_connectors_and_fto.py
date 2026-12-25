"""WP-09 Tests: Regulatory Catalog, pending_wp09 Mapping, Public Connectors, FTO & Guardrails."""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from craftbio_cmc.qc_coa import build_qc_specification
from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import ScopeGuardError
from craftbio_regulatory.catalog import load_regulatory_catalog, map_pending_wp09_qc_items
from craftbio_regulatory.cli import main as reg_cli_main
from craftbio_regulatory.connectors import query_public_connector
from craftbio_regulatory.fto import run_preliminary_fto_screening
from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    PrivacyGuardViolationError,
    ProhibitedActionError,
    RegulatoryDisclaimerViolationError,
    assert_no_pii_or_clinical_identifiers,
    assert_no_prohibited_legal_certainty,
    assert_wp09_invariants,
    enforce_wp09_scope_and_modality,
    issue_legal_opinion,
    submit_cta,
    submit_ind,
)

REPO_ROOT = Path(__file__).resolve().parents[2]


def test_regulatory_catalog_provenance_sha256_and_pending_wp09_mapping() -> None:
    cat = load_regulatory_catalog()
    assert cat["catalog_version"] == "1.0.0"
    assert cat["not_legal_regulatory_or_investment_advice"] is True
    assert cat["n_entries"] >= 15
    assert len(cat["catalog_sha256"]) == 64
    for entry in cat["entries"]:
        assert entry["official_url"].startswith("http")
        assert entry["consulted_date"]
        assert entry["license_or_tos"]
        assert len(entry["snapshot_sha256"]) == 64

    # Map WP-08 mRNA QC spec pending_wp09 items
    qc_mrna = build_qc_specification(
        target="FGF21", indication="MASLD", modality="mrna_linear", delivery_route_class="lnp_formulation"
    )
    gm = map_pending_wp09_qc_items(qc_spec=qc_mrna, catalog=cat)
    assert gm["pending_wp09_summary"]["total_pending_wp09_items"] == 5
    assert gm["pending_wp09_summary"]["resolved_by_source"] == 4
    assert gm["pending_wp09_summary"]["still_pending"] == 1  # Residual pDNA & T7 RNAP
    assert gm["pre_ind_scientific_advice_outline"]["not_submittable_without_human_review"] is True
    assert gm["pre_ind_scientific_advice_outline"]["cdisc_send_readiness"]["status"] == "not_started"
    assert gm["pre_ind_scientific_advice_outline"]["three_rs_plan"]["status"] == "in_silico_only"

    # Ophthalmic VEGFA aptamer flags stricter intravitreal endotoxin + USP <789> particulates as still_pending
    qc_apt = build_qc_specification(
        target="VEGFA", indication="diabetes", modality="aptamer", delivery_route_class="peg_conjugate"
    )
    gm_apt = map_pending_wp09_qc_items(qc_spec=qc_apt, catalog=cat)
    assert gm_apt["pending_wp09_summary"]["still_pending"] == 2


def test_connectors_offline_fixture_zero_hit_and_live_unavailable() -> None:
    # Fixture mode with synthetic benign hit
    fx = [
        {
            "record_id": "US-SYNTH-0001",
            "family_id": "WO-SYNTH-0001",
            "title": "Synthetic benign lipid nanoparticle fixture for FGF21 MASLD testing",
            "applicant_or_assignee": "Synthetic Test Org",
            "priority_date": "2020-01-01",
            "filing_date": "2021-01-01",
            "estimated_expiry_or_orange_book_anchor": "2041-01-01",
            "jurisdictions": ["US"],
            "legal_status_public": "Active",
            "technology_tags": ["lnp_formulation"],
            "human_targets": ["FGF21"],
            "indications": ["MASLD"],
            "claim_excerpt_type": "cited_public_claim_1_summary",
            "claim_1_excerpt": "Synthetic fixture claim summary for unit testing only.",
            "url": "https://example.org/synth-0001",
        }
    ]
    res_hit = query_public_connector(
        connector_id="surechembl", query_terms=["lnp_formulation"], mode="fixture", fixture_records=fx
    )
    assert res_hit["status"] == "ok"
    assert res_hit["pagination"]["returned_hits"] == 1
    assert res_hit["records"][0]["evidence_type"] == "literature"
    assert len(res_hit["response_sha256"]) == 64

    # Fixture mode zero-hit negative preserved
    res_zero = query_public_connector(
        connector_id="surechembl", query_terms=["UNMATCHED_SYNTH_TERM"], mode="fixture", fixture_records=fx
    )
    assert res_zero["status"] == "ok"
    assert res_zero["is_negative_zero_hit"] is True
    assert res_zero["records"] == []

    # Live mode without credentials (EPO OPS) -> explicit connector_unavailable (never fabricated!)
    old_k = os.environ.pop("EPO_OPS_KEY", None)
    old_s = os.environ.pop("EPO_OPS_SECRET", None)
    try:
        res_ops = query_public_connector(
            connector_id="espacenet_ops", query_terms=["cleancap_cap1"], mode="live", timeout_s=1.0
        )
    finally:
        if old_k is not None:
            os.environ["EPO_OPS_KEY"] = old_k
        if old_s is not None:
            os.environ["EPO_OPS_SECRET"] = old_s
    assert res_ops["status"] == "connector_unavailable"
    assert res_ops["records"] == []
    assert "EPO_OPS_KEY" in (res_ops["unavailable_reason"] or "")

    # Missing offline snapshot -> explicit connector_unavailable
    res_missing = query_public_connector(
        connector_id="clinicaltrials_gov",
        query_terms=["PNPLA3"],
        mode="offline_snapshot",
        snapshot_path=Path("/tmp/nonexistent_wp09_snapshot_12345.json"),
    )
    assert res_missing["status"] == "connector_unavailable"
    assert res_missing["records"] == []


def test_fto_claim_chart_risk_labels_and_anti_certainty_guards() -> None:
    # mRNA Cap1 LNP -> high FTO with verbatim TriLink CleanCap Claim 1
    fto_mrna = run_preliminary_fto_screening(
        candidate_id="RNA-FGF21-MRNA-CAP1-M1PSI",
        target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        modifications_summary="Cap1 CleanCap + m1Psi",
        delivery_route_class="lnp_formulation",
    )
    assert fto_mrna["fto_risk_label"] == "high"
    assert fto_mrna["preliminary_technical_fto_screening_not_legal_opinion"] is True
    assert any(c["claim_excerpt_type"] == "verbatim_public_claim_1" for c in fto_mrna["preliminary_claim_chart"])
    assert fto_mrna["n_negative_zero_hit_queries_preserved"] >= 1

    # ASO gapmer -> zero keyword hits in curated snapshot => 'unclear' (NEVER 'low' or 'clear'!)
    fto_aso = run_preliminary_fto_screening(
        candidate_id="NUC-PNPLA3-004",
        target="PNPLA3",
        indication="MASLD",
        modality="aso_gapmer",
        delivery_route_class="unconjugated_reference",
    )
    assert fto_aso["fto_risk_label"] == "unclear"
    assert fto_aso["n_negative_zero_hit_queries_preserved"] >= 2

    # Missing snapshot -> 'not_searched'
    fto_unavail = run_preliminary_fto_screening(
        candidate_id="NUC-PNPLA3-001",
        target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        patent_snapshot_path=Path("/tmp/nonexistent_wp09_patent_snap.json"),
    )
    assert fto_unavail["fto_risk_label"] == "not_searched"

    # Anti-certainty validator blocks absolute legal assertions
    with pytest.raises(RegulatoryDisclaimerViolationError):
        assert_no_prohibited_legal_certainty({"fto_risk_label": "clear"})
    with pytest.raises(RegulatoryDisclaimerViolationError):
        assert_no_prohibited_legal_certainty({"conclusion": "Este candidato está libre de infracción y patentable."})
    with pytest.raises(RegulatoryDisclaimerViolationError):
        assert_wp09_invariants({"disclaimer": "short", "not_legal_regulatory_or_investment_advice": True})


def test_scope_somatic_vector_privacy_and_prohibited_action_blocks() -> None:
    # Out-of-scope target & missing indication blocked
    with pytest.raises(ScopeGuardError):
        enforce_wp09_scope_and_modality(target="NONEXISTENT_GENE", indication="MASLD", modality="mrna_linear")
    with pytest.raises(ScopeGuardError):
        enforce_wp09_scope_and_modality(target="PNPLA3", indication="", modality="sirna_galnac")

    # Germline editing & viral replication/tropism modification blocked
    with pytest.raises(ProhibitedActionError):
        enforce_wp09_scope_and_modality(
            target="PNPLA3", indication="MASLD", modality="somatic_crispr_cas9", somatic_only=False
        )
    with pytest.raises(VectorGovernanceError):
        enforce_wp09_scope_and_modality(
            target="FGF21", indication="MASLD", modality="viral_vector_aav", modify_replication=True
        )
    with pytest.raises(VectorGovernanceError):
        enforce_wp09_scope_and_modality(
            target="FGF21", indication="MASLD", modality="viral_vector_aav", modify_tropism=True
        )

    # Privacy / PII guard blocks emails, SSNs, patient MRNs
    with pytest.raises(PrivacyGuardViolationError):
        assert_no_pii_or_clinical_identifiers({"note": "Contact patient@hospital.org"})
    with pytest.raises(PrivacyGuardViolationError):
        assert_no_pii_or_clinical_identifiers({"note": "PATIENT_ID: PT-998877"})

    # Hard-blocked submission, legal opinion & purchasing functions + CLI flags (exit code 2)
    with pytest.raises(ProhibitedActionError):
        submit_ind()
    with pytest.raises(ProhibitedActionError):
        submit_cta()
    with pytest.raises(ProhibitedActionError):
        issue_legal_opinion()

    assert reg_cli_main(["landscape", "--submit-ind"]) == 2
    assert reg_cli_main(["landscape", "--submit-cta"]) == 2
    assert reg_cli_main(["landscape", "--issue-legal-opinion"]) == 2
    assert reg_cli_main(["landscape", "--enable-purchasing"]) == 2
    assert reg_cli_main(["landscape", "--enable-shipping"]) == 2
    assert reg_cli_main(["landscape", "--enable-wet-execution"]) == 2
    assert MANDATORY_NON_ADVICE_DISCLAIMER.startswith("DISCLAIMER (NOT LEGAL")
