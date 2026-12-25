"""WP-04 tests: endpoint registry contract, WP-02 failed-model exclusions, and negative contract checks."""

from __future__ import annotations

import pytest

from craftbio_develop.nucleic_endpoints import assess_nucleic_candidate
from craftbio_develop.peptide_endpoints import assess_peptide_candidate
from craftbio_develop.registry import (
    ENDPOINT_REGISTRY,
    EXCLUDED_WP02_FAIL_MODELS,
    VALID_CALIBRATION_STATUSES,
    VALID_ENGINES,
    ContractViolationError,
    EndpointResult,
    ExcludedModelError,
    guard_against_excluded_model,
    list_endpoint_registry,
    validate_endpoint_result,
)
from craftbio_discover.scope import ScopeGuardError


def test_endpoint_registry_contract_completeness() -> None:
    all_eps = list_endpoint_registry()
    assert len(all_eps) == 12
    pep_eps = list_endpoint_registry("peptide")
    nuc_eps = list_endpoint_registry("nucleic_acid")
    assert len(pep_eps) == 7
    assert len(nuc_eps) == 5

    for spec in ENDPOINT_REGISTRY.values():
        assert spec.engine in VALID_ENGINES
        assert spec.calibration_status in VALID_CALIBRATION_STATUSES
        assert spec.applicability_domain
        assert spec.uncertainty_method
        assert spec.abstention_policy
        assert len(spec.limitations) >= 1

    # Explicitly confirm MHC-I is declared not_evaluated and excluded models are registered
    assert ENDPOINT_REGISTRY["pep_mhc1_immunogenicity"].engine == "not_evaluated"
    assert ENDPOINT_REGISTRY["pep_mhc1_immunogenicity"].calibration_status == "not_evaluated"
    assert "admetcraft_qsar_peptide" in EXCLUDED_WP02_FAIL_MODELS
    assert "seqcraft_solubility_peptide" in EXCLUDED_WP02_FAIL_MODELS


def test_excluded_wp02_fail_models_are_hard_blocked_on_peptides() -> None:
    with pytest.raises(ExcludedModelError, match="admetcraft_qsar_peptide"):
        guard_against_excluded_model("admetcraft_qsar_peptide", "peptide_cyclic")

    with pytest.raises(ExcludedModelError, match="seqcraft_solubility_peptide"):
        guard_against_excluded_model("seqcraft_solubility_peptide", "peptide_lipopeptide")

    cand = {
        "id": "PEP-EXCL-01",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_lipopeptide",
        "sequence_or_structure": "semaglutide_core",
        "modifications_chemistry": {"summary": "Aib8", "modifications": ["Aib8"]},
        "delivery": {"system": "albumin_binding_acylation", "route": "SC", "target_tissue": "pancreas"},
    }
    with pytest.raises(ExcludedModelError):
        assess_peptide_candidate(cand, try_excluded_model="admetcraft_qsar_peptide")
    with pytest.raises(ExcludedModelError):
        assess_peptide_candidate(cand, try_excluded_model="seqcraft_solubility_peptide")


def test_contract_rejects_missing_uncertainty_evidence_or_bad_hash() -> None:
    base_kwargs = dict(
        endpoint_id="pep_hemolysis_risk",
        modality="peptide_cyclic",
        indication="diabetes",
        human_target="GLP1R",
        value=0.95,
        unit="non_hemolytic_safety_prob_0_1",
        evidence_type="predicted",
        uncertainty={"method": "split_conformal_wp02", "summary": "90% coverage"},
        ad_status="in_domain",
        abstain=False,
        verdict="pass",
        reason="Low hemolytic risk",
        tool="wp04",
        tool_version="1.0.0",
        calibration_status="calibrated_wp02",
        provenance_sha256="a" * 64,
        details={},
    )
    # Valid baseline passes
    validate_endpoint_result(EndpointResult(**base_kwargs))

    # Missing uncertainty.method -> rejected
    bad_unc = {**base_kwargs, "uncertainty": {"summary": "no method"}}
    with pytest.raises(ContractViolationError, match="uncertainty.method"):
        validate_endpoint_result(EndpointResult(**bad_unc))

    # Invalid evidence_type -> rejected
    bad_ev = {**base_kwargs, "evidence_type": "invented"}
    with pytest.raises(ContractViolationError, match="evidence_type"):
        validate_endpoint_result(EndpointResult(**bad_ev))

    # Invalid provenance_sha256 -> rejected
    bad_hash = {**base_kwargs, "provenance_sha256": "short"}
    with pytest.raises(ContractViolationError, match="provenance_sha256"):
        validate_endpoint_result(EndpointResult(**bad_hash))

    # Contradictory not_evaluated + calibrated_wp02 -> rejected
    bad_ne = {**base_kwargs, "verdict": "not_evaluated", "calibration_status": "calibrated_wp02"}
    with pytest.raises(ContractViolationError, match="cannot be both not_evaluated"):
        validate_endpoint_result(EndpointResult(**bad_ne))


def test_scope_guard_and_somatic_only_enforced_in_endpoints() -> None:
    out_of_scope = {
        "id": "BAD-01",
        "indication": "infectious_disease",
        "human_target": "GLP1R",
        "modality": "peptide_linear",
        "sequence_or_structure": "HAEGTFTSDV",
    }
    with pytest.raises(ScopeGuardError):
        assess_peptide_candidate(out_of_scope)

    germline_edit = {
        "id": "BAD-EDIT-01",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "somatic_crispr_cas9",
        "sequence_or_structure": "AGGTGATCTTCTGGATCCTG",
        "modifications_chemistry": {"summary": "sgRNA", "modifications": ["2'-OMe"]},
        "delivery": {"system": "lnp", "route": "IV", "target_tissue": "liver"},
        "scope_flags": {"somatic_only": False},
    }
    with pytest.raises(ValueError, match="somatic_only=True"):
        assess_nucleic_candidate(germline_edit)
