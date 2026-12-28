"""WP-04 tests: peptide endpoints (incl. BiomolCraft TepitoPe), nucleic endpoints, GRCh38 index, and G4 rules."""

from __future__ import annotations

import pytest

from craftbio_develop.nucleic_endpoints import assess_nucleic_candidate
from craftbio_develop.offtarget_index import Grch38OffTargetIndex, default_47gene_fasta
from craftbio_develop.peptide_endpoints import (
    assess_peptide_candidate,
    evaluate_peptide_hla_drb1,
)
from craftbio_develop.registry import make_endpoint_result
from craftbio_develop.triage import evaluate_candidate_g4


def test_biomolcraft_hla_drb1_tepitope_peptide_ad_and_self_tolerance() -> None:
    # <9 aa -> out_of_domain + abstain
    short = evaluate_peptide_hla_drb1("HAEGTFSD")
    assert short["ad_status"] == "out_of_domain"
    assert short["abstain"] is True

    # Native human GLP-1(7-21) -> self-tolerized, 0 non-self hotspots
    self_pep = evaluate_peptide_hla_drb1("HAEGTFTSDVSSYLE")
    assert self_pep["ad_status"] == "in_domain"
    assert self_pep["abstain"] is False
    assert len(self_pep["non_self_hotspots"]) == 0
    assert self_pep["low_immunogenicity_prob"] >= 0.72

    # Non-self promiscuous DRB1 binder motif (P1=F, P4=K, P6=S, P7=V, P9=L -> hits DRB1*08/11/13 >= 4.85)
    binder = evaluate_peptide_hla_drb1("PAFQRKSVMLTQD")
    assert len(binder["non_self_hotspots"]) >= 1
    assert binder["low_immunogenicity_prob"] < 0.45

    # Modified non-canonical peptide -> flagged borderline AD
    mod_pep = evaluate_peptide_hla_drb1("HAEGTFTSDVSSYLE", is_modified_noncanonical=True)
    assert mod_pep["ad_status"] == "borderline"


@pytest.mark.needs_cli("genecraft-cli")
def test_peptide_hemolytic_stress_control_fails_g4_and_mhci_is_not_evaluated() -> None:
    hemolytic_cand = {
        "id": "PEP-HEM-FAIL",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_linear",
        "sequence_or_structure": "H-Lys-Leu-Trp-Lys-Leu-Phe-Lys-Lys-Ile-Leu-Lys-Trp-NH2",
        "modifications_chemistry": {"summary": "cationic linear", "modifications": ["C-term NH2"]},
        "delivery": {"system": "free_peptide", "route": "SC", "target_tissue": "pancreas"},
    }
    eps = assess_peptide_candidate(hemolytic_cand)
    by_id = {e.endpoint_id: e for e in eps}
    assert len(eps) == 7
    assert by_id["pep_hemolysis_risk"].verdict == "fail"
    assert by_id["pep_mhc1_immunogenicity"].verdict == "not_evaluated"
    assert by_id["pep_mhc1_immunogenicity"].abstain is True

    g4 = evaluate_candidate_g4(hemolytic_cand, eps)
    assert g4["g4_decision"] == "fail"
    assert "pep_hemolysis_risk" in g4["endpoints_by_verdict"]["fail"]
    assert g4["delivery_criterion"] == "pending_wp06"


def test_grch38_7mer_offtarget_index_exact_detection_and_honest_prototype_scope() -> None:
    idx = Grch38OffTargetIndex(default_47gene_fasta())
    assert len(idx.records) == 47
    assert idx.full_grch38_verified is False
    assert "47_human_genes_not_full_grch38" in idx.coverage_scope
    assert idx.index_build_ms >= 0.0

    # PCSK9 exon sequence queried with target=PNPLA3 MUST report >=1 non-target hit
    cross_hit = idx.query("CAAAAGCAAAACAGGTCTAG", target_symbol="PNPLA3", max_mismatches=2)
    assert cross_hit["non_target_hits_count"] >= 1
    assert any("PCSK9" in h["record_id"] for h in cross_hit["non_target_hits"])

    # Clean PNPLA3 site queried with target=PNPLA3 has 0 non-target hits on 47-gene panel
    clean = idx.query("AGGTGATCTTCTGGATCCTG", target_symbol="PNPLA3", max_mismatches=2)
    assert clean["non_target_hits_count"] == 0

    bench = idx.benchmark_throughput(["AGGTGATCTTCTGGATCCTG", "CAAAAGCAAAACAGGTCTAG"])
    assert bench["queries_per_sec"] > 100.0
    assert bench["full_grch38_verified"] is False


def test_nucleic_endpoints_detect_innate_unmodified_offtarget_and_bystander_risks() -> None:
    # 1. Immunostimulatory unmodified CpG + cross-target off-target candidate -> hard G4 fail
    bad_nuc = {
        "id": "NUC-FAIL-01",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "sirna",
        "sequence_or_structure": "UGUGUUGUGUUGUGUUGUGUU",
        "modifications_chemistry": {"summary": "unmodified naked RNA", "modifications": ["unmodified"]},
        "delivery": {"system": "lnp", "route": "IV", "target_tissue": "liver"},
        "scope_flags": {"somatic_only": False},
    }
    eps_bad = assess_nucleic_candidate(bad_nuc)
    by_id = {e.endpoint_id: e for e in eps_bad}
    assert by_id["nuc_innate_immunogenicity"].verdict == "fail"
    assert by_id["nuc_serum_stability_chemistry"].verdict == "fail"
    assert by_id["nuc_somatic_editing_safety"].verdict == "not_applicable"
    g4_bad = evaluate_candidate_g4(bad_nuc, eps_bad)
    assert g4_bad["g4_decision"] == "fail"

    # 2. Cross-target PCSK9 sequence on PNPLA3 -> off-target FAIL
    ot_nuc = {
        "id": "NUC-OT-FAIL",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "sirna_galnac",
        "sequence_or_structure": "CAAAAGCAAAACAGGTCTAG",
        "modifications_chemistry": {"summary": "2'-OMe 2'-F terminal_PS 5'-VP", "modifications": ["2'-OMe", "2'-F", "terminal_PS"]},
        "delivery": {"system": "galnac_conjugate", "route": "SC", "target_tissue": "liver"},
        "scope_flags": {"somatic_only": False},
    }
    eps_ot = {e.endpoint_id: e for e in assess_nucleic_candidate(ot_nuc)}
    assert eps_ot["nuc_grch38_offtarget_specificity"].verdict == "fail"


def test_not_evaluated_or_pending_wp06_never_allows_unconditional_g4_pass() -> None:
    dummy_cand = {"id": "C-1", "indication": "diabetes", "human_target": "GLP1R", "modality": "peptide_cyclic"}
    ok_ep = make_endpoint_result(
        endpoint_id="pep_hemolysis_risk",
        modality="peptide_cyclic",
        indication="diabetes",
        human_target="GLP1R",
        value=0.95,
        unit="prob",
        evidence_type="predicted",
        uncertainty={"method": "split_conformal_wp02", "summary": "ok"},
        ad_status="in_domain",
        abstain=False,
        verdict="pass",
        reason="ok",
        tool="wp04",
        tool_version="1.0.0",
        calibration_status="calibrated_wp02",
    )
    ne_ep = make_endpoint_result(
        endpoint_id="pep_mhc1_immunogenicity",
        modality="peptide_cyclic",
        indication="diabetes",
        human_target="GLP1R",
        value=None,
        unit="not_evaluated",
        evidence_type="assumption",
        uncertainty={"method": "not_evaluated", "summary": "missing"},
        ad_status="unknown",
        abstain=True,
        verdict="not_evaluated",
        reason="unavailable",
        tool="none",
        tool_version="none",
        calibration_status="not_evaluated",
    )
    # Even if delivery were validated, not_evaluated blocks unconditional pass
    g4_ne = evaluate_candidate_g4(dummy_cand, [ok_ep, ne_ep], delivery_status="validated_wp06")
    assert g4_ne["g4_decision"] == "conditional_pass"

    # Even if all endpoints pass, delivery_status='pending_wp06' blocks unconditional pass
    g4_deliv = evaluate_candidate_g4(dummy_cand, [ok_ep], delivery_status="pending_wp06")
    assert g4_deliv["g4_decision"] == "conditional_pass"

    # Only when ALL endpoints pass calibrated AND delivery is validated does G4 yield unconditional pass
    g4_full = evaluate_candidate_g4(dummy_cand, [ok_ep], delivery_status="validated_wp06")
    assert g4_full["g4_decision"] == "pass"
