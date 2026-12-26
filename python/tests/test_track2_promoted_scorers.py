"""Tests for promoted Track 2A (HLA-DRB1 Platt 1D + L2 conformal) & Track 2B (Clinical PBPK t1/2) calibrators."""

from __future__ import annotations

import json
import math
from pathlib import Path

from craftbio_bench.track2_calibration import default_track2_dir
from craftbio_develop.empirical_scorers import (
    build_track2_empirical_model_cards,
    load_promoted_track2_models,
    score_peptide_hla_drb1_iedb_calibrated,
)
from craftbio_develop.triage import assess_candidates
from craftbio_pkpd.calibration import predict_pbpk_thalf_track2_calibrated
from craftbio_pkpd.gate_g6 import assess_candidate_pkpd
from craftbio_pnt.schemas import load_allowlist
from craftbio_pnt.validator import validate_entity


def _sample_peptide_candidate() -> dict:
    p = Path(__file__).resolve().parents[2] / "benchmarks" / "option_c" / "clinical_panel_wp01.json"
    cands = json.loads(p.read_text(encoding="utf-8"))["candidates"]
    return next(c for c in cands if c["id"] == "CLIN-PEP-SEMAGLUTIDE")


def test_track2_promoted_model_cards_and_weight_parity() -> None:
    models = load_promoted_track2_models()
    committed = json.loads((default_track2_dir() / "track2_calibration_results.json").read_text(encoding="utf-8"))
    assert models["benchmark_sha256"] == committed["content_sha256"]

    cards = build_track2_empirical_model_cards()
    assert len(cards) == 2
    assert {c["id"] for c in cards} == {"MC-TRACK2A-IEDB-HLA-DRB1", "MC-TRACK2B-CLINICAL-PBPK-THALF"}
    al = load_allowlist()
    for card in cards:
        rep = validate_entity(card, "ModelCard", allowlist=al)
        assert rep.valid, f"ModelCard {card['id']} invalid: {rep.errors}"
        assert card["calibration_coverage"]["calibrated"] is True


def test_track2a_hla_drb1_scorer_and_opt_in_triage() -> None:
    # 1. Universal promiscuous HLA-DRB1 binder PADRE should score high binding / low safety
    padre = score_peptide_hla_drb1_iedb_calibrated(
        "AKFVAAWTLKAAA", target="GLP1R", indication="diabetes", modality="peptide_linear"
    )
    assert padre.calibration_status == "conditional_wp02"
    assert padre.ad_status == "in_domain"
    assert padre.abstain is False
    assert padre.details["max_non_self_platt1d_bind_prob"] >= 0.70
    assert padre.verdict in ("flag", "fail")

    # 2. Short < 9 aa peptide MUST abstain OOD
    short = score_peptide_hla_drb1_iedb_calibrated(
        "ACDEFG", target="GLP1R", indication="diabetes", modality="peptide_linear"
    )
    assert short.ad_status == "out_of_domain"
    assert short.abstain is True
    assert short.verdict == "abstain"

    # 3. Opt-in in assess_candidates (default False preserves exact legacy endpoint set)
    sema = _sample_peptide_candidate()
    res_default = assess_candidates([sema])
    eps_default = {e["endpoint_id"] for e in res_default["candidates"][0]["endpoint_results"]}
    assert "pep_mhc2_hla_drb1_iedb_calibrated" not in eps_default

    res_optin = assess_candidates([sema], use_track2_calibrated_models=True)
    eps_optin = {e["endpoint_id"]: e for e in res_optin["candidates"][0]["endpoint_results"]}
    assert "pep_mhc2_hla_drb1_iedb_calibrated" in eps_optin
    t2_ep = eps_optin["pep_mhc2_hla_drb1_iedb_calibrated"]
    assert t2_ep["calibration_status"] == "conditional_wp02"
    assert t2_ep["details"]["model_card_ref"] == "MC-TRACK2A-IEDB-HLA-DRB1"


def test_track2b_pbpk_calibrator_and_opt_in_gate_g6() -> None:
    # 1. Direct API check on GalNAc-siRNA (shrinkage bias corrects 31.2 h raw -> ~8-9 h clinical plasma t1/2!)
    out = predict_pbpk_thalf_track2_calibrated(raw_t_half_h=31.2, modality="sirna_galnac", albumin_binding_flag=False)
    assert out["calibration_status"] == "conditional_wp02"
    assert out["model_card_ref"] == "MC-TRACK2B-CLINICAL-PBPK-THALF"
    assert out["group_in_calibration_domain"] is True
    assert out["calibrated_t_half_h"] < out["raw_t_half_h"]
    lo_h, hi_h = out["conformal_90_ci_h"]
    assert lo_h < out["calibrated_t_half_h"] < hi_h
    assert math.isclose(math.log10(out["calibrated_t_half_h"]), out["calibrated_log10_h"], abs_tol=1e-3)

    # 2. Opt-in in assess_candidate_pkpd (default False leaves track2b_calibrated_thalf absent)
    sema = _sample_peptide_candidate()
    g6_default = assess_candidate_pkpd(candidate=sema, probe_admetcraft_component=False)
    assert "track2b_calibrated_thalf" not in g6_default

    g6_optin = assess_candidate_pkpd(
        candidate=sema, probe_admetcraft_component=False, use_track2_pk_calibration=True
    )
    assert "track2b_calibrated_thalf" in g6_optin
    assert g6_optin["track2b_calibrated_thalf"]["model_card_ref"] == "MC-TRACK2B-CLINICAL-PBPK-THALF"
    assert g6_optin["g6_decision"] != "pass"
