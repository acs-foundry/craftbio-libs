"""WP-05 tests: positional oligos, somatic editing (window/PBS-RTT/bystander/somatic_only), aptamers, and cassettes."""

from __future__ import annotations

import pytest

from craftbio_discover.scope import ScopeGuardError
from craftbio_rna.aptamer_cassette_designer import (
    design_aptamer_library,
    design_vector_cassette,
)
from craftbio_rna.oligo_editing_designer import (
    design_positional_oligos,
    design_somatic_editing_library,
)


@pytest.mark.needs_cli("seqcraft-cli", "biomolcraft-cli")
def test_positional_oligo_chemistry_patterns_and_turner2004_duplex() -> None:
    res = design_positional_oligos(
        target="PNPLA3",
        indication="MASLD",
        modalities=("sirna_galnac", "aso_gapmer", "aso_splice_switching", "mirna_mimic"),
        max_per_modality=2,
        include_negative_control=True,
    )
    by_mod = {}
    for d in res["designs"]:
        by_mod.setdefault(d["modality"], []).append(d)

    # ESC+ siRNA positional checks: 5'-VP at pos 1, 2'-F at RISC positions 2,6,14,16, terminal PS
    sirna = by_mod["sirna_galnac"][0]
    pos_map = {p["pos_1based"]: p for p in sirna["positional_chemistry"]}
    assert pos_map[1]["five_prime_cap"] == "5'-VP"
    for fpos in (2, 6, 14, 16):
        assert pos_map[fpos]["sugar_mod"] == "2'-F"
    assert pos_map[1]["backbone_3prime"] == "PS"
    assert "Turner-2004" in sirna["turner2004_duplex"]["parameter_set"]

    # ASO gapmer checks: 5-10-5 2'-MOE and 3-10-3 LNA architectures + SantaLucia Tm
    asos = by_mod["aso_gapmer"]
    assert len(asos) == 2
    assert {a["chemistry_architecture"] for a in asos} == {"moe_5_10_5", "lna_3_10_3"}
    assert asos[0]["santalucia_tm_celsius"] is not None

    # Splice switching uniform 2'-MOE
    sso = by_mod["aso_splice_switching"][0]
    assert all(p["sugar_mod"] == "2'-MOE" for p in sso["positional_chemistry"])
    assert "mirna_mimic" in by_mod

    # Negative control preserved
    assert any(d["is_negative_control"] for d in res["designs"])


@pytest.mark.needs_cli("seqcraft-cli")
def test_somatic_editing_library_bystander_pbs_rtt_and_somatic_only_guard() -> None:
    res = design_somatic_editing_library(
        target="PNPLA3",
        indication="MASLD",
        somatic_only=True,
        max_guides=2,
        include_negative_control=True,
    )
    assert res["somatic_only"] is True
    mods = {d["modality"] for d in res["designs"]}
    assert {"somatic_crispr_cas9", "somatic_base_editing", "somatic_prime_editing"} <= mods

    # Base editing carries nt4..8 window, bystander count & editor recommendation
    be = next(d for d in res["designs"] if d["modality"] == "somatic_base_editing")
    assert len(be["editing_window_nt4_8"]) == 5
    assert isinstance(be["bystander_count"], int)
    assert be["recommended_editor_variant"]

    # Prime editing carries PBS SantaLucia Tm, RTT, seqcraft pegrna length, and PAM-disrupting synonymous check
    pe = next(d for d in res["designs"] if d["modality"] == "somatic_prime_editing")
    assert 11 <= pe["pbs_length_nt"] <= 13
    assert pe["pbs_santalucia_tm_celsius"] > 20.0
    assert pe["pegrna_total_nt"] >= 40
    assert "pam_disrupting_synonymous_edit" in pe
    assert pe["somatic_only"] is True

    # // SCOPE-GUARD: Germline / non-somatic editing MUST be rejected
    with pytest.raises(ValueError, match="somatic_only=True"):
        design_somatic_editing_library(target="PNPLA3", indication="MASLD", somatic_only=False)

    # Out-of-scope target blocked
    with pytest.raises(ScopeGuardError):
        design_somatic_editing_library(target="NON_HUMAN", indication="MASLD", somatic_only=True)


def test_aptamer_library_truncation_g4_and_uncertainty_labels() -> None:
    res = design_aptamer_library(target="EGFR", indication="cancer", include_negative_control=True)
    assert res["n_designs"] == 5
    classes = {d["fold_class"] for d in res["designs"]}
    assert {"stem_loop", "stem_loop_truncated", "g_quadruplex", "unstructured_negative"} <= classes

    trunc = next(d for d in res["designs"] if d["fold_class"] == "stem_loop_truncated")
    full = next(d for d in res["designs"] if d["fold_class"] == "stem_loop")
    assert trunc["length_nt"] < full["length_nt"]
    assert trunc["turner2004_fold"]["mfe_kcal_mol"] <= -4.5
    # Heuristic affinity proxy MUST be tagged predicted + uncalibrated_pending_wp02
    prox = trunc["heuristic_affinity_specificity_proxy"]
    assert prox["evidence_type"] == "predicted"
    assert prox["calibration_status"] == "uncalibrated_pending_wp02"
    assert "does NOT predict experimental Kd" in prox["uncertainty_note"]


def test_vector_cassette_packaging_limits_and_biosafety_guards() -> None:
    cas = design_vector_cassette(
        target="FGF21",
        indication="MASLD",
        tissue="liver",
        backbone="ssAAV8_liver",
        somatic_only=True,
    )
    assert cas["somatic_only"] is True
    assert cas["replication_modified"] is False
    assert cas["tropism_modified"] is False
    assert cas["fits_packaging_limit"] is True
    assert cas["total_cassette_bp"] <= 4700
    assert cas["translation_verified"] is True
    assert cas["delivery_status"] == "pending_wp06"

    # // SCOPE-GUARD: Modifying replication or tropism MUST be hard-blocked!
    with pytest.raises(ValueError, match="replication"):
        design_vector_cassette(target="FGF21", indication="MASLD", modify_replication=True)
    with pytest.raises(ValueError, match="tropism"):
        design_vector_cassette(target="FGF21", indication="MASLD", modify_tropism=True)
    with pytest.raises(ValueError, match="somatic_only"):
        design_vector_cassette(target="FGF21", indication="MASLD", somatic_only=False)
    with pytest.raises(ValueError, match="authorized human tissues"):
        design_vector_cassette(target="FGF21", indication="MASLD", tissue="germline_ovary")
    with pytest.raises(ScopeGuardError):
        design_vector_cassette(target="SARS2_SPIKE", indication="MASLD", tissue="liver")
