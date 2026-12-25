"""WP-12 Tests: Capabilities Inventory, 3D RNA Reference Motifs, Determinism, 3-Scale Separation, OOD & Accessibility."""

from __future__ import annotations

import time
from pathlib import Path

import pytest

from craftbio_discover.scope import ScopeGuardError
from craftbio_struct.accessibility import (
    compute_window_opening_energy_turner2004,
    map_construct_site_accessibility,
)
from craftbio_struct.capabilities import build_structural_capabilities_matrix
from craftbio_struct.rna_3d import (
    predict_peptide_3d_descriptor,
    predict_rna_3d_descriptor,
    validate_reference_rna_motifs,
)


def test_structural_capabilities_matrix_honest_statuses_and_determinism() -> None:
    m1 = build_structural_capabilities_matrix(probe_live=False)
    m2 = build_structural_capabilities_matrix(probe_live=False)
    assert m1["matrix_sha256"] == m2["matrix_sha256"]
    assert m1["n_capabilities"] >= 10
    assert m1["status_counts"]["validated_engine"] >= 3
    assert m1["status_counts"]["heuristic_proxy"] >= 5
    assert m1["status_counts"]["connector_stub"] >= 1
    assert m1["status_counts"]["not_available"] >= 1

    # Explicitly verifies 3-scale separation policy
    pol = m1["three_scale_separation_policy"]
    assert "turner" in pol["scale_1_turner_2004"].lower()
    assert "biomolcraft" in pol["scale_2_biomolcraft_2d"].lower()
    assert "coarse-grained" in pol["scale_3_3d_descriptor"].lower()


def test_reference_motifs_uucg_hairpin_and_g4_geometry_and_determinism() -> None:
    ref = validate_reference_rna_motifs()
    assert ref["all_reference_checks_passed"] is True, ref["checks"]

    # Deterministic coordinates & PDB hashes
    d1 = predict_rna_3d_descriptor(
        sequence="GGGCUUCGGCCC",
        human_target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        construct_id="DET-UUCG",
        include_pdb_text=True,
    )
    d2 = predict_rna_3d_descriptor(
        sequence="GGGCUUCGGCCC",
        human_target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        construct_id="DET-UUCG",
        include_pdb_text=True,
    )
    assert d1["descriptor_sha256"] == d2["descriptor_sha256"]
    assert d1["pdb_sha256"] == d2["pdb_sha256"]
    assert d1["evidence_type"] == "predicted"
    assert d1["calibration_status"] == "uncalibrated_pending_wp02"
    assert "ATOM      1  P" in str(d1["pdb_text"])

    # Strict 3-scale separation present in output
    scales = d1["energy_scales_separated"]
    assert set(scales.keys()) == {"turner_2004_kcal_mol", "biomolcraft_inhouse_2d", "coarse_grained_3d_descriptor"}
    assert scales["turner_2004_kcal_mol"]["mfe_kcal_mol"] < -4.0
    assert scales["coarse_grained_3d_descriptor"]["geometry"]["coarse_clash_count_lt_2p5a"] == 0


def test_long_rna_abstains_ood_with_bounded_window_runtime_and_mod_flags() -> None:
    # 1200 nt synthetic benign mRNA > 320 nt AD limit must abstain full-length & finish fast (< 3s)
    long_seq = "GAAUAAACUAGUAUUCUUCUGGUCCCCACAGACUCAGAGAGAACCCGCCACCAUG" + ("GCUGACUACCUGGAGAAG" * 64)
    assert len(long_seq) > 1000
    t0 = time.monotonic()
    res = predict_rna_3d_descriptor(
        sequence=long_seq,
        human_target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        modifications_summary="CleanCap Cap1 m1Psi",
        construct_id="SYNTH-LONG-MRNA",
    )
    elapsed = time.monotonic() - t0
    assert elapsed < 3.0, f"Long RNA bounded windowing took too long: {elapsed:.2f}s"
    assert res["abstain"] is True
    assert res["full_length_3d_abstain"] is True
    assert res["windowed_domain_proxy_only"] is True
    assert res["ad_status"] == "out_of_domain"
    assert len(res["windows"]) == 3
    assert "m1psi" in res["unparameterized_modifications"]

    # Out-of-scope target rejected by WP-01 allowlist
    with pytest.raises(ScopeGuardError):
        predict_rna_3d_descriptor(
            sequence="GGGCUUCGGCCC",
            human_target="OUT_OF_SCOPE_GENE",
            indication="MASLD",
        )


def test_exact_constrained_accessibility_on_hairpin_and_grch38_snp_overlap() -> None:
    # Known UUCG hairpin: GGGCUUCGGCCC -> ((((....))))
    # Unpaired apical loop [4, 8) MUST have exact DeltaG_open == 0.0 kcal/mol!
    w_loop = compute_window_opening_energy_turner2004("GGGCUUCGGCCC", 4, 8)
    assert w_loop["delta_g_open_kcal_mol"] == 0.0
    assert w_loop["pairs_disrupted"] == 0
    assert w_loop["energy_scale"] == "turner_2004_kcal_mol"

    # Paired 5' stem [0, 4) MUST have positive unfolding energy > 4.0 kcal/mol!
    w_stem = compute_window_opening_energy_turner2004("GGGCUUCGGCCC", 0, 4)
    assert w_stem["delta_g_open_kcal_mol"] > 4.0
    assert w_stem["pairs_disrupted"] == 4

    # PNPLA3 exon 3 spacer maps to GRCh38-PNPLA3-EX3-01 and detects rs738409 SNP overlap
    s3d = predict_rna_3d_descriptor(
        sequence="CCAGAAGAUCACCUGCUCCA",
        human_target="PNPLA3",
        indication="MASLD",
        modality="somatic_crispr_cas9",
    )
    acc = map_construct_site_accessibility(
        construct_id="PNPLA3-TEST-GUIDE",
        sequence="CCAGAAGAUCACCUGCUCCA",
        human_target="PNPLA3",
        indication="MASLD",
        modality="somatic_crispr_cas9",
        rna_3d_descriptor=s3d,
    )
    assert acc["evidence_type"] == "predicted"
    assert any(loc["locus_id"] == "GRCH38-PNPLA3-EX3-01" for loc in acc["grch38_locus_overlaps"])
    assert any(loc["snp_overlaps_seed_or_pam"] is True for loc in acc["grch38_locus_overlaps"])

    # Peptide 3D template flags noncanonical HELM modifications honestly as borderline
    pep = predict_peptide_3d_descriptor(
        sequence_or_helm="PEPTIDE1{H.[Aib].E.G.T.F.T.S.D.V.[am]}$$$$",
        human_target="GLP1R",
        indication="diabetes",
        modality="peptide_linear",
        modifications_summary="Aib substitution",
        use_biomolcraft_cli=False,
    )
    assert pep["ad_status"] == "borderline"
    assert pep["evidence_type"] == "predicted"
