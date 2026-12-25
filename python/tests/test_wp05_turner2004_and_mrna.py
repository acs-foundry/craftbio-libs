"""WP-05 tests: Turner-2004 RNA thermodynamic folding, codon optimization, and mRNA/circRNA/saRNA design."""

from __future__ import annotations

import pytest

from craftbio_discover.scope import ScopeGuardError
from craftbio_rna.mrna_designer import (
    HUMAN_THERAPEUTIC_PROTEIN_CATALOG,
    audit_sequence_constraints,
    design_rna_constructs,
    optimize_human_cds,
    translate_rna,
)
from craftbio_rna.turner2004 import (
    detect_g_quadruplex,
    detect_viennarna,
    duplex_energy_turner2004,
    fold_turner2004,
    local_window_accessibility,
)


def test_turner2004_matches_exact_analytical_tetraloop_and_thermodynamic_order() -> None:
    # Exact Turner-2004 analytical check for GGGCUUCGGCCC:
    # GC/GC (-3.26) + GC/GC (-3.26) + GC/CG (-3.42) + CUUCGG tetraloop (5.60 - 3.00 = +2.60) = -7.34 kcal/mol
    f_uucg = fold_turner2004("GGGCUUCGGCCC")
    assert f_uucg.dot_bracket == "((((....))))"
    assert f_uucg.mfe_kcal_mol == pytest.approx(-7.34, abs=0.02)
    assert f_uucg.hairpin_count == 1
    assert f_uucg.max_stem_bp == 4
    assert "Turner-2004" in f_uucg.parameter_set

    # GC-rich hairpin must fold strictly more stably than AU-rich hairpin of identical length
    f_gc = fold_turner2004("GGGGAAAACCCC")
    f_au = fold_turner2004("AAAAUUUUUUUU")
    assert f_gc.mfe_kcal_mol < f_au.mfe_kcal_mol

    # Canonical G-quadruplex detection
    g4 = detect_g_quadruplex("UUAGGGUUAGGGUUAGGGUUAGGG")
    assert len(g4) == 1
    assert g4[0]["length_nt"] >= 21

    # Duplex delta-G and 5'-vs-3' thermodynamic asymmetry
    # Weak 5'-end (AAAU) vs strong 3'-end (GGGC) -> favorable RISC guide loading (ddG > 0)
    asym = duplex_energy_turner2004("AAAUACUGACUGACUGGGC")
    assert asym["duplex_dg_kcal_mol"] < -20.0
    assert asym["asymmetry_ddg_5_minus_3_kcal_mol"] > 0.0
    assert asym["favorable_risc_guide_loading"] is True

    # Sliding-window accessibility for long transcripts
    prof = local_window_accessibility("GAAUAAACUAGUAUUCUUCUGGUCCCCACAGACUCAGAGAGAACCC" * 3, window=40, step=20)
    assert prof["n_windows"] >= 4
    assert "Turner-2004" in prof["parameter_set"]

    # Honest ViennaRNA probe (never fabricates availability)
    v = detect_viennarna()
    assert isinstance(v["available"], bool)


def test_human_codon_optimization_preserves_exact_protein_and_removes_forbidden_motifs() -> None:
    for sym, meta in HUMAN_THERAPEUTIC_PROTEIN_CATALOG.items():
        prot = meta["protein_aa"]
        opt = optimize_human_cds(prot, minimize_uridine=True, use_seqcraft_baseline=False)
        assert opt["translation_verified"] is True
        assert translate_rna(opt["cds_rna_5to3"]) == prot
        assert opt["cai_human"] >= 0.85
        assert opt["uridine_percent"] < 25.0
        audit = audit_sequence_constraints(opt["cds_rna_5to3"])
        assert audit["restriction_sites_found"] == [], f"{sym}: {audit}"
        assert audit["cryptic_splice_motifs_found"] == [], f"{sym}: {audit}"
        assert audit["are_instability_count"] == 0
        assert audit["tlr7_8_motifs_count"] == 0
        assert audit["homopolymers_ge_5nt"] == []

    # CpG-avoiding mode for DNA/AAV cassettes eliminates codon-boundary CG dinucleotides (e.g. GCC+GGC -> GCA+GGC)
    opt_std = optimize_human_cds("MAGAGAGAGAGAGAG", avoid_cpg=False, use_seqcraft_baseline=False)
    opt_nocpg = optimize_human_cds("MAGAGAGAGAGAGAG", avoid_cpg=True, use_seqcraft_baseline=False)
    assert translate_rna(opt_nocpg["cds_rna_5to3"]) == "MAGAGAGAGAGAGAG"
    assert opt_std["cds_rna_5to3"].count("CG") > 0
    assert opt_nocpg["cds_rna_5to3"].count("CG") == 0


def test_design_rna_constructs_architectures_coordinates_and_scope_guard() -> None:
    res = design_rna_constructs(
        target="INS",
        indication="diabetes",
        architectures=("mrna_linear", "circrna", "sarna"),
        include_negative_control=True,
    )
    assert res["n_constructs"] == 4
    mods = [c["modality"] for c in res["constructs"]]
    assert "mrna_linear" in mods and "circrna" in mods and "sarna" in mods

    for c in res["constructs"]:
        assert c["translation_verified"] is True
        assert c["delivery_status"] == "pending_wp06"
        assert len(c["construct_sha256"]) == 64
        # Coordinate map must cover entire sequence contiguously from 1..total_length_nt
        anns = c["annotations"]
        assert anns[0]["start_1based"] == 1
        assert anns[-1]["end_1based"] == c["total_length_nt"]
        assert sum(a["length_nt"] for a in anns) == c["total_length_nt"]
        # Explainable scores present (no opaque single score)
        assert "codon_optimization_and_translation" in c["explainable_scores"]
        assert "turner2004_5prime_accessibility" in c["explainable_scores"]
        assert "ivt_manufacturing_feasibility" in c["explainable_scores"]

    # Out-of-scope target/indication blocked
    with pytest.raises(ScopeGuardError):
        design_rna_constructs(target="OUT_OF_SCOPE", indication="diabetes")
    with pytest.raises(ScopeGuardError):
        design_rna_constructs(target="FGF21", indication="infectious_disease")
