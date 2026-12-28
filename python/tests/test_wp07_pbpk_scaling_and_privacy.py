"""WP-07 Tests: PBPK Mass Conservation, Modality PK/PD, Scaling, Sensitivity, AdmetCraft Block & Privacy."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

from craftbio_delivery.registry import VectorGovernanceError
from craftbio_develop.registry import ExcludedModelError
from craftbio_discover.scope import ScopeGuardError
from craftbio_pkpd.admet_adapter import (
    CURATED_COMPONENT_SMILES,
    evaluate_small_mol_component_admet,
)
from craftbio_pkpd.cli import main as pkpd_cli_main
from craftbio_pkpd.omics_bridge import (
    PrivacyViolationError,
    ingest_local_dose_response_table,
    ingest_local_pk_nca_table,
)
from craftbio_pkpd.pbpk import evaluate_exposure_response, simulate_modality_pbpk_pd
from craftbio_pkpd.scaling_sensitivity import run_sensitivity_and_uncertainty, scale_interspecies_pk


@pytest.mark.parametrize(
    "target,indication,modality,tissue",
    [
        ("GLP1R", "diabetes", "peptide_linear", "pancreas"),
        ("GLP1R", "diabetes", "peptide_lipopeptide", "pancreas"),
        ("PNPLA3", "MASLD", "sirna_galnac", "liver"),
        ("PNPLA3", "MASLD", "aso_gapmer", "liver"),
        ("FGF21", "MASLD", "mrna_linear", "liver"),
        ("FGF21", "MASLD", "circrna", "liver"),
        ("PNPLA3", "MASLD", "somatic_crispr_cas9", "liver"),
        ("VEGFA", "diabetes", "aptamer", "pancreas"),
        ("FGF21", "MASLD", "viral_vector_aav", "liver"),
    ],
)
def test_pbpk_exact_mass_conservation_across_all_modalities(
    target: str, indication: str, modality: str, tissue: str
) -> None:
    sim = simulate_modality_pbpk_pd(
        target=target,
        indication=indication,
        modality=modality,
        target_tissue=tissue,
    )
    mb = sim["mass_balance_audit"]
    assert mb["evidence_type"] == "computed"
    assert mb["mass_conserved"] is True
    assert mb["max_relative_error"] < 1e-5
    assert mb["final_relative_error"] < 1e-5
    assert sim["pk_summary"]["t_half_systemic_h"] > 0.0
    assert sim["descriptor_only"] is True


def test_modality_pk_pd_physiological_hierarchies_and_exposure_response() -> None:
    # Peptide hierarchy: lipopeptide t1/2 >> cyclic t1/2 >> unmodified linear t1/2
    lin = simulate_modality_pbpk_pd(
        target="GLP1R", indication="diabetes", modality="peptide_linear", target_tissue="pancreas", proteolytic_stability_score=0.1
    )
    cyc = simulate_modality_pbpk_pd(
        target="GLP1R", indication="diabetes", modality="peptide_cyclic", target_tissue="pancreas", proteolytic_stability_score=0.85
    )
    lipo = simulate_modality_pbpk_pd(
        target="GLP1R", indication="diabetes", modality="peptide_lipopeptide", target_tissue="pancreas", proteolytic_stability_score=0.92
    )
    assert lipo["pk_summary"]["t_half_systemic_h"] > cyc["pk_summary"]["t_half_systemic_h"] * 10.0
    assert cyc["pk_summary"]["t_half_systemic_h"] > lin["pk_summary"]["t_half_systemic_h"] * 5.0

    # circRNA shows longer trough PD durability than linear mRNA at Q2W
    mrna = simulate_modality_pbpk_pd(
        target="FGF21", indication="MASLD", modality="mrna_linear", target_tissue="liver"
    )
    circ = simulate_modality_pbpk_pd(
        target="FGF21", indication="MASLD", modality="circrna", target_tissue="liver"
    )
    assert circ["pd_summary"]["trough_effect_last_interval_pct"] > mrna["pd_summary"]["trough_effect_last_interval_pct"]

    # Somatic CRISPR editing retains durable day-180 edited allele fraction from single IV dose
    edit = simulate_modality_pbpk_pd(
        target="PNPLA3", indication="MASLD", modality="somatic_crispr_cas9", target_tissue="liver"
    )
    assert edit["regimen"]["n_doses"] == 1
    assert edit["pd_summary"]["trough_effect_last_interval_pct"] >= 25.0

    # GalNAc-siRNA concentrates strongly in liver over plasma
    gal = simulate_modality_pbpk_pd(
        target="PNPLA3", indication="MASLD", modality="sirna_galnac", target_tissue="liver"
    )
    assert gal["pk_summary"]["target_tissue_to_plasma_auc_ratio"] > 10.0

    # Exact Hill Emax equation check
    er_half = evaluate_exposure_response(concentration_nm=5.0, ec50_nm=5.0, emax_pct=90.0, hill_n=1.5)
    assert er_half["effect_pct"] == pytest.approx(45.0, abs=1e-3)
    er_hi = evaluate_exposure_response(concentration_nm=50.0, ec50_nm=5.0, emax_pct=90.0, hill_n=1.5)
    assert er_hi["effect_pct"] > er_half["effect_pct"]


def test_interspecies_scaling_and_deterministic_sensitivity_uncertainty() -> None:
    sc = scale_interspecies_pk(
        target="PNPLA3",
        indication="MASLD",
        modality="sirna_galnac",
        human_cl_l_h=0.80,
        human_vd_l=35.0,
        human_dose_mg=150.0,
    )
    sp = sc["species_projections"]
    assert sp["mouse"]["predicted_cl_l_h"] < sp["rat"]["predicted_cl_l_h"] < sp["cynomolgus_monkey"]["predicted_cl_l_h"] < sp["human"]["predicted_cl_l_h"]
    assert sc["recommended_preclinical_species"]["primary"] == "cynomolgus_monkey"

    s1 = run_sensitivity_and_uncertainty(
        target="GLP1R", indication="diabetes", modality="peptide_lipopeptide", target_tissue="pancreas"
    )
    s2 = run_sensitivity_and_uncertainty(
        target="GLP1R", indication="diabetes", modality="peptide_lipopeptide", target_tissue="pancreas"
    )
    assert s1["sensitivity_sha256"] == s2["sensitivity_sha256"]
    lo, med, hi = s1["uncertainty_envelope_p5_p50_p95"]["t_half_h"]
    assert lo <= med <= hi


@pytest.mark.needs_cli("admetcraft-cli")
def test_admetcraft_hard_blocked_on_peptides_and_scoped_for_small_mol_components() -> None:
    # Hard block on peptide PK
    with pytest.raises(ExcludedModelError):
        evaluate_small_mol_component_admet(
            component_name="GLP1_peptide",
            smiles="CC(C)C",
            component_role="peptide_pk",
            parent_modality="peptide_linear",
        )
    # CLI exit code 2 on blocked peptide PK
    rc = pkpd_cli_main(
        [
            "admet-component",
            "--name",
            "GLP1_peptide",
            "--smiles",
            "CC(C)C",
            "--role",
            "peptide_pk",
            "--parent-modality",
            "peptide_linear",
        ]
    )
    assert rc == 2

    # Allowed for small-molecule lipid/linker component ONLY
    c18 = CURATED_COMPONENT_SMILES["C18_octadecanedioic_acid"]
    res = evaluate_small_mol_component_admet(
        component_name="C18_octadecanedioic_acid",
        smiles=c18["smiles"],
        component_role=c18["role"],
        parent_modality="peptide_lipopeptide",
    )
    assert res["peptide_pk_exclusion_enforced"] is True
    if res["evaluated"]:
        assert res["molecular_weight_da"] == pytest.approx(314.46, abs=1.0)
        assert len(res["provenance_sha256"]) == 64


def test_omics_analyst_local_nca_and_privacy_pii_blocks(tmp_path: Path) -> None:
    # 1. Valid synthetic anonymized PK NCA table (exact mono-exponential t1/2 = 6.0 h)
    k = math.log(2.0) / 6.0
    nca_csv = tmp_path / "anon_pk_nca.csv"
    lines = ["subject_id,group,time,conc"]
    for sid in ("SUBJ_001", "SUBJ_002"):
        for t in (0.5, 1.0, 2.0, 4.0, 8.0, 12.0, 24.0):
            c = 1000.0 * math.exp(-k * t) if t >= 1.0 else 600.0
            lines.append(f"{sid},GLP1R_LIPO_1MG,{t},{c:.4f}")
    nca_csv.write_text("\n".join(lines) + "\n", encoding="utf-8")

    nca = ingest_local_pk_nca_table(nca_csv, dose_mg_kg=1.0, route="extravascular")
    assert nca["evidence_type"] == "measured"
    assert nca["privacy_verified_no_pii"] is True
    assert nca["group_summary"]["GLP1R_LIPO_1MG"]["t_half_mean"] == pytest.approx(6.0, abs=0.05)

    # 2. Valid anonymized 4PL dose-response table
    dr_csv = tmp_path / "anon_dose_response.csv"
    dr_csv.write_text(
        "compound,dose,response\n"
        "CAND_01,0.1,5\nCAND_01,1.0,22\nCAND_01,10.0,55\nCAND_01,100.0,90\nCAND_01,1000.0,95\n",
        encoding="utf-8",
    )
    dr = ingest_local_dose_response_table(dr_csv, dose_unit="nM", activity_cutoff=50.0)
    assert dr["evidence_type"] == "measured"
    assert dr["curves"][0]["active_call"] == "active"
    assert 3.0 < dr["curves"][0]["empirical_ec50"] < 15.0

    # 3. Privacy blocks: restricted path segments MUST raise PrivacyViolationError
    for bad_path in (
        Path("/tmp/_PRIVADO/pk.csv"),
        Path("/tmp/00_raw/clinical.csv"),
        Path("/tmp/Clin-ViaObesidad_RENDITIONS/table.csv"),
    ):
        with pytest.raises(PrivacyViolationError):
            ingest_local_pk_nca_table(bad_path)

    # 4. PII column block
    pii_csv = tmp_path / "bad_pii.csv"
    pii_csv.write_text("subject_id,patient_name,group,time,conc\nS1,Jane Doe,G1,1,100\n", encoding="utf-8")
    with pytest.raises(PrivacyViolationError):
        ingest_local_pk_nca_table(pii_csv)

    # 5. PII email cell value block
    email_csv = tmp_path / "bad_email.csv"
    email_csv.write_text("subject_id,group,time,conc\njane@example.com,G1,1,100\n", encoding="utf-8")
    with pytest.raises(PrivacyViolationError):
        ingest_local_pk_nca_table(email_csv)


def test_wp07_scope_and_vector_governance_blocks() -> None:
    with pytest.raises(ScopeGuardError):
        simulate_modality_pbpk_pd(target="FAKE_GENE", indication="MASLD", modality="sirna_galnac")
    with pytest.raises(ScopeGuardError):
        simulate_modality_pbpk_pd(target="GLP1R", indication="cancer", modality="peptide_lipopeptide")
    with pytest.raises(ValueError, match="SCOPE-GUARD"):
        simulate_modality_pbpk_pd(target="FGF21", indication="MASLD", modality="mrna_linear", target_tissue="brain")
    with pytest.raises(VectorGovernanceError):
        simulate_modality_pbpk_pd(
            target="PNPLA3", indication="MASLD", modality="somatic_crispr_cas9", somatic_only=False
        )
    with pytest.raises(VectorGovernanceError):
        simulate_modality_pbpk_pd(
            target="FGF21", indication="MASLD", modality="viral_vector_aav", modify_tropism=True
        )
    with pytest.raises(VectorGovernanceError):
        simulate_modality_pbpk_pd(
            target="FGF21", indication="MASLD", modality="viral_vector_aav", modify_replication=True
        )
