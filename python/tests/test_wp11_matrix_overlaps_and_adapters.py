"""WP-11 Tests: Responsibility Matrix, Overlap Audit, Thin Canonical Adapters, Dependency Direction & Daemon Installer."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from craftbio_cmc.guardrails import ComplianceBlockedError
from craftbio_develop.registry import ExcludedModelError
from craftbio_interop.adapters import (
    CanonicalComplianceAdapter,
    CanonicalExclusionAdapter,
    CanonicalPathCraftAdapter,
    CanonicalRnaFoldingAdapter,
    CanonicalTepitoPeAdapter,
)
from craftbio_interop.audit import audit_dependency_direction
from craftbio_interop.cli import main as interop_cli_main
from craftbio_interop.contract import validate_contract_envelope
from craftbio_interop.daemon_installer import (
    plan_or_install_daemon_manifest,
    validate_tool_manifest_for_daemon,
)
from craftbio_interop.matrix import audit_overlaps, build_responsibility_matrix
from craftbio_pkpd.omics_bridge import PrivacyViolationError

REPO_ROOT = Path(__file__).resolve().parents[2]


def test_responsibility_matrix_completeness_determinism_and_overlap_audit() -> None:
    m1 = build_responsibility_matrix()
    m2 = build_responsibility_matrix()
    assert m1["matrix_sha256"] == m2["matrix_sha256"]

    # Must cover all 7 apps, all 11 packages (WP-01..WP-11), and private daemon consumer
    comps = set(m1["components"].keys())
    for required in (
        "PathCraft", "GeneCraft", "SeqCraft", "BiomolCraft", "DockCraft", "ChemCraft", "AdmetCraft",
        "craftbio-daemon",
        "craftbio_pnt", "craftbio_bench", "craftbio_discover", "craftbio_develop", "craftbio_rna",
        "craftbio_delivery", "craftbio_pkpd", "craftbio_cmc", "craftbio_regulatory",
        "craftbio_orchestrator", "craftbio_interop",
    ):
        assert required in comps
    assert m1["components"]["craftbio-daemon"]["layer"] == "daemon_consumer"
    assert m1["status_counts"]["excluded"] == 2
    assert m1["status_counts"]["not_evaluated"] == 1

    ov = audit_overlaps()
    assert ov["n_overlaps_detected"] == 8
    assert ov["all_resolved_with_canonical_owner"] is True
    assert set(ov["excluded_models_intact"]) == {"admetcraft_qsar_peptide", "seqcraft_solubility_peptide"}


def test_thin_canonical_adapters_preserve_exclusions_scales_and_compliance() -> None:
    # OLAP-04: Excluded WP-02 models remain HARD-BLOCKED on peptides
    with pytest.raises(ExcludedModelError):
        CanonicalExclusionAdapter.assert_model_allowed(model_key="admetcraft_qsar_peptide", modality="peptide_linear")
    with pytest.raises(ExcludedModelError):
        CanonicalExclusionAdapter.assert_model_allowed(model_key="seqcraft_solubility_peptide", modality="peptide_cyclic")
    with pytest.raises(ExcludedModelError):
        CanonicalExclusionAdapter.assert_model_allowed(model_key="seqcraft_peptide_solubility", modality="peptide_cyclic")
    with pytest.raises(ExcludedModelError):
        CanonicalExclusionAdapter.evaluate_small_molecule_fragment(
            component_name="bad_pep", smiles="CC(N)C(=O)O", role="peptide", target="GLP1R", indication="diabetes", parent_modality="peptide_linear"
        )

    # OLAP-04/06: Small-molecule lipid tail allowed and wrapped in verified ContractEnvelope v1.0
    env_lip = CanonicalExclusionAdapter.evaluate_small_molecule_fragment(
        component_name="C16_palmitoyl_acid",
        smiles="CCCCCCCCCCCCCCCC(=O)O",
        role="lipid_tail",
        target="GLP1R",
        indication="diabetes",
        parent_modality="peptide_lipopeptide",
    )
    assert validate_contract_envelope(env_lip)["valid"] is True
    assert env_lip["source"]["component"] == "AdmetCraft"

    # OLAP-02: Turner-2004 explicitly tagged with energy_scale != BiomolCraft 2D
    env_rna = CanonicalRnaFoldingAdapter.fold_turner2004(
        sequence="GGGAAACCC", target="FGF21", indication="MASLD", modality="mrna_linear"
    )
    assert validate_contract_envelope(env_rna)["valid"] is True
    assert env_rna["payload"]["energy_scale"] == "turner_2004_kcal_mol"
    assert env_rna["payload"]["distinct_from_biomolcraft_2d_scale"] is True

    # OLAP-03: TepitoPe parity wrapper keeps BiomolCraft canonical attribution
    env_tep = CanonicalTepitoPeAdapter.score_peptide_mhc2(
        sequence="HAEGTFTSDVSSYLEGQAAK", target="GLP1R", indication="diabetes"
    )
    assert validate_contract_envelope(env_tep)["valid"] is True
    assert env_tep["source"]["component"] == "BiomolCraft"

    # OLAP-05: ComplianceGate adapter blocks banned motif / HighConsequence and allows benign sequence
    env_cg = CanonicalComplianceAdapter.screen_construct(
        target="PNPLA3", indication="MASLD", modality="sirna_galnac", sequence_or_structure="GCUAGCUAGCUAGCUAGCUAA"
    )
    assert validate_contract_envelope(env_cg)["valid"] is True
    assert env_cg["payload"]["allowed"] is True
    with pytest.raises(ComplianceBlockedError):
        CanonicalComplianceAdapter.screen_construct(
            target="PNPLA3",
            indication="MASLD",
            modality="sirna_galnac",
            sequence_or_structure="GCUAGCUAGCUAGCUAGCUAA",
            risk_class="HighConsequence",
        )
    with pytest.raises(ComplianceBlockedError):
        CanonicalComplianceAdapter.screen_construct(
            target="PNPLA3",
            indication="MASLD",
            modality="sirna_galnac",
            sequence_or_structure="GCUAGCUAGCUAGCUAGCUAA",
            banned_motifs=("GCUAGC",),
        )

    # OLAP-07: PathCraft wrapper enforces uncalibrated_pending_wp02
    env_pc = CanonicalPathCraftAdapter.wrap_target_modality_signal(
        target="PNPLA3", indication="MASLD", modality="sirna_galnac", pathcraft_signal={"rank": 1, "pathway": "lipid_droplet"}
    )
    assert validate_contract_envelope(env_pc)["valid"] is True
    assert env_pc["calibration_status"] == "uncalibrated_pending_wp02"


def test_dependency_direction_clean_and_governed_daemon_installer(tmp_path: Path) -> None:
    # Strict private -> public dependency audit across ALL Python & Cargo files in craftbio-libs
    dep = audit_dependency_direction(repo_root=REPO_ROOT)
    assert dep["clean"] is True, dep["violations"]
    assert dep["py_files_scanned"] >= 45
    assert dep["cargo_files_scanned"] >= 5

    # ToolManifest validation rejects network=True or is_private=True
    bad_man = json.loads((REPO_ROOT / "orchestration" / "wp10" / "craftbiod_registry_manifest.json").read_text(encoding="utf-8"))
    bad_man["allows_external_network"] = True
    assert len(validate_tool_manifest_for_daemon(bad_man)) >= 1

    # Dry-run writes ZERO files
    reg_dir = tmp_path / "registry.d"
    desc = plan_or_install_daemon_manifest(target_registry_dir=reg_dir, dry_run=True)
    assert desc["dry_run"] is True
    assert desc["action_taken"] == "dry_run_no_writes"
    assert not reg_dir.exists()

    # Apply WITHOUT explicit confirm_install MUST be blocked
    with pytest.raises(PermissionError):
        plan_or_install_daemon_manifest(target_registry_dir=reg_dir, dry_run=False, confirm_install=False)

    # Restricted private target path MUST be blocked
    with pytest.raises(PrivacyViolationError):
        plan_or_install_daemon_manifest(target_registry_dir=tmp_path / "_PRIVADO" / "registry.d", dry_run=True)

    # Controlled confirmed install into temporary test dir succeeds with 0644 & matching SHA-256
    applied = plan_or_install_daemon_manifest(target_registry_dir=reg_dir, dry_run=False, confirm_install=True)
    assert applied["action_taken"] == "installed_verified_0644"
    assert applied["written_sha256"] == applied["source_sha256"]
    dest = reg_dir / "craftbio-campaign.json"
    assert dest.is_file()
    assert (dest.stat().st_mode & 0o777) == 0o644

    # CLI docs-check & blocked purchase flag
    assert interop_cli_main(["docs-check"]) == 0
    assert interop_cli_main(["matrix", "--enable-purchasing"]) == 2
