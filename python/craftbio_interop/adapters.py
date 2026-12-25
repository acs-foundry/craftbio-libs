"""WP-11 Thin Canonical Consolidation Adapters (Single-Owner Policy Without Breaking APIs).

// SCOPE-GUARD:
// - Resolves OLAP-01..OLAP-07 via thin, contract-wrapped adapters delegating strictly to the single
//   canonical owner of each capability, returning verified `craftbio-contract/1.0` envelopes.
// - NEVER weakens WP-02 model exclusions (`AdmetCraft` QSAR / `SeqCraft` solubility on peptides),
//   ComplianceGate, vector governance, or somatic-only invariants.
"""

from __future__ import annotations

from typing import Any

from craftbio_cmc.guardrails import run_compliance_and_sequence_screen
from craftbio_develop.peptide_endpoints import evaluate_peptide_hla_drb1
from craftbio_develop.registry import ExcludedModelError, guard_against_excluded_model
from craftbio_interop.contract import migrate_to_contract_envelope
from craftbio_pkpd.admet_adapter import evaluate_small_mol_component_admet
from craftbio_rna.turner2004 import fold_turner2004


class CanonicalExclusionAdapter:
    """OLAP-04 / OLAP-06 single canonical exclusion & small-molecule domain partition adapter."""

    _KEY_ALIASES: dict[str, str] = {
        "seqcraft_peptide_solubility": "seqcraft_solubility_peptide",
        "seqcraft_solubility": "seqcraft_solubility_peptide",
        "admetcraft_peptide": "admetcraft_qsar_peptide",
    }

    @classmethod
    def assert_model_allowed(cls, *, model_key: str, modality: str) -> None:
        # // SCOPE-GUARD: Delegates strictly to WP-04 single canonical exclusion guard
        canonical_key = cls._KEY_ALIASES.get(model_key, model_key)
        guard_against_excluded_model(canonical_key, modality)

    @staticmethod
    def evaluate_small_molecule_fragment(
        *,
        component_name: str,
        smiles: str,
        role: str,
        target: str,
        indication: str,
        parent_modality: str,
        allowlist_path: Any = None,
    ) -> dict[str, Any]:
        """Allow AdmetCraft ONLY for small-molecule lipid/linker/excipient fragments; hard-block peptides."""
        if role == "peptide" or parent_modality.startswith("peptide_") and role not in ("ionizable_lipid", "linker", "lipid_tail", "excipient"):
            guard_against_excluded_model("admetcraft_qsar_peptide", "peptide_linear")
        raw = evaluate_small_mol_component_admet(
            component_name=component_name,
            smiles=smiles,
            component_role=role,
            parent_modality=parent_modality,
        )
        return migrate_to_contract_envelope(
            raw,
            source_path_or_uri=f"admetcraft_scoped:{component_name}",
            component="AdmetCraft",
            component_version="1.4.0",
            layer="app",
            kind="evidence",
            evidence_type="predicted",
            calibration_status="conditional_wp02",
            indications=[indication],
            human_targets=[target],
            modalities=[parent_modality],
            uncertainty_summary="AdmetCraft TDC QSAR strictly restricted to MW<=900 Da lipid/linker fragment; hard-excluded on peptides.",
            allowlist_path=allowlist_path,
        )


class CanonicalRnaFoldingAdapter:
    """OLAP-02 explicit energy-scale separator between Turner-2004 (kcal/mol) and BiomolCraft 2D scale."""

    @staticmethod
    def fold_turner2004(
        *,
        sequence: str,
        target: str,
        indication: str,
        modality: str,
        allowlist_path: Any = None,
    ) -> dict[str, Any]:
        res = fold_turner2004(sequence)
        payload = {
            "schema_version": "craftbio-wp11-rna-fold-adapter/1.0",
            "canonical_engine": "craftbio_rna.turner2004",
            "energy_scale": "turner_2004_kcal_mol",
            "distinct_from_biomolcraft_2d_scale": True,
            "mfe_kcal_mol": res.mfe_kcal_mol,
            "dot_bracket": res.dot_bracket,
            "paired_fraction_pct": res.paired_fraction_pct,
            "length_nt": res.folded_len,
            "truncated": res.truncated,
            "limitations": [
                "No pseudoknots modeled.",
                "No m1Psi / 2'-OMe / LNA modified-nucleoside DeltaG shift parameters.",
            ],
        }
        return migrate_to_contract_envelope(
            payload,
            source_path_or_uri="craftbio_rna.turner2004",
            component="craftbio_rna",
            component_version="1.0.0",
            layer="package",
            kind="evidence",
            evidence_type="computed",
            calibration_status="uncalibrated_pending_wp02",
            indications=[indication],
            human_targets=[target],
            modalities=[modality],
            uncertainty_summary="Authentic Turner-2004 (37 C, 1 M NaCl) kcal/mol MFE; never conflated with BiomolCraft in-house 2D scale.",
            allowlist_path=allowlist_path,
        )


class CanonicalTepitoPeAdapter:
    """OLAP-03 verified parity wrapper preserving BiomolCraft as canonical TepitoPe algorithm owner."""

    @staticmethod
    def score_peptide_mhc2(
        *,
        sequence: str,
        target: str,
        indication: str,
        modality: str = "peptide_linear",
        allowlist_path: Any = None,
    ) -> dict[str, Any]:
        raw = evaluate_peptide_hla_drb1(sequence)
        payload = {
            "schema_version": "craftbio-wp11-tepitope-parity/1.0",
            "canonical_algorithm_owner": "BiomolCraft (v1.3.0 HLA-DRB1 TepitoPe 9-mer matrix)",
            "wrapper_engine": "craftbio_develop.peptide_endpoints.evaluate_peptide_hla_drb1",
            "unit": "tepitope_max_9mer_score",
            "result": raw,
        }
        return migrate_to_contract_envelope(
            payload,
            source_path_or_uri="craftbio_develop:tepitope_parity_wrapper",
            component="BiomolCraft",
            component_version="1.3.0",
            layer="app",
            kind="evidence",
            evidence_type="predicted",
            calibration_status="conditional_wp02",
            indications=[indication],
            human_targets=[target],
            modalities=[modality],
            uncertainty_summary="Verified Python parity port of BiomolCraft HLA-DRB1 TepitoPe; peptide MHC-I remains not_evaluated.",
            allowlist_path=allowlist_path,
        )


class CanonicalComplianceAdapter:
    """OLAP-05 thin ComplianceGate wrapper aligned with GeneCraft `gene-core::evaluate_compliance`."""

    @staticmethod
    def screen_construct(
        *,
        target: str,
        indication: str,
        modality: str,
        sequence_or_structure: str,
        project_id: str = "craftbio-interop-screen",
        purpose: str = "in silico therapeutic construct screening",
        host: str = "in_vitro",
        risk_class: str = "Standard",
        somatic_only: bool = True,
        banned_motifs: tuple[str, ...] = (),
        allowlist_path: Any = None,
    ) -> dict[str, Any]:
        # // SCOPE-GUARD: Reuses WP-08 GeneCraft-aligned ComplianceGate without weakening any block
        raw = run_compliance_and_sequence_screen(
            project_id=project_id,
            purpose=purpose,
            human_target=target,
            indication=indication,
            modality=modality,
            sequence_or_structure=sequence_or_structure,
            host=host,
            risk_class=risk_class,
            somatic_only=somatic_only,
            banned_motifs=banned_motifs,
            allowlist_path=allowlist_path,
        )
        return migrate_to_contract_envelope(
            raw,
            source_path_or_uri="genecraft_compliance_gate_parity",
            component="GeneCraft",
            component_version="0.4.2",
            layer="app",
            kind="evidence",
            evidence_type="computed",
            calibration_status="not_applicable",
            indications=[indication],
            human_targets=[target],
            modalities=[modality],
            uncertainty_summary="Deterministic CompliancePolicy::default() sequence & scope gate aligned with GeneCraft gene-core.",
            allowlist_path=allowlist_path,
        )


class CanonicalPathCraftAdapter:
    """OLAP-07 wrapper enforcing mandatory `uncalibrated_pending_wp02` tag on PathCraft target rankings."""

    @staticmethod
    def wrap_target_modality_signal(
        *,
        target: str,
        indication: str,
        modality: str,
        pathcraft_signal: dict[str, Any],
        allowlist_path: Any = None,
    ) -> dict[str, Any]:
        payload = {
            "schema_version": "craftbio-wp11-pathcraft-wrapper/1.0",
            "canonical_owner": "PathCraft (pathcraft-cli 1.4.0)",
            "calibration_warning": "uncalibrated_pending_wp02 — PathCraft target-modality ranking lacks held-out WP-02 clinical benchmark.",
            "signal": pathcraft_signal,
        }
        return migrate_to_contract_envelope(
            payload,
            source_path_or_uri="pathcraft-cli:1.4.0",
            component="PathCraft",
            component_version="1.4.0",
            layer="app",
            kind="evidence",
            evidence_type="predicted",
            calibration_status="uncalibrated_pending_wp02",
            indications=[indication],
            human_targets=[target],
            modalities=[modality],
            uncertainty_summary="Causal KG signal from PathCraft 1.4.0; explicitly marked uncalibrated_pending_wp02.",
            allowlist_path=allowlist_path,
        )


__all__ = [
    "ExcludedModelError",
    "CanonicalExclusionAdapter",
    "CanonicalRnaFoldingAdapter",
    "CanonicalTepitoPeAdapter",
    "CanonicalComplianceAdapter",
    "CanonicalPathCraftAdapter",
]
