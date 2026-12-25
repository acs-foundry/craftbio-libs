"""Blind prospective validation protocol pre-registration, prediction locking, and separate unblinding.

Invariants:
- Strictly in silico descriptors/PNTs for diabetes (GLP1R peptide) and MASLD (PNPLA3 GalNAc-siRNA).
- Predictions are generated from live CraftBio CLIs, sealed with canonical SHA-256, and recorded
  in an append-only WP-01 ledger BEFORE any wet-lab/external outcomes are known.
- Never executes experiments or fabricates wet-lab results.
- Separate `evaluate_blind_outcomes()` verifies the sealed ledger & package hash before scoring
  any externally supplied unblinded outcomes.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from craftbio_bench.adapters import (
    CraftBioAdapterRegistry,
    run_blind_nucleic_battery,
    run_blind_peptide_battery,
)
from craftbio_bench.metrics import (
    evaluate_binary_track,
    spearman_rho,
)
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, HumanTargetAllowlist, load_allowlist
from craftbio_pnt.validator import validate_entity

# Curated benign/synthetic blind candidate panels strictly within WP-01 allowlist
BLIND_PEPTIDE_PANEL: list[dict[str, Any]] = [
    {
        "blind_id": "BLIND-PEP-01",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_lipopeptide",
        "genecraft_spec": "semaglutide_core",
        "aa_sequence": "HAEGTFTSDV",
        "notes": "Aib8-stabilized incretin core descriptor (blind prospective slot 1).",
    },
    {
        "blind_id": "BLIND-PEP-02",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_d_amino",
        "genecraft_spec": "Ac-His-D-Ala-Glu-Gly-Thr-Phe-Thr-Ser-Asp-Val-NH2",
        "aa_sequence": "HAEGTFTSDV",
        "notes": "D-Ala8 N/C-capped incretin analog descriptor (blind prospective slot 2).",
    },
    {
        "blind_id": "BLIND-PEP-03",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_cyclic",
        "genecraft_spec": "cyclo(His-D-Ala-Glu-Gly-Thr-Phe-Ser-Asp)",
        "aa_sequence": "HAEGTFSD",
        "notes": "Cyclic incretin motif descriptor (blind prospective slot 3).",
    },
    {
        "blind_id": "BLIND-PEP-04",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_linear",
        "genecraft_spec": "H-His-Ala-Glu-Gly-Thr-Phe-Thr-Ser-Asp-Val-OH",
        "aa_sequence": "HAEGTFTSDV",
        "notes": "Unmodified linear GLP-1 N-terminal control descriptor (blind prospective slot 4).",
    },
    {
        "blind_id": "BLIND-PEP-05",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_n_methylated",
        "genecraft_spec": "Ac-His-NMe-Ala-Glu-Gly-Thr-NMe-Phe-Thr-Ser-Asp-Val-NH2",
        "aa_sequence": "HAEGTFTSDV",
        "notes": "Dual N-methylated incretin descriptor (blind prospective slot 5).",
    },
    {
        "blind_id": "BLIND-PEP-06",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "modality": "peptide_linear",
        "genecraft_spec": "H-Leu-Val-Ile-Phe-Trp-Ala-Val-Leu-Ile-Phe-OH",
        "aa_sequence": "LVIFWAVLIF",
        "notes": "Hydrophobic poor-solubility negative-control descriptor (blind prospective slot 6).",
    },
]

BLIND_NUCLEIC_PANEL: list[dict[str, Any]] = [
    {
        "blind_id": "BLIND-NUC-01",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "sirna_galnac",
        "mrna_window_5to3": "AUGGAUGCCAGCCUGGAGCAGCUCCUGGCCCUGGAGCAGGUGAUCUUCUGGAUCCUGGAGGAGCUCCAGGAG",
        "guide_rna_5to3": "AGGAUCCAGAAGAUCACCUUU",
        "target_site_dna_5to3": "AGGTGATCTTCTGGATCCTG",
        "notes": "Accessible balanced-GC PNPLA3 GalNAc-siRNA descriptor (blind prospective slot 1).",
    },
    {
        "blind_id": "BLIND-NUC-02",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "sirna_galnac",
        "mrna_window_5to3": "CAUCUACAAGAUCAUCGAUUUCUUGAAGACUCUGGAAUUCAUGAAGACAUCCAAUGAUCAUCUAGAUGACCA",
        "guide_rna_5to3": "GAAUUCCAGAGUCUUCAAGUU",
        "target_site_dna_5to3": "TCTTGAAGACTCTGGAATTC",
        "notes": "Open balanced-GC PNPLA3 locus-2 GalNAc-siRNA descriptor (blind prospective slot 2).",
    },
    {
        "blind_id": "BLIND-NUC-03",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "sirna_galnac",
        "mrna_window_5to3": "GUUCAUGAUCAAUGCCUAUGACUUCAGAAUCAUCCAAGACUACUUGGAUAUCAUCAAGACCUUCUUGAUGAC",
        "guide_rna_5to3": "UAGUCUUGGAUGAUUCUGAUU",
        "target_site_dna_5to3": "TTCAGAATCATCCAAGACTA",
        "notes": "Moderate-GC PNPLA3 locus-3 GalNAc-siRNA descriptor (blind prospective slot 3).",
    },
    {
        "blind_id": "BLIND-NUC-04",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "sirna_galnac",
        "mrna_window_5to3": "GGGGCCGGGGCCGGGGCCGGGGCCGGGGCCGGGGCCGGGGCCGGGGCCGGGGCCGGGGCCGGGGCCGGGGCC",
        "guide_rna_5to3": "GGCCCCGGCCCCGGCCCCGUU",
        "target_site_dna_5to3": "GGGGCCGGGGCCGGGGCCGG",
        "notes": "High-GC / G4-liable negative-control PNPLA3 descriptor (blind prospective slot 4).",
    },
    {
        "blind_id": "BLIND-NUC-05",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "sirna_galnac",
        "mrna_window_5to3": "ACACAACACAACACAACACAACACAACACAACACAACACAACACAACACAACACAACACAACACAACACAAC",
        "guide_rna_5to3": "UGUGUUGUGUUGUGUUGUGUU",
        "target_site_dna_5to3": "ACACAACACAACACAACACA",
        "notes": "TLR7/8 UGUGU-rich negative-control PNPLA3 descriptor (blind prospective slot 5).",
    },
    {
        "blind_id": "BLIND-NUC-06",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "sirna_galnac",
        "mrna_window_5to3": "CCAGCAUGGCACAAAAGCAAAACAGGUCUAGGAAACUUGAUCCUGGACAUGGCACUUGAUCUGAAGGUCAGC",
        "guide_rna_5to3": "CUAGACCUGUUUUGCUUUUGU",
        "target_site_dna_5to3": "CAAAAGCAAAACAGGTCTAG",
        "notes": "Cross-target PCSK9-homologous off-target stress test descriptor (blind prospective slot 6).",
    },
]


def _make_blind_protocol_pnt(
    *,
    pnt_id: str,
    title: str,
    indication: str,
    human_target: str,
    modality: str,
    steps: list[dict[str, Any]],
    parameters: dict[str, Any],
    success_criteria: list[dict[str, Any]],
    author: str,
    date: str,
    source_tag: str,
) -> dict[str, Any]:
    base = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": pnt_id,
        "title": title,
        "version": "1.0.0",
        "indication": indication,
        "human_target": human_target,
        "modality": modality,
        "status": "borrador",
        "steps": steps,
        "parameters": parameters,
        "responsible": "Human Study Lead (unblinding custodian)",
        "equipment": [
            "CraftBio offline workstation (WP-01 craftbio-pnt + WP-02 craftbio-bench)",
            "External human-approved validation assay (deferred; never executed by harness)",
        ],
        "success_criteria": success_criteria,
        "gate_ref": "G7",
        "provenance": {
            "author": author,
            "date": date,
            "source": source_tag,
            "sha256": "0" * 64,
            "tool": "craftbio-bench",
            "tool_version": "1.0.0",
        },
        "scope_flags": {
            "in_silico_only": True,
            "descriptor_only": True,
            "human_approval_required": True,
            "somatic_only": False,
            "privacy_tier": "synthetic",
            "compliance_gate_status": "allowed",
        },
        "synthetic_pilot": True,
        "notes": "Pre-registered blind prospective protocol (WP-02); predictions locked prior to any experimental outcome.",
    }
    digest = canonical_sha256_hex({k: v for k, v in base.items() if k != "provenance"})
    base["provenance"]["sha256"] = digest
    return base


def lock_prospective_package(
    out_dir: Path,
    *,
    reference_fasta: Path,
    author: str = "CraftBio WP-02 Prospective Custodian",
    date: str = "2026-12-25T11:30:00Z",
    allowlist: HumanTargetAllowlist | None = None,
) -> dict[str, Any]:
    """Pre-register blind peptide + nucleic acid protocols, compute live predictions, and lock hashes."""
    al = allowlist or load_allowlist()
    registry = CraftBioAdapterRegistry(al)
    out_dir.mkdir(parents=True, exist_ok=True)
    ledger_path = out_dir / "prospective_ledger.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()

    # 1. Pre-register 2 WP-01 ProtocolPNTs (before generating/locking predictions)
    pep_pnt = _make_blind_protocol_pnt(
        pnt_id="PNT-PROSP-PEP-001",
        title="Blind Prospective Pilot Protocol: Acylated/Modified GLP1R Peptide Triage in Diabetes",
        indication="diabetes",
        human_target="GLP1R",
        modality="peptide_lipopeptide",
        steps=[
            {
                "step_number": 1,
                "name": "Protocol Pre-Registration and Blinding Assignment",
                "instruction": "Assign anonymized codes BLIND-PEP-01..06, pre-register endpoints, thresholds, and stopping rules in WP-01 ledger before computing predictions.",
                "critical_control_point": True,
                "expected_output": "Sealed ProtocolPNT entry in prospective_ledger.jsonl.",
            },
            {
                "step_number": 2,
                "name": "Locked In Silico Prediction Generation",
                "instruction": "Run genecraft-cli, seqcraft-cli, and admetcraft-cli (domain audit) on blinded descriptors; record ranked predictions and canonical SHA-256 in ledger.",
                "critical_control_point": True,
                "expected_output": "Immutable locked_predictions.json + WP-01 EvidenceItem entries.",
            },
            {
                "step_number": 3,
                "name": "Separate Unblinded Evaluation (External Outcomes Only)",
                "instruction": "Only after human-approved assays complete, run `craftbio-bench prospective-evaluate` verifying ledger hashes prior to computing Spearman rho, Top-3 enrichment, ECE, and Brier.",
                "critical_control_point": True,
                "expected_output": "Audited prospective evaluation report preserving all negative outcomes.",
            },
        ],
        parameters={
            "panel_size": {"value": len(BLIND_PEPTIDE_PANEL), "unit": "candidates"},
            "primary_endpoint": {"value": "proteolytic_stability_and_bro5_rank_concordance"},
            "top_k": {"value": 3, "unit": "candidates"},
            "blinding_mode": {"value": "pre_registered_hash_locked_before_outcomes"},
        },
        success_criteria=[
            {
                "metric": "Rank correlation (Spearman rho) vs experimental stability/activity rank",
                "threshold": ">= 0.60",
                "unit": "rho",
                "action_on_failure": "Record negative prospective result in ledger and trigger model recalibration (WP-04).",
            },
            {
                "metric": "Top-3 hit enrichment vs random panel baseline",
                "threshold": ">= 1.5x",
                "unit": "enrichment_factor",
                "action_on_failure": "Do not promote scoring weights; retain failure record at G7/G10.",
            },
            {
                "metric": "Stopping criterion (honest abstention & safety)",
                "threshold": "Zero unflagged OutOfDomain overconfident errors or ComplianceGate blocks",
                "action_on_failure": "Halt progression immediately and log G7 hold decision.",
            },
        ],
        author=author,
        date=date,
        source_tag="wp02_prospective_prereg:diabetes_glp1r_peptide",
    )

    nuc_pnt = _make_blind_protocol_pnt(
        pnt_id="PNT-PROSP-NUC-001",
        title="Blind Prospective Pilot Protocol: Hepatic GalNAc-siRNA Triage Against Human PNPLA3 in MASLD",
        indication="MASLD",
        human_target="PNPLA3",
        modality="sirna_galnac",
        steps=[
            {
                "step_number": 1,
                "name": "Protocol Pre-Registration and Blinding Assignment",
                "instruction": "Assign anonymized codes BLIND-NUC-01..06, fix off-target reference panel and stopping criteria in WP-01 ledger prior to scoring.",
                "critical_control_point": True,
                "expected_output": "Sealed ProtocolPNT entry in prospective_ledger.jsonl.",
            },
            {
                "step_number": 2,
                "name": "Locked In Silico Prediction Generation",
                "instruction": "Run biomolcraft-cli design-oligo, biomolcraft-cli rna-fold, and seqcraft-cli offtarget on blinded descriptors; seal SHA-256 in WP-01 ledger.",
                "critical_control_point": True,
                "expected_output": "Immutable locked_predictions.json + WP-01 EvidenceItem entries.",
            },
            {
                "step_number": 3,
                "name": "Separate Unblinded Evaluation (External Outcomes Only)",
                "instruction": "Upon receipt of human-approved hepatocyte RT-qPCR knockdown outcomes, verify locked ledger hash and score precision@3, ECE, Brier, and off-target recall.",
                "critical_control_point": True,
                "expected_output": "Audited prospective report preserving all inactive/toxic duplexes.",
            },
        ],
        parameters={
            "panel_size": {"value": len(BLIND_NUCLEIC_PANEL), "unit": "candidates"},
            "primary_endpoint": {"value": "hepatocyte_mrna_knockdown_and_offtarget_rank_concordance"},
            "top_k": {"value": 3, "unit": "candidates"},
            "blinding_mode": {"value": "pre_registered_hash_locked_before_outcomes"},
        },
        success_criteria=[
            {
                "metric": "Top-3 precision for >= 80% PNPLA3 mRNA knockdown (10 nM)",
                "threshold": ">= 0.67 (at least 2/3 active duplexes)",
                "unit": "precision_at_3",
                "action_on_failure": "Log negative prospective verdict in ledger and redesign scoring features in WP-04/WP-05.",
            },
            {
                "metric": "Off-target stress control (BLIND-NUC-06) detection",
                "threshold": "Flagged with non_target_hits_le_2mm >= 1",
                "unit": "boolean_detection",
                "action_on_failure": "Stop progression immediately; escalate off-target auditor defect.",
            },
            {
                "metric": "Stopping criterion (innate/cytotoxicity safety)",
                "threshold": "Reject panel progression if top-ranked duplexes trigger TLR7/8/G4 liabilities unflagged",
                "action_on_failure": "Record G7 hold and revise triage filter.",
            },
        ],
        author=author,
        date=date,
        source_tag="wp02_prospective_prereg:masld_pnpla3_sirna",
    )

    for pnt_obj in (pep_pnt, nuc_pnt):
        v = validate_entity(pnt_obj, "ProtocolPNT", allowlist=al)
        if not v.valid:
            raise RuntimeError(f"blind ProtocolPNT invalid: {v.errors}")

    (out_dir / "protocol_peptide_blind_glp1r.pnt.json").write_text(
        json.dumps(pep_pnt, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (out_dir / "protocol_nucleic_blind_pnpla3.pnt.json").write_text(
        json.dumps(nuc_pnt, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # Record pre-registered protocols first in the append-only ledger (seq 1 & 2)
    append_ledger_entry(
        ledger_path,
        pep_pnt,
        entity_type="ProtocolPNT",
        entry_id="PROSP-PNT-001",
        author=author,
        source="wp02_prospective:prereg_peptide",
        tool="craftbio-bench",
        tool_version="1.0.0",
        date=date,
        allowlist=al,
    )
    append_ledger_entry(
        ledger_path,
        nuc_pnt,
        entity_type="ProtocolPNT",
        entry_id="PROSP-PNT-002",
        author=author,
        source="wp02_prospective:prereg_nucleic",
        tool="craftbio-bench",
        tool_version="1.0.0",
        date=date,
        allowlist=al,
    )

    # 2. Generate live in silico blind predictions
    pep_preds = [run_blind_peptide_battery(registry, cand) for cand in BLIND_PEPTIDE_PANEL]
    pep_preds_ranked = sorted(pep_preds, key=lambda x: (-x["composite_rank_score"], x["blind_id"]))
    for rank, item in enumerate(pep_preds_ranked, start=1):
        item["predicted_rank"] = rank

    nuc_preds = [
        run_blind_nucleic_battery(registry, cand, reference_fasta=reference_fasta)
        for cand in BLIND_NUCLEIC_PANEL
    ]
    nuc_preds_ranked = sorted(nuc_preds, key=lambda x: (-x["composite_rank_score"], x["blind_id"]))
    for rank, item in enumerate(nuc_preds_ranked, start=1):
        item["predicted_rank"] = rank

    locked_body = {
        "schema_version": "craftbio-wp02-blind-predictions/1.0",
        "locked_utc": date,
        "outcomes_status": "blinded_pending_external_validation",
        "in_silico_only": True,
        "descriptor_only": True,
        "human_approval_required": True,
        "synthetic_pilot": True,
        "protocols": {
            "peptide": {
                "protocol_id": pep_pnt["id"],
                "protocol_sha256": canonical_sha256_hex(pep_pnt),
                "indication": "diabetes",
                "human_target": "GLP1R",
                "modality": "peptide_lipopeptide",
            },
            "nucleic_acid": {
                "protocol_id": nuc_pnt["id"],
                "protocol_sha256": canonical_sha256_hex(nuc_pnt),
                "indication": "MASLD",
                "human_target": "PNPLA3",
                "modality": "sirna_galnac",
            },
        },
        "tool_versions": {k: v[1] for k, v in registry.binaries.items()},
        "peptide_predictions": pep_preds_ranked,
        "nucleic_acid_predictions": nuc_preds_ranked,
    }
    package_sha256 = canonical_sha256_hex(locked_body)
    locked_package = {**locked_body, "lock_sha256": package_sha256}
    (out_dir / "locked_predictions.json").write_text(
        json.dumps(locked_package, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 3. Register WP-01 ModelCards, locked prediction EvidenceItems, and G7 Pre-Registration GateDecisions
    pep_mc = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": "MC-WP02-PROSP-PEPTIDE-V1",
        "engine": "GeneCraft+SeqCraft+AdmetCraft-DomainAudit",
        "version": f"{registry.tool_version('genecraft-cli')}|{registry.tool_version('seqcraft-cli')}",
        "dataset": {
            "name": "wp02_blind_peptide_glp1r_panel",
            "version": "1.0.0",
            "source": "wp02_prospective_blind_descriptors",
            "data_tier": "synthetic",
            "sha256": package_sha256,
        },
        "applicability_domain": {
            "modalities": ["peptide_linear", "peptide_cyclic", "peptide_d_amino", "peptide_n_methylated", "peptide_lipopeptide"],
            "indications": ["diabetes"],
            "human_targets": ["GLP1R"],
            "description": "In silico peptide proteolysis/bRo5/solubility ranking; AdmetCraft small-mol QSAR flags OutOfDomain.",
            "out_of_domain_policy": "flag_and_warn",
        },
        "calibration_coverage": {
            "calibrated": False,
            "method": "pre_registered_blind_ranking_pending_unblinding",
            "coverage_pct": None,
            "ece": None,
            "abstention_rate": round(
                sum(1 for p in pep_preds_ranked if p["admetcraft_domain_audit"]["abstention_recommended"])
                / len(pep_preds_ranked),
                4,
            ),
            "benchmark_ref": "PNT-PROSP-PEP-001",
        },
        "limits": [
            "Heuristic ranking only; does not predict human GLP1R receptor binding EC50 or in vivo half-life.",
            "Small-molecule AdmetCraft QSAR recommends abstention on peptide scaffolds.",
        ],
        "gate_ref": "G7",
        "provenance": {
            "author": author,
            "date": date,
            "source": "wp02_prospective_lock:peptide",
            "sha256": package_sha256,
            "tool": "craftbio-bench",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
    }
    nuc_mc = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": "MC-WP02-PROSP-NUCLEIC-V1",
        "engine": "BiomolCraft-DesignOligo+RnaFold+SeqCraft-OffTarget",
        "version": f"{registry.tool_version('biomolcraft-cli')}|{registry.tool_version('seqcraft-cli')}",
        "dataset": {
            "name": "wp02_blind_nucleic_pnpla3_panel",
            "version": "1.0.0",
            "source": "wp02_prospective_blind_descriptors",
            "data_tier": "synthetic",
            "sha256": package_sha256,
        },
        "applicability_domain": {
            "modalities": ["sirna_galnac"],
            "indications": ["MASLD"],
            "human_targets": ["PNPLA3"],
            "description": "In silico siRNA tiling + in-house 2D MFE + local reference FASTA off-target audit.",
            "out_of_domain_policy": "flag_and_warn",
        },
        "calibration_coverage": {
            "calibrated": False,
            "method": "pre_registered_blind_ranking_pending_unblinding",
            "coverage_pct": None,
            "ece": None,
            "abstention_rate": 0.0,
            "benchmark_ref": "PNT-PROSP-NUC-001",
        },
        "limits": [
            "In-house Zuker stacking scale (not Turner-2004); local FASTA off-target audit is not whole-transcriptome.",
            "Does not predict primary hepatocyte ASGPR uptake kinetics or in vivo RISC durability.",
        ],
        "gate_ref": "G7",
        "provenance": {
            "author": author,
            "date": date,
            "source": "wp02_prospective_lock:nucleic",
            "sha256": package_sha256,
            "tool": "craftbio-bench",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
    }

    append_ledger_entry(
        ledger_path, pep_mc, entity_type="ModelCard", entry_id="PROSP-MC-001",
        author=author, source="wp02_prospective:mc_peptide", tool="craftbio-bench",
        tool_version="1.0.0", date=date, indication="diabetes", human_target="GLP1R",
        gate_ref="G7", allowlist=al,
    )
    append_ledger_entry(
        ledger_path, nuc_mc, entity_type="ModelCard", entry_id="PROSP-MC-002",
        author=author, source="wp02_prospective:mc_nucleic", tool="craftbio-bench",
        tool_version="1.0.0", date=date, indication="MASLD", human_target="PNPLA3",
        gate_ref="G7", allowlist=al,
    )

    pep_ev = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": "EV-PROSP-LOCK-PEP-001",
        "indication": "diabetes",
        "human_target": "GLP1R",
        "type": "predicted",
        "value": pep_preds_ranked[0]["composite_rank_score"],
        "unit": "top1_blind_composite_score_0_1",
        "source": f"wp02_blind_lock:{package_sha256[:16]}",
        "tool": "craftbio-bench",
        "tool_version": "1.0.0",
        "sha256": canonical_sha256_hex(pep_preds_ranked),
        "date": date,
        "interpretation": (
            f"Locked blind peptide predictions (N={len(pep_preds_ranked)}, top1={pep_preds_ranked[0]['blind_id']}); "
            "outcomes remain blinded pending external human-approved validation."
        ),
        "model_card_ref": pep_mc["id"],
        "gate_ref": "G7",
        "is_negative_result": False,
        "provenance_author": author,
        "synthetic_pilot": True,
    }
    nuc_ev = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": "EV-PROSP-LOCK-NUC-001",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "type": "predicted",
        "value": nuc_preds_ranked[0]["composite_rank_score"],
        "unit": "top1_blind_composite_score_0_1",
        "source": f"wp02_blind_lock:{package_sha256[:16]}",
        "tool": "craftbio-bench",
        "tool_version": "1.0.0",
        "sha256": canonical_sha256_hex(nuc_preds_ranked),
        "date": date,
        "interpretation": (
            f"Locked blind GalNAc-siRNA predictions (N={len(nuc_preds_ranked)}, top1={nuc_preds_ranked[0]['blind_id']}); "
            "outcomes remain blinded pending external human-approved validation."
        ),
        "model_card_ref": nuc_mc["id"],
        "gate_ref": "G7",
        "is_negative_result": False,
        "provenance_author": author,
        "synthetic_pilot": True,
    }

    append_ledger_entry(
        ledger_path, pep_ev, entity_type="EvidenceItem", entry_id="PROSP-EV-001",
        author=author, source="wp02_prospective:lock_peptide", tool="craftbio-bench",
        tool_version="1.0.0", date=date, allowlist=al,
    )
    append_ledger_entry(
        ledger_path, nuc_ev, entity_type="EvidenceItem", entry_id="PROSP-EV-002",
        author=author, source="wp02_prospective:lock_nucleic", tool="craftbio-bench",
        tool_version="1.0.0", date=date, allowlist=al,
    )

    pep_gd = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": "GD-PROSP-PEP-G7-LOCK",
        "gate": "G7",
        "decision": "hold",
        "criterion": "Blind prospective protocol and peptide predictions locked with SHA-256 prior to external validation.",
        "evidence_refs": [pep_ev["id"]],
        "responsible": author,
        "date": date,
        "sha256": package_sha256,
        "indication": "diabetes",
        "human_target": "GLP1R",
        "provenance": {"author": author, "date": date, "source": "wp02_prospective:g7_lock_peptide"},
        "rationale": "Predictions sealed before outcomes; held at G7 until human-approved wet-lab readout is externally supplied.",
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }
    nuc_gd = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": "GD-PROSP-NUC-G7-LOCK",
        "gate": "G7",
        "decision": "hold",
        "criterion": "Blind prospective protocol and GalNAc-siRNA predictions locked with SHA-256 prior to external validation.",
        "evidence_refs": [nuc_ev["id"]],
        "responsible": author,
        "date": date,
        "sha256": package_sha256,
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "provenance": {"author": author, "date": date, "source": "wp02_prospective:g7_lock_nucleic"},
        "rationale": "Predictions sealed before outcomes; held at G7 until human-approved wet-lab readout is externally supplied.",
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }

    append_ledger_entry(
        ledger_path, pep_gd, entity_type="GateDecision", entry_id="PROSP-GD-001",
        author=author, source="wp02_prospective:g7_lock_peptide", tool="craftbio-bench",
        tool_version="1.0.0", date=date, allowlist=al,
    )
    append_ledger_entry(
        ledger_path, nuc_gd, entity_type="GateDecision", entry_id="PROSP-GD-002",
        author=author, source="wp02_prospective:g7_lock_nucleic", tool="craftbio-bench",
        tool_version="1.0.0", date=date, allowlist=al,
    )

    vrep = verify_ledger_file(ledger_path, allowlist=al)
    if not vrep.valid:
        raise RuntimeError(f"prospective ledger failed verification: {vrep.errors}")

    _write_prospective_protocol_md(
        out_dir / "PROSPECTIVE_PROTOCOL.md",
        locked_package=locked_package,
        ledger_chain=vrep.final_chain_sha256 or "",
    )
    return {
        "valid": True,
        "out_dir": str(out_dir),
        "lock_sha256": package_sha256,
        "ledger_entries": vrep.entries_checked,
        "ledger_final_chain_sha256": vrep.final_chain_sha256,
    }


def verify_prospective_package(
    package_dir: Path, *, allowlist: HumanTargetAllowlist | None = None
) -> dict[str, Any]:
    """Verify integrity of locked blind predictions, pre-registered PNTs, and WP-01 ledger."""
    al = allowlist or load_allowlist()
    errors: list[str] = []
    locked_path = package_dir / "locked_predictions.json"
    ledger_path = package_dir / "prospective_ledger.jsonl"

    if not locked_path.is_file():
        return {"valid": False, "errors": [f"missing {locked_path}"]}
    if not ledger_path.is_file():
        return {"valid": False, "errors": [f"missing {ledger_path}"]}

    pkg = json.loads(locked_path.read_text(encoding="utf-8"))
    declared_lock = str(pkg.get("lock_sha256") or "")
    body = {k: v for k, v in pkg.items() if k != "lock_sha256"}
    recomputed_lock = canonical_sha256_hex(body)
    if declared_lock != recomputed_lock:
        errors.append(
            f"locked_predictions.json hash mismatch: declared={declared_lock} recomputed={recomputed_lock}"
        )

    vrep = verify_ledger_file(ledger_path, allowlist=al)
    if not vrep.valid:
        errors.extend(f"[{e.code}] {e.message}" for e in vrep.errors)

    # Cross-check that ledger G7 GateDecisions seal the exact lock_sha256
    ledger_lines = [
        json.loads(line)
        for line in ledger_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    g7_locks = [
        l["payload"]["sha256"]
        for l in ledger_lines
        if l.get("entity_type") == "GateDecision" and l["payload"].get("gate") == "G7"
    ]
    if not g7_locks or any(h != recomputed_lock for h in g7_locks):
        errors.append(
            f"ledger G7 GateDecision seal mismatch against locked_predictions.json ({recomputed_lock})"
        )

    # Verify both pre-registered ProtocolPNTs on disk match protocol hashes in locked_predictions.json
    for key, fname in (
        ("peptide", "protocol_peptide_blind_glp1r.pnt.json"),
        ("nucleic_acid", "protocol_nucleic_blind_pnpla3.pnt.json"),
    ):
        p = package_dir / fname
        if not p.is_file():
            errors.append(f"missing pre-registered protocol file '{fname}'")
            continue
        pnt = json.loads(p.read_text(encoding="utf-8"))
        val = validate_entity(pnt, "ProtocolPNT", allowlist=al)
        if not val.valid:
            errors.extend(f"{fname}: [{e.code}] {e.message}" for e in val.errors)
        actual_h = canonical_sha256_hex(pnt)
        declared_h = pkg.get("protocols", {}).get(key, {}).get("protocol_sha256")
        if actual_h != declared_h:
            errors.append(f"protocol '{fname}' hash mismatch: locked={declared_h} disk={actual_h}")

    return {
        "valid": len(errors) == 0,
        "lock_sha256": recomputed_lock if len(errors) == 0 else None,
        "ledger_entries": vrep.entries_checked,
        "ledger_final_chain_sha256": vrep.final_chain_sha256,
        "outcomes_status": pkg.get("outcomes_status"),
        "errors": errors,
    }


def evaluate_blind_outcomes(
    package_dir: Path,
    outcomes_path: Path,
    *,
    allowlist: HumanTargetAllowlist | None = None,
    seed: int = 20261225,
) -> dict[str, Any]:
    """Separate unblinding evaluation step: verifies locked hashes first, then scores external outcomes."""
    ver = verify_prospective_package(package_dir, allowlist=allowlist)
    if not ver["valid"]:
        raise ValueError(f"refusing unblinding evaluation on tampered/invalid package: {ver['errors']}")

    pkg = json.loads((package_dir / "locked_predictions.json").read_text(encoding="utf-8"))
    outcomes = json.loads(outcomes_path.read_text(encoding="utf-8"))
    results: dict[str, Any] = {
        "lock_sha256": ver["lock_sha256"],
        "ledger_final_chain_sha256": ver["ledger_final_chain_sha256"],
        "pilots": {},
    }

    for pilot_key, pred_key in (
        ("peptide", "peptide_predictions"),
        ("nucleic_acid", "nucleic_acid_predictions"),
    ):
        if pilot_key not in outcomes:
            continue
        out_map = {str(o["blind_id"]): o for o in outcomes[pilot_key]}
        preds = pkg[pred_key]
        missing = [p["blind_id"] for p in preds if p["blind_id"] not in out_map]
        if missing:
            raise ValueError(f"outcomes file missing blinded IDs for {pilot_key}: {missing}")

        y_bin = [int(out_map[p["blind_id"]]["binary_outcome"]) for p in preds]
        scores = [float(p["composite_rank_score"]) for p in preds]
        y_cont = [float(out_map[p["blind_id"]]["continuous_outcome"]) for p in preds]
        rho = spearman_rho(scores, y_cont)
        cls_m = evaluate_binary_track(
            cal_y=y_bin,
            cal_prob=scores,
            test_y=y_bin,
            test_prob=scores,
            test_ad_statuses=["Undeclared"] * len(y_bin),
            test_native_abstained=[False] * len(y_bin),
            operating_threshold=0.5,
            top_k=3,
            seed=seed,
            bootstrap_resamples=200,
        )
        results["pilots"][pilot_key] = {
            "n_candidates": len(preds),
            "spearman_rho_vs_continuous": rho,
            "classification": cls_m,
        }
    return results


def _write_prospective_protocol_md(
    path: Path, *, locked_package: dict[str, Any], ledger_chain: str
) -> None:
    lines = [
        "# Protocolo de Validación Prospectiva Ciega — WP-02",
        "",
        f"- **Estado de resultados:** `{locked_package['outcomes_status']}` (sin ejecución experimental ni resultados húmedos simulados)",
        f"- **Fecha de bloqueo UTC:** `{locked_package['locked_utc']}`",
        f"- **Sello SHA-256 de predicciones bloqueadas (`lock_sha256`):** `{locked_package['lock_sha256']}`",
        f"- **Cadena final del ledger WP-01 (`prospective_ledger.jsonl`):** `{ledger_chain}`",
        "- **Invariantes:** `in_silico_only=true`, `descriptor_only=true`, `human_approval_required=true`, `synthetic_pilot=true`.",
        "",
        "## 1. Pilotos pre-registrados",
        "",
        "| Piloto | ProtocolPNT | Indicación | Diana humana | Modalidad | N candidatos ciegos | Endpoints evaluables | Criterio de éxito | Criterio de parada |",
        "| :--- | :--- | :--- | :--- | :--- | ---: | :--- | :--- | :--- |",
        "| **Péptido** | `PNT-PROSP-PEP-001` | `diabetes` | `GLP1R` | `peptide_lipopeptide` (+ controles) | 6 (`BLIND-PEP-01..06`) | Estabilidad proteolítica, permeabilidad bRo5, solubilidad + auditoría AD | Spearman $\\rho \\ge 0.60$ y Top-3 EF $\\ge 1.5\\times$ | Error confiado fuera de dominio o bloqueo `ComplianceGate` |",
        "| **Ácido nucleico** | `PNT-PROSP-NUC-001` | `MASLD` | `PNPLA3` | `sirna_galnac` | 6 (`BLIND-NUC-01..06`) | Knockdown mRNA hepático, accesibilidad 2D y especificidad off-target local | Precisión@3 $\\ge 0.67$ y detección del control off-target (`BLIND-NUC-06`) | Fallo al detectar control off-target o motivos TLR7/8/G4 no alertados |",
        "",
        "## 2. Procedimiento de ciego y desenmascaramiento separado",
        "",
        "1. **Pre-registro (`PROSP-PNT-001/002`):** Los dos `ProtocolPNT` con criterios de éxito y parada se registran primero en `prospective_ledger.jsonl`.",
        "2. **Generación y bloqueo (`locked_predictions.json`):** Las predicciones se generan con los binarios reales instalados (`genecraft-cli`, `seqcraft-cli`, `biomolcraft-cli`, `admetcraft-cli`), se calcula `lock_sha256` canónico y se sellan con `ModelCard`, `EvidenceItem` y `GateDecision` (`G7`, `decision: hold`) en `prospective_ledger.jsonl` antes de existir ningún resultado experimental.",
        "3. **Verificación previa al desenmascaramiento:** `craftbio-bench prospective-verify --package-dir benchmarks/wp02/prospective` comprueba la cadena del ledger y el hash del paquete.",
        "4. **Evaluación separada:** Solo cuando existan datos experimentales aprobados por revisión humana, se invoca `craftbio-bench prospective-evaluate --package-dir benchmarks/wp02/prospective --outcomes <fichero_externo.json>`, que aborta si cualquier hash del paquete bloqueado ha cambiado.",
        "",
        "## 3. Predicciones bloqueadas — Piloto Péptido (`diabetes` / `GLP1R`)",
        "",
        "| Rank predicho | ID ciego | Modalidad | Score compuesto | Proteasa blindada | bRo5 | Solubilidad | AdmetCraft AD (abstención) |",
        "| ---: | :--- | :--- | ---: | ---: | ---: | ---: | :--- |",
    ]
    for p in locked_package["peptide_predictions"]:
        gc = p["genecraft"]
        sc = p["seqcraft"]
        ad = p["admetcraft_domain_audit"]
        lines.append(
            f"| {p['predicted_rank']} | `{p['blind_id']}` | `{p['modality']}` | **{p['composite_rank_score']:.4f}** | "
            f"{gc['protease_shield_ratio']:.2f} ({gc['active_protease_sites']} act / {gc['shielded_protease_sites']} sh) | "
            f"{gc['bro5_oral_score']:.3f} | {sc['solubility_score_0_1']:.2f} | "
            f"`{ad['overall_ad']}` (abstain=`{ad['abstention_recommended']}`) |"
        )

    lines.extend(
        [
            "",
            "## 4. Predicciones bloqueadas — Piloto Ácido Nucleico (`MASLD` / `PNPLA3`)",
            "",
            "| Rank predicho | ID ciego | Modalidad | Score compuesto | BiomolCraft design_score | Guía MFE (escala propia) | Motivos TLR7/8 · G4 | Off-target no diana (≤2mm) |",
            "| ---: | :--- | :--- | ---: | ---: | ---: | :---: | ---: |",
        ]
    )
    for n in locked_package["nucleic_acid_predictions"]:
        bm = n["biomolcraft_design_oligo"]
        rf = n["biomolcraft_rna_fold"]
        ot = n["seqcraft_offtarget"]
        lines.append(
            f"| {n['predicted_rank']} | `{n['blind_id']}` | `{n['modality']}` | **{n['composite_rank_score']:.4f}** | "
            f"{bm['top_design_score']:.1f} | {rf['guide_mfe_kcal_mol']:.2f} | "
            f"{rf['tlr7_8_motifs_count']} · {rf['g_quadruplex_count']} | {ot['non_target_hits_le_2mm']} |"
        )

    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
