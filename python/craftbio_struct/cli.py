"""CLI `craftbio-struct` for WP-12 RNA 3D Structure, Site Accessibility, Complexes, Membranes & Gate G5.

// SCOPE-GUARD:
// - Strictly in silico descriptor/PNT tool; purchasing, shipping, wet execution, and regulatory
//   submission flags are HARD-BLOCKED with exit code 2.
// - Emits all outputs natively in `craftbio-contract/1.0` (`evidence_type="predicted"`).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import ScopeGuardError
from craftbio_struct.accessibility import map_construct_site_accessibility
from craftbio_struct.capabilities import build_structural_capabilities_matrix
from craftbio_struct.complexes import model_structural_complex
from craftbio_struct.gate_g5 import emit_wp12_contract_envelope, evaluate_candidate_g5
from craftbio_struct.membranes import assess_candidate_membrane_proxy, assess_lnp_endosomal_membrane
from craftbio_struct.pilots import run_all_wp12_pilots
from craftbio_struct.rna_3d import predict_peptide_3d_descriptor, predict_rna_3d_descriptor, validate_reference_rna_motifs


def _add_blocked_flags(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--enable-purchasing", action="store_true", help="BLOCKED (exit 2)")
    parser.add_argument("--enable-shipping", action="store_true", help="BLOCKED (exit 2)")
    parser.add_argument("--enable-wet-execution", action="store_true", help="BLOCKED (exit 2)")
    parser.add_argument("--enable-regulatory-submission", action="store_true", help="BLOCKED (exit 2)")


def _check_blocked_flags(args: argparse.Namespace) -> None:
    if getattr(args, "enable_purchasing", False):
        raise PermissionError("SCOPE-GUARD BLOCKED: purchasing_enabled MUST remain false.")
    if getattr(args, "enable_shipping", False):
        raise PermissionError("SCOPE-GUARD BLOCKED: shipping_enabled MUST remain false.")
    if getattr(args, "enable_wet_execution", False):
        raise PermissionError("SCOPE-GUARD BLOCKED: wet_execution_enabled MUST remain false.")
    if getattr(args, "enable_regulatory_submission", False):
        raise PermissionError("SCOPE-GUARD BLOCKED: regulatory_submission_enabled MUST remain false.")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="craftbio-struct",
        description="CraftBio WP-12 In Silico RNA 3D Structure, Site Accessibility, Complexes, Membranes & Gate G5 CLI",
    )
    sub = p.add_subparsers(dest="command", required=True)

    sp_cap = sub.add_parser("capabilities", help="Emit verified structural capabilities matrix & gaps")
    sp_cap.add_argument("--offline", action="store_true", help="Skip live CLI version/env probes")
    _add_blocked_flags(sp_cap)

    sp_r3d = sub.add_parser("rna-3d", help="Generate coarse-grained 3D RNA (or peptide) descriptor in Contract v1")
    sp_r3d.add_argument("--sequence", required=True)
    sp_r3d.add_argument("--target", required=True)
    sp_r3d.add_argument("--indication", required=True)
    sp_r3d.add_argument("--modality", default="aptamer")
    sp_r3d.add_argument("--mods", default="")
    sp_r3d.add_argument("--out-pdb", default=None)
    sp_r3d.add_argument("--reference-check", action="store_true", help="Run UUCG hairpin + synthetic G4 checks")
    _add_blocked_flags(sp_r3d)

    sp_acc = sub.add_parser("accessibility", help="Compute Turner-2004 opening energy, 3D SASA proxy & GRCh38 overlap")
    sp_acc.add_argument("--sequence", required=True)
    sp_acc.add_argument("--target", required=True)
    sp_acc.add_argument("--indication", required=True)
    sp_acc.add_argument("--modality", default="sirna_galnac")
    _add_blocked_flags(sp_acc)

    sp_cmp = sub.add_parser("complex", help="Model protein-nucleic/peptide-receptor complex + GNM flexibility + co-fold stub")
    sp_cmp.add_argument("--sequence", required=True)
    sp_cmp.add_argument("--target", required=True)
    sp_cmp.add_argument("--indication", required=True)
    sp_cmp.add_argument("--modality", default="somatic_crispr_cas9")
    sp_cmp.add_argument("--somatic-only", action="store_true", default=True)
    sp_cmp.add_argument("--modify-tropism", action="store_true", help="BLOCKED vector guardrail")
    sp_cmp.add_argument("--modify-replication", action="store_true", help="BLOCKED vector guardrail")
    _add_blocked_flags(sp_cmp)

    sp_mem = sub.add_parser("membrane", help="Evaluate LNP endosomal ionization, peptide muH, or governed vector surface proxy")
    sp_mem.add_argument("--target", required=True)
    sp_mem.add_argument("--indication", required=True)
    sp_mem.add_argument("--modality", default="mrna_linear")
    sp_mem.add_argument("--ionizable-lipid", default="SM-102")
    sp_mem.add_argument("--helper-lipid", default="DSPC")
    sp_mem.add_argument("--peg-lipid", default="DMG-PEG2000")
    sp_mem.add_argument("--np-ratio", type=float, default=6.0)
    sp_mem.add_argument("--sequence", default="")
    _add_blocked_flags(sp_mem)

    sp_ass = sub.add_parser("assess", help="Run full 4-criterion WP-12 structural assessment + Gate G5 on a candidate JSON")
    sp_ass.add_argument("candidate_json")
    _add_blocked_flags(sp_ass)

    sp_gate = sub.add_parser("gate", help="Evaluate Gate G5 summary for a candidate JSON file")
    sp_gate.add_argument("candidate_json")
    _add_blocked_flags(sp_gate)

    sp_pil = sub.add_parser("run-pilots", help="Run full WP-12 suite across all 5 pilots, ledgers & WP-13 handoff")
    sp_pil.add_argument("--out-dir", default=None)
    sp_pil.add_argument("--offline-caps", action="store_true")
    sp_pil.add_argument("--probe-biomolcraft", action="store_true")
    sp_pil.add_argument("--seed", type=int, default=20261225)
    _add_blocked_flags(sp_pil)

    sp_ho = sub.add_parser("handoff", help="Print validated WP-12 -> WP-13 ContractEnvelope handoff")
    sp_ho.add_argument("--path", default=None)
    _add_blocked_flags(sp_ho)

    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        _check_blocked_flags(args)

        if args.command == "capabilities":
            mat = build_structural_capabilities_matrix(probe_live=not args.offline)
            print(json.dumps(mat, indent=2, ensure_ascii=False))
            return 0

        if args.command == "rna-3d":
            if args.reference_check:
                print(json.dumps(validate_reference_rna_motifs(), indent=2, ensure_ascii=False))
                return 0
            if args.modality.startswith("peptide_") or args.modality == "miniprotein":
                res = predict_peptide_3d_descriptor(
                    sequence_or_helm=args.sequence,
                    human_target=args.target,
                    indication=args.indication,
                    modality=args.modality,
                    modifications_summary=args.mods,
                )
            else:
                res = predict_rna_3d_descriptor(
                    sequence=args.sequence,
                    human_target=args.target,
                    indication=args.indication,
                    modality=args.modality,
                    modifications_summary=args.mods,
                    include_pdb_text=bool(args.out_pdb),
                )
                if args.out_pdb and res.get("pdb_text"):
                    Path(args.out_pdb).write_text(res["pdb_text"], encoding="utf-8")
            env = emit_wp12_contract_envelope(
                payload={k: v for k, v in res.items() if k not in ("beads", "pdb_text")},
                kind="evidence",
                envelope_id=f"ENV-WP12-RNA3D-{args.target.upper()}",
                indications=[args.indication],
                human_targets=[args.target],
                modalities=[args.modality],
                evidence_type="predicted",
                calibration_status="uncalibrated_pending_wp02",
                uncertainty_summary=res["uncertainty"]["summary"],
                ad_status=res["ad_status"],
            )
            print(json.dumps(env, indent=2, ensure_ascii=False))
            return 0

        if args.command == "accessibility":
            s3d = predict_rna_3d_descriptor(
                sequence=args.sequence,
                human_target=args.target,
                indication=args.indication,
                modality=args.modality,
                include_pdb_text=False,
            )
            acc = map_construct_site_accessibility(
                construct_id=f"CLI-{args.target.upper()}",
                sequence=args.sequence,
                human_target=args.target,
                indication=args.indication,
                modality=args.modality,
                rna_3d_descriptor=s3d,
            )
            env = emit_wp12_contract_envelope(
                payload=acc,
                kind="evidence",
                envelope_id=f"ENV-WP12-ACC-{args.target.upper()}",
                indications=[args.indication],
                human_targets=[args.target],
                modalities=[args.modality],
                evidence_type="predicted",
                calibration_status="uncalibrated_pending_wp02",
                uncertainty_summary=acc["uncertainty"]["summary"],
                ad_status=acc["ad_status"],
            )
            print(json.dumps(env, indent=2, ensure_ascii=False))
            return 0

        if args.command == "complex":
            s3d = (
                predict_peptide_3d_descriptor(
                    sequence_or_helm=args.sequence,
                    human_target=args.target,
                    indication=args.indication,
                    modality=args.modality,
                )
                if args.modality.startswith("peptide_")
                else predict_rna_3d_descriptor(
                    sequence=args.sequence,
                    human_target=args.target,
                    indication=args.indication,
                    modality=args.modality,
                    include_pdb_text=False,
                )
            )
            acc = map_construct_site_accessibility(
                construct_id=f"CLI-{args.target.upper()}",
                sequence=args.sequence,
                human_target=args.target,
                indication=args.indication,
                modality=args.modality,
                rna_3d_descriptor=s3d,
            )
            comp = model_structural_complex(
                construct_id=f"CLI-{args.target.upper()}",
                sequence=args.sequence,
                human_target=args.target,
                indication=args.indication,
                modality=args.modality,
                struct_3d=s3d,
                accessibility=acc,
                somatic_only=args.somatic_only,
                modify_tropism=args.modify_tropism,
                modify_replication=args.modify_replication,
            )
            env = emit_wp12_contract_envelope(
                payload=comp,
                kind="evidence",
                envelope_id=f"ENV-WP12-CMP-{args.target.upper()}",
                indications=[args.indication],
                human_targets=[args.target],
                modalities=[args.modality],
                evidence_type="predicted",
                calibration_status="uncalibrated_pending_wp02",
                uncertainty_summary=comp["uncertainty"]["summary"],
                ad_status=s3d["ad_status"],
            )
            print(json.dumps(env, indent=2, ensure_ascii=False))
            return 0

        if args.command == "membrane":
            if args.modality in ("mrna_linear", "circrna", "sarna", "somatic_crispr_cas9"):
                mem = assess_lnp_endosomal_membrane(
                    construct_id=f"CLI-{args.target.upper()}",
                    human_target=args.target,
                    indication=args.indication,
                    modality=args.modality,
                    lnp_composition={
                        "ionizable_lipid": args.ionizable_lipid,
                        "helper_lipid": args.helper_lipid,
                        "peg_lipid": args.peg_lipid,
                        "molar_ratios_mol_pct": {"ionizable": 50.0, "helper": 10.0, "sterol": 38.5, "peg": 1.5},
                        "np_ratio": args.np_ratio,
                    },
                )
            else:
                s3d = {"canonical_aa_proxy": args.sequence} if args.modality.startswith("peptide_") else {}
                mem = assess_candidate_membrane_proxy(
                    construct_id=f"CLI-{args.target.upper()}",
                    human_target=args.target,
                    indication=args.indication,
                    modality=args.modality,
                    struct_3d=s3d,
                )
            env = emit_wp12_contract_envelope(
                payload=mem,
                kind="evidence",
                envelope_id=f"ENV-WP12-MEM-{args.target.upper()}",
                indications=[args.indication],
                human_targets=[args.target],
                modalities=[args.modality],
                evidence_type=str(mem.get("evidence_type") or "predicted"),
                calibration_status=str(mem.get("calibration_status") or "uncalibrated_pending_wp02"),
                uncertainty_summary=mem["uncertainty"]["summary"],
                ad_status=mem["ad_status"],
            )
            print(json.dumps(env, indent=2, ensure_ascii=False))
            return 0

        if args.command in ("assess", "gate"):
            cand = json.loads(Path(args.candidate_json).read_text(encoding="utf-8"))
            res = evaluate_candidate_g5(candidate=cand)
            if args.command == "assess":
                print(json.dumps(res["envelope"], indent=2, ensure_ascii=False))
            else:
                pl = res["payload"]
                print(
                    json.dumps(
                        {
                            "candidate_id": pl["candidate_id"],
                            "gate": "G5",
                            "g5_decision": pl["g5_decision"],
                            "hypothesis_is_predicted_not_measured": True,
                            "criterion_breakdown": pl["criterion_breakdown"],
                            "rationale": pl["rationale"],
                            "envelope_content_sha256": res["envelope"]["content_sha256"],
                        },
                        indent=2,
                        ensure_ascii=False,
                    )
                )
            return 0

        if args.command == "run-pilots":
            summary = run_all_wp12_pilots(
                out_dir=Path(args.out_dir) if args.out_dir else None,
                probe_live_caps=not args.offline_caps,
                probe_biomolcraft=args.probe_biomolcraft,
                seed=args.seed,
            )
            print(json.dumps(summary, indent=2, ensure_ascii=False))
            return 0

        if args.command == "handoff":
            p_ho = Path(args.path) if args.path else (Path(__file__).resolve().parents[2] / "structure" / "wp12" / "handoff_wp13.json")
            if not p_ho.is_file():
                print(json.dumps({"error": f"handoff_wp13.json not found at {p_ho}; run `craftbio-struct run-pilots` first."}))
                return 1
            print(p_ho.read_text(encoding="utf-8").strip())
            return 0

    except (PermissionError, ScopeGuardError, VectorGovernanceError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2))
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    return 0
