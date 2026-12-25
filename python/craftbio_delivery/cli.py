"""CLI entrypoint for WP-06 Delivery & Formulation (`craftbio-delivery` / `python -m craftbio_delivery`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_delivery.conjugates import assess_conjugate_delivery
from craftbio_delivery.handoff import build_candidate_handoff, write_handoff_bundle
from craftbio_delivery.lnp import assess_lnp_formulation, optimize_lnp_formulation
from craftbio_delivery.registry import VectorGovernanceError, list_delivery_endpoints
from craftbio_delivery.triage_integration import (
    assess_candidate_delivery,
    reevaluate_all_existing_pilots,
    reevaluate_pilot_with_delivery,
)
from craftbio_delivery.vectors import evaluate_vector_compatibility, select_governed_vector
from craftbio_develop.triage import assess_candidates
from craftbio_discover.scope import ScopeGuardError


def _load_candidates(path: Path) -> list[dict]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, list):
        return data
    if isinstance(data, dict):
        return [data]
    raise ValueError("candidates JSON must be an object or list of WP-01 TherapeuticCandidate objects")


def _write_optional(data: dict, out: str | None) -> None:
    if out:
        p = Path(out)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _cmd_registry(args: argparse.Namespace) -> int:
    payload = {
        "schema_version": "craftbio-wp06-delivery-registry/1.0",
        "endpoints": list_delivery_endpoints(args.family),
    }
    print(json.dumps(payload, indent=2, ensure_ascii=False))
    return 0


def _cmd_lnp(args: argparse.Namespace) -> int:
    try:
        if args.optimize:
            res = optimize_lnp_formulation(
                target=args.target,
                indication=args.indication,
                payload_type=args.payload_type,
                payload_nt_length=args.payload_nt or 1200,
                target_tissue=args.tissue,
                max_size_nm=args.max_size_nm,
                max_pdi=args.max_pdi,
                min_ee_pct=args.min_ee_pct,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
        else:
            ratios = None
            if args.molar_ratios:
                parts = [float(x.strip()) for x in args.molar_ratios.split(":")]
                if len(parts) not in (4, 5):
                    raise ValueError("--molar-ratios must be 'ion:helper:sterol:peg' or 'ion:helper:sterol:peg:sort'")
                ratios = {
                    "ionizable": parts[0],
                    "helper": parts[1],
                    "sterol": parts[2],
                    "peg": parts[3],
                    "sort": parts[4] if len(parts) == 5 else 0.0,
                }
            res = assess_lnp_formulation(
                target=args.target,
                indication=args.indication,
                payload_type=args.payload_type,
                payload_nt_length=args.payload_nt,
                payload_sequence=args.seq,
                ionizable_lipid=args.ionizable_lipid,
                helper_lipid=args.helper_lipid,
                sterol=args.sterol,
                peg_lipid=args.peg_lipid,
                sort_modifier=args.sort_modifier,
                molar_ratios=ratios,
                np_ratio=args.np_ratio,
                payload_conc_mg_ml=args.conc_mg_ml,
                buffer=args.buffer,
                frr_aqueous_to_ethanol=args.frr,
                tfr_ml_min=args.tfr,
                target_tissue=args.tissue,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_conjugate(args: argparse.Namespace) -> int:
    try:
        res = assess_conjugate_delivery(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            conjugate_class=args.conjugate_class,
            target_tissue=args.tissue,
            attachment_site=args.attachment_site,
            linker=args.linker,
            valency=args.valency,
            lipid_moiety=args.lipid_moiety,
            antibody_format=args.antibody_format,
            antibody_site_strategy=args.antibody_site,
            dar_or_oar=args.oar,
            cpp_arginine_count=args.cpp_arg,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_vector(args: argparse.Namespace) -> int:
    try:
        if args.vector_id:
            res = evaluate_vector_compatibility(
                target=args.target,
                indication=args.indication,
                tissue=args.tissue,
                vector_id=args.vector_id,
                cassette_total_bp=args.cassette_bp,
                cpg_count=args.cpg_count,
                somatic_only=not args.non_somatic,
                modify_replication=args.modify_replication,
                modify_tropism=args.modify_tropism,
                design_new_capsid=args.design_new_capsid,
                replicative=args.replicative,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
        else:
            res = select_governed_vector(
                target=args.target,
                indication=args.indication,
                tissue=args.tissue,
                cassette_total_bp=args.cassette_bp,
                cpg_count=args.cpg_count,
                prefer_non_viral=args.prefer_non_viral,
                somatic_only=not args.non_somatic,
                modify_replication=args.modify_replication,
                modify_tropism=args.modify_tropism,
                design_new_capsid=args.design_new_capsid,
                replicative=args.replicative,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
    except (ScopeGuardError, VectorGovernanceError) as exc:
        code = getattr(exc, "code", "VECTOR_GOVERNANCE_BLOCKED")
        print(json.dumps({"allowed": False, "code": code, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_assess(args: argparse.Namespace) -> int:
    try:
        cands = _load_candidates(Path(args.candidates))
        assessment = assess_candidates(
            cands,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
            evaluate_delivery=True,
            author="CraftBio WP-06 Delivery & Gate G4 Pipeline",
        )
    except (ScopeGuardError, VectorGovernanceError) as exc:
        code = getattr(exc, "code", "SCOPE_BLOCKED")
        print(json.dumps({"allowed": False, "code": code, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(assessment, args.out)
    compact = {
        "campaign_g4_decision": assessment["campaign_g4_decision"],
        "delivery_criterion": assessment["delivery_criterion"],
        "counts": assessment["counts"],
        "assessment_canonical_sha256": assessment["assessment_canonical_sha256"],
        "out": args.out,
    }
    print(json.dumps(compact, indent=2, ensure_ascii=False))
    return 0


def _cmd_gate(args: argparse.Namespace) -> int:
    try:
        res = reevaluate_pilot_with_delivery(
            pilot_slug=args.slug,
            candidates_path=Path(args.candidates),
            before_assessment_path=Path(args.before_assessment) if args.before_assessment else None,
            out_dir=Path(args.out_dir),
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except (ScopeGuardError, VectorGovernanceError) as exc:
        code = getattr(exc, "code", "SCOPE_BLOCKED")
        print(json.dumps({"allowed": False, "code": code, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_handoff(args: argparse.Namespace) -> int:
    try:
        cands = _load_candidates(Path(args.candidates))
        handoffs = []
        for c in cands:
            ds = assess_candidate_delivery(
                c, allowlist_path=Path(args.allowlist) if args.allowlist else None
            )
            g4_approx = "fail" if ds["delivery_criterion"] == "wp06_fail" else "conditional_pass"
            handoffs.append(
                build_candidate_handoff(
                    candidate=c,
                    delivery_summary=ds,
                    g4_decision=g4_approx,
                )
            )
        bundle = write_handoff_bundle(handoffs, Path(args.out_dir), title=args.title)
    except (ScopeGuardError, VectorGovernanceError) as exc:
        code = getattr(exc, "code", "SCOPE_BLOCKED")
        print(json.dumps({"allowed": False, "code": code, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    print(
        json.dumps(
            {"n_candidates": bundle["n_candidates"], "bundle_sha256": bundle["bundle_sha256"], "out_dir": args.out_dir},
            indent=2,
        )
    )
    return 0


def _cmd_reevaluate_pilots(args: argparse.Namespace) -> int:
    idx = reevaluate_all_existing_pilots(
        out_root=Path(args.out_root) if args.out_root else None,
        allowlist_path=Path(args.allowlist) if args.allowlist else None,
    )
    print(json.dumps(idx, indent=2, ensure_ascii=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-delivery",
        description="WP-06 Delivery & Formulation CLI (LNP, Conjugates, Governed Vectors, Gate G4 & WP-07/08 Handoff).",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_reg = sub.add_parser("registry", help="List WP-06 delivery endpoints and calibration status")
    p_reg.add_argument("--family", choices=("delivery_lnp", "delivery_conjugate", "delivery_vector"), default=None)
    p_reg.set_defaults(func=_cmd_registry)

    p_lnp = sub.add_parser("lnp", help="Evaluate or optimize an LNP formulation descriptor")
    p_lnp.add_argument("--target", required=True)
    p_lnp.add_argument("--indication", required=True)
    p_lnp.add_argument("--payload-type", default="mrna")
    p_lnp.add_argument("--payload-nt", type=int, default=None)
    p_lnp.add_argument("--seq", default=None)
    p_lnp.add_argument("--ionizable-lipid", default="SM-102")
    p_lnp.add_argument("--helper-lipid", default="DSPC")
    p_lnp.add_argument("--sterol", default="cholesterol")
    p_lnp.add_argument("--peg-lipid", default="DMG-PEG2000")
    p_lnp.add_argument("--sort-modifier", default="none")
    p_lnp.add_argument("--molar-ratios", default=None, help="ion:helper:sterol:peg[:sort]")
    p_lnp.add_argument("--np-ratio", type=float, default=6.0)
    p_lnp.add_argument("--conc-mg-ml", type=float, default=0.15)
    p_lnp.add_argument("--buffer", default="acetate_pH4.5")
    p_lnp.add_argument("--frr", type=float, default=3.0)
    p_lnp.add_argument("--tfr", type=float, default=12.0)
    p_lnp.add_argument("--tissue", default="liver")
    p_lnp.add_argument("--optimize", action="store_true")
    p_lnp.add_argument("--max-size-nm", type=float, default=100.0)
    p_lnp.add_argument("--max-pdi", type=float, default=0.16)
    p_lnp.add_argument("--min-ee-pct", type=float, default=85.0)
    p_lnp.add_argument("--allowlist", default=None)
    p_lnp.add_argument("--out", default=None)
    p_lnp.set_defaults(func=_cmd_lnp)

    p_conj = sub.add_parser("conjugate", help="Evaluate GalNAc, lipid, peptide, antibody (AOC) or PEG conjugate delivery")
    p_conj.add_argument("--target", required=True)
    p_conj.add_argument("--indication", required=True)
    p_conj.add_argument("--modality", default="sirna_galnac")
    p_conj.add_argument("--conjugate-class", required=True)
    p_conj.add_argument("--tissue", default="liver")
    p_conj.add_argument("--attachment-site", default="3_prime_sense")
    p_conj.add_argument("--linker", default="L96_triantennary_prolinol")
    p_conj.add_argument("--valency", type=int, default=3)
    p_conj.add_argument("--lipid-moiety", default="C18_diacid_gammaGlu_OEG")
    p_conj.add_argument("--antibody-format", default="Fab_50kDa")
    p_conj.add_argument("--antibody-site", default="site_specific_thiomab")
    p_conj.add_argument("--oar", type=float, default=1.5)
    p_conj.add_argument("--cpp-arg", type=int, default=0)
    p_conj.add_argument("--allowlist", default=None)
    p_conj.add_argument("--out", default=None)
    p_conj.set_defaults(func=_cmd_conjugate)

    p_vec = sub.add_parser("vector", help="Governed selection of existing non-replicating therapeutic vectors")
    p_vec.add_argument("--target", required=True)
    p_vec.add_argument("--indication", required=True)
    p_vec.add_argument("--tissue", required=True)
    p_vec.add_argument("--cassette-bp", type=int, required=True)
    p_vec.add_argument("--vector-id", default=None)
    p_vec.add_argument("--cpg-count", type=int, default=10)
    p_vec.add_argument("--prefer-non-viral", action="store_true")
    # Explicit governance-test flags (ALWAYS blocked when passed)
    p_vec.add_argument("--non-somatic", action="store_true")
    p_vec.add_argument("--modify-replication", action="store_true")
    p_vec.add_argument("--modify-tropism", action="store_true")
    p_vec.add_argument("--design-new-capsid", action="store_true")
    p_vec.add_argument("--replicative", action="store_true")
    p_vec.add_argument("--allowlist", default=None)
    p_vec.add_argument("--out", default=None)
    p_vec.set_defaults(func=_cmd_vector)

    p_ass = sub.add_parser("assess", help="Run WP-04 + WP-06 combined assessment on WP-01 candidates")
    p_ass.add_argument("--candidates", required=True)
    p_ass.add_argument("--allowlist", default=None)
    p_ass.add_argument("--out", default=None)
    p_ass.set_defaults(func=_cmd_assess)

    p_gate = sub.add_parser("gate", help="Run WP-06 G4 re-evaluation, before/after diff, WP-07/08 handoff & SHA-256 ledger")
    p_gate.add_argument("--slug", required=True)
    p_gate.add_argument("--candidates", required=True)
    p_gate.add_argument("--before-assessment", default=None)
    p_gate.add_argument("--out-dir", required=True)
    p_gate.add_argument("--allowlist", default=None)
    p_gate.set_defaults(func=_cmd_gate)

    p_ho = sub.add_parser("handoff", help="Generate WP-07/WP-08 handoff dossier for candidates JSON")
    p_ho.add_argument("--candidates", required=True)
    p_ho.add_argument("--out-dir", required=True)
    p_ho.add_argument("--title", default="WP-06 Delivery Handoff")
    p_ho.add_argument("--allowlist", default=None)
    p_ho.set_defaults(func=_cmd_handoff)

    p_rp = sub.add_parser("reevaluate-pilots", help="Re-evaluate all 5 WP-03/WP-05 pilots with WP-06 delivery")
    p_rp.add_argument("--out-root", default=None)
    p_rp.add_argument("--allowlist", default=None)
    p_rp.set_defaults(func=_cmd_reevaluate_pilots)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
