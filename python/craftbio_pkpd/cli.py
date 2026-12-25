"""CLI entrypoint for WP-07 PK/PD, Biodistribution & Gate G6 (`craftbio-pkpd` / `python -m craftbio_pkpd`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_delivery.registry import VectorGovernanceError
from craftbio_develop.registry import ExcludedModelError
from craftbio_discover.scope import ScopeGuardError
from craftbio_pkpd.admet_adapter import CURATED_COMPONENT_SMILES, evaluate_small_mol_component_admet
from craftbio_pkpd.calibration import run_wp07_pk_calibration
from craftbio_pkpd.gate_g6 import assess_candidate_pkpd, run_all_five_pilots_wp07, run_pilot_wp07_g6
from craftbio_pkpd.omics_bridge import (
    PrivacyViolationError,
    ingest_local_dose_response_table,
    ingest_local_pk_nca_table,
)
from craftbio_pkpd.pbpk import evaluate_exposure_response, simulate_modality_pbpk_pd
from craftbio_pkpd.registry import list_pkpd_endpoints
from craftbio_pkpd.scaling_sensitivity import run_sensitivity_and_uncertainty, scale_interspecies_pk


def _write_optional(data: dict, out: str | None) -> None:
    if out:
        p = Path(out)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _cmd_registry(args: argparse.Namespace) -> int:
    print(
        json.dumps(
            {
                "schema_version": "craftbio-wp07-pkpd-registry/1.0",
                "endpoints": list_pkpd_endpoints(args.family),
                "curated_small_mol_components": sorted(CURATED_COMPONENT_SMILES.keys()),
            },
            indent=2,
            ensure_ascii=False,
        )
    )
    return 0


def _cmd_pbpk(args: argparse.Namespace) -> int:
    try:
        res = simulate_modality_pbpk_pd(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            target_tissue=args.tissue,
            dose_mg_override=args.dose_mg,
            interval_h_override=args.interval_h,
            n_doses_override=args.n_doses,
            route_override=args.route,
            somatic_only=not args.non_somatic,
            modify_replication=args.modify_replication,
            modify_tropism=args.modify_tropism,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except (ScopeGuardError, VectorGovernanceError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_tmdd(args: argparse.Namespace) -> int:
    return _cmd_pbpk(args)


def _cmd_exposure_response(args: argparse.Namespace) -> int:
    try:
        res = evaluate_exposure_response(
            concentration_nm=args.conc_nm,
            ec50_nm=args.ec50_nm,
            emax_pct=args.emax_pct,
            hill_n=args.hill,
        )
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_scale(args: argparse.Namespace) -> int:
    try:
        sc = scale_interspecies_pk(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            human_cl_l_h=args.human_cl,
            human_vd_l=args.human_vd,
            human_dose_mg=args.human_dose_mg,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        if args.with_sensitivity:
            sc["sensitivity_and_uncertainty"] = run_sensitivity_and_uncertainty(
                target=args.target,
                indication=args.indication,
                modality=args.modality,
                target_tissue=args.tissue,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(sc, args.out)
    print(json.dumps(sc, indent=2, ensure_ascii=False))
    return 0


def _cmd_admet_component(args: argparse.Namespace) -> int:
    try:
        res = evaluate_small_mol_component_admet(
            component_name=args.name,
            smiles=args.smiles,
            component_role=args.role,
            parent_modality=args.parent_modality,
        )
    except ExcludedModelError as exc:
        print(json.dumps({"blocked": True, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_ingest_nca(args: argparse.Namespace) -> int:
    try:
        if args.mode == "dose_response":
            res = ingest_local_dose_response_table(
                Path(args.file), dose_unit=args.dose_unit, activity_cutoff=args.cutoff
            )
        else:
            res = ingest_local_pk_nca_table(
                Path(args.file),
                dose_mg_kg=args.dose_mg_kg,
                route=args.route,
            )
    except PrivacyViolationError as exc:
        print(json.dumps({"privacy_blocked": True, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_calibrate(args: argparse.Namespace) -> int:
    res = run_wp07_pk_calibration(
        out_dir=Path(args.out_dir) if args.out_dir else None,
        allowlist_path=Path(args.allowlist) if args.allowlist else None,
    )
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_assess(args: argparse.Namespace) -> int:
    try:
        cands = json.loads(Path(args.candidates).read_text(encoding="utf-8"))
        if isinstance(cands, dict):
            cands = [cands]
        ho_map: dict = {}
        if args.wp06_handoff:
            ho = json.loads(Path(args.wp06_handoff).read_text(encoding="utf-8"))
            ho_map = {h["candidate_id"]: h for h in (ho.get("handoffs") or [])}
        dossiers = [
            assess_candidate_pkpd(
                candidate=c,
                wp06_handoff=ho_map.get(c["id"]),
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
            for c in cands
        ]
        out = {
            "n_candidates": len(dossiers),
            "g6_counts": {
                "pass": sum(1 for d in dossiers if d["g6_decision"] == "pass"),
                "conditional_pass": sum(1 for d in dossiers if d["g6_decision"] == "conditional_pass"),
                "fail": sum(1 for d in dossiers if d["g6_decision"] == "fail"),
            },
            "dossiers": dossiers,
        }
    except (ScopeGuardError, VectorGovernanceError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(out, args.out)
    print(json.dumps({"n_candidates": out["n_candidates"], "g6_counts": out["g6_counts"], "out": args.out}, indent=2))
    return 0


def _cmd_gate(args: argparse.Namespace) -> int:
    try:
        res = run_pilot_wp07_g6(
            pilot_slug=args.slug,
            candidates_path=Path(args.candidates),
            wp06_handoff_path=Path(args.wp06_handoff) if args.wp06_handoff else None,
            wp06_g4_assessment_path=Path(args.wp06_g4) if args.wp06_g4 else None,
            out_dir=Path(args.out_dir),
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except (ScopeGuardError, VectorGovernanceError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_handoff(args: argparse.Namespace) -> int:
    return _cmd_gate(args)


def _cmd_run_pilots(args: argparse.Namespace) -> int:
    idx = run_all_five_pilots_wp07(
        out_root=Path(args.out_root) if args.out_root else None,
        allowlist_path=Path(args.allowlist) if args.allowlist else None,
    )
    print(json.dumps(idx, indent=2, ensure_ascii=False))
    return 0


def _add_pbpk_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--target", required=True)
    p.add_argument("--indication", required=True)
    p.add_argument("--modality", required=True)
    p.add_argument("--tissue", default="liver")
    p.add_argument("--dose-mg", type=float, default=None)
    p.add_argument("--interval-h", type=float, default=None)
    p.add_argument("--n-doses", type=int, default=None)
    p.add_argument("--route", choices=("iv", "sc"), default=None)
    p.add_argument("--non-somatic", action="store_true")
    p.add_argument("--modify-replication", action="store_true")
    p.add_argument("--modify-tropism", action="store_true")
    p.add_argument("--allowlist", default=None)
    p.add_argument("--out", default=None)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-pkpd",
        description="WP-07 Mechanistic PBPK/PD, TMDD, Interspecies Scaling & Gate G6 CLI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_reg = sub.add_parser("registry", help="List WP-07 PK/PD endpoints and calibration status")
    p_reg.add_argument("--family", default=None)
    p_reg.set_defaults(func=_cmd_registry)

    p_pbpk = sub.add_parser("pbpk", help="Run 7-compartment human PBPK + modality PD ODE with mass-balance check")
    _add_pbpk_args(p_pbpk)
    p_pbpk.set_defaults(func=_cmd_pbpk)

    p_tmdd = sub.add_parser("tmdd", help="Run QSS TMDD / RISC / mRNA / somatic editing PD simulation")
    _add_pbpk_args(p_tmdd)
    p_tmdd.set_defaults(func=_cmd_tmdd)

    p_er = sub.add_parser("exposure-response", help="Evaluate Hill Emax exposure-response equation")
    p_er.add_argument("--conc-nm", type=float, required=True)
    p_er.add_argument("--ec50-nm", type=float, required=True)
    p_er.add_argument("--emax-pct", type=float, default=95.0)
    p_er.add_argument("--hill", type=float, default=1.2)
    p_er.add_argument("--out", default=None)
    p_er.set_defaults(func=_cmd_exposure_response)

    p_sc = sub.add_parser("scale", help="Run interspecies allometric/PBPK scaling and optional OAT sensitivity")
    p_sc.add_argument("--target", required=True)
    p_sc.add_argument("--indication", required=True)
    p_sc.add_argument("--modality", required=True)
    p_sc.add_argument("--tissue", default="liver")
    p_sc.add_argument("--human-cl", type=float, required=True)
    p_sc.add_argument("--human-vd", type=float, required=True)
    p_sc.add_argument("--human-dose-mg", type=float, required=True)
    p_sc.add_argument("--with-sensitivity", action="store_true")
    p_sc.add_argument("--allowlist", default=None)
    p_sc.add_argument("--out", default=None)
    p_sc.set_defaults(func=_cmd_scale)

    p_adm = sub.add_parser("admet-component", help="Evaluate small-molecule lipid/linker via AdmetCraft (blocks peptides)")
    p_adm.add_argument("--name", required=True)
    p_adm.add_argument("--smiles", required=True)
    p_adm.add_argument("--role", required=True)
    p_adm.add_argument("--parent-modality", default="mrna_linear")
    p_adm.add_argument("--out", default=None)
    p_adm.set_defaults(func=_cmd_admet_component)

    p_nca = sub.add_parser("ingest-nca", help="Privacy-hardened local ingestion of anonymized omics-analyst NCA / 4PL tables")
    p_nca.add_argument("--file", required=True)
    p_nca.add_argument("--mode", choices=("nca", "dose_response"), default="nca")
    p_nca.add_argument("--dose-mg-kg", type=float, default=10.0)
    p_nca.add_argument("--route", default="extravascular")
    p_nca.add_argument("--dose-unit", default="nM")
    p_nca.add_argument("--cutoff", type=float, default=100.0)
    p_nca.add_argument("--out", default=None)
    p_nca.set_defaults(func=_cmd_ingest_nca)

    p_cal = sub.add_parser("calibrate", help="Run craftbio-bench PK t1/2 calibration evaluation")
    p_cal.add_argument("--out-dir", default=None)
    p_cal.add_argument("--allowlist", default=None)
    p_cal.set_defaults(func=_cmd_calibrate)

    p_ass = sub.add_parser("assess", help="Assess WP-01 candidates with WP-07 PK/PD endpoints")
    p_ass.add_argument("--candidates", required=True)
    p_ass.add_argument("--wp06-handoff", default=None)
    p_ass.add_argument("--allowlist", default=None)
    p_ass.add_argument("--out", default=None)
    p_ass.set_defaults(func=_cmd_assess)

    p_gate = sub.add_parser("gate", help="Emit GateDecision G6 package, Dose/PK/PD dossier, WP-08 handoff & SHA-256 ledger")
    p_gate.add_argument("--slug", required=True)
    p_gate.add_argument("--candidates", required=True)
    p_gate.add_argument("--wp06-handoff", default=None)
    p_gate.add_argument("--wp06-g4", default=None)
    p_gate.add_argument("--out-dir", required=True)
    p_gate.add_argument("--allowlist", default=None)
    p_gate.set_defaults(func=_cmd_gate)

    p_ho = sub.add_parser("handoff", help="Emit WP-08 CMC + WP-04/WP-06 feedback handoff & G6 package")
    p_ho.add_argument("--slug", required=True)
    p_ho.add_argument("--candidates", required=True)
    p_ho.add_argument("--wp06-handoff", default=None)
    p_ho.add_argument("--wp06-g4", default=None)
    p_ho.add_argument("--out-dir", required=True)
    p_ho.add_argument("--allowlist", default=None)
    p_ho.set_defaults(func=_cmd_handoff)

    p_rp = sub.add_parser("run-pilots", help="Run WP-07 calibration + Gate G6 across all 5 WP-06 pilots")
    p_rp.add_argument("--out-root", default=None)
    p_rp.add_argument("--allowlist", default=None)
    p_rp.set_defaults(func=_cmd_run_pilots)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
