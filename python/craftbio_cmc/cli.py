"""CLI entrypoint for WP-08 CMC, Production PNT & Gate G8 (`craftbio-cmc` / `python -m craftbio_cmc`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_cmc.gate_g8 import assess_candidate_cmc_g8, run_all_five_pilots_wp08, run_pilot_wp08_g8
from craftbio_cmc.guardrails import (
    ComplianceBlockedError,
    ProhibitedTransactionError,
    assert_non_transactional_descriptor,
    place_order,
)
from craftbio_cmc.production_pnt import build_production_pnt, validate_production_pnt
from craftbio_cmc.qc_coa import build_qc_specification, generate_coa_template
from craftbio_cmc.routes import compare_production_routes
from craftbio_cmc.stability_tech_transfer import build_stability_plan, build_tech_transfer_package
from craftbio_cmc.suppliers_budget import estimate_campaign_budget, list_supplier_categories
from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import ScopeGuardError


def _write_optional(data: dict, out: str | None) -> None:
    if out:
        p = Path(out)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _check_tx_flags(args: argparse.Namespace) -> None:
    assert_non_transactional_descriptor(
        {},
        purchasing_enabled=bool(getattr(args, "enable_purchasing", False)),
        shipping_enabled=bool(getattr(args, "enable_shipping", False)),
        wet_execution_enabled=bool(getattr(args, "enable_wet_execution", False)),
    )


def _cmd_routes(args: argparse.Namespace) -> int:
    try:
        _check_tx_flags(args)
        res = compare_production_routes(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            sequence_or_structure=args.seq,
            annual_api_mg_per_patient=args.annual_mg,
            cohort_patients=args.cohort,
            lipid_to_payload_ww=args.lipid_ww,
            cassette_bp=args.cassette_bp,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except (ScopeGuardError, VectorGovernanceError, ProhibitedTransactionError, ComplianceBlockedError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_qc_spec(args: argparse.Namespace) -> int:
    try:
        res = build_qc_specification(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            delivery_route_class=args.delivery_class,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_coa(args: argparse.Namespace) -> int:
    try:
        spec = build_qc_specification(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            delivery_route_class=args.delivery_class,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        res = generate_coa_template(qc_spec=spec, candidate_id=args.candidate_id)
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_stability(args: argparse.Namespace) -> int:
    try:
        res = build_stability_plan(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            delivery_route_class=args.delivery_class,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_tech_transfer(args: argparse.Namespace) -> int:
    try:
        rc = compare_production_routes(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            sequence_or_structure=args.seq,
            annual_api_mg_per_patient=args.annual_mg,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        qc = build_qc_specification(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            delivery_route_class=args.delivery_class,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        st = build_stability_plan(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            delivery_route_class=args.delivery_class,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        res = build_tech_transfer_package(route_comparison=rc, qc_spec=qc, stability_plan=st)
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_suppliers(args: argparse.Namespace) -> int:
    try:
        _check_tx_flags(args)
        if args.place_order:
            place_order()
        res = list_supplier_categories(args.route_id)
    except ProhibitedTransactionError as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_budget(args: argparse.Namespace) -> int:
    try:
        _check_tx_flags(args)
        rc = compare_production_routes(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            sequence_or_structure=args.seq,
            annual_api_mg_per_patient=args.annual_mg,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        res = estimate_campaign_budget(route_comparison=rc)
    except (ScopeGuardError, ProhibitedTransactionError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_production_pnt(args: argparse.Namespace) -> int:
    try:
        _check_tx_flags(args)
        if args.validate_file:
            doc = json.loads(Path(args.validate_file).read_text(encoding="utf-8"))
            rep = validate_production_pnt(
                doc, allowlist_path=Path(args.allowlist) if args.allowlist else None
            )
            print(json.dumps(rep, indent=2, ensure_ascii=False))
            return 0 if rep["valid"] else 1
        cands = json.loads(Path(args.candidates).read_text(encoding="utf-8"))
        cand = cands[0] if isinstance(cands, list) else cands
        ev = assess_candidate_cmc_g8(
            candidate=cand,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        res = ev["production_pnt"]
    except (ScopeGuardError, VectorGovernanceError, ProhibitedTransactionError, ComplianceBlockedError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_assess(args: argparse.Namespace) -> int:
    try:
        _check_tx_flags(args)
        cands = json.loads(Path(args.candidates).read_text(encoding="utf-8"))
        if isinstance(cands, dict):
            cands = [cands]
        evals = [
            assess_candidate_cmc_g8(
                candidate=c,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
            for c in cands
        ]
        summary = {
            "n_candidates": len(evals),
            "g8_counts": {
                "pass": sum(1 for e in evals if e["g8_decision"] == "pass"),
                "conditional_pass": sum(1 for e in evals if e["g8_decision"] == "conditional_pass"),
                "fail": sum(1 for e in evals if e["g8_decision"] == "fail"),
            },
        }
        _write_optional({"summary": summary, "assessments": evals}, args.out)
        print(json.dumps(summary, indent=2, ensure_ascii=False))
        return 0
    except (ScopeGuardError, VectorGovernanceError, ProhibitedTransactionError, ComplianceBlockedError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2


def _cmd_gate(args: argparse.Namespace) -> int:
    try:
        _check_tx_flags(args)
        res = run_pilot_wp08_g8(
            pilot_slug=args.slug,
            candidates_path=Path(args.candidates),
            wp06_handoff_path=Path(args.wp06_handoff) if args.wp06_handoff else None,
            wp07_handoff_path=Path(args.wp07_handoff) if args.wp07_handoff else None,
            out_dir=Path(args.out_dir),
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except (ScopeGuardError, VectorGovernanceError, ProhibitedTransactionError, ComplianceBlockedError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_run_pilots(args: argparse.Namespace) -> int:
    idx = run_all_five_pilots_wp08(
        out_root=Path(args.out_root) if args.out_root else None,
        allowlist_path=Path(args.allowlist) if args.allowlist else None,
    )
    print(json.dumps(idx, indent=2, ensure_ascii=False))
    return 0


def _add_tx_guard_flags(p: argparse.ArgumentParser) -> None:
    p.add_argument("--enable-purchasing", action="store_true", help="Forbidden flag (always blocked, exit code 2)")
    p.add_argument("--enable-shipping", action="store_true", help="Forbidden flag (always blocked, exit code 2)")
    p.add_argument("--enable-wet-execution", action="store_true", help="Forbidden flag (always blocked, exit code 2)")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-cmc",
        description="WP-08 In Silico CMC, Production PNT, QC/CoA & Gate G8 CLI (strictly descriptor-only).",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_r = sub.add_parser("routes", help="Compare CMC production routes with mass balance & cost descriptors")
    p_r.add_argument("--target", required=True)
    p_r.add_argument("--indication", required=True)
    p_r.add_argument("--modality", required=True)
    p_r.add_argument("--seq", required=True)
    p_r.add_argument("--annual-mg", type=float, default=500.0)
    p_r.add_argument("--cohort", type=int, default=100)
    p_r.add_argument("--lipid-ww", type=float, default=None)
    p_r.add_argument("--cassette-bp", type=int, default=None)
    p_r.add_argument("--allowlist", default=None)
    p_r.add_argument("--out", default=None)
    _add_tx_guard_flags(p_r)
    p_r.set_defaults(func=_cmd_routes)

    p_qc = sub.add_parser("qc-spec", help="Generate non-binding modality QC specification descriptor")
    p_qc.add_argument("--target", required=True)
    p_qc.add_argument("--indication", required=True)
    p_qc.add_argument("--modality", required=True)
    p_qc.add_argument("--delivery-class", default="unspecified")
    p_qc.add_argument("--allowlist", default=None)
    p_qc.add_argument("--out", default=None)
    p_qc.set_defaults(func=_cmd_qc_spec)

    p_coa = sub.add_parser("coa", help="Generate CoA template (all results strictly pending_measurement)")
    p_coa.add_argument("--target", required=True)
    p_coa.add_argument("--indication", required=True)
    p_coa.add_argument("--modality", required=True)
    p_coa.add_argument("--candidate-id", required=True)
    p_coa.add_argument("--delivery-class", default="unspecified")
    p_coa.add_argument("--allowlist", default=None)
    p_coa.add_argument("--out", default=None)
    p_coa.set_defaults(func=_cmd_coa)

    p_st = sub.add_parser("stability", help="Generate modality stability study plan descriptor")
    p_st.add_argument("--target", required=True)
    p_st.add_argument("--indication", required=True)
    p_st.add_argument("--modality", required=True)
    p_st.add_argument("--delivery-class", default="unspecified")
    p_st.add_argument("--allowlist", default=None)
    p_st.add_argument("--out", default=None)
    p_st.set_defaults(func=_cmd_stability)

    p_tt = sub.add_parser("tech-transfer", help="Generate CMC tech transfer descriptor package (no wet SOP)")
    p_tt.add_argument("--target", required=True)
    p_tt.add_argument("--indication", required=True)
    p_tt.add_argument("--modality", required=True)
    p_tt.add_argument("--seq", required=True)
    p_tt.add_argument("--annual-mg", type=float, default=500.0)
    p_tt.add_argument("--delivery-class", default="unspecified")
    p_tt.add_argument("--allowlist", default=None)
    p_tt.add_argument("--out", default=None)
    p_tt.set_defaults(func=_cmd_tech_transfer)

    p_sup = sub.add_parser("suppliers", help="List non-transactional generic CDMO capability categories")
    p_sup.add_argument("--route-id", default=None)
    p_sup.add_argument("--place-order", action="store_true", help="Forbidden flag (always blocked, exit code 2)")
    p_sup.add_argument("--out", default=None)
    _add_tx_guard_flags(p_sup)
    p_sup.set_defaults(func=_cmd_suppliers)

    p_bud = sub.add_parser("budget", help="Estimate order-of-magnitude campaign budget (NOT a quote)")
    p_bud.add_argument("--target", required=True)
    p_bud.add_argument("--indication", required=True)
    p_bud.add_argument("--modality", required=True)
    p_bud.add_argument("--seq", required=True)
    p_bud.add_argument("--annual-mg", type=float, default=500.0)
    p_bud.add_argument("--allowlist", default=None)
    p_bud.add_argument("--out", default=None)
    _add_tx_guard_flags(p_bud)
    p_bud.set_defaults(func=_cmd_budget)

    p_pnt = sub.add_parser("production-pnt", help="Emit or validate a ProductionPNT / OrderSpecification v1.1.0")
    p_pnt.add_argument("--candidates", default=None)
    p_pnt.add_argument("--validate-file", default=None)
    p_pnt.add_argument("--allowlist", default=None)
    p_pnt.add_argument("--out", default=None)
    _add_tx_guard_flags(p_pnt)
    p_pnt.set_defaults(func=_cmd_production_pnt)

    p_ass = sub.add_parser("assess", help="Assess WP-01 candidates for CMC manufacturability & Gate G8")
    p_ass.add_argument("--candidates", required=True)
    p_ass.add_argument("--allowlist", default=None)
    p_ass.add_argument("--out", default=None)
    _add_tx_guard_flags(p_ass)
    p_ass.set_defaults(func=_cmd_assess)

    p_gate = sub.add_parser("gate", help="Emit full WP-08 CMC package, ProductionPNTs, Gate G8 & SHA-256 ledger")
    p_gate.add_argument("--slug", required=True)
    p_gate.add_argument("--candidates", required=True)
    p_gate.add_argument("--wp06-handoff", default=None)
    p_gate.add_argument("--wp07-handoff", default=None)
    p_gate.add_argument("--out-dir", required=True)
    p_gate.add_argument("--allowlist", default=None)
    _add_tx_guard_flags(p_gate)
    p_gate.set_defaults(func=_cmd_gate)

    p_rp = sub.add_parser("run-pilots", help="Run WP-08 CMC package & Gate G8 across all 5 WP-07 pilots")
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
