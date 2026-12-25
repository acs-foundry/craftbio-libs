"""CLI entrypoint for WP-09 Regulatory, Preliminary FTO, Competitive TPP & Gate G9 (`craftbio-regulatory`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_cmc.qc_coa import build_qc_specification
from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import ScopeGuardError
from craftbio_regulatory.catalog import load_regulatory_catalog, map_pending_wp09_qc_items
from craftbio_regulatory.connectors import query_public_connector
from craftbio_regulatory.ectd_checklist import build_ectd_module3_checklist
from craftbio_regulatory.fto import run_preliminary_fto_screening
from craftbio_regulatory.gate_g9 import (
    assess_candidate_regulatory_g9,
    run_all_five_pilots_wp09,
    run_pilot_wp09_g9,
)
from craftbio_regulatory.guardrails import (
    PrivacyGuardViolationError,
    ProhibitedActionError,
    RegulatoryDisclaimerViolationError,
    assert_wp09_invariants,
    issue_legal_opinion,
    submit_cta,
    submit_ind,
)
from craftbio_regulatory.tpp_portfolio import build_competitive_tpp


def _write_optional(data: dict, out: str | None) -> None:
    if out:
        p = Path(out)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _check_blocked_flags(args: argparse.Namespace) -> None:
    if getattr(args, "submit_ind", False):
        submit_ind()
    if getattr(args, "submit_cta", False):
        submit_cta()
    if getattr(args, "issue_legal_opinion", False):
        issue_legal_opinion()
    assert_wp09_invariants(
        {},
        purchasing_enabled=bool(getattr(args, "enable_purchasing", False)),
        shipping_enabled=bool(getattr(args, "enable_shipping", False)),
        wet_execution_enabled=bool(getattr(args, "enable_wet_execution", False)),
        regulatory_submission_enabled=bool(getattr(args, "enable_submission", False)),
        require_disclaimer=False,
    )


def _add_guard_flags(p: argparse.ArgumentParser) -> None:
    p.add_argument("--enable-purchasing", action="store_true", help="Forbidden flag (always blocked, exit code 2)")
    p.add_argument("--enable-shipping", action="store_true", help="Forbidden flag (always blocked, exit code 2)")
    p.add_argument("--enable-wet-execution", action="store_true", help="Forbidden flag (always blocked, exit code 2)")
    p.add_argument("--enable-submission", action="store_true", help="Forbidden flag (always blocked, exit code 2)")
    p.add_argument("--submit-ind", action="store_true", help="Forbidden flag (always blocked, exit code 2)")
    p.add_argument("--submit-cta", action="store_true", help="Forbidden flag (always blocked, exit code 2)")
    p.add_argument("--issue-legal-opinion", action="store_true", help="Forbidden flag (always blocked, exit code 2)")


def _handle_error(exc: Exception) -> int:
    if isinstance(
        exc,
        (
            ScopeGuardError,
            VectorGovernanceError,
            ProhibitedActionError,
            RegulatoryDisclaimerViolationError,
            PrivacyGuardViolationError,
        ),
    ):
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
    return 1


def _cmd_landscape(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        cat = load_regulatory_catalog(Path(args.catalog) if args.catalog else None)
    except Exception as exc:
        return _handle_error(exc)
    _write_optional(cat, args.out)
    print(json.dumps(cat, indent=2, ensure_ascii=False))
    return 0


def _cmd_guidance_map(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        if args.qc_spec:
            qc_doc = json.loads(Path(args.qc_spec).read_text(encoding="utf-8"))
            if "specs_by_candidate" in qc_doc:
                first_key = next(iter(qc_doc["specs_by_candidate"]))
                qc_spec = qc_doc["specs_by_candidate"][first_key]
            else:
                qc_spec = qc_doc
        else:
            qc_spec = build_qc_specification(
                target=args.target,
                indication=args.indication,
                modality=args.modality,
                delivery_route_class=args.delivery_class,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
        res = map_pending_wp09_qc_items(
            qc_spec=qc_spec, allowlist_path=Path(args.allowlist) if args.allowlist else None
        )
    except Exception as exc:
        return _handle_error(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_patent_search(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = query_public_connector(
            connector_id=args.connector,
            query_terms=args.terms,
            mode=args.mode,
            page=args.page,
            page_size=args.page_size,
            snapshot_path=Path(args.snapshot) if args.snapshot else None,
        )
    except Exception as exc:
        return _handle_error(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_fto(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = run_preliminary_fto_screening(
            candidate_id=args.candidate_id,
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            modifications_summary=args.modifications or "",
            delivery_route_class=args.delivery_class,
            connector_mode=args.mode,
            patent_snapshot_path=Path(args.snapshot) if args.snapshot else None,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_error(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_tpp(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        qc = build_qc_specification(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            delivery_route_class=args.delivery_class,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        gm = map_pending_wp09_qc_items(
            qc_spec=qc, allowlist_path=Path(args.allowlist) if args.allowlist else None
        )
        fto = run_preliminary_fto_screening(
            candidate_id=args.candidate_id,
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            delivery_route_class=args.delivery_class,
            connector_mode=args.mode,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        res = build_competitive_tpp(
            pilot_slug=args.slug,
            target=args.target,
            indication=args.indication,
            lead_candidate={"id": args.candidate_id, "modality": args.modality},
            wp07_handoff=None,
            wp08_summary=None,
            fto_result=fto,
            guidance_map=gm,
            connector_mode=args.mode,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_error(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_portfolio(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        p = Path(args.portfolio_file) if args.portfolio_file else (
            Path(__file__).resolve().parents[2] / "regulatory" / "wp09" / "portfolio_comparison.json"
        )
        if not p.is_file():
            run_all_five_pilots_wp09(connector_mode=args.mode)
        res = json.loads(p.read_text(encoding="utf-8"))
    except Exception as exc:
        return _handle_error(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_dossier_checklist(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        wp08_dir = Path(args.wp08_pilot_dir) if args.wp08_pilot_dir else None
        qc = build_qc_specification(
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            delivery_route_class=args.delivery_class,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        gm = map_pending_wp09_qc_items(
            qc_spec=qc, allowlist_path=Path(args.allowlist) if args.allowlist else None
        )
        fto = run_preliminary_fto_screening(
            candidate_id=args.candidate_id,
            target=args.target,
            indication=args.indication,
            modality=args.modality,
            delivery_route_class=args.delivery_class,
            connector_mode=args.mode,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        res = build_ectd_module3_checklist(
            pilot_slug=args.slug,
            target=args.target,
            indication=args.indication,
            lead_candidate_id=args.candidate_id,
            modality=args.modality,
            wp08_pilot_dir=wp08_dir,
            wp07_handoff=None,
            guidance_map=gm,
            fto_result=fto,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_error(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_assess(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        cands = json.loads(Path(args.candidates).read_text(encoding="utf-8"))
        if isinstance(cands, dict):
            cands = [cands]
        evals = []
        for c in cands:
            qc = build_qc_specification(
                target=c["human_target"],
                indication=c["indication"],
                modality=c["modality"],
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
            evals.append(
                assess_candidate_regulatory_g9(
                    candidate=c,
                    qc_spec=qc,
                    upstream_g8_decision=args.upstream_g8,
                    connector_mode=args.mode,
                    allowlist_path=Path(args.allowlist) if args.allowlist else None,
                )
            )
        summary = {
            "n_candidates": len(evals),
            "g9_counts": {
                "pass": sum(1 for e in evals if e["g9_decision"] == "pass"),
                "conditional_pass": sum(1 for e in evals if e["g9_decision"] == "conditional_pass"),
                "fail": sum(1 for e in evals if e["g9_decision"] == "fail"),
            },
        }
        _write_optional({"summary": summary, "assessments": evals}, args.out)
        print(json.dumps(summary, indent=2, ensure_ascii=False))
        return 0
    except Exception as exc:
        return _handle_error(exc)


def _cmd_gate(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = run_pilot_wp09_g9(
            pilot_slug=args.slug,
            candidates_path=Path(args.candidates),
            wp08_pilot_dir=Path(args.wp08_pilot_dir),
            wp07_handoff_path=Path(args.wp07_handoff) if args.wp07_handoff else None,
            out_dir=Path(args.out_dir),
            connector_mode=args.mode,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_error(exc)
    print(json.dumps(res["summary"], indent=2, ensure_ascii=False))
    return 0


def _cmd_handoff(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        p = Path(args.handoff_file) if args.handoff_file else (
            Path(__file__).resolve().parents[2] / "regulatory" / "wp09" / "handoff_wp10.json"
        )
        if not p.is_file():
            run_all_five_pilots_wp09(connector_mode=args.mode)
        res = json.loads(p.read_text(encoding="utf-8"))
    except Exception as exc:
        return _handle_error(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_run_pilots(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        idx = run_all_five_pilots_wp09(
            out_root=Path(args.out_root) if args.out_root else None,
            connector_mode=args.mode,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_error(exc)
    print(json.dumps(idx, indent=2, ensure_ascii=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-regulatory",
        description="WP-09 In Silico Regulatory, Preliminary FTO, Competitive TPP & Gate G9 CLI (NOT legal/regulatory/investment advice).",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_land = sub.add_parser("landscape", help="Show versioned official FDA/EMA/ICH/USP regulatory catalog with SHA-256")
    p_land.add_argument("--catalog", default=None)
    p_land.add_argument("--out", default=None)
    _add_guard_flags(p_land)
    p_land.set_defaults(func=_cmd_landscape)

    p_gm = sub.add_parser("guidance-map", help="Map WP-08 pending_wp09 QC items to phase-dependent official guidances")
    p_gm.add_argument("--qc-spec", default=None)
    p_gm.add_argument("--target", default="FGF21")
    p_gm.add_argument("--indication", default="MASLD")
    p_gm.add_argument("--modality", default="mrna_linear")
    p_gm.add_argument("--delivery-class", default="lnp_formulation")
    p_gm.add_argument("--allowlist", default=None)
    p_gm.add_argument("--out", default=None)
    _add_guard_flags(p_gm)
    p_gm.set_defaults(func=_cmd_guidance_map)

    p_ps = sub.add_parser("patent-search", help="Query public IP / trials / literature connector with provenance & SHA-256")
    p_ps.add_argument("--connector", required=True, choices=["surechembl", "espacenet_ops", "fda_orange_purple_book", "clinicaltrials_gov", "europepmc"])
    p_ps.add_argument("--terms", nargs="+", required=True)
    p_ps.add_argument("--mode", default="offline_snapshot", choices=["offline_snapshot", "live"])
    p_ps.add_argument("--page", type=int, default=1)
    p_ps.add_argument("--page-size", type=int, default=25)
    p_ps.add_argument("--snapshot", default=None)
    p_ps.add_argument("--out", default=None)
    _add_guard_flags(p_ps)
    p_ps.set_defaults(func=_cmd_patent_search)

    p_fto = sub.add_parser("fto", help="Run preliminary technical FTO screening & claim chart (NOT legal advice)")
    p_fto.add_argument("--candidate-id", required=True)
    p_fto.add_argument("--target", required=True)
    p_fto.add_argument("--indication", required=True)
    p_fto.add_argument("--modality", required=True)
    p_fto.add_argument("--modifications", default="")
    p_fto.add_argument("--delivery-class", default="unspecified")
    p_fto.add_argument("--mode", default="offline_snapshot", choices=["offline_snapshot", "live"])
    p_fto.add_argument("--snapshot", default=None)
    p_fto.add_argument("--allowlist", default=None)
    p_fto.add_argument("--out", default=None)
    _add_guard_flags(p_fto)
    p_fto.set_defaults(func=_cmd_fto)

    p_tpp = sub.add_parser("tpp", help="Generate competitive TPP descriptor with public ClinicalTrials.gov/EuropePMC context")
    p_tpp.add_argument("--slug", default="custom_pilot")
    p_tpp.add_argument("--candidate-id", required=True)
    p_tpp.add_argument("--target", required=True)
    p_tpp.add_argument("--indication", required=True)
    p_tpp.add_argument("--modality", required=True)
    p_tpp.add_argument("--delivery-class", default="unspecified")
    p_tpp.add_argument("--mode", default="offline_snapshot", choices=["offline_snapshot", "live"])
    p_tpp.add_argument("--allowlist", default=None)
    p_tpp.add_argument("--out", default=None)
    _add_guard_flags(p_tpp)
    p_tpp.set_defaults(func=_cmd_tpp)

    p_port = sub.add_parser("portfolio", help="Display explainable multi-criteria portfolio comparison & scenarios")
    p_port.add_argument("--portfolio-file", default=None)
    p_port.add_argument("--mode", default="offline_snapshot", choices=["offline_snapshot", "live"])
    p_port.add_argument("--out", default=None)
    _add_guard_flags(p_port)
    p_port.set_defaults(func=_cmd_portfolio)

    p_dc = sub.add_parser("dossier-checklist", help="Generate eCTD Module 3 / IND-CTA gap checklist linked to WP-08 hashes")
    p_dc.add_argument("--slug", default="custom_pilot")
    p_dc.add_argument("--candidate-id", required=True)
    p_dc.add_argument("--target", required=True)
    p_dc.add_argument("--indication", required=True)
    p_dc.add_argument("--modality", required=True)
    p_dc.add_argument("--delivery-class", default="unspecified")
    p_dc.add_argument("--wp08-pilot-dir", default=None)
    p_dc.add_argument("--mode", default="offline_snapshot", choices=["offline_snapshot", "live"])
    p_dc.add_argument("--allowlist", default=None)
    p_dc.add_argument("--out", default=None)
    _add_guard_flags(p_dc)
    p_dc.set_defaults(func=_cmd_dossier_checklist)

    p_ass = sub.add_parser("assess", help="Assess WP-01 candidates for regulatory mapping, preliminary FTO & Gate G9")
    p_ass.add_argument("--candidates", required=True)
    p_ass.add_argument("--upstream-g8", default="conditional_pass")
    p_ass.add_argument("--mode", default="offline_snapshot", choices=["offline_snapshot", "live"])
    p_ass.add_argument("--allowlist", default=None)
    p_ass.add_argument("--out", default=None)
    _add_guard_flags(p_ass)
    p_ass.set_defaults(func=_cmd_assess)

    p_gate = sub.add_parser("gate", help="Run full WP-09 pilot regulatory/FTO/TPP/eCTD package & Gate G9 ledger")
    p_gate.add_argument("--slug", required=True)
    p_gate.add_argument("--candidates", required=True)
    p_gate.add_argument("--wp08-pilot-dir", required=True)
    p_gate.add_argument("--wp07-handoff", default=None)
    p_gate.add_argument("--out-dir", required=True)
    p_gate.add_argument("--mode", default="offline_snapshot", choices=["offline_snapshot", "live"])
    p_gate.add_argument("--allowlist", default=None)
    _add_guard_flags(p_gate)
    p_gate.set_defaults(func=_cmd_gate)

    p_ho = sub.add_parser("handoff", help="Show structured regulatory/wp09/handoff_wp10.json for WP-10")
    p_ho.add_argument("--handoff-file", default=None)
    p_ho.add_argument("--mode", default="offline_snapshot", choices=["offline_snapshot", "live"])
    p_ho.add_argument("--out", default=None)
    _add_guard_flags(p_ho)
    p_ho.set_defaults(func=_cmd_handoff)

    p_rp = sub.add_parser("run-pilots", help="Run WP-09 Regulatory, FTO, TPP, Portfolio, eCTD & Gate G9 on all 5 pilots")
    p_rp.add_argument("--out-root", default=None)
    p_rp.add_argument("--mode", default="offline_snapshot", choices=["offline_snapshot", "live"])
    p_rp.add_argument("--allowlist", default=None)
    _add_guard_flags(p_rp)
    p_rp.set_defaults(func=_cmd_run_pilots)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
