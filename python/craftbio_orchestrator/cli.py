"""CLI entrypoint for WP-10 DBTL Campaign Orchestrator, ModelRegistry, Active Learning & Read-Only MCP (`craftbio-campaign`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import ScopeGuardError
from craftbio_orchestrator import __version__
from craftbio_orchestrator.active_learning import run_synthetic_oracle_convergence_test
from craftbio_orchestrator.continuous_bench import (
    ingest_g7_measurements_and_reevaluate,
    run_continuous_benchmark_check,
)
from craftbio_orchestrator.mcp_status import (
    build_craftbiod_tool_manifest,
    read_campaign_gates,
    read_campaign_status,
    read_drift_alerts,
    read_executive_portfolio,
    read_model_registry,
    read_next_round_proposal,
    serve_mcp_stdio,
)
from craftbio_orchestrator.schema_v12 import validate_campaign_state
from craftbio_orchestrator.state_machine import IllegalTransitionError, run_pilot_campaign_end_to_end
from craftbio_pkpd.omics_bridge import PrivacyViolationError
from craftbio_regulatory.guardrails import (
    PrivacyGuardViolationError,
    ProhibitedActionError,
    RegulatoryDisclaimerViolationError,
    assert_wp09_invariants,
)


def _check_blocked_flags(args: argparse.Namespace) -> None:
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


def _handle_err(exc: Exception) -> int:
    if isinstance(
        exc,
        (
            ScopeGuardError,
            VectorGovernanceError,
            ProhibitedActionError,
            RegulatoryDisclaimerViolationError,
            PrivacyGuardViolationError,
            PrivacyViolationError,
            IllegalTransitionError,
        ),
    ):
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
    return 1


def _cmd_run_pilot(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = run_pilot_campaign_end_to_end(
            out_dir=Path(args.out_dir) if args.out_dir else None,
            campaign_id=args.campaign_id,
            budget_cap_usd=args.budget_cap,
            seed=args.seed,
            dry_run=bool(args.dry_run),
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_status(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = read_campaign_status(Path(args.campaign_dir) if args.campaign_dir else None)
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_gates(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = read_campaign_gates(Path(args.campaign_dir) if args.campaign_dir else None)
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_models(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = read_model_registry(Path(args.campaign_dir) if args.campaign_dir else None)
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_drift(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = read_drift_alerts(Path(args.campaign_dir) if args.campaign_dir else None)
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_next_round(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = read_next_round_proposal(Path(args.campaign_dir) if args.campaign_dir else None)
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_portfolio(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = read_executive_portfolio(Path(args.portfolio_dir) if getattr(args, "portfolio_dir", None) else None)
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_bench_check(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        hist = Path(args.history) if args.history else (
            Path(__file__).resolve().parents[2] / "orchestration" / "wp10" / "benchmark_history.jsonl"
        )
        res = run_continuous_benchmark_check(
            history_path=hist,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_ingest_g7(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = ingest_g7_measurements_and_reevaluate(
            records_path=Path(args.records),
            table_kind=args.kind,
            ledger_path=Path(args.ledger) if args.ledger else None,
            seed=args.seed,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_validate_state(args: argparse.Namespace) -> int:
    try:
        doc = json.loads(Path(args.file).read_text(encoding="utf-8"))
        rep = validate_campaign_state(
            doc, allowlist_path=Path(args.allowlist) if args.allowlist else None
        )
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(rep, indent=2, ensure_ascii=False))
    return 0 if rep["valid"] else 1


def _cmd_oracle_check(args: argparse.Namespace) -> int:
    res = run_synthetic_oracle_convergence_test(
        seed=args.seed, n_rounds=args.rounds, budget_cap=args.budget
    )
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_daemon_manifest(args: argparse.Namespace) -> int:
    res = build_craftbiod_tool_manifest(
        campaign_dir=Path(args.campaign_dir) if args.campaign_dir else None
    )
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_mcp(args: argparse.Namespace) -> int:
    return serve_mcp_stdio(
        campaign_dir=Path(args.campaign_dir) if args.campaign_dir else None
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-campaign",
        description="CraftBio DBTL Campaign Orchestrator, ModelRegistry, VOI Active Learning & Read-Only MCP CLI.",
    )
    parser.add_argument("--version", action="version", version=f"craftbio-campaign {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_rp = sub.add_parser("run-pilot", help="Execute end-to-end 5-pilot DBTL campaign (G0-G10)")
    p_rp.add_argument("--campaign-id", default="CAMP-CRAFTBIO-WP10-FIVE-PILOTS-R1")
    p_rp.add_argument("--budget-cap", type=float, default=250_000.0)
    p_rp.add_argument("--seed", type=int, default=20261225)
    p_rp.add_argument("--dry-run", action="store_true")
    p_rp.add_argument("--out-dir", default=None)
    p_rp.add_argument("--allowlist", default=None)
    _add_guard_flags(p_rp)
    p_rp.set_defaults(func=_cmd_run_pilot)

    for name, fn, help_txt in (
        ("status", _cmd_status, "Read-only campaign status overview"),
        ("gates", _cmd_gates, "Read-only G0-G10 gate states and pilot matrix"),
        ("models", _cmd_models, "Read-only centralized ModelRegistry"),
        ("drift", _cmd_drift, "Read-only ModelRegistry drift alerts"),
        ("next-round", _cmd_next_round, "Read-only explainable VOI Gate G7 proposal"),
        ("daemon-manifest", _cmd_daemon_manifest, "Emit craftbio-daemon registry.d ToolManifest JSON"),
    ):
        p = sub.add_parser(name, help=help_txt)
        p.add_argument("--campaign-dir", default=None)
        _add_guard_flags(p)
        p.set_defaults(func=fn)

    p_pf = sub.add_parser("portfolio", help="Read-only Executive Pre-G7 Therapeutic Portfolio summary (PNPLA3 + KRAS + GLP1R/GCGR)")
    p_pf.add_argument("--portfolio-dir", default=None)
    _add_guard_flags(p_pf)
    p_pf.set_defaults(func=_cmd_portfolio)

    p_bc = sub.add_parser("bench-check", help="Run continuous benchmark manifest/regression check")
    p_bc.add_argument("--history", default=None)
    p_bc.add_argument("--allowlist", default=None)
    _add_guard_flags(p_bc)
    p_bc.set_defaults(func=_cmd_bench_check)

    p_g7 = sub.add_parser("ingest-g7", help="Ingest anonymized local G7 assay results & conditionally recalibrate")
    p_g7.add_argument("--records", required=True)
    p_g7.add_argument("--kind", default="assay_results_jsonl", choices=["assay_results_jsonl", "pk_nca_csv", "dose_response_csv"])
    p_g7.add_argument("--ledger", default=None)
    p_g7.add_argument("--seed", type=int, default=20261225)
    p_g7.add_argument("--allowlist", default=None)
    _add_guard_flags(p_g7)
    p_g7.set_defaults(func=_cmd_ingest_g7)

    p_val = sub.add_parser("validate-state", help="Validate CampaignState v1.2.0 JSON file")
    p_val.add_argument("file")
    p_val.add_argument("--allowlist", default=None)
    p_val.set_defaults(func=_cmd_validate_state)

    p_orc = sub.add_parser("oracle-check", help="Run deterministic synthetic oracle convergence check")
    p_orc.add_argument("--seed", type=int, default=20261225)
    p_orc.add_argument("--rounds", type=int, default=8)
    p_orc.add_argument("--budget", type=float, default=100.0)
    p_orc.set_defaults(func=_cmd_oracle_check)

    p_mcp = sub.add_parser("mcp", help="Run local read-only JSON-RPC 2.0 STDIO MCP status server")
    p_mcp.add_argument("--campaign-dir", default=None)
    p_mcp.set_defaults(func=_cmd_mcp)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
