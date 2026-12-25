"""CLI entrypoint for WP-11 Interoperability, Responsibility Matrix & Unified Contract v1 (`craftbio-interop`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_discover.scope import ScopeGuardError
from craftbio_interop.audit import (
    audit_dependency_direction,
    audit_historical_artifacts,
    run_wp11_interoperability_suite,
)
from craftbio_interop.contract import (
    migrate_to_contract_envelope,
    validate_contract_envelope,
)
from craftbio_interop.daemon_installer import plan_or_install_daemon_manifest
from craftbio_interop.matrix import audit_overlaps, build_responsibility_matrix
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
            ProhibitedActionError,
            RegulatoryDisclaimerViolationError,
            PrivacyGuardViolationError,
            PrivacyViolationError,
            PermissionError,
        ),
    ):
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
    return 1


def _write_optional(data: dict, out: str | None) -> None:
    if out:
        p = Path(out)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _cmd_matrix(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = build_responsibility_matrix(probe_live_binaries=bool(args.probe_binaries))
    except Exception as exc:
        return _handle_err(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_audit_overlaps(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = audit_overlaps()
    except Exception as exc:
        return _handle_err(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_validate_envelope(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        doc = json.loads(Path(args.file).read_text(encoding="utf-8"))
        rep = validate_contract_envelope(
            doc, allowlist_path=Path(args.allowlist) if args.allowlist else None
        )
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(rep, indent=2, ensure_ascii=False))
    return 0 if rep["valid"] else 1


def _cmd_migrate_envelope(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        src = Path(args.file)
        doc = json.loads(src.read_text(encoding="utf-8"))
        env = migrate_to_contract_envelope(
            doc,
            source_path_or_uri=src.name,
            kind=args.kind,
            evidence_type=args.evidence_type,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_err(exc)
    _write_optional(env, args.out)
    print(json.dumps(env, indent=2, ensure_ascii=False))
    return 0


def _cmd_validate_artifacts(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = audit_historical_artifacts(
            allowlist_path=Path(args.allowlist) if args.allowlist else None
        )
        rep = res["report"]
    except Exception as exc:
        return _handle_err(exc)
    _write_optional(rep, args.out)
    print(json.dumps(rep, indent=2, ensure_ascii=False))
    return 0 if rep["counts"]["non_conformant"] == 0 else 1


def _cmd_registry_install(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        # Default is ALWAYS dry_run=True unless --apply is explicitly specified
        dry_run = not bool(args.apply)
        res = plan_or_install_daemon_manifest(
            manifest_path=Path(args.manifest) if args.manifest else None,
            target_registry_dir=Path(args.target_dir) if args.target_dir else None,
            dry_run=dry_run,
            confirm_install=bool(args.confirm_install),
        )
    except Exception as exc:
        return _handle_err(exc)
    _write_optional(res, args.out)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_docs_check(args: argparse.Namespace) -> int:
    root = Path(__file__).resolve().parents[2]
    required_docs = [
        "schemas/contract/v1/contract_envelope.schema.json",
        "schemas/contract/v1/CHANGELOG.md",
        "schemas/contract/v1/DEPRECATION_POLICY.md",
        "interoperability/wp11/responsibility_matrix.json",
        "interoperability/wp11/responsibility_matrix.md",
        "interoperability/wp11/overlap_audit.json",
        "interoperability/wp11/dependency_direction_audit.json",
        "interoperability/wp11/historical_artifacts_audit.json",
        "interoperability/wp11/historical_artifacts_audit.md",
        "interoperability/wp11/daemon_install_descriptor.json",
        "interoperability/wp11/ADR-0003-interoperability-contract.md",
        "interoperability/wp11/README.md",
        "interoperability/wp11/handoff_wp12.json",
    ]
    missing = [rel for rel in required_docs if not (root / rel).is_file()]
    dep = audit_dependency_direction(repo_root=root)
    ok = (len(missing) == 0) and dep["clean"]
    out = {
        "docs_check_passed": ok,
        "required_docs_checked": len(required_docs),
        "missing_docs": missing,
        "dependency_direction_clean": dep["clean"],
        "dependency_violations": dep["violations"],
    }
    print(json.dumps(out, indent=2, ensure_ascii=False))
    return 0 if ok else 1


def _cmd_run_all(args: argparse.Namespace) -> int:
    try:
        _check_blocked_flags(args)
        res = run_wp11_interoperability_suite(
            out_dir=Path(args.out_dir) if args.out_dir else None,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except Exception as exc:
        return _handle_err(exc)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-interop",
        description="WP-11 CraftBio Responsibility Matrix, Unified Contract v1 & Governed Interoperability CLI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_m = sub.add_parser("matrix", help="Emit single-source-of-truth responsibility matrix")
    p_m.add_argument("--probe-binaries", action="store_true")
    p_m.add_argument("--out", default=None)
    _add_guard_flags(p_m)
    p_m.set_defaults(func=_cmd_matrix)

    p_ao = sub.add_parser("audit-overlaps", help="Run reproducible cross-app/package overlap audit")
    p_ao.add_argument("--out", default=None)
    _add_guard_flags(p_ao)
    p_ao.set_defaults(func=_cmd_audit_overlaps)

    p_ve = sub.add_parser("validate-envelope", help="Validate a craftbio-contract/1.0 JSON envelope")
    p_ve.add_argument("file")
    p_ve.add_argument("--allowlist", default=None)
    _add_guard_flags(p_ve)
    p_ve.set_defaults(func=_cmd_validate_envelope)

    p_me = sub.add_parser("migrate-envelope", help="Non-destructively wrap a WP-01..WP-10 document into Contract v1")
    p_me.add_argument("file")
    p_me.add_argument("--kind", default=None)
    p_me.add_argument("--evidence-type", default=None)
    p_me.add_argument("--allowlist", default=None)
    p_me.add_argument("--out", default=None)
    _add_guard_flags(p_me)
    p_me.set_defaults(func=_cmd_migrate_envelope)

    p_va = sub.add_parser("validate-artifacts", help="Audit all historical WP-01..WP-10 artifacts without modifying them")
    p_va.add_argument("--allowlist", default=None)
    p_va.add_argument("--out", default=None)
    _add_guard_flags(p_va)
    p_va.set_defaults(func=_cmd_validate_artifacts)

    p_ri = sub.add_parser("registry-install", help="Governed craftbio-daemon registry.d installer (--dry-run default)")
    p_ri.add_argument("--manifest", default=None)
    p_ri.add_argument("--target-dir", default=None)
    p_ri.add_argument("--dry-run", action="store_true", default=True, help="Default safe mode (no writes)")
    p_ri.add_argument("--apply", action="store_true", help="Disable dry-run (requires --confirm-install)")
    p_ri.add_argument("--confirm-install", action="store_true", help="Explicit human confirmation to write manifest")
    p_ri.add_argument("--out", default=None)
    _add_guard_flags(p_ri)
    p_ri.set_defaults(func=_cmd_registry_install)

    p_dc = sub.add_parser("docs-check", help="Verify WP-11 docs, contract files & dependency direction")
    p_dc.set_defaults(func=_cmd_docs_check)

    p_ra = sub.add_parser("run-all", help="Generate all WP-11 artifacts under interoperability/wp11/")
    p_ra.add_argument("--out-dir", default=None)
    p_ra.add_argument("--allowlist", default=None)
    _add_guard_flags(p_ra)
    p_ra.set_defaults(func=_cmd_run_all)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
