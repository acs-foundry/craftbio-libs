"""CLI entrypoint for `craftbio-pnt-py` / `python -m craftbio_pnt`."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import (
    LEDGER_SCHEMA_VERSION,
    PNT_SCHEMA_SEMVER,
    PNT_SCHEMA_VERSION,
    SCHEMA_FILENAMES,
    load_allowlist,
)
from craftbio_pnt.validator import (
    read_text_bounded,
    resolve_sandbox_root,
    resolve_write_sandbox_root,
    validate_file,
)


def _cmd_validate(args: argparse.Namespace) -> int:
    try:
        sbx = resolve_sandbox_root(Path(args.sandbox_root) if args.sandbox_root else None)
        allowlist = load_allowlist(Path(args.allowlist) if args.allowlist else None)
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    try:
        report = validate_file(
            Path(args.file),
            args.schema,
            allowlist=allowlist,
            sandbox_root=sbx,
        )
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    if args.json:
        print(json.dumps(report.to_dict(), indent=2, ensure_ascii=False))
    elif report.valid:
        print(f"OK [{report.schema}] '{args.file}' valid (canonical_sha256={report.canonical_sha256})")
    else:
        print(
            f"INVALID [{report.schema}] '{args.file}' ({len(report.errors)} error(s)):",
            file=sys.stderr,
        )
        for err in report.errors:
            field = err.field or "-"
            print(f"  - [{err.code}] ({field}): {err.message}", file=sys.stderr)
    return 0 if report.valid else 1


def _cmd_ledger_verify(args: argparse.Namespace) -> int:
    try:
        sbx = resolve_sandbox_root(Path(args.sandbox_root) if args.sandbox_root else None)
        allowlist = load_allowlist(Path(args.allowlist) if args.allowlist else None)
    except Exception as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    report = verify_ledger_file(Path(args.path), allowlist=allowlist, sandbox_root=sbx)
    if args.json:
        print(json.dumps(report.to_dict(), indent=2, ensure_ascii=False))
    elif report.valid:
        print(
            f"OK ledger '{report.ledger_path}' verified: entries={report.entries_checked}, "
            f"negative_results={report.negative_results_preserved}, "
            f"gate_decisions={report.gate_decisions_preserved}, "
            f"final_chain_sha256={report.final_chain_sha256}"
        )
    else:
        print(
            f"INVALID ledger '{report.ledger_path}' ({len(report.errors)} error(s)):",
            file=sys.stderr,
        )
        for err in report.errors:
            field = err.field or "-"
            print(f"  - [{err.code}] ({field}): {err.message}", file=sys.stderr)
    return 0 if report.valid else 1


def _cmd_ledger_append(args: argparse.Namespace) -> int:
    try:
        read_sbx = resolve_sandbox_root(Path(args.sandbox_root) if args.sandbox_root else None)
        write_sbx = resolve_write_sandbox_root(
            Path(args.sandbox_root) if args.sandbox_root else None
        )
        allowlist = load_allowlist(Path(args.allowlist) if args.allowlist else None)
        payload = json.loads(read_text_bounded(Path(args.entity_file), sandbox_root=read_sbx))
        entry = append_ledger_entry(
            Path(args.path),
            payload,
            entity_type=args.schema,
            entry_id=args.entry_id,
            author=args.author,
            source=args.source,
            event_type=args.event_type,
            tool=args.tool,
            tool_version=args.tool_version,
            version=args.version,
            date=args.date,
            indication=args.indication,
            human_target=args.target,
            gate_ref=args.gate_ref,
            is_negative_result=True if args.negative else None,
            supersedes_entry_id=args.supersedes,
            notes=args.notes,
            allowlist=allowlist,
            sandbox_root=write_sbx,
        )
    except Exception as exc:
        print(f"REJECTED ledger append: {exc}", file=sys.stderr)
        return 1

    print(json.dumps(entry, indent=2, ensure_ascii=False))
    return 0


def _cmd_schemas(_args: argparse.Namespace) -> int:
    items = [
        {
            "name": name,
            "schema_file": fname,
            "schema_version": LEDGER_SCHEMA_VERSION if name == "LedgerEntry" else PNT_SCHEMA_VERSION,
            "version": PNT_SCHEMA_SEMVER,
        }
        for name, fname in SCHEMA_FILENAMES.items()
    ]
    print(json.dumps({"schemas": items}, indent=2, ensure_ascii=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-pnt",
        description="WP-01 PNT/Campaign JSON Schema validator and append-only SHA-256 ledger CLI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_val = sub.add_parser("validate", help="Validate a JSON file against a WP-01 schema")
    p_val.add_argument("file", help="Path to JSON document")
    p_val.add_argument("--schema", required=True, help="Entity schema name (e.g. ProtocolPNT, Campaign)")
    p_val.add_argument("--allowlist", default=None, help="Optional custom human target allowlist JSON")
    p_val.add_argument("--sandbox-root", default=None, help="Optional sandbox root directory")
    p_val.add_argument("--json", action="store_true", help="Emit structured JSON validation report")
    p_val.set_defaults(func=_cmd_validate)

    p_led = sub.add_parser("ledger", help="Manage and verify append-only JSONL evidence ledgers")
    led_sub = p_led.add_subparsers(dest="ledger_command", required=True)

    p_ver = led_sub.add_parser("verify", help="Verify SHA-256 chain and embedded payloads in a JSONL ledger")
    p_ver.add_argument("path", help="Path to JSONL ledger")
    p_ver.add_argument("--allowlist", default=None)
    p_ver.add_argument("--sandbox-root", default=None)
    p_ver.add_argument("--json", action="store_true")
    p_ver.set_defaults(func=_cmd_ledger_verify)

    p_app = led_sub.add_parser("append", help="Validate an entity and append a chained entry to a JSONL ledger")
    p_app.add_argument("path", help="Path to JSONL ledger")
    p_app.add_argument("--entity-file", required=True)
    p_app.add_argument("--schema", required=True)
    p_app.add_argument("--entry-id", required=True)
    p_app.add_argument("--author", required=True)
    p_app.add_argument("--source", required=True)
    p_app.add_argument("--event-type", default=None)
    p_app.add_argument("--tool", default="craftbio-pnt-py")
    p_app.add_argument("--tool-version", default="1.0.0")
    p_app.add_argument("--version", default="1.0.0")
    p_app.add_argument("--date", default=None)
    p_app.add_argument("--indication", default=None)
    p_app.add_argument("--target", default=None)
    p_app.add_argument("--gate-ref", default=None)
    p_app.add_argument("--negative", action="store_true")
    p_app.add_argument("--supersedes", default=None)
    p_app.add_argument("--notes", default=None)
    p_app.add_argument("--allowlist", default=None)
    p_app.add_argument("--sandbox-root", default=None)
    p_app.set_defaults(func=_cmd_ledger_append)

    p_sch = sub.add_parser("schemas", help="List available versioned WP-01 schemas")
    p_sch.set_defaults(func=_cmd_schemas)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
