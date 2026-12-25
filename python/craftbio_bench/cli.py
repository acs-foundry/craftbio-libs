"""CLI entrypoint for WP-02 benchmark harness (`craftbio-bench` / `python -m craftbio_bench`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_bench.adapters import detect_cli_binary
from craftbio_bench.prospective import (
    evaluate_blind_outcomes,
    lock_prospective_package,
    verify_prospective_package,
)
from craftbio_bench.runner import repo_root, run_benchmark, verify_dataset_manifest
from craftbio_pnt.schemas import SCHEMA_FILENAMES, default_schemas_dir, load_allowlist


def _cmd_check_prereqs(_args: argparse.Namespace) -> int:
    sdir = default_schemas_dir()
    missing_schemas = [
        fname for fname in SCHEMA_FILENAMES.values() if not (sdir / fname).is_file()
    ]
    allowlist_ok = (sdir / "human_target_allowlist.json").is_file()
    if allowlist_ok:
        al = load_allowlist()
        n_targets = len(al.target_indications)
    else:
        n_targets = 0
    binaries = {
        name: {"path": str(p) if p else None, "version": ver}
        for name in (
            "genecraft-cli",
            "seqcraft-cli",
            "biomolcraft-cli",
            "admetcraft-cli",
            "dockcraft-cli",
            "pathcraft-cli",
            "craftbiod",
        )
        for p, ver in [detect_cli_binary(name)]
    }
    ok = len(missing_schemas) == 0 and allowlist_ok
    payload = {
        "wp01_ready": ok,
        "schemas_dir": str(sdir),
        "missing_schemas": missing_schemas,
        "allowlist_targets": n_targets,
        "craftbio_binaries": binaries,
    }
    print(json.dumps(payload, indent=2, ensure_ascii=False))
    return 0 if ok else 1


def _cmd_verify_datasets(args: argparse.Namespace) -> int:
    rep = verify_dataset_manifest(Path(args.manifest))
    print(json.dumps(rep, indent=2, ensure_ascii=False))
    return 0 if rep["valid"] else 1


def _cmd_run(args: argparse.Namespace) -> int:
    summary = run_benchmark(Path(args.config), Path(args.out_dir))
    compact = {
        "run_id": summary["run_id"],
        "tracks_evaluated": summary["tracks_evaluated"],
        "tracks_not_evaluable": summary["tracks_not_evaluable"],
        "results_canonical_sha256": summary["results_canonical_sha256"],
        "ledger": summary["ledger"],
        "out_dir": str(args.out_dir),
    }
    print(json.dumps(compact, indent=2, ensure_ascii=False))
    return 0


def _cmd_prospective_lock(args: argparse.Namespace) -> int:
    ref_fasta = Path(args.reference_fasta)
    if not ref_fasta.is_absolute():
        ref_fasta = repo_root() / ref_fasta
    res = lock_prospective_package(
        Path(args.out_dir),
        reference_fasta=ref_fasta,
        author=args.author,
        date=args.date,
    )
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_prospective_verify(args: argparse.Namespace) -> int:
    res = verify_prospective_package(Path(args.package_dir))
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0 if res["valid"] else 1


def _cmd_prospective_evaluate(args: argparse.Namespace) -> int:
    try:
        res = evaluate_blind_outcomes(Path(args.package_dir), Path(args.outcomes))
    except ValueError as exc:
        print(f"REJECTED prospective evaluation: {exc}", file=sys.stderr)
        return 1
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-bench",
        description="WP-02 reproducible modality benchmark harness and blind prospective lock CLI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_pre = sub.add_parser("check-prereqs", help="Verify WP-01 contracts and installed CraftBio CLIs")
    p_pre.set_defaults(func=_cmd_check_prereqs)

    p_vd = sub.add_parser("verify-datasets", help="Verify dataset SHA-256 hashes, WP-01 scope, and anti-leakage splits")
    p_vd.add_argument(
        "--manifest",
        default=str(repo_root() / "benchmarks" / "wp02" / "datasets" / "manifest.json"),
    )
    p_vd.set_defaults(func=_cmd_verify_datasets)

    p_run = sub.add_parser("run", help="Run benchmark config and emit JSON/CSV/MD + WP-01 ledger")
    p_run.add_argument(
        "--config",
        default=str(repo_root() / "benchmarks" / "wp02" / "configs" / "baseline_wp02.json"),
    )
    p_run.add_argument(
        "--out-dir",
        default=str(repo_root() / "benchmarks" / "wp02" / "baseline"),
    )
    p_run.set_defaults(func=_cmd_run)

    p_pl = sub.add_parser("prospective-lock", help="Pre-register blind protocols and lock hashed predictions in WP-01 ledger")
    p_pl.add_argument(
        "--out-dir",
        default=str(repo_root() / "benchmarks" / "wp02" / "prospective"),
    )
    p_pl.add_argument(
        "--reference-fasta",
        default="benchmarks/wp02/datasets/nucleic_offtarget_reference_panel.fasta",
    )
    p_pl.add_argument("--author", default="CraftBio WP-02 Prospective Custodian")
    p_pl.add_argument("--date", default="2026-12-25T11:30:00Z")
    p_pl.set_defaults(func=_cmd_prospective_lock)

    p_pv = sub.add_parser("prospective-verify", help="Verify locked blind predictions and WP-01 ledger hashes")
    p_pv.add_argument(
        "--package-dir",
        default=str(repo_root() / "benchmarks" / "wp02" / "prospective"),
    )
    p_pv.set_defaults(func=_cmd_prospective_verify)

    p_pe = sub.add_parser("prospective-evaluate", help="Separate unblinding evaluation against external outcomes JSON")
    p_pe.add_argument("--package-dir", required=True)
    p_pe.add_argument("--outcomes", required=True)
    p_pe.set_defaults(func=_cmd_prospective_evaluate)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
