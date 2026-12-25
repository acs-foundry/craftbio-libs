"""CLI entrypoint for WP-03 discovery & generation (`craftbio-discover` / `python -m craftbio_discover`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_discover.connectors import (
    ConnectorUnavailableError,
    list_connectors,
    run_connector,
)
from craftbio_discover.generators import (
    PEPTIDE_SCAN_MODES,
    generate_nucleic_library,
    generate_peptide_library,
)
from craftbio_discover.mining import (
    mine_nucleic_loci,
    mine_peptides,
    verify_catalog_manifest,
)
from craftbio_discover.scope import ScopeGuardError, check_scope
from craftbio_discover.shortlist import build_discovery_shortlist


def _cmd_scope_check(args: argparse.Namespace) -> int:
    al_path = Path(args.allowlist) if args.allowlist else None
    res = check_scope(args.target, args.indication, allowlist_path=al_path)
    print(json.dumps(res.to_dict(), indent=2, ensure_ascii=False))
    return 0 if res.allowed else 2


def _cmd_verify_catalogs(args: argparse.Namespace) -> int:
    mpath = Path(args.manifest) if args.manifest else None
    al_path = Path(args.allowlist) if args.allowlist else None
    res = verify_catalog_manifest(mpath, allowlist_path=al_path)
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0 if res["valid"] else 1


def _cmd_mine_peptides(args: argparse.Namespace) -> int:
    try:
        res = mine_peptides(
            indication=args.indication,
            target=args.target,
            source_filter=args.source,
            manifest_path=Path(args.manifest) if args.manifest else None,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
            enrich_live=not args.no_live,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    out_text = json.dumps(res, indent=2, ensure_ascii=False)
    if args.out:
        Path(args.out).write_text(out_text + "\n", encoding="utf-8")
    print(out_text)
    return 0


def _cmd_mine_nucleic(args: argparse.Namespace) -> int:
    try:
        res = mine_nucleic_loci(
            indication=args.indication,
            target=args.target,
            modality_filter=args.modality,
            manifest_path=Path(args.manifest) if args.manifest else None,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
            enrich_live=not args.no_live,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    out_text = json.dumps(res, indent=2, ensure_ascii=False)
    if args.out:
        Path(args.out).write_text(out_text + "\n", encoding="utf-8")
    print(out_text)
    return 0


def _cmd_generate_peptide(args: argparse.Namespace) -> int:
    modes = [m.strip() for m in args.modes.split(",") if m.strip()]
    try:
        res = generate_peptide_library(
            target=args.target,
            indication=args.indication,
            seed_spec=args.seed_spec,
            modes=modes,
            max_per_mode=args.max_per_mode,
            include_admet_domain_audit=args.with_admet_audit,
            seed=args.seed,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    out_text = json.dumps(res, indent=2, ensure_ascii=False)
    if args.out:
        Path(args.out).write_text(out_text + "\n", encoding="utf-8")
    print(out_text)
    return 0


def _cmd_generate_nucleic(args: argparse.Namespace) -> int:
    mods = [m.strip() for m in args.modalities.split(",") if m.strip()]
    try:
        res = generate_nucleic_library(
            target=args.target,
            indication=args.indication,
            modalities=mods,
            max_per_modality=args.max_per_modality,
            seed=args.seed,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    out_text = json.dumps(res, indent=2, ensure_ascii=False)
    if args.out:
        Path(args.out).write_text(out_text + "\n", encoding="utf-8")
    print(out_text)
    return 0


def _cmd_shortlist(args: argparse.Namespace) -> int:
    try:
        modes = [m.strip() for m in args.peptide_modes.split(",") if m.strip()]
        mods = [m.strip() for m in args.nucleic_modalities.split(",") if m.strip()]
        res = build_discovery_shortlist(
            target=args.target,
            indication=args.indication,
            family=args.family,
            out_dir=Path(args.out_dir),
            top_k=args.top_k,
            diversity_max_jaccard=args.max_jaccard,
            peptide_modes=modes,
            peptide_seed_spec=args.seed_spec,
            nucleic_modalities=mods,
            max_per_bucket=args.max_per_bucket,
            include_admet_domain_audit=args.with_admet_audit,
            seed=args.seed,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    compact = {
        "indication": res["indication"],
        "human_target": res["human_target"],
        "family": res["family"],
        "n_total": res["n_total"],
        "n_selected": res["n_selected"],
        "n_discarded_negatives_preserved": res["n_discarded_negatives_preserved"],
        "gate_decisions": res["gate_decisions"],
        "shortlist_canonical_sha256": res["shortlist_canonical_sha256"],
        "ledger": res["ledger"],
        "out_dir": str(args.out_dir),
    }
    print(json.dumps(compact, indent=2, ensure_ascii=False))
    return 0


def _cmd_connectors_list(_args: argparse.Namespace) -> int:
    print(json.dumps(list_connectors(), indent=2, ensure_ascii=False))
    return 0


def _cmd_connectors_run(args: argparse.Namespace) -> int:
    params = json.loads(args.params_json) if args.params_json else {}
    try:
        res = run_connector(
            args.name,
            target=args.target,
            indication=args.indication,
            parameters=params,
            seed=args.seed,
            strict=args.strict,
            emit_dir=Path(args.emit_dir) if args.emit_dir else None,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    except ConnectorUnavailableError as exc:
        print(json.dumps({"status": "unavailable_strict_error", "error": str(exc)}, indent=2), file=sys.stderr)
        return 3
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-discover",
        description="WP-03 Discovery & Generation CLI with WP-01 SCOPE-GUARD and SHA-256 ledger.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # scope check
    p_scope = sub.add_parser("scope", help="WP-01 human target allowlist SCOPE-GUARD commands")
    sub_scope = p_scope.add_subparsers(dest="scope_cmd", required=True)
    p_sc = sub_scope.add_parser("check", help="Validate (target, indication) against WP-01 allowlist (default-deny)")
    p_sc.add_argument("--target", default="")
    p_sc.add_argument("--indication", default="")
    p_sc.add_argument("--allowlist", default=None)
    p_sc.set_defaults(func=_cmd_scope_check)

    # verify-catalogs
    p_vc = sub.add_parser("verify-catalogs", help="Verify SHA-256 hashes and scope of WP-03 discovery catalogs")
    p_vc.add_argument("--manifest", default=None)
    p_vc.add_argument("--allowlist", default=None)
    p_vc.set_defaults(func=_cmd_verify_catalogs)

    # mine-peptides
    p_mp = sub.add_parser("mine-peptides", help="Mine in-scope peptide seeds with provenance and live GeneCraft/PathCraft context")
    p_mp.add_argument("--indication", required=True)
    p_mp.add_argument("--target", default=None)
    p_mp.add_argument("--source", default=None)
    p_mp.add_argument("--manifest", default=None)
    p_mp.add_argument("--allowlist", default=None)
    p_mp.add_argument("--no-live", action="store_true")
    p_mp.add_argument("--out", default=None)
    p_mp.set_defaults(func=_cmd_mine_peptides)

    # mine-nucleic
    p_mn = sub.add_parser("mine-nucleic", help="Mine GRCh38 human target loci with coordinates, isoforms, SNPs, and accessibility")
    p_mn.add_argument("--indication", required=True)
    p_mn.add_argument("--target", default=None)
    p_mn.add_argument("--modality", default=None)
    p_mn.add_argument("--manifest", default=None)
    p_mn.add_argument("--allowlist", default=None)
    p_mn.add_argument("--no-live", action="store_true")
    p_mn.add_argument("--out", default=None)
    p_mn.set_defaults(func=_cmd_mine_nucleic)

    # generate-peptide
    p_gp = sub.add_parser("generate-peptide", help="Generate combinatorial peptide library reusing GeneCraft")
    p_gp.add_argument("--target", required=True)
    p_gp.add_argument("--indication", required=True)
    p_gp.add_argument("--seed-spec", default=None)
    p_gp.add_argument("--modes", default=",".join(PEPTIDE_SCAN_MODES))
    p_gp.add_argument("--max-per-mode", type=int, default=3)
    p_gp.add_argument("--with-admet-audit", action="store_true")
    p_gp.add_argument("--seed", type=int, default=20261225)
    p_gp.add_argument("--allowlist", default=None)
    p_gp.add_argument("--out", default=None)
    p_gp.set_defaults(func=_cmd_generate_peptide)

    # generate-nucleic
    p_gn = sub.add_parser("generate-nucleic", help="Generate nucleic acid candidate library reusing BiomolCraft & SeqCraft")
    p_gn.add_argument("--target", required=True)
    p_gn.add_argument("--indication", required=True)
    p_gn.add_argument("--modalities", default="sirna_galnac,aso_gapmer")
    p_gn.add_argument("--max-per-modality", type=int, default=4)
    p_gn.add_argument("--seed", type=int, default=20261225)
    p_gn.add_argument("--allowlist", default=None)
    p_gn.add_argument("--out", default=None)
    p_gn.set_defaults(func=_cmd_generate_nucleic)

    # shortlist
    p_sl = sub.add_parser("shortlist", help="Generate diverse explainable shortlist exported as WP-01 TherapeuticCandidates + SHA-256 ledger")
    p_sl.add_argument("--target", required=True)
    p_sl.add_argument("--indication", required=True)
    p_sl.add_argument("--family", choices=("peptide", "nucleic"), required=True)
    p_sl.add_argument("--out-dir", required=True)
    p_sl.add_argument("--top-k", type=int, default=5)
    p_sl.add_argument("--max-jaccard", type=float, default=0.78)
    p_sl.add_argument("--peptide-modes", default=",".join(PEPTIDE_SCAN_MODES))
    p_sl.add_argument("--seed-spec", default=None)
    p_sl.add_argument("--nucleic-modalities", default="sirna_galnac,aso_gapmer")
    p_sl.add_argument("--max-per-bucket", type=int, default=3)
    p_sl.add_argument("--with-admet-audit", action="store_true")
    p_sl.add_argument("--seed", type=int, default=20261225)
    p_sl.add_argument("--allowlist", default=None)
    p_sl.set_defaults(func=_cmd_shortlist)

    # connectors
    p_co = sub.add_parser("connectors", help="Inspect or run external SOTA connectors and honest stubs")
    sub_co = p_co.add_subparsers(dest="conn_cmd", required=True)
    p_cl = sub_co.add_parser("list", help="List all registered external connectors and live availability")
    p_cl.set_defaults(func=_cmd_connectors_list)
    p_cr = sub_co.add_parser("run", help="Invoke a connector or emit an honest provenance-stamped stub / job bundle")
    p_cr.add_argument("--name", required=True)
    p_cr.add_argument("--target", required=True)
    p_cr.add_argument("--indication", required=True)
    p_cr.add_argument("--params-json", default=None)
    p_cr.add_argument("--seed", type=int, default=20261225)
    p_cr.add_argument("--strict", action="store_true")
    p_cr.add_argument("--emit-dir", default=None)
    p_cr.add_argument("--allowlist", default=None)
    p_cr.set_defaults(func=_cmd_connectors_run)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
