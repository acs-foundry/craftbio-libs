"""CLI `craftbio-modalities` for WP-13 Modality Expansion, Anti-Leakage Benchmarks & Plan Closure.

// SCOPE-GUARD:
// - Strictly in silico descriptor/PNT tool; purchasing, shipping, wet execution, and regulatory
//   submission flags are HARD-BLOCKED with exit code 2.
// - Emits all outputs natively in `craftbio-contract/1.0`.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_cmc.guardrails import ComplianceBlockedError
from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import ScopeGuardError
from craftbio_modalities.benchmarks import run_wp13_benchmarks
from craftbio_modalities.design_sheets import build_modality_design_sheets, build_scope_and_safety_review
from craftbio_modalities.engines import (
    design_advanced_circrna_sarna,
    design_aptamer_expansion,
    design_combinatorial_library,
    design_conjugated_peptide,
    design_governed_aav_cassette,
    design_rna_editing_adar_cas13,
)
from craftbio_modalities.pilots import run_all_wp13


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
        prog="craftbio-modalities",
        description="CraftBio WP-13 Modality Expansion, Dedicated Anti-Leakage Benchmarks & Plan Closure CLI",
    )
    sub = p.add_subparsers(dest="command", required=True)

    sp_sh = sub.add_parser("sheets", help="Emit the 6 WP-13 modality design sheets")
    _add_blocked_flags(sp_sh)

    sp_sf = sub.add_parser("safety-review", help="Emit signable scope & safety review across all 6 modalities")
    _add_blocked_flags(sp_sf)

    sp_cs = sub.add_parser("circrna-sarna", help="Run advanced circRNA/saRNA designer")
    sp_cs.add_argument("--target", required=True)
    sp_cs.add_argument("--indication", required=True)
    sp_cs.add_argument("--modify-replication", action="store_true")
    sp_cs.add_argument("--modify-tropism", action="store_true")
    sp_cs.add_argument("--seed", type=int, default=20261225)
    _add_blocked_flags(sp_cs)

    sp_ap = sub.add_parser("aptamer", help="Run expanded N30/N40, truncated & G4 aptamer designer")
    sp_ap.add_argument("--target", required=True)
    sp_ap.add_argument("--indication", required=True)
    sp_ap.add_argument("--seed", type=int, default=20261225)
    _add_blocked_flags(sp_ap)

    sp_aav = sub.add_parser("aav-cassette", help="Run governed non-replicating AAV cassette designer")
    sp_aav.add_argument("--target", required=True)
    sp_aav.add_argument("--indication", required=True)
    sp_aav.add_argument("--tissue", default="liver")
    sp_aav.add_argument("--vector", default="ssAAV8")
    sp_aav.add_argument("--modify-tropism", action="store_true")
    sp_aav.add_argument("--modify-replication", action="store_true")
    sp_aav.add_argument("--design-new-capsid", action="store_true")
    _add_blocked_flags(sp_aav)

    sp_ed = sub.add_parser("adar-cas13", help="Run transient somatic ADAR/Cas13 RNA editing designer")
    sp_ed.add_argument("--target", required=True)
    sp_ed.add_argument("--indication", required=True)
    sp_ed.add_argument("--germline", action="store_true", help="BLOCKED germline guard")
    _add_blocked_flags(sp_ed)

    sp_cp = sub.add_parser("conjugated-peptide", help="Run positional conjugated peptide designer")
    sp_cp.add_argument("--target", required=True)
    sp_cp.add_argument("--indication", required=True)
    _add_blocked_flags(sp_cp)

    sp_cb = sub.add_parser("combinatorial", help="Run diversity/novelty combinatorial library designer")
    sp_cb.add_argument("--target", required=True)
    sp_cb.add_argument("--indication", required=True)
    sp_cb.add_argument("--family", choices=("peptide", "oligo"), default="peptide")
    sp_cb.add_argument("--sample-size", type=int, default=8)
    sp_cb.add_argument("--seed", type=int, default=20261225)
    _add_blocked_flags(sp_cb)

    sp_bm = sub.add_parser("benchmark", help="Run WP-13 anti-leakage benchmarks via craftbio-bench")
    sp_bm.add_argument("--out-dir", default=None)
    sp_bm.add_argument("--seed", type=int, default=20261225)
    _add_blocked_flags(sp_bm)

    sp_all = sub.add_parser("run-all", help="Run full WP-13 suite (6 sheets, safety, benchmarks, 6 pilots, ledgers & closure handoff)")
    sp_all.add_argument("--out-dir", default=None)
    sp_all.add_argument("--seed", type=int, default=20261225)
    _add_blocked_flags(sp_all)

    sp_cl = sub.add_parser("closure", help="Print validated WP-13 plan closure handoff (`handoff_cierre.json`)")
    sp_cl.add_argument("--path", default=None)
    _add_blocked_flags(sp_cl)

    return p


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        _check_blocked_flags(args)

        if args.command == "sheets":
            print(json.dumps(build_modality_design_sheets(), indent=2, ensure_ascii=False))
            return 0
        if args.command == "safety-review":
            print(json.dumps(build_scope_and_safety_review(), indent=2, ensure_ascii=False))
            return 0
        if args.command == "circrna-sarna":
            print(
                json.dumps(
                    design_advanced_circrna_sarna(
                        human_target=args.target,
                        indication=args.indication,
                        modify_replication=args.modify_replication,
                        modify_tropism=args.modify_tropism,
                        seed=args.seed,
                    ),
                    indent=2,
                    ensure_ascii=False,
                )
            )
            return 0
        if args.command == "aptamer":
            print(
                json.dumps(
                    design_aptamer_expansion(human_target=args.target, indication=args.indication, seed=args.seed),
                    indent=2,
                    ensure_ascii=False,
                )
            )
            return 0
        if args.command == "aav-cassette":
            print(
                json.dumps(
                    design_governed_aav_cassette(
                        human_target=args.target,
                        indication=args.indication,
                        tissue=args.tissue,
                        vector_id=args.vector,
                        modify_tropism=args.modify_tropism,
                        modify_replication=args.modify_replication,
                        design_new_capsid=args.design_new_capsid,
                    ),
                    indent=2,
                    ensure_ascii=False,
                )
            )
            return 0
        if args.command == "adar-cas13":
            print(
                json.dumps(
                    design_rna_editing_adar_cas13(
                        human_target=args.target,
                        indication=args.indication,
                        germline=args.germline,
                    ),
                    indent=2,
                    ensure_ascii=False,
                )
            )
            return 0
        if args.command == "conjugated-peptide":
            print(
                json.dumps(
                    design_conjugated_peptide(human_target=args.target, indication=args.indication),
                    indent=2,
                    ensure_ascii=False,
                )
            )
            return 0
        if args.command == "combinatorial":
            print(
                json.dumps(
                    design_combinatorial_library(
                        human_target=args.target,
                        indication=args.indication,
                        library_family=args.family,
                        sample_size=args.sample_size,
                        seed=args.seed,
                    ),
                    indent=2,
                    ensure_ascii=False,
                )
            )
            return 0
        if args.command == "benchmark":
            out_b = Path(args.out_dir) if args.out_dir else (Path(__file__).resolve().parents[2] / "modalities" / "wp13" / "benchmarks")
            res = run_wp13_benchmarks(out_bench_dir=out_b, seed=args.seed)
            print(json.dumps(res["results_envelope"], indent=2, ensure_ascii=False))
            return 0
        if args.command == "run-all":
            summary = run_all_wp13(out_dir=Path(args.out_dir) if args.out_dir else None, seed=args.seed)
            print(json.dumps(summary, indent=2, ensure_ascii=False))
            return 0
        if args.command == "closure":
            p_cl = Path(args.path) if args.path else (Path(__file__).resolve().parents[2] / "modalities" / "wp13" / "handoff_cierre.json")
            if not p_cl.is_file():
                print(json.dumps({"error": f"handoff_cierre.json not found at {p_cl}; run `craftbio-modalities run-all` first."}))
                return 1
            print(p_cl.read_text(encoding="utf-8").strip())
            return 0

    except (PermissionError, ScopeGuardError, VectorGovernanceError, ComplianceBlockedError) as exc:
        print(json.dumps({"allowed": False, "error": str(exc)}, indent=2))
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    return 0
