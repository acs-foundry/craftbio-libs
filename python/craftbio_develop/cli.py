"""CLI entrypoint for WP-04 developability & safety triage (`craftbio-develop` / `python -m craftbio_develop`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_develop.offtarget_index import Grch38OffTargetIndex, default_47gene_fasta
from craftbio_develop.registry import EXCLUDED_WP02_FAIL_MODELS, list_endpoint_registry
from craftbio_develop.triage import assess_candidates, emit_g4_package, render_g4_report_md
from craftbio_discover.scope import ScopeGuardError


def _load_candidates_file(path: Path) -> list[dict]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(data, list):
        return data
    if isinstance(data, dict):
        return [data]
    raise ValueError("candidates JSON must be an object or a list of WP-01 TherapeuticCandidate objects")


def _cmd_registry(args: argparse.Namespace) -> int:
    payload = {
        "schema_version": "craftbio-wp04-endpoint-registry/1.0",
        "endpoints": list_endpoint_registry(args.family),
        "excluded_wp02_fail_models": EXCLUDED_WP02_FAIL_MODELS,
    }
    print(json.dumps(payload, indent=2, ensure_ascii=False))
    return 0


def _cmd_assess(args: argparse.Namespace) -> int:
    try:
        cands = _load_candidates_file(Path(args.candidates))
        assessment = assess_candidates(
            cands,
            grch38_fasta=Path(args.grch38_fasta) if args.grch38_fasta else None,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
            delivery_status=args.delivery_status,
            evaluate_delivery=bool(args.with_delivery),
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1

    if args.out:
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out).write_text(json.dumps(assessment, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    compact = {
        "campaign_g4_decision": assessment["campaign_g4_decision"],
        "counts": assessment["counts"],
        "delivery_criterion": assessment["delivery_criterion"],
        "assessment_canonical_sha256": assessment["assessment_canonical_sha256"],
        "out": args.out,
    }
    print(json.dumps(compact, indent=2, ensure_ascii=False))
    return 0


def _cmd_gate(args: argparse.Namespace) -> int:
    try:
        if args.candidates:
            cands = _load_candidates_file(Path(args.candidates))
            assessment = assess_candidates(
                cands,
                grch38_fasta=Path(args.grch38_fasta) if args.grch38_fasta else None,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
                delivery_status=args.delivery_status,
                evaluate_delivery=bool(args.with_delivery),
            )
        elif args.assessment:
            assessment = json.loads(Path(args.assessment).read_text(encoding="utf-8"))
        else:
            raise ValueError("pass either --candidates or --assessment")

        summary = emit_g4_package(
            assessment,
            Path(args.out_dir),
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1

    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


def _cmd_report(args: argparse.Namespace) -> int:
    assessment = json.loads(Path(args.assessment).read_text(encoding="utf-8"))
    out_p = Path(args.out)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    render_g4_report_md(assessment, out_p)
    print(json.dumps({"report_written": str(out_p), "campaign_g4_decision": assessment["campaign_g4_decision"]}, indent=2))
    return 0


def _cmd_index_benchmark(args: argparse.Namespace) -> int:
    fa = Path(args.fasta) if args.fasta else default_47gene_fasta()
    idx = Grch38OffTargetIndex(fa)
    queries = [
        "AGGTGATCTTCTGGATCCTG",
        "CAAAAGCAAAACAGGTCTAG",
        "GGAGCTGGTGGCGTAGGCAA",
        "TCTGGATCCCAGAAGGTGAG",
        "CCTGGCCCCTGTCATCTTCT",
    ]
    print(json.dumps(idx.benchmark_throughput(queries), indent=2, ensure_ascii=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-develop",
        description="WP-04 Modality-Specific Developability, Safety Triage & Gate G4 CLI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_reg = sub.add_parser("registry", help="Print endpoint registry, calibration status, and excluded WP-02 models")
    p_reg.add_argument("--family", choices=("peptide", "nucleic_acid"), default=None)
    p_reg.set_defaults(func=_cmd_registry)

    p_ass = sub.add_parser("assess", help="Assess WP-01 TherapeuticCandidate(s) across modality endpoints")
    p_ass.add_argument("--candidates", required=True)
    p_ass.add_argument("--out", default=None)
    p_ass.add_argument("--grch38-fasta", default=None)
    p_ass.add_argument("--allowlist", default=None)
    p_ass.add_argument("--delivery-status", default="pending_wp06")
    p_ass.add_argument("--with-delivery", action="store_true", help="Evaluate WP-06 delivery endpoints and replace pending_wp06")
    p_ass.set_defaults(func=_cmd_assess)

    p_gate = sub.add_parser("gate", help="Emit explainable GateDecision G4 package and WP-01 SHA-256 ledger")
    p_gate.add_argument("--candidates", default=None)
    p_gate.add_argument("--assessment", default=None)
    p_gate.add_argument("--out-dir", required=True)
    p_gate.add_argument("--grch38-fasta", default=None)
    p_gate.add_argument("--allowlist", default=None)
    p_gate.add_argument("--delivery-status", default="pending_wp06")
    p_gate.add_argument("--with-delivery", action="store_true", help="Evaluate WP-06 delivery endpoints and replace pending_wp06")
    p_gate.set_defaults(func=_cmd_gate)

    p_rep = sub.add_parser("report", help="Render Markdown G4 dossier from an assessment JSON")
    p_rep.add_argument("--assessment", required=True)
    p_rep.add_argument("--out", required=True)
    p_rep.set_defaults(func=_cmd_report)

    p_idx = sub.add_parser("index-benchmark", help="Measure 7-mer GRCh38 off-target index build and query throughput")
    p_idx.add_argument("--fasta", default=None)
    p_idx.set_defaults(func=_cmd_index_benchmark)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
