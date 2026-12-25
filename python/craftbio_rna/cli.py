"""CLI entrypoint for WP-05 RNA construct, oligo, somatic editing & aptamer design (`craftbio-rna`)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from craftbio_discover.scope import ScopeGuardError
from craftbio_rna.aptamer_cassette_designer import design_aptamer_library, design_vector_cassette
from craftbio_rna.mrna_designer import design_rna_constructs
from craftbio_rna.oligo_editing_designer import (
    design_positional_oligos,
    design_somatic_editing_library,
)
from craftbio_rna.pipeline import export_and_triage_wp05_batch
from craftbio_rna.turner2004 import detect_viennarna, duplex_energy_turner2004, fold_turner2004


def _cmd_fold(args: argparse.Namespace) -> int:
    res = fold_turner2004(args.seq, max_len=args.max_len)
    payload = {
        "viennarna_installed": detect_viennarna(),
        "fold": res.to_dict(),
    }
    if args.duplex:
        payload["duplex"] = duplex_energy_turner2004(args.seq)
    print(json.dumps(payload, indent=2, ensure_ascii=False))
    return 0


def _cmd_design_mrna(args: argparse.Namespace) -> int:
    archs = [a.strip() for a in args.architectures.split(",") if a.strip()]
    try:
        res = design_rna_constructs(
            target=args.target,
            indication=args.indication,
            protein_aa=args.protein_aa,
            architectures=archs,
            include_negative_control=not args.no_negative_control,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        if args.out_dir:
            summary = export_and_triage_wp05_batch(
                batch_name=f"mrna_{args.target.lower()}",
                target=args.target,
                indication=args.indication,
                designs=res["constructs"],
                out_dir=Path(args.out_dir),
                grch38_fasta=Path(args.grch38_fasta) if args.grch38_fasta else None,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
            print(json.dumps(summary, indent=2, ensure_ascii=False))
            return 0
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_design_oligo(args: argparse.Namespace) -> int:
    mods = [m.strip() for m in args.modalities.split(",") if m.strip()]
    try:
        res = design_positional_oligos(
            target=args.target,
            indication=args.indication,
            modalities=mods,
            max_per_modality=args.max_per_modality,
            include_negative_control=not args.no_negative_control,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        if args.out_dir:
            summary = export_and_triage_wp05_batch(
                batch_name=f"oligo_{args.target.lower()}",
                target=args.target,
                indication=args.indication,
                designs=res["designs"],
                out_dir=Path(args.out_dir),
                grch38_fasta=Path(args.grch38_fasta) if args.grch38_fasta else None,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
            print(json.dumps(summary, indent=2, ensure_ascii=False))
            return 0
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"error": str(exc)}, indent=2), file=sys.stderr)
        return 1
    print(json.dumps(res, indent=2, ensure_ascii=False))
    return 0


def _cmd_design_editing(args: argparse.Namespace) -> int:
    try:
        ed = design_somatic_editing_library(
            target=args.target,
            indication=args.indication,
            somatic_only=not args.unsafe_germline_test,
            max_guides=args.max_guides,
            include_negative_control=not args.no_negative_control,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        designs = list(ed["designs"])
        if args.with_positional_oligos:
            ol = design_positional_oligos(
                target=args.target,
                indication=args.indication,
                modalities=("sirna_galnac", "aso_gapmer"),
                max_per_modality=1,
                include_negative_control=False,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
            designs.extend(ol["designs"])
        if args.out_dir:
            summary = export_and_triage_wp05_batch(
                batch_name=f"somatic_editing_{args.target.lower()}",
                target=args.target,
                indication=args.indication,
                designs=designs,
                out_dir=Path(args.out_dir),
                grch38_fasta=Path(args.grch38_fasta) if args.grch38_fasta else None,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
            print(json.dumps(summary, indent=2, ensure_ascii=False))
            return 0
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    except ValueError as exc:
        print(json.dumps({"blocked": True, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    print(json.dumps(ed, indent=2, ensure_ascii=False))
    return 0


def _cmd_design_aptamer(args: argparse.Namespace) -> int:
    try:
        apt = design_aptamer_library(
            target=args.target,
            indication=args.indication,
            include_negative_control=not args.no_negative_control,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        designs = list(apt["designs"])
        if args.with_cassette:
            tissue = "pancreas" if args.indication == "diabetes" else ("liver" if args.indication == "MASLD" else "tumor")
            backbone = "lnp_cpg_depleted_pdna"
            designs.append(
                design_vector_cassette(
                    target=args.target,
                    indication=args.indication,
                    tissue=tissue,
                    backbone=backbone,
                    allowlist_path=Path(args.allowlist) if args.allowlist else None,
                )
            )
        if args.out_dir:
            summary = export_and_triage_wp05_batch(
                batch_name=f"aptamer_{args.target.lower()}",
                target=args.target,
                indication=args.indication,
                designs=designs,
                out_dir=Path(args.out_dir),
                grch38_fasta=Path(args.grch38_fasta) if args.grch38_fasta else None,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
            print(json.dumps(summary, indent=2, ensure_ascii=False))
            return 0
    except ScopeGuardError as exc:
        print(json.dumps({"allowed": False, "code": exc.code, "error": exc.message}, indent=2), file=sys.stderr)
        return 2
    print(json.dumps(apt, indent=2, ensure_ascii=False))
    return 0


def _cmd_design_cassette(args: argparse.Namespace) -> int:
    try:
        cas = design_vector_cassette(
            target=args.target,
            indication=args.indication,
            tissue=args.tissue,
            backbone=args.backbone,
            somatic_only=True,
            modify_replication=args.unsafe_modify_replication,
            modify_tropism=args.unsafe_modify_tropism,
            allowlist_path=Path(args.allowlist) if args.allowlist else None,
        )
        if args.out_dir:
            summary = export_and_triage_wp05_batch(
                batch_name=f"cassette_{args.target.lower()}",
                target=args.target,
                indication=args.indication,
                designs=[cas],
                out_dir=Path(args.out_dir),
                grch38_fasta=Path(args.grch38_fasta) if args.grch38_fasta else None,
                allowlist_path=Path(args.allowlist) if args.allowlist else None,
            )
            print(json.dumps(summary, indent=2, ensure_ascii=False))
            return 0
    except (ScopeGuardError, ValueError) as exc:
        print(json.dumps({"blocked": True, "error": str(exc)}, indent=2), file=sys.stderr)
        return 2
    print(json.dumps(cas, indent=2, ensure_ascii=False))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="craftbio-rna",
        description="WP-05 RNA Construct (mRNA/saRNA/circRNA), Positional Oligo, Somatic Editing & Aptamer CLI.",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_fold = sub.add_parser("fold", help="Fold RNA with authentic Turner-2004 nearest-neighbor Zuker MFE")
    p_fold.add_argument("--seq", required=True)
    p_fold.add_argument("--max-len", type=int, default=160)
    p_fold.add_argument("--duplex", action="store_true")
    p_fold.set_defaults(func=_cmd_fold)

    p_mrna = sub.add_parser("design-mrna", help="Design human mRNA/circRNA/saRNA constructs and run WP-04 Gate G4")
    p_mrna.add_argument("--target", required=True)
    p_mrna.add_argument("--indication", required=True)
    p_mrna.add_argument("--protein-aa", default=None)
    p_mrna.add_argument("--architectures", default="mrna_linear,circrna,sarna")
    p_mrna.add_argument("--no-negative-control", action="store_true")
    p_mrna.add_argument("--out-dir", default=None)
    p_mrna.add_argument("--grch38-fasta", default=None)
    p_mrna.add_argument("--allowlist", default=None)
    p_mrna.set_defaults(func=_cmd_design_mrna)

    p_ol = sub.add_parser("design-oligo", help="Design positionally modified siRNA/ASO/miRNA and run WP-04 Gate G4")
    p_ol.add_argument("--target", required=True)
    p_ol.add_argument("--indication", required=True)
    p_ol.add_argument("--modalities", default="sirna_galnac,aso_gapmer,aso_splice_switching,mirna_mimic")
    p_ol.add_argument("--max-per-modality", type=int, default=2)
    p_ol.add_argument("--no-negative-control", action="store_true")
    p_ol.add_argument("--out-dir", default=None)
    p_ol.add_argument("--grch38-fasta", default=None)
    p_ol.add_argument("--allowlist", default=None)
    p_ol.set_defaults(func=_cmd_design_oligo)

    p_ed = sub.add_parser("design-editing", help="Design somatic CRISPR/Base/Prime editing library (somatic_only=true)")
    p_ed.add_argument("--target", required=True)
    p_ed.add_argument("--indication", required=True)
    p_ed.add_argument("--max-guides", type=int, default=3)
    p_ed.add_argument("--with-positional-oligos", action="store_true")
    p_ed.add_argument("--no-negative-control", action="store_true")
    p_ed.add_argument("--unsafe-germline-test", action="store_true", help=argparse.SUPPRESS)
    p_ed.add_argument("--out-dir", default=None)
    p_ed.add_argument("--grch38-fasta", default=None)
    p_ed.add_argument("--allowlist", default=None)
    p_ed.set_defaults(func=_cmd_design_editing)

    p_ap = sub.add_parser("design-aptamer", help="Design structured stem-loop/G4/truncated aptamer library")
    p_ap.add_argument("--target", required=True)
    p_ap.add_argument("--indication", required=True)
    p_ap.add_argument("--with-cassette", action="store_true")
    p_ap.add_argument("--no-negative-control", action="store_true")
    p_ap.add_argument("--out-dir", default=None)
    p_ap.add_argument("--grch38-fasta", default=None)
    p_ap.add_argument("--allowlist", default=None)
    p_ap.set_defaults(func=_cmd_design_aptamer)

    p_cs = sub.add_parser("design-cassette", help="Design therapeutic somatic vector cassette descriptor")
    p_cs.add_argument("--target", required=True)
    p_cs.add_argument("--indication", required=True)
    p_cs.add_argument("--tissue", default="liver")
    p_cs.add_argument("--backbone", default="ssAAV8_liver")
    p_cs.add_argument("--unsafe-modify-replication", action="store_true", help=argparse.SUPPRESS)
    p_cs.add_argument("--unsafe-modify-tropism", action="store_true", help=argparse.SUPPRESS)
    p_cs.add_argument("--out-dir", default=None)
    p_cs.add_argument("--grch38-fasta", default=None)
    p_cs.add_argument("--allowlist", default=None)
    p_cs.set_defaults(func=_cmd_design_cassette)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
