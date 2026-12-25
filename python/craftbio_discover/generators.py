"""WP-03 Combinatorial library generators reusing GeneCraft, SeqCraft, BiomolCraft, and AdmetCraft.

Invariants:
- // SCOPE-GUARD: Every call enforces `(target, indication)` against WP-01 `human_target_allowlist.json`.
- Somatic editing and vector modalities strictly require `somatic_only=True`.
- Never fabricates predictions: every score comes directly from installed CraftBio CLIs, with
  explicit WP-02 calibration/AD status attached (`wp02_baseline_conditional_pass`,
  `wp02_baseline_fail_domain_shift`, or `uncalibrated_pending_wp02`).
"""

from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path
from typing import Any

from craftbio_bench.adapters import detect_cli_binary
from craftbio_discover.mining import mine_nucleic_loci, mine_peptides, repo_root
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex

PEPTIDE_SCAN_MODES: tuple[str, ...] = (
    "ala",
    "trp",
    "n_methyl",
    "d_amino",
    "truncation",
    "cyclization",
    "staple",
    "lipidation",
)

SOMATIC_ONLY_MODALITIES: frozenset[str] = frozenset(
    {
        "somatic_crispr_cas9",
        "somatic_base_editing",
        "somatic_prime_editing",
        "somatic_cas12_cas13",
        "somatic_adar",
        "plasmid_dna_vector",
        "viral_vector_aav",
    }
)

THREE_TO_ONE: dict[str, str] = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Aib": "A", "Sar": "G", "Orn": "K", "Dab": "K", "S5": "A", "R8": "A",
}


def default_reference_fasta() -> Path:
    return (
        repo_root()
        / "benchmarks"
        / "wp02"
        / "datasets"
        / "nucleic_offtarget_reference_panel.fasta"
    )


def _run_json_cli(
    cmd: list[str], *, env_extra: dict[str, str] | None = None, timeout_s: int = 30
) -> Any:
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    proc = subprocess.run(
        cmd,
        check=False,
        capture_output=True,
        text=True,
        timeout=timeout_s,
        env=env,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"CLI command failed (rc={proc.returncode}): {' '.join(cmd)} | stderr={proc.stderr.strip()}"
        )
    return json.loads(proc.stdout)


import json  # noqa: E402


def _parse_linear_residues_from_notation(notation: str) -> tuple[str, list[str], str]:
    """Extract (n_cap, residue_tokens, c_cap) from linear GeneCraft notation."""
    clean = notation.split("|")[0].strip()
    if clean.startswith("cyclo(") and clean.endswith(")"):
        inner = clean[len("cyclo(") : -1]
        tokens = _split_monomers(inner)
        return "", tokens, ""
    tokens = _split_monomers(clean)
    n_cap = ""
    c_cap = ""
    if tokens and tokens[0] in ("H", "Ac", "C10", "C12", "C14", "C16", "C18", "Palm", "6MeC8"):
        n_cap = tokens[0]
        tokens = tokens[1:]
    if tokens and tokens[-1] in ("OH", "NH2", "am"):
        c_cap = tokens[-1]
        tokens = tokens[:-1]
    return n_cap, tokens, c_cap


def _split_monomers(expr: str) -> list[str]:
    """Split dash-separated GeneCraft notation while preserving `D-Xaa` and `NMe-Xaa` tokens."""
    raw = [p for p in expr.strip().split("-") if p]
    out: list[str] = []
    i = 0
    while i < len(raw):
        tok = raw[i]
        if tok in ("D", "NMe") and i + 1 < len(raw):
            out.append(f"{tok}-{raw[i + 1]}")
            i += 2
        else:
            out.append(tok)
            i += 1
    return out


def _tokens_to_aa(tokens: list[str]) -> str:
    chars: list[str] = []
    for tok in tokens:
        base = tok.replace("D-", "").replace("NMe-", "")
        chars.append(THREE_TO_ONE.get(base, "A"))
    return "".join(chars) or "AAAAA"


def _join_linear(n_cap: str, tokens: list[str], c_cap: str) -> str:
    parts: list[str] = []
    if n_cap:
        parts.append(n_cap)
    parts.extend(tokens)
    if c_cap:
        parts.append(c_cap)
    return "-".join(parts)


def _modality_from_mode(mode: str, is_cyclic: bool) -> str:
    if mode == "lipidation":
        return "peptide_lipopeptide"
    if mode == "staple":
        return "peptide_stapled"
    if mode == "cyclization" or is_cyclic:
        return "peptide_cyclic"
    if mode == "n_methyl":
        return "peptide_n_methylated"
    if mode == "d_amino":
        return "peptide_d_amino"
    return "peptide_linear"


def generate_peptide_library(
    *,
    target: str,
    indication: str,
    seed_spec: str | None = None,
    seed_id: str | None = None,
    mechanism: str | None = None,
    modes: list[str] | tuple[str, ...] = PEPTIDE_SCAN_MODES,
    max_per_mode: int = 3,
    include_admet_domain_audit: bool = True,
    seed: int = 20261225,
    allowlist_path: Path | None = None,
    manifest_path: Path | None = None,
) -> dict[str, Any]:
    """Generate a combinatorial peptide library reusing `genecraft-cli` (+ SeqCraft/AdmetCraft audits)."""
    # // SCOPE-GUARD: Strict target + indication enforcement before any generation.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)

    unknown_modes = [m for m in modes if m not in PEPTIDE_SCAN_MODES]
    if unknown_modes:
        raise ValueError(
            f"unsupported peptide scan mode(s) {unknown_modes}; allowed: {list(PEPTIDE_SCAN_MODES)}"
        )

    gc_bin, gc_ver = detect_cli_binary("genecraft-cli")
    sc_bin, sc_ver = detect_cli_binary("seqcraft-cli")
    ad_bin, ad_ver = detect_cli_binary("admetcraft-cli")
    if gc_bin is None:
        raise RuntimeError("genecraft-cli not installed; required for peptide library generation")

    # Resolve seed spec from WP-03 peptide catalog if not explicitly supplied
    parent_seed_meta: dict[str, Any] | None = None
    if seed_spec is None:
        mined = mine_peptides(
            indication=indication,
            target=target,
            manifest_path=manifest_path,
            allowlist_path=allowlist_path,
            enrich_live=False,
        )
        if not mined["seeds"]:
            raise ValueError(
                f"no peptide seed found in catalog for ({target}, {indication}); pass --seed-spec explicitly"
            )
        parent_seed_meta = mined["seeds"][0]
        if seed_id:
            match = [s for s in mined["seeds"] if s["seed_id"] == seed_id]
            if not match:
                raise ValueError(f"seed_id '{seed_id}' not found for ({target}, {indication})")
            parent_seed_meta = match[0]
        seed_spec = str(parent_seed_meta["genecraft_spec"])
        mechanism = mechanism or str(parent_seed_meta["mechanism"])
    else:
        mechanism = mechanism or f"In silico peptide candidate targeting human {target} in {indication}"

    parent_build = _run_json_cli([str(gc_bin), "nrp", "build", seed_spec, "--json"])
    parent_dev = parent_build["developability"]
    parent_notation = str(parent_build.get("notation") or seed_spec)
    if parent_notation == "semaglutide_core":
        parent_notation = "H-His-Aib-Glu-Gly-Thr-Phe-Thr-Ser-Asp-Val-NH2"
    n_cap, base_tokens, c_cap = _parse_linear_residues_from_notation(parent_notation)
    parent_aa = _tokens_to_aa(base_tokens)

    # Collect raw (mode, mutation_label, spec_string) proposals
    proposals: list[tuple[str, str, str]] = [("parent", "parent_seed", seed_spec)]

    gc_scan_map = {
        "ala": "ala",
        "d_amino": "d-scan",
        "n_methyl": "nme",
        "staple": "staple",
    }

    for mode in modes:
        if mode in gc_scan_map:
            scan_out = _run_json_cli(
                [str(gc_bin), "nrp", "scan", seed_spec, "--mode", gc_scan_map[mode], "--json"]
            )
            variants = scan_out.get("variants") or []
            # Prioritize top proteolytic shielding / bRo5 variants deterministically
            ranked_v = sorted(
                variants,
                key=lambda v: (
                    int(v.get("active_protease_sites", 99)),
                    -float(v.get("bro5_oral_score", 0.0)),
                    str(v.get("notation", "")),
                ),
            )[:max_per_mode]
            for v in ranked_v:
                proposals.append(
                    (mode, str(v.get("mutation") or v.get("position_label") or mode), str(v["notation"]))
                )
        elif mode == "trp":
            count = 0
            for idx, tok in enumerate(base_tokens):
                if count >= max_per_mode:
                    break
                if tok in ("Trp", "D-Trp", "NMe-Trp", "Aib"):
                    continue
                mut_tokens = list(base_tokens)
                mut_tokens[idx] = "Trp"
                if parent_dev.get("is_cyclic"):
                    spec = f"cyclo({'-'.join(mut_tokens)})"
                else:
                    spec = _join_linear(n_cap or "Ac", mut_tokens, c_cap or "NH2")
                proposals.append(("trp", f"Pos {idx + 1}: {tok} -> Trp", spec))
                count += 1
        elif mode == "truncation":
            if len(base_tokens) >= 7:
                trunc_specs = [
                    ("C-term -1 truncation", _join_linear(n_cap or "Ac", base_tokens[:-1], c_cap or "NH2")),
                    ("C-term -2 truncation", _join_linear(n_cap or "Ac", base_tokens[:-2], c_cap or "NH2")),
                    ("N-term -1 truncation", _join_linear("Ac", base_tokens[1:], c_cap or "NH2")),
                ]
                for lbl, spec in trunc_specs[:max_per_mode]:
                    proposals.append(("truncation", lbl, spec))
        elif mode == "cyclization":
            cyc_tokens = base_tokens[: min(len(base_tokens), 8)]
            if len(cyc_tokens) >= 5:
                proposals.append(("cyclization", f"head-to-tail cyclo(1-{len(cyc_tokens)})", f"cyclo({'-'.join(cyc_tokens)})"))
                if len(cyc_tokens) >= 6:
                    # Also propose a D-aa turn-stabilized macrocycle
                    d_cyc = list(cyc_tokens)
                    if not d_cyc[1].startswith(("D-", "NMe-")) and d_cyc[1] not in ("Gly", "Aib"):
                        d_cyc[1] = f"D-{d_cyc[1]}"
                    proposals.append(
                        ("cyclization", f"D-turn cyclo(1-{len(d_cyc)})", f"cyclo({'-'.join(d_cyc)})")
                    )
        elif mode == "lipidation":
            lip_specs = [
                ("N-term C16 palmitoylation", _join_linear("C16", base_tokens, c_cap or "NH2")),
                ("N-term C12 lauroylation", _join_linear("C12", base_tokens, c_cap or "NH2")),
            ]
            for lbl, spec in lip_specs[:max_per_mode]:
                proposals.append(("lipidation", lbl, spec))

    # Build and score every unique candidate live with GeneCraft (+ SeqCraft + optional AdmetCraft AD audit)
    seen_smiles: set[str] = set()
    candidates: list[dict[str, Any]] = []
    craft_data = os.environ.get("CRAFT_DATA_DIR") or str(Path.home() / "Datos" / "CraftBio")

    for idx, (mode, mutation_label, spec) in enumerate(proposals, start=1):
        try:
            b_out = _run_json_cli([str(gc_bin), "nrp", "build", spec, "--json"])
        except Exception as exc:
            # Record failed build cleanly instead of silently dropping
            candidates.append(
                {
                    "candidate_local_id": f"PEP-{target}-{idx:03d}",
                    "indication": indication,
                    "human_target": target,
                    "transformation_mode": mode,
                    "mutation": mutation_label,
                    "genecraft_spec": spec,
                    "build_valid": False,
                    "build_error": str(exc),
                }
            )
            continue

        dev = b_out["developability"]
        smiles = str(dev.get("canonical_smiles") or spec)
        if smiles in seen_smiles:
            continue
        seen_smiles.add(smiles)

        _, tok_list, _ = _parse_linear_residues_from_notation(spec if spec != "semaglutide_core" else parent_notation)
        aa_seq = _tokens_to_aa(tok_list) if tok_list else parent_aa
        cid = f"PEP-{target}-{len(candidates) + 1:03d}"

        act_sites = int(dev.get("active_protease_sites", 0))
        sh_sites = int(dev.get("shielded_protease_sites", 0))
        tot_sites = act_sites + sh_sites
        shield_ratio = 1.0 if tot_sites == 0 else round(sh_sites / tot_sites, 4)

        sc_block: dict[str, Any] | None = None
        if sc_bin is not None:
            sc_out = _run_json_cli([str(sc_bin), "analyze", "--seq", aa_seq, "--id", cid, "--json"])
            sc_block = {
                "tool": "seqcraft-cli",
                "tool_version": sc_ver,
                "calibration_status": "wp02_baseline_fail_on_modified_peptides",
                "solubility_score_0_1": sc_out.get("solubility_score_0_1"),
                "gravy": sc_out.get("gravy"),
                "isoelectric_point_pi": sc_out.get("isoelectric_point_pi"),
            }

        admet_block: dict[str, Any] | None = None
        if include_admet_domain_audit and ad_bin is not None:
            try:
                ad_out = _run_json_cli(
                    [str(ad_bin), "eval", smiles, "--name", cid],
                    env_extra={"CRAFT_DATA_DIR": craft_data},
                )
                qsar = ad_out.get("qsar") or {}
                bio_ep = next(
                    (e for e in (qsar.get("endpoints") or []) if e.get("endpoint_id") == "bioavailability_ma"),
                    None,
                )
                admet_block = {
                    "tool": "admetcraft-cli",
                    "tool_version": ad_ver,
                    "calibration_status": "wp02_baseline_fail_domain_shift_small_mol_qsar",
                    "overall_ad": (qsar.get("overall_ad") or {}).get("status", "OutOfDomain"),
                    "bioavailability_conformal_call": bio_ep.get("conformal_call") if bio_ep else None,
                    "abstention_recommended": True,
                    "domain_shift_note": (
                        "WP-02 demonstrated small-molecule QSAR fails on peptides (AUC=0.375 on "
                        "bioavailability_ma; 50% CI90 coverage on half_life_obach). Do not use for ranking."
                    ),
                }
            except Exception as exc:
                admet_block = {
                    "tool": "admetcraft-cli",
                    "tool_version": ad_ver,
                    "calibration_status": "wp02_baseline_fail_domain_shift_small_mol_qsar",
                    "overall_ad": "OutOfDomain",
                    "abstention_recommended": True,
                    "error": str(exc),
                }

        modality = _modality_from_mode(mode, bool(dev.get("is_cyclic")))
        rec: dict[str, Any] = {
            "candidate_local_id": cid,
            "indication": indication,
            "human_target": target,
            "modality": modality,
            "transformation_mode": mode,
            "mutation": mutation_label,
            "mechanism": mechanism,
            "genecraft_spec": spec,
            "helm": dev.get("helm"),
            "aa_sequence_approx": aa_seq,
            "canonical_smiles": smiles,
            "build_valid": True,
            "genecraft": {
                "tool": "genecraft-cli",
                "tool_version": gc_ver,
                "calibration_status": "wp02_baseline_conditional_pass_no_native_ad",
                "average_mw": dev.get("average_mw"),
                "tpsa": dev.get("tpsa"),
                "charge_ph74": dev.get("charge_ph74"),
                "bro5_oral_score": dev.get("bro5_oral_score"),
                "bro5_verdict": dev.get("bro5_verdict"),
                "active_protease_sites": act_sites,
                "shielded_protease_sites": sh_sites,
                "protease_shield_ratio": shield_ratio,
                "is_cyclic": bool(dev.get("is_cyclic")),
                "liabilities": list(dev.get("liabilities") or []),
            },
            "seqcraft": sc_block,
            "admetcraft_domain_audit": admet_block,
            "parent_seed_id": parent_seed_meta["seed_id"] if parent_seed_meta else "custom_seed",
            "source_citation": parent_seed_meta["citation"] if parent_seed_meta else "User-supplied in-scope descriptor",
            "synthetic_pilot": True,
        }
        rec["record_sha256"] = canonical_sha256_hex(rec)
        candidates.append(rec)

    return {
        "schema_version": "craftbio-wp03-peptide-library/1.0",
        "indication": indication,
        "human_target": target,
        "seed": seed,
        "parent_seed_spec": seed_spec,
        "parent_seed_id": parent_seed_meta["seed_id"] if parent_seed_meta else "custom_seed",
        "modes_executed": list(modes),
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "tool_versions": {
            "genecraft-cli": gc_ver,
            "seqcraft-cli": sc_ver,
            "admetcraft-cli": ad_ver,
        },
        "n_candidates": len(candidates),
        "candidates": candidates,
    }


def _chemistry_descriptor_for_nucleic(modality: str, target: str) -> tuple[dict[str, Any], dict[str, Any], str]:
    """Return (modifications_chemistry, delivery, mechanism_template) for a nucleic acid modality."""
    if modality == "sirna_galnac":
        return (
            {
                "summary": "ESC-style 2'-OMe / 2'-F alternating pattern with terminal PS linkages and 3'-sense triantennary GalNAc",
                "backbone": "Phosphodiester with 2x terminal phosphorothioate (PS) overhangs",
                "conjugate": "Triantennary GalNAc (ASGPR hepatocyte targeting)",
                "termini_or_cap": "5'-VP (vinylphosphonate) on antisense guide; 3'-GalNAc on sense",
                "modifications": ["2'-OMe", "2'-F", "terminal_PS", "5'-vinylphosphonate", "triantennary_GalNAc"],
            },
            {
                "system": "galnac_conjugate",
                "route": "Subcutaneous (SC)",
                "target_tissue": "Human hepatocyte (ASGPR-mediated uptake)",
                "formulation_notes": "Aqueous PBS/saline buffer descriptor; descriptor only.",
            },
            f"RISC/Ago2-mediated hepatic mRNA cleavage of human {target}",
        )
    if modality == "sirna":
        return (
            {
                "summary": "2'-OMe / 2'-F nuclease-stabilized siRNA duplex with terminal PS linkages",
                "backbone": "Phosphodiester with terminal PS",
                "termini_or_cap": "5'-phosphate / 3'-dTdT or UU overhang",
                "modifications": ["2'-OMe", "2'-F", "terminal_PS"],
            },
            {
                "system": "lnp",
                "route": "Intravenous (IV)",
                "target_tissue": "Target human disease tissue (LNP descriptor)",
                "formulation_notes": "LNP formulation predictive modeling deferred to WP-06.",
            },
            f"RISC/Ago2-mediated mRNA knockdown of human {target}",
        )
    if modality == "aso_gapmer":
        return (
            {
                "summary": "5-10-5 2'-MOE / DNA phosphorothioate RNase H1 gapmer descriptor",
                "backbone": "Full phosphorothioate (PS) with 5-Me-C in CpG motifs",
                "termini_or_cap": "5-nt 2'-MOE wings flanking 10-nt 2'-deoxy gap",
                "modifications": ["2'-MOE_wings", "phosphorothioate", "5-methylcytosine"],
            },
            {
                "system": "other_therapeutic_delivery",
                "route": "Subcutaneous (SC) or IV",
                "target_tissue": "Human liver / disease tissue",
                "formulation_notes": "Unconjugated or GalNAc-conjugated ASO descriptor.",
            },
            f"RNase H1-mediated degradation of human {target} pre-mRNA/mRNA",
        )
    if modality == "aso_splice_switching":
        return (
            {
                "summary": "Uniform 2'-MOE phosphorothioate steric-blocking splice-switching ASO (RNase H-incompetent)",
                "backbone": "Full phosphorothioate (PS), uniform 2'-MOE",
                "modifications": ["uniform_2'-MOE", "phosphorothioate", "5-methylcytosine"],
            },
            {
                "system": "galnac_conjugate",
                "route": "Subcutaneous (SC)",
                "target_tissue": "Human hepatocyte",
                "formulation_notes": "Steric splice modulation descriptor mimicking protective LoF isoform.",
            },
            f"Steric splice-site modulation of human {target} pre-mRNA",
        )
    if modality in ("mirna_mimic", "antagomir"):
        return (
            {
                "summary": f"2'-OMe/PS stabilized {modality} duplex/oligo descriptor",
                "backbone": "Phosphorothioate + 2'-OMe sugar stabilization",
                "modifications": ["2'-OMe", "phosphorothioate"],
            },
            {
                "system": "lnp",
                "route": "IV or SC",
                "target_tissue": "Human target tissue",
                "formulation_notes": "Requires WP-06 tissue-tropic delivery specification.",
            },
            f"Post-transcriptional miRNA-pathway modulation of human {target} 3'-UTR",
        )
    if modality in ("mrna_linear", "circrna", "sarna"):
        cap = "CleanCap AG (Cap1) + 100-nt segmented poly(A)" if modality != "circrna" else "Permuted intron-exon (PIE) circular backbone + IRES"
        mods = ["N1-methylpseudouridine (m1Psi)", "Cap1", "segmented_polyA"] if modality == "mrna_linear" else ["circRNA_PIE_IRES" if modality == "circrna" else "saRNA_subgenomic_replicon_descriptor"]
        return (
            {
                "summary": f"{modality} therapeutic expression construct descriptor with Kozak/UTR optimization",
                "backbone": "IVT single-stranded RNA construct",
                "termini_or_cap": cap,
                "modifications": mods,
            },
            {
                "system": "lnp",
                "route": "Intravenous (IV) or Intramuscular (IM)",
                "target_tissue": "Human liver / disease tissue",
                "formulation_notes": "LNP encapsulation and dsRNA purification QC deferred to WP-06/WP-08.",
            },
            f"Therapeutic protein expression/restoration of human {target} via {modality}",
        )
    if modality in ("somatic_crispr_cas9", "somatic_cas12_cas13", "somatic_base_editing", "somatic_prime_editing"):
        return (
            {
                "summary": f"End-modified synthetic guide/pegRNA descriptor (2'-OMe/PS terminal 3 nt) for {modality} (somatic_only)",
                "backbone": "Synthetic single-guide / pegRNA with 5'/3' 2'-OMe + PS end protection",
                "modifications": ["2'-OMe_terminal_3nt", "PS_terminal_3nt", "somatic_only_guard"],
            },
            {
                "system": "lnp",
                "route": "Intravenous (IV) hepatic/somatic LNP",
                "target_tissue": "Human somatic tissue (non-germline strictly enforced)",
                "formulation_notes": "Co-formulated editor mRNA + sgRNA/pegRNA descriptor (WP-05/WP-06).",
            },
            f"Strictly somatic {modality} targeting human {target} locus",
        )
    if modality == "aptamer":
        return (
            {
                "summary": "2'-F pyrimidine / 2'-OMe purine nuclease-resistant SELEX RNA aptamer descriptor with 3'-idT cap",
                "backbone": "Modified RNA SELEX scaffold",
                "termini_or_cap": "3'-inverted dT (idT) exonuclease cap + optional 40 kDa PEG",
                "modifications": ["2'-F_pyr", "2'-OMe_pur", "3'-inverted_dT"],
            },
            {
                "system": "other_therapeutic_delivery",
                "route": "Intravenous (IV) or Subcutaneous (SC)",
                "target_tissue": "Extracellular / tumor microenvironment",
                "formulation_notes": "Structured RNA aptamer descriptor; 3D folding/SELEX validation pending WP-05/WP-12.",
            },
            f"High-affinity structured RNA aptamer antagonism of human {target}",
        )
    # plasmid_dna_vector / cassette
    return (
        {
            "summary": "CpG-depleted somatic expression cassette descriptor (promoter + Kozak + CDS/shRNA + bGH polyA)",
            "backbone": "Double-stranded circular DNA cassette descriptor (somatic_only)",
            "modifications": ["CpG_depleted_backbone", "somatic_only_guard"],
        },
        {
            "system": "lnp",
            "route": "Somatic targeted delivery",
            "target_tissue": "Human somatic target tissue",
            "formulation_notes": "Descriptor only; vector safety/CMC deferred to WP-06/WP-08.",
        },
        f"Somatic cassette-mediated expression/modulation of human {target}",
    )


def generate_nucleic_library(
    *,
    target: str,
    indication: str,
    modalities: list[str] | tuple[str, ...] = ("sirna_galnac", "aso_gapmer"),
    max_per_modality: int = 4,
    seed: int = 20261225,
    reference_fasta: Path | None = None,
    allowlist_path: Path | None = None,
    manifest_path: Path | None = None,
) -> dict[str, Any]:
    """Generate a nucleic acid candidate library over GRCh38 loci reusing BiomolCraft & SeqCraft."""
    # // SCOPE-GUARD: Strict target + indication enforcement before any generation.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)

    bm_bin, bm_ver = detect_cli_binary("biomolcraft-cli")
    sc_bin, sc_ver = detect_cli_binary("seqcraft-cli")
    if bm_bin is None or sc_bin is None:
        raise RuntimeError("biomolcraft-cli and seqcraft-cli are required for nucleic acid generation")

    ref_fa = reference_fasta or default_reference_fasta()
    mined = mine_nucleic_loci(
        indication=indication,
        target=target,
        manifest_path=manifest_path,
        allowlist_path=allowlist_path,
        enrich_live=True,
    )
    if not mined["loci"]:
        raise ValueError(
            f"no GRCh38 locus found in catalog for ({target}, {indication})"
        )

    organ = "liver" if indication == "MASLD" else "systemic"
    candidates: list[dict[str, Any]] = []
    seen_seqs: set[tuple[str, str]] = set()

    def _audit_offtarget(query_dna: str, pam_filter: str = "none") -> dict[str, Any]:
        out = _run_json_cli(
            [
                str(sc_bin),
                "offtarget",
                "--query",
                query_dna,
                "--fasta",
                str(ref_fa),
                "--max-mismatches",
                "2",
                "--pam-filter",
                pam_filter,
                "--json",
            ]
        )
        prefix = f"{target}_"
        non_target_hits = [
            h for h in (out.get("hits") or []) if not str(h.get("record_id", "")).startswith(prefix)
        ]
        return {
            "tool": "seqcraft-cli",
            "tool_version": sc_ver,
            "reference_panel": ref_fa.name,
            "records_scanned": out.get("records_scanned", 0),
            "non_target_hits_le_2mm": len(non_target_hits),
            "non_target_hit_ids": [h.get("record_id") for h in non_target_hits[:5]],
            "domain_warning": "Local 10-gene human reference panel only (0 hits != GRCh38 genome-wide clearance).",
        }

    for modality in modalities:
        somatic_only = modality in SOMATIC_ONLY_MODALITIES
        chem_desc, deliv_desc, mech_desc = _chemistry_descriptor_for_nucleic(modality, target)
        mod_count = 0

        for locus in mined["loci"]:
            if mod_count >= max_per_modality:
                break
            mrna = str(locus["mrna_window_5to3"])
            dna = str(locus["dna_template_5to3"])
            locus_coords = {
                "assembly": locus["assembly"],
                "chromosome": locus["chromosome"],
                "start_1based": locus["start_1based"],
                "end_1based": locus["end_1based"],
                "strand": locus["strand"],
                "transcript_id": locus["transcript_id"],
                "exon_number": locus["exon_number"],
                "region_type": locus["region_type"],
                "isoforms_covered": locus["isoforms_covered"],
                "pan_isoform": locus["pan_isoform"],
                "known_snps": locus["known_snps"],
                "splice_site_distance_nt": locus["splice_site_distance_nt"],
                "mirna_sites": locus["mirna_sites"],
            }

            if modality in ("sirna_galnac", "sirna", "aso_gapmer", "aso_splice_switching"):
                bm_mod = "sirna" if modality.startswith("sirna") else "aso"
                oligo_out = _run_json_cli(
                    [
                        str(bm_bin),
                        "design-oligo",
                        "--seq",
                        mrna,
                        "--modality",
                        bm_mod,
                        "--name",
                        target,
                        "--organ",
                        organ,
                        "--top",
                        str(max_per_modality),
                        "--json",
                    ]
                )
                for cand in oligo_out.get("candidates") or []:
                    if mod_count >= max_per_modality:
                        break
                    guide_rna = str(cand.get("antisense_guide_5to3") or cand.get("guide_seq") or "").upper()
                    if not guide_rna:
                        pos = int(cand.get("mrna_start_1based", 1)) - 1
                        guide_rna = mrna[pos : pos + 21] or mrna[:21]
                    key = (modality, guide_rna)
                    if key in seen_seqs:
                        continue
                    seen_seqs.add(key)

                    # Sense target site DNA directly from BiomolCraft candidate or locus coordinates
                    target_site_rna = str(cand.get("target_site_5to3") or "").upper()
                    if target_site_rna:
                        site_dna = target_site_rna.replace("U", "T")
                    else:
                        t_start = max(0, int(cand.get("mrna_start_1based", 1)) - 1)
                        site_dna = dna[t_start : t_start + 20]
                    if len(site_dna) < 18:
                        site_dna = dna[:20]

                    fold = _run_json_cli([str(bm_bin), "rna-fold", "--seq", guide_rna, "--json"])
                    sc_oligo = _run_json_cli(
                        [
                            str(sc_bin),
                            "oligo",
                            "--modality",
                            bm_mod,
                            "--sequence",
                            site_dna,
                            "--target",
                            target,
                            "--json",
                        ]
                    )
                    ot = _audit_offtarget(site_dna, pam_filter="none")
                    cid = f"NUC-{target}-{len(candidates) + 1:03d}"
                    chem_inst = dict(chem_desc)
                    if cand.get("chemical_modification_pattern"):
                        chem_inst["modifications"] = list(chem_desc["modifications"]) + [
                            f"pattern:{cand['chemical_modification_pattern']}"
                        ]
                    rec = {
                        "candidate_local_id": cid,
                        "indication": indication,
                        "human_target": target,
                        "modality": modality,
                        "sequence_or_structure": guide_rna,
                        "sequence_representation": "rna_5_to_3",
                        "target_site_dna_5to3": site_dna,
                        "modifications_chemistry": chem_inst,
                        "delivery": deliv_desc,
                        "mechanism": mech_desc,
                        "somatic_only": somatic_only,
                        "locus_id": locus["locus_id"],
                        "grch38_locus": locus_coords,
                        "biomolcraft_design_oligo": {
                            "tool": "biomolcraft-cli",
                            "tool_version": bm_ver,
                            "calibration_status": "wp02_baseline_conditional_pass_no_native_ad",
                            "design_score": float(cand.get("design_score", 0.0)),
                            "mrna_start_1based": cand.get("mrna_start_1based"),
                            "mrna_end_1based": cand.get("mrna_end_1based"),
                            "seed_2to8": cand.get("seed_2to8"),
                            "target_local_unpaired_pct": cand.get("target_local_unpaired_pct"),
                            "five_prime_asymmetry_ok": cand.get("five_prime_asymmetry_ok"),
                            "guide_self_mfe_kcal_mol": cand.get("guide_self_mfe_kcal_mol"),
                            "tlr7_8_flag": bool(cand.get("tlr7_8_flag")),
                            "g4_flag": bool(cand.get("g4_flag")),
                            "chemical_modification_pattern": cand.get("chemical_modification_pattern"),
                            "rationale": list(cand.get("rationale") or []),
                        },
                        "biomolcraft_rna_fold": {
                            "tool": "biomolcraft-cli",
                            "tool_version": bm_ver,
                            "mfe_kcal_mol": fold["fold"]["mfe_kcal_mol"],
                            "gc_percent": fold["fold"]["gc_percent"],
                            "uridine_percent": fold["fold"]["uridine_percent"],
                            "tlr7_8_motifs_count": fold["tlr7_8_motifs_count"],
                            "g_quadruplex_count": len(fold.get("g_quadruplex_motifs") or []),
                        },
                        "seqcraft_oligo_descriptor": {
                            "tool": "seqcraft-cli",
                            "tool_version": sc_ver,
                            "calibration_status": "uncalibrated_pending_wp02",
                            "scores": sc_oligo.get("scores"),
                        },
                        "seqcraft_offtarget": ot,
                        "source_citation": locus["citation"],
                        "synthetic_pilot": bool(locus.get("synthetic_pilot", True)),
                    }
                    rec["record_sha256"] = canonical_sha256_hex(rec)
                    candidates.append(rec)
                    mod_count += 1

            elif modality in ("mirna_mimic", "antagomir"):
                sc_mod = "mirna_mimic" if modality == "mirna_mimic" else "mirna_antagomir"
                for offset in (0, 12, 24):
                    if mod_count >= max_per_modality or offset + 21 > len(dna):
                        break
                    site_dna = dna[offset : offset + 21]
                    rna_seq = site_dna.replace("T", "U")
                    key = (modality, rna_seq)
                    if key in seen_seqs:
                        continue
                    seen_seqs.add(key)
                    sc_oligo = _run_json_cli(
                        [str(sc_bin), "oligo", "--modality", sc_mod, "--sequence", site_dna, "--target", target, "--json"]
                    )
                    fold = _run_json_cli([str(bm_bin), "rna-fold", "--seq", rna_seq, "--json"])
                    ot = _audit_offtarget(site_dna[:20], pam_filter="none")
                    cid = f"NUC-{target}-{len(candidates) + 1:03d}"
                    rec = {
                        "candidate_local_id": cid,
                        "indication": indication,
                        "human_target": target,
                        "modality": modality,
                        "sequence_or_structure": rna_seq,
                        "sequence_representation": "rna_5_to_3",
                        "target_site_dna_5to3": site_dna,
                        "modifications_chemistry": chem_desc,
                        "delivery": deliv_desc,
                        "mechanism": mech_desc,
                        "somatic_only": somatic_only,
                        "locus_id": locus["locus_id"],
                        "grch38_locus": locus_coords,
                        "biomolcraft_rna_fold": {
                            "tool": "biomolcraft-cli",
                            "tool_version": bm_ver,
                            "mfe_kcal_mol": fold["fold"]["mfe_kcal_mol"],
                            "gc_percent": fold["fold"]["gc_percent"],
                            "uridine_percent": fold["fold"]["uridine_percent"],
                            "tlr7_8_motifs_count": fold["tlr7_8_motifs_count"],
                            "g_quadruplex_count": len(fold.get("g_quadruplex_motifs") or []),
                        },
                        "seqcraft_oligo_descriptor": {
                            "tool": "seqcraft-cli",
                            "tool_version": sc_ver,
                            "calibration_status": "uncalibrated_pending_wp02",
                            "scores": sc_oligo.get("scores"),
                        },
                        "seqcraft_offtarget": ot,
                        "source_citation": locus["citation"],
                        "synthetic_pilot": True,
                    }
                    rec["record_sha256"] = canonical_sha256_hex(rec)
                    candidates.append(rec)
                    mod_count += 1

            elif modality in ("somatic_crispr_cas9", "somatic_cas12_cas13", "somatic_base_editing", "somatic_prime_editing"):
                nuclease = "cas12a" if modality == "somatic_cas12_cas13" else "spcas9"
                guides_out = _run_json_cli(
                    [
                        str(sc_bin),
                        "guides",
                        "--template",
                        dna,
                        "--nuclease",
                        nuclease,
                        "--max",
                        str(max_per_modality),
                        "--json",
                    ]
                )
                for g in (guides_out if isinstance(guides_out, list) else []):
                    if mod_count >= max_per_modality:
                        break
                    spacer = str(g.get("spacer") or g.get("sequence") or "").upper()
                    if not spacer:
                        continue
                    key = (modality, spacer)
                    if key in seen_seqs:
                        continue
                    seen_seqs.add(key)

                    pegrna_block: dict[str, Any] | None = None
                    if modality == "somatic_prime_editing":
                        pbs = spacer[:13] if len(spacer) >= 13 else spacer.ljust(13, "A")
                        rtt = dna[:14] if len(dna) >= 14 else spacer[:14]
                        pegrna_out = _run_json_cli(
                            [
                                str(sc_bin),
                                "pegrna",
                                "--spacer",
                                spacer,
                                "--pbs",
                                pbs,
                                "--rt-template",
                                rtt,
                                "--nuclease",
                                nuclease,
                                "--name",
                                f"{target}_pe_{mod_count + 1}",
                                "--json",
                            ]
                        )
                        pegrna_block = {
                            "tool": "seqcraft-cli",
                            "tool_version": sc_ver,
                            "calibration_status": "uncalibrated_pending_wp02",
                            "pbs": pegrna_out["pbs"],
                            "rt_template": pegrna_out["rt_template"],
                            "total_nt": pegrna_out["total_nt"],
                        }

                    ot = _audit_offtarget(spacer, pam_filter=nuclease)
                    cid = f"NUC-{target}-{len(candidates) + 1:03d}"
                    seq_out = (
                        f"{spacer}{pegrna_block['pbs']}{pegrna_block['rt_template']}"
                        if pegrna_block is not None
                        else spacer
                    )
                    rec = {
                        "candidate_local_id": cid,
                        "indication": indication,
                        "human_target": target,
                        "modality": modality,
                        "sequence_or_structure": seq_out,
                        "sequence_representation": "dna_5_to_3",
                        "target_site_dna_5to3": spacer,
                        "modifications_chemistry": chem_desc,
                        "delivery": deliv_desc,
                        "mechanism": mech_desc,
                        "somatic_only": True,  # // SCOPE-GUARD: Strictly somatic only
                        "locus_id": locus["locus_id"],
                        "grch38_locus": locus_coords,
                        "seqcraft_guide": {
                            "tool": "seqcraft-cli",
                            "tool_version": sc_ver,
                            "calibration_status": "wp02_baseline_conditional_pass_pam_qc_only",
                            "nuclease": nuclease,
                            "pam": g.get("pam"),
                            "strand": g.get("strand"),
                            "design_score": float(g.get("design_score", 0.0)),
                            "gc_pct": g.get("gc_pct"),
                            "poly_t_run": g.get("poly_t_run"),
                        },
                        "seqcraft_pegrna": pegrna_block,
                        "seqcraft_offtarget": ot,
                        "source_citation": locus["citation"],
                        "synthetic_pilot": bool(locus.get("synthetic_pilot", True)),
                    }
                    rec["record_sha256"] = canonical_sha256_hex(rec)
                    candidates.append(rec)
                    mod_count += 1

            elif modality in ("mrna_linear", "circrna", "sarna"):
                # Generate leader/construct variants audited live with BiomolCraft rna-fold
                variants_rna = [
                    ("native_locus_leader", mrna),
                    ("kozak_optimized_leader", f"ACAUUUGCUUCUGACACAACUGUGUUCACUAGCAACCUCAAACAGACACCAUG{mrna[15:54]}"),
                    ("u_depleted_leader", re.sub(r"UGUGU", "CGAGC", f"GCCACCAUG{mrna[:54]}")),
                ]
                for v_label, rna_seq in variants_rna:
                    if mod_count >= max_per_modality:
                        break
                    key = (modality, rna_seq)
                    if key in seen_seqs:
                        continue
                    seen_seqs.add(key)
                    fold = _run_json_cli([str(bm_bin), "rna-fold", "--seq", rna_seq, "--json"])
                    cid = f"NUC-{target}-{len(candidates) + 1:03d}"
                    rec = {
                        "candidate_local_id": cid,
                        "indication": indication,
                        "human_target": target,
                        "modality": modality,
                        "variant_label": v_label,
                        "sequence_or_structure": rna_seq,
                        "sequence_representation": "rna_5_to_3",
                        "modifications_chemistry": chem_desc,
                        "delivery": deliv_desc,
                        "mechanism": mech_desc,
                        "somatic_only": False,
                        "locus_id": locus["locus_id"],
                        "grch38_locus": locus_coords,
                        "biomolcraft_rna_fold": {
                            "tool": "biomolcraft-cli",
                            "tool_version": bm_ver,
                            "calibration_status": "wp02_baseline_conditional_pass_len_le_320nt",
                            "has_kozak_aug": bool(fold["has_kozak_aug"]),
                            "first_30nt_mfe_kcal_mol": fold["first_30nt_mfe_kcal_mol"],
                            "mfe_kcal_mol": fold["fold"]["mfe_kcal_mol"],
                            "gc_percent": fold["fold"]["gc_percent"],
                            "uridine_percent": fold["fold"]["uridine_percent"],
                            "tlr7_8_motifs_count": fold["tlr7_8_motifs_count"],
                            "g_quadruplex_count": len(fold.get("g_quadruplex_motifs") or []),
                            "au_rich_elements_count": fold["au_rich_elements_count"],
                        },
                        "source_citation": locus["citation"],
                        "synthetic_pilot": True,
                    }
                    rec["record_sha256"] = canonical_sha256_hex(rec)
                    candidates.append(rec)
                    mod_count += 1

            elif modality == "aptamer":
                # Structured stem-loop RNA aptamer descriptors audited live via BiomolCraft rna-fold
                core_a = mrna[:16]
                core_b = mrna[16:32]
                aptamers = [
                    ("stem_loop_selex_a", f"GGGAGACAAG{core_a}CUUGUCUCCC"),
                    ("stem_loop_selex_b", f"GGCAUCGAAG{core_b}CUUCGAUGCC"),
                ]
                for v_label, apt_seq in aptamers:
                    if mod_count >= max_per_modality:
                        break
                    key = (modality, apt_seq)
                    if key in seen_seqs:
                        continue
                    seen_seqs.add(key)
                    fold = _run_json_cli([str(bm_bin), "rna-fold", "--seq", apt_seq, "--json"])
                    cid = f"NUC-{target}-{len(candidates) + 1:03d}"
                    rec = {
                        "candidate_local_id": cid,
                        "indication": indication,
                        "human_target": target,
                        "modality": "aptamer",
                        "variant_label": v_label,
                        "sequence_or_structure": apt_seq,
                        "sequence_representation": "rna_5_to_3",
                        "modifications_chemistry": chem_desc,
                        "delivery": deliv_desc,
                        "mechanism": mech_desc,
                        "somatic_only": False,
                        "locus_id": locus["locus_id"],
                        "grch38_locus": locus_coords,
                        "biomolcraft_rna_fold": {
                            "tool": "biomolcraft-cli",
                            "tool_version": bm_ver,
                            "calibration_status": "uncalibrated_pending_wp02",
                            "mfe_kcal_mol": fold["fold"]["mfe_kcal_mol"],
                            "gc_percent": fold["fold"]["gc_percent"],
                            "uridine_percent": fold["fold"]["uridine_percent"],
                            "tlr7_8_motifs_count": fold["tlr7_8_motifs_count"],
                            "g_quadruplex_count": len(fold.get("g_quadruplex_motifs") or []),
                        },
                        "source_citation": locus["citation"],
                        "synthetic_pilot": True,
                    }
                    rec["record_sha256"] = canonical_sha256_hex(rec)
                    candidates.append(rec)
                    mod_count += 1

            elif modality == "plasmid_dna_vector":
                cassette_dna = f"GCCACCATG{dna[:45]}TGATAA"
                key = (modality, cassette_dna)
                if key not in seen_seqs and mod_count < max_per_modality:
                    seen_seqs.add(key)
                    cid = f"NUC-{target}-{len(candidates) + 1:03d}"
                    rec = {
                        "candidate_local_id": cid,
                        "indication": indication,
                        "human_target": target,
                        "modality": "plasmid_dna_vector",
                        "sequence_or_structure": cassette_dna,
                        "sequence_representation": "dna_5_to_3",
                        "modifications_chemistry": chem_desc,
                        "delivery": deliv_desc,
                        "mechanism": mech_desc,
                        "somatic_only": True,  # // SCOPE-GUARD: Strictly somatic only
                        "locus_id": locus["locus_id"],
                        "grch38_locus": locus_coords,
                        "source_citation": locus["citation"],
                        "synthetic_pilot": True,
                    }
                    rec["record_sha256"] = canonical_sha256_hex(rec)
                    candidates.append(rec)
                    mod_count += 1
            else:
                raise ValueError(f"unsupported nucleic acid modality '{modality}'")

    return {
        "schema_version": "craftbio-wp03-nucleic-library/1.0",
        "indication": indication,
        "human_target": target,
        "seed": seed,
        "modalities_requested": list(modalities),
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "tool_versions": {
            "biomolcraft-cli": bm_ver,
            "seqcraft-cli": sc_ver,
        },
        "n_candidates": len(candidates),
        "candidates": candidates,
    }
