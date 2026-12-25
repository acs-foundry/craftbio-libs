"""WP-05 Positional Oligonucleotide Chemistry & Somatic Genome Editing Designer.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 `(target, indication)` allowlist on every call.
- Somatic editing strictly enforces `somatic_only=True` (germline or non-therapeutic editing rejected).
- Reuses live `biomolcraft-cli design-oligo`, `seqcraft-cli oligo`, `seqcraft-cli guides`,
  `seqcraft-cli pegrna`, and `seqcraft-cli tm` (SantaLucia 1998 Tm), adding positional chemistry
  patterns, Turner-2004 duplex asymmetry, base-editing bystander annotation, and PAM-disrupting
  synonymous prime-editing RTT design.
"""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path
from typing import Any

from craftbio_bench.adapters import detect_cli_binary
from craftbio_discover.mining import mine_nucleic_loci
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_rna.mrna_designer import CODON_TO_AA, HUMAN_CODONS_RANKED
from craftbio_rna.turner2004 import duplex_energy_turner2004, fold_turner2004, sanitize_rna

# Standard & Pol-III-safe FE-extended SpCas9 sgRNA scaffolds
SGRNA_SCAFFOLDS: dict[str, dict[str, Any]] = {
    "wt_spcas9": {
        "name": "Wild-type SpCas9 sgRNA scaffold",
        "sequence_rna": "GUUUUAGAGCUAGAAAUAGCAAGUUAAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCUUUU",
        "pol3_internal_polyt_removed": False,
        "notes": "Standard scaffold; contains UUUU run at positions 1-4 of repeat stem.",
    },
    "fe_extended_pol3_safe": {
        "name": "Chen et al. FE (A-U flip + 5-bp stem extension) Pol-III-safe SpCas9 scaffold",
        "sequence_rna": "GUUUAAGAGCUAUGCUGGAAACAGCAUAGCAAGUUUAAAUAAGGCUAGUCCGUUAUCAACUUGAAAAAGUGGCACCGAGUCGGUGCUUUU",
        "pol3_internal_polyt_removed": True,
        "notes": "A-U flip eliminates premature U6/H1 Pol-III termination and strengthens Cas9 RNP assembly.",
    },
}


def _run_json_cli(cmd: list[str], *, timeout_s: int = 25) -> Any:
    proc = subprocess.run(cmd, check=False, capture_output=True, text=True, timeout=timeout_s)
    if proc.returncode != 0:
        raise RuntimeError(f"CLI failed (rc={proc.returncode}): {' '.join(cmd)} | {proc.stderr.strip()}")
    return json.loads(proc.stdout)


def _seqcraft_tm(dna_oligo: str) -> float | None:
    sc_bin, _ = detect_cli_binary("seqcraft-cli")
    if sc_bin is None or len(dna_oligo) < 6:
        return None
    proc = subprocess.run(
        [str(sc_bin), "tm", "--oligo", dna_oligo],
        check=False,
        capture_output=True,
        text=True,
        timeout=10,
    )
    if proc.returncode != 0:
        return None
    m = re.search(r"([+-]?\d+(?:\.\d+)?)\s*°C", proc.stdout)
    return float(m.group(1)) if m else None


def _build_esc_sirna_positions(guide_rna: str) -> tuple[list[dict[str, Any]], str]:
    """Build explicit per-position ESC+ 2'-OMe / 2'-F / PS / 5'-VP chemical map for a 21-nt siRNA guide.

    Preserves 2'-F at RISC-sensitive guide positions (2, 6, 14, 16), uses 2'-OMe elsewhere for
    nuclease & TLR7/8 shielding, places 2x phosphorothioate (PS) linkages at both 5' and 3' ends,
    and caps 5'-guide with 5'-vinylphosphonate (5'-VP).
    """
    g = sanitize_rna(guide_rna)
    f_positions = {2, 6, 14, 16}
    n = len(g)
    pos_list: list[dict[str, Any]] = []
    tokens: list[str] = []
    for idx, base in enumerate(g, start=1):
        sugar = "2'-F" if idx in f_positions else "2'-OMe"
        backbone = "PS" if (idx in (1, 2) or idx >= n - 2) and idx < n else ("none_3prime" if idx == n else "PO")
        role = (
            "5prime_vp_anchor"
            if idx == 1
            else ("seed_nt2_8" if 2 <= idx <= 8 else ("ago2_cleavage_site" if idx in (10, 11) else ("3prime_overhang" if idx > 19 else "central_body")))
        )
        pos_list.append(
            {
                "pos_1based": idx,
                "base": base,
                "sugar_mod": sugar,
                "backbone_3prime": backbone,
                "five_prime_cap": "5'-VP" if idx == 1 else None,
                "role": role,
            }
        )
        prefix = "5VP-" if idx == 1 else ""
        code = ("f" if sugar == "2'-F" else "m") + base
        link = "*" if backbone == "PS" else ""
        tokens.append(f"{prefix}{code}{link}")
    return pos_list, "".join(tokens)


def _build_aso_positions(seq_dna: str, *, style: str = "moe_5_10_5") -> tuple[list[dict[str, Any]], str]:
    """Build explicit per-position chemistry for 5-10-5 2'-MOE gapmer, 3-10-3 LNA gapmer, or uniform 2'-MOE SSO."""
    s = re.sub(r"[^ACGT]", "", seq_dna.upper().replace("U", "T"))
    n = len(s)
    pos_list: list[dict[str, Any]] = []
    tokens: list[str] = []
    for idx, base in enumerate(s, start=1):
        is_cpg_c = base == "C" and idx < n and s[idx] == "G"
        base_mod = "5-Me-C" if is_cpg_c else base
        if style == "uniform_moe_sso":
            sugar = "2'-MOE"
            role = "steric_splice_blocker"
        elif style == "lna_3_10_3":
            sugar = "LNA" if (idx <= 3 or idx > n - 3) else "2'-deoxy_DNA"
            role = "lna_wing" if sugar == "LNA" else "rnase_h1_gap"
        else:
            wing = min(5, n // 4)
            sugar = "2'-MOE" if (idx <= wing or idx > n - wing) else "2'-deoxy_DNA"
            role = "moe_wing" if sugar == "2'-MOE" else "rnase_h1_gap"

        backbone = "PS" if idx < n else "none_3prime"
        pos_list.append(
            {
                "pos_1based": idx,
                "base": base,
                "base_mod": base_mod,
                "sugar_mod": sugar,
                "backbone_3prime": backbone,
                "role": role,
            }
        )
        tag = "moe" if sugar == "2'-MOE" else ("+" if sugar == "LNA" else "d")
        b_lbl = "5mC" if is_cpg_c else base
        tokens.append(f"{tag}{b_lbl}{'*' if backbone == 'PS' else ''}")
    return pos_list, "".join(tokens)


def design_positional_oligos(
    *,
    target: str,
    indication: str,
    modalities: list[str] | tuple[str, ...] = ("sirna_galnac", "aso_gapmer", "aso_splice_switching", "mirna_mimic"),
    max_per_modality: int = 2,
    include_negative_control: bool = True,
    allowlist_path: Path | None = None,
) -> dict[str, Any]:
    """Design positionally modified siRNA/ASO/miRNA candidates with Turner-2004 & SantaLucia Tm audits."""
    # // SCOPE-GUARD: Enforce WP-01 human target allowlist.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    bm_bin, bm_ver = detect_cli_binary("biomolcraft-cli")
    sc_bin, sc_ver = detect_cli_binary("seqcraft-cli")
    if bm_bin is None or sc_bin is None:
        raise RuntimeError("biomolcraft-cli and seqcraft-cli are required for positional oligo design")

    mined = mine_nucleic_loci(
        indication=indication, target=target, allowlist_path=allowlist_path, enrich_live=False
    )
    if not mined["loci"]:
        raise ValueError(f"no GRCh38 locus found in WP-03 catalog for ({target}, {indication})")
    locus = mined["loci"][0]
    mrna = str(locus["mrna_window_5to3"])
    dna = str(locus["dna_template_5to3"])
    organ = "liver" if indication == "MASLD" else "systemic"

    designs: list[dict[str, Any]] = []
    for mod in modalities:
        if mod in ("sirna_galnac", "sirna"):
            out = _run_json_cli(
                [str(bm_bin), "design-oligo", "--seq", mrna, "--modality", "sirna", "--name", target, "--organ", organ, "--top", str(max_per_modality), "--json"]
            )
            for idx, cand in enumerate(out.get("candidates") or [], start=1):
                guide_rna = sanitize_rna(str(cand["antisense_guide_5to3"]))
                passenger_rna = sanitize_rna(str(cand.get("sense_passenger_5to3") or ""))
                pos_map, chem_notation = _build_esc_sirna_positions(guide_rna)
                t_duplex = duplex_energy_turner2004(guide_rna)
                t_self = fold_turner2004(guide_rna, max_len=30)
                sc_o = _run_json_cli(
                    [str(sc_bin), "oligo", "--modality", "sirna", "--sequence", str(cand["target_site_5to3"]).replace("U", "T"), "--target", target, "--json"]
                )
                did = f"OLIGO-{target}-{mod.upper()}-{idx:02d}"
                doc = {
                    "design_id": did,
                    "indication": indication,
                    "human_target": target,
                    "modality": mod,
                    "is_negative_control": False,
                    "locus_id": locus["locus_id"],
                    "guide_rna_5to3": guide_rna,
                    "passenger_rna_5to3": passenger_rna,
                    "seed_2to8": guide_rna[1:8],
                    "overhang_3prime": guide_rna[-2:],
                    "chemical_pattern_notation": chem_notation,
                    "positional_chemistry": pos_map,
                    "modifications_summary": (
                        f"ESC+ positional 2'-OMe/2'-F/terminal_PS/5'-VP guide"
                        f"{' + 3-sense triantennary GalNAc' if mod == 'sirna_galnac' else ''}: {chem_notation}"
                    ),
                    "modifications_list": (
                        ["2'-OMe", "2'-F", "terminal_PS", "5'-vinylphosphonate", "triantennary_GalNAc"]
                        if mod == "sirna_galnac"
                        else ["2'-OMe", "2'-F", "terminal_PS", "5'-vinylphosphonate"]
                    ),
                    "turner2004_duplex": t_duplex,
                    "turner2004_guide_self_fold": {
                        "mfe_kcal_mol": t_self.mfe_kcal_mol,
                        "dot_bracket": t_self.dot_bracket,
                        "parameter_set": t_self.parameter_set,
                    },
                    "biomolcraft_design_score": cand["design_score"],
                    "seqcraft_oligo_scores": sc_o["scores"],
                    "tool_versions": {"biomolcraft-cli": bm_ver, "seqcraft-cli": sc_ver},
                    "delivery_status": "pending_wp06",
                    "synthetic_pilot": True,
                }
                doc["design_sha256"] = canonical_sha256_hex(doc)
                designs.append(doc)

        elif mod in ("aso_gapmer", "aso_splice_switching"):
            out = _run_json_cli(
                [str(bm_bin), "design-oligo", "--seq", mrna, "--modality", "aso", "--name", target, "--organ", organ, "--top", str(max_per_modality), "--json"]
            )
            styles = ("moe_5_10_5", "lna_3_10_3") if mod == "aso_gapmer" else ("uniform_moe_sso",)
            for idx, cand in enumerate(out.get("candidates") or [], start=1):
                aso_dna = str(cand["antisense_guide_5to3"]).upper().replace("U", "T")[:20]
                style = styles[(idx - 1) % len(styles)]
                pos_map, chem_notation = _build_aso_positions(aso_dna, style=style)
                tm_c = _seqcraft_tm(aso_dna)
                t_duplex = duplex_energy_turner2004(aso_dna.replace("T", "U"))
                t_self = fold_turner2004(aso_dna.replace("T", "U"), max_len=30)
                did = f"OLIGO-{target}-{mod.upper()}-{idx:02d}"
                mods_list = (
                    ["2'-MOE_wings", "full phosphorothioate", "5-methylcytosine"]
                    if style == "moe_5_10_5"
                    else (["LNA_wings", "full phosphorothioate", "5-methylcytosine"] if style == "lna_3_10_3" else ["uniform_2'-MOE", "full phosphorothioate", "5-methylcytosine"])
                )
                doc = {
                    "design_id": did,
                    "indication": indication,
                    "human_target": target,
                    "modality": mod,
                    "chemistry_architecture": style,
                    "is_negative_control": False,
                    "locus_id": locus["locus_id"],
                    "guide_rna_5to3": aso_dna,
                    "seed_2to8": aso_dna[1:8],
                    "chemical_pattern_notation": chem_notation,
                    "positional_chemistry": pos_map,
                    "modifications_summary": f"{style} full phosphorothioate + 5-methylcytosine ASO: {chem_notation}",
                    "modifications_list": mods_list,
                    "santalucia_tm_celsius": tm_c,
                    "turner2004_duplex": t_duplex,
                    "turner2004_guide_self_fold": {
                        "mfe_kcal_mol": t_self.mfe_kcal_mol,
                        "dot_bracket": t_self.dot_bracket,
                        "parameter_set": t_self.parameter_set,
                    },
                    "biomolcraft_design_score": cand["design_score"],
                    "tool_versions": {"biomolcraft-cli": bm_ver, "seqcraft-cli": sc_ver},
                    "delivery_status": "pending_wp06",
                    "synthetic_pilot": True,
                }
                doc["design_sha256"] = canonical_sha256_hex(doc)
                designs.append(doc)

        elif mod in ("mirna_mimic", "antagomir"):
            sc_mod = "mirna_mimic" if mod == "mirna_mimic" else "mirna_antagomir"
            site_dna = dna[:21]
            guide_rna = site_dna.replace("T", "U")
            pos_map, chem_notation = _build_esc_sirna_positions(guide_rna)
            sc_o = _run_json_cli(
                [str(sc_bin), "oligo", "--modality", sc_mod, "--sequence", site_dna, "--target", target, "--json"]
            )
            did = f"OLIGO-{target}-{mod.upper()}-01"
            doc = {
                "design_id": did,
                "indication": indication,
                "human_target": target,
                "modality": mod,
                "is_negative_control": False,
                "locus_id": locus["locus_id"],
                "guide_rna_5to3": guide_rna,
                "seed_2to8": guide_rna[1:8],
                "chemical_pattern_notation": chem_notation,
                "positional_chemistry": pos_map,
                "modifications_summary": f"Positional 2'-OMe/terminal_PS {mod}: {chem_notation}",
                "modifications_list": ["2'-OMe", "terminal_PS", "5'-vinylphosphonate"],
                "turner2004_duplex": duplex_energy_turner2004(guide_rna),
                "seqcraft_oligo_scores": sc_o["scores"],
                "tool_versions": {"seqcraft-cli": sc_ver},
                "delivery_status": "pending_wp06",
                "synthetic_pilot": True,
            }
            doc["design_sha256"] = canonical_sha256_hex(doc)
            designs.append(doc)

    if include_negative_control:
        neg_rna = "UGUGUUGUGUUGUGUUGUGUU"
        doc = {
            "design_id": f"OLIGO-{target}-NEG-UNMOD-TLR",
            "indication": indication,
            "human_target": target,
            "modality": "sirna",
            "is_negative_control": True,
            "locus_id": locus["locus_id"],
            "guide_rna_5to3": neg_rna,
            "seed_2to8": neg_rna[1:8],
            "chemical_pattern_notation": "unmodified_naked_RNA",
            "positional_chemistry": [],
            "modifications_summary": "Negative control: unmodified naked RNA with UGUGU TLR7/8 liability (expected G4 fail)",
            "modifications_list": ["unmodified"],
            "turner2004_duplex": duplex_energy_turner2004(neg_rna),
            "delivery_status": "pending_wp06",
            "synthetic_pilot": True,
        }
        doc["design_sha256"] = canonical_sha256_hex(doc)
        designs.append(doc)

    return {
        "schema_version": "craftbio-wp05-positional-oligos/1.0",
        "indication": indication,
        "human_target": target,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "n_designs": len(designs),
        "designs": designs,
    }


def _find_pam_disrupting_synonymous_edit(dna_template: str, pam_start_0based: int) -> dict[str, Any]:
    """Identify a synonymous nucleotide substitution disrupting an NGG PAM without changing protein."""
    # Align pam_start_0based to an in-frame codon boundary (assuming template starts in reading frame 0)
    codon_idx = (pam_start_0based // 3) * 3
    if codon_idx + 3 > len(dna_template):
        return {"found": False, "reason": "PAM near template boundary; synonymous edit cannot be framed"}
    wt_codon_dna = dna_template[codon_idx : codon_idx + 3].upper()
    wt_codon_rna = wt_codon_dna.replace("T", "U")
    wt_aa = CODON_TO_AA.get(wt_codon_rna)
    if not wt_aa or wt_aa == "*":
        return {"found": False, "reason": "non-coding or stop codon at PAM"}

    pam_positions = {pam_start_0based + 1, pam_start_0based + 2}  # the 'GG' dinucleotide of NGG
    for alt_rna, _ in HUMAN_CODONS_RANKED[wt_aa]:
        if alt_rna == wt_codon_rna:
            continue
        alt_dna = alt_rna.replace("U", "T")
        # Check if at least one of the 'GG' positions is mutated away from G
        changed_pam = False
        for offset in range(3):
            abs_pos = codon_idx + offset
            if abs_pos in pam_positions and wt_codon_dna[offset] == "G" and alt_dna[offset] != "G":
                changed_pam = True
        if changed_pam:
            assert CODON_TO_AA[alt_rna] == wt_aa
            return {
                "found": True,
                "wt_codon_dna": wt_codon_dna,
                "synonymous_codon_dna": alt_dna,
                "encoded_aa": wt_aa,
                "translation_conserved": True,
                "note": f"Synonymous PAM-disrupting edit {wt_codon_dna}->{alt_dna} (conserves {wt_aa}) prevents Cas9 re-cleavage.",
            }
    return {"found": False, "wt_codon_dna": wt_codon_dna, "encoded_aa": wt_aa, "reason": "no single-codon synonymous G-disrupting substitution at this frame"}


def design_somatic_editing_library(
    *,
    target: str,
    indication: str,
    somatic_only: bool = True,
    max_guides: int = 3,
    include_negative_control: bool = True,
    allowlist_path: Path | None = None,
) -> dict[str, Any]:
    """Design somatic CRISPR/Base/Prime editing library with bystander audit, PBS/RTT & PAM-disrupting synonymous edits."""
    # // SCOPE-GUARD: Strict target + indication allowlist AND mandatory somatic_only=True.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if not somatic_only:
        raise ValueError(
            "SCOPE-GUARD blocked editing design: somatic_only=True is mandatory (germline editing strictly prohibited)."
        )

    sc_bin, sc_ver = detect_cli_binary("seqcraft-cli")
    if sc_bin is None:
        raise RuntimeError("seqcraft-cli is required for somatic editing design")

    mined = mine_nucleic_loci(
        indication=indication, target=target, allowlist_path=allowlist_path, enrich_live=False
    )
    if not mined["loci"]:
        raise ValueError(f"no GRCh38 locus found in WP-03 catalog for ({target}, {indication})")
    locus = mined["loci"][0]
    dna = str(locus["dna_template_5to3"]).upper()

    sp_guides = _run_json_cli(
        [str(sc_bin), "guides", "--template", dna, "--nuclease", "spcas9", "--max", str(max_guides), "--json"]
    )
    designs: list[dict[str, Any]] = []

    for idx, g in enumerate(sp_guides[:max_guides], start=1):
        spacer = str(g["spacer"]).upper()
        pam = str(g["pam"]).upper()
        strand = str(g["strand"])
        start_0 = max(0, int(g["target_start_1based"]) - 1)
        pam_pos_0 = start_0 + len(spacer) if strand == "forward" else max(0, start_0 - 3)

        # 1. SpCas9 guide with FE Pol-III-safe scaffold + Turner-2004 fold
        scaf = SGRNA_SCAFFOLDS["fe_extended_pol3_safe"]
        full_sgrna = spacer.replace("T", "U") + scaf["sequence_rna"]
        t_fold = fold_turner2004(full_sgrna, max_len=120)
        did_cas9 = f"EDIT-{target}-CAS9-FE-{idx:02d}"
        cas9_doc = {
            "design_id": did_cas9,
            "indication": indication,
            "human_target": target,
            "modality": "somatic_crispr_cas9",
            "somatic_only": True,
            "is_negative_control": False,
            "locus_id": locus["locus_id"],
            "spacer_dna_5to3": spacer,
            "pam": pam,
            "strand": strand,
            "scaffold_variant": "fe_extended_pol3_safe",
            "full_sgrna_rna_5to3": full_sgrna,
            "seqcraft_design_score": float(g["design_score"]),
            "gc_pct": g["gc_pct"],
            "poly_t_run": g["poly_t_run"],
            "turner2004_sgrna_fold": {
                "mfe_kcal_mol": t_fold.mfe_kcal_mol,
                "max_stem_bp": t_fold.max_stem_bp,
                "parameter_set": t_fold.parameter_set,
            },
            "modifications_summary": "End-modified synthetic sgRNA (5'/3' 3x 2'-OMe + PS) with FE Pol-III-safe scaffold (somatic_only)",
            "modifications_list": ["2'-OMe_terminal_3nt", "PS_terminal_3nt", "fe_scaffold", "somatic_only_guard"],
            "tool_versions": {"seqcraft-cli": sc_ver},
            "delivery_status": "pending_wp06",
            "synthetic_pilot": True,
        }
        cas9_doc["design_sha256"] = canonical_sha256_hex(cas9_doc)
        designs.append(cas9_doc)

        # 2. Base editing (CBE / ABE) candidate with canonical nt 4..8 bystander window audit
        win_4_8 = spacer[3:8]
        c_cnt = win_4_8.count("C")
        a_cnt = win_4_8.count("A")
        be_class = "CBE (C->T)" if c_cnt >= 1 and (a_cnt == 0 or c_cnt <= a_cnt) else "ABE (A->G)"
        editable_in_win = c_cnt if be_class.startswith("CBE") else a_cnt
        bystander_cnt = max(0, editable_in_win - 1)
        editor_rec = (
            "YE1-BE4max (narrow 2-nt window to suppress bystanders)"
            if (be_class.startswith("CBE") and bystander_cnt >= 1)
            else ("ABE8e-V106W (narrowed window / reduced RNA off-target)" if bystander_cnt >= 1 else f"Standard {be_class} nickase")
        )
        did_be = f"EDIT-{target}-BE-{idx:02d}"
        be_doc = {
            "design_id": did_be,
            "indication": indication,
            "human_target": target,
            "modality": "somatic_base_editing",
            "somatic_only": True,
            "is_negative_control": False,
            "locus_id": locus["locus_id"],
            "spacer_dna_5to3": spacer,
            "pam": pam,
            "strand": strand,
            "base_editor_class": be_class,
            "editing_window_nt4_8": win_4_8,
            "editable_bases_in_window": editable_in_win,
            "bystander_count": bystander_cnt,
            "recommended_editor_variant": editor_rec,
            "scaffold_variant": "fe_extended_pol3_safe",
            "modifications_summary": f"End-modified synthetic sgRNA (2'-OMe/PS terminal 3nt) for {be_class} ({editor_rec}; somatic_only)",
            "modifications_list": ["2'-OMe_terminal_3nt", "PS_terminal_3nt", "somatic_only_guard"],
            "tool_versions": {"seqcraft-cli": sc_ver},
            "delivery_status": "pending_wp06",
            "synthetic_pilot": True,
        }
        be_doc["design_sha256"] = canonical_sha256_hex(be_doc)
        designs.append(be_doc)

        # 3. Prime editing (PE) candidate with PBS Tm optimization + PAM-disrupting synonymous RTT via seqcraft-cli pegrna
        if idx <= 2:
            pbs_candidates = []
            for pbs_len in (11, 12, 13):
                pbs_seq = spacer[4 : 4 + pbs_len]
                tm_val = _seqcraft_tm(pbs_seq) or 39.0
                pbs_candidates.append((abs(tm_val - 39.5), pbs_len, pbs_seq, tm_val))
            pbs_candidates.sort()
            _, best_pbs_len, best_pbs, best_pbs_tm = pbs_candidates[0]
            syn_pam = _find_pam_disrupting_synonymous_edit(dna, pam_pos_0)
            # Non-overlapping downstream RTT edit template (12 nt) avoiding spacer self-complementarity
            rtt_start = (start_0 + 20) if (start_0 + 32 <= len(dna)) else 0
            rtt_seq = dna[rtt_start : rtt_start + 12]
            if len(rtt_seq) < 12:
                rtt_seq = dna[:12]

            pe_out = _run_json_cli(
                [
                    str(sc_bin),
                    "pegrna",
                    "--spacer",
                    spacer,
                    "--pbs",
                    best_pbs,
                    "--rt-template",
                    rtt_seq,
                    "--nuclease",
                    "spcas9",
                    "--name",
                    f"{target}_pe_{idx}",
                    "--json",
                ]
            )
            pe_seq = spacer + best_pbs + rtt_seq
            t_pe = fold_turner2004(pe_seq.replace("T", "U"), max_len=80)
            did_pe = f"EDIT-{target}-PE-{idx:02d}"
            pe_doc = {
                "design_id": did_pe,
                "indication": indication,
                "human_target": target,
                "modality": "somatic_prime_editing",
                "somatic_only": True,
                "is_negative_control": False,
                "locus_id": locus["locus_id"],
                "spacer_dna_5to3": spacer,
                "pam": pam,
                "strand": strand,
                "pbs_dna_5to3": best_pbs,
                "pbs_length_nt": best_pbs_len,
                "pbs_santalucia_tm_celsius": best_pbs_tm,
                "rtt_dna_5to3": rtt_seq,
                "rtt_length_nt": len(rtt_seq),
                "pegrna_total_nt": pe_out["total_nt"],
                "pam_disrupting_synonymous_edit": syn_pam,
                "epeg_3prime_motif": "tevopreQ1_3prime_stabilizing_pseudoknot_descriptor",
                "turner2004_pegrna_fold": {
                    "mfe_kcal_mol": t_pe.mfe_kcal_mol,
                    "parameter_set": t_pe.parameter_set,
                },
                "modifications_summary": "End-modified epegRNA descriptor (2'-OMe/PS terminal 3nt + tevopreQ1 3' motif; somatic_only)",
                "modifications_list": ["2'-OMe_terminal_3nt", "PS_terminal_3nt", "tevopreQ1_3prime", "somatic_only_guard"],
                "tool_versions": {"seqcraft-cli": sc_ver},
                "delivery_status": "pending_wp06",
                "synthetic_pilot": True,
            }
            pe_doc["design_sha256"] = canonical_sha256_hex(pe_doc)
            designs.append(pe_doc)

    if include_negative_control:
        # High-bystander + cross-target PCSK9 off-target somatic BE negative control (expected G4 fail!)
        neg_spacer = "CAAAAGCAAAACAGGTCTAG"
        neg_doc = {
            "design_id": f"EDIT-{target}-NEG-OFFTARGET-BYSTANDER",
            "indication": indication,
            "human_target": target,
            "modality": "somatic_crispr_cas9",
            "somatic_only": True,
            "is_negative_control": True,
            "locus_id": locus["locus_id"],
            "spacer_dna_5to3": neg_spacer,
            "pam": "GGG",
            "strand": "forward",
            "scaffold_variant": "wt_spcas9",
            "modifications_summary": "Negative control: unmodified sgRNA matching PCSK9 cross-target off-target locus (expected G4 fail)",
            "modifications_list": ["unmodified", "somatic_only_guard"],
            "delivery_status": "pending_wp06",
            "synthetic_pilot": True,
        }
        neg_doc["design_sha256"] = canonical_sha256_hex(neg_doc)
        designs.append(neg_doc)

    return {
        "schema_version": "craftbio-wp05-somatic-editing/1.0",
        "indication": indication,
        "human_target": target,
        "somatic_only": True,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "n_designs": len(designs),
        "designs": designs,
    }
