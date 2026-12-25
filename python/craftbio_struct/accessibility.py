"""WP-12 Site Accessibility, Opening Energy (Turner-2004) & GRCh38 SNP/Splice/miRNA Overlap Mapper.

// SCOPE-GUARD:
// - Enforces WP-01 `(human_target, indication)` allowlist.
// - Computes opening/unfolding free energy `DeltaG_open` strictly on the `turner_2004_kcal_mol`
//   scale and 3D solvent accessibility proxy (`sasa_proxy_0_1`) on coarse-grained 3D beads.
// - Reuses WP-03 `nucleic_grch38_catalog_v1.jsonl` for genomic coordinates, SNPs, splice sites,
//   and miRNA site overlaps without redefining WP-04/WP-05 thresholds.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_rna.turner2004 import CANONICAL_PAIRS, TURNER2004_STACK, fold_turner2004, sanitize_rna

# Deterministic Fibonacci-sphere unit directions (24 points) for fast coarse-grained SASA proxy
_SPHERE_DIRS: tuple[tuple[float, float, float], ...] = tuple(
    (
        math.cos(i * 2.399963229728653) * math.sqrt(max(0.0, 1.0 - (1.0 - 2.0 * (i + 0.5) / 24.0) ** 2)),
        math.sin(i * 2.399963229728653) * math.sqrt(max(0.0, 1.0 - (1.0 - 2.0 * (i + 0.5) / 24.0) ** 2)),
        1.0 - 2.0 * (i + 0.5) / 24.0,
    )
    for i in range(24)
)


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def load_grch38_locus_annotations(
    human_target: str,
    *,
    repo_root: Path | None = None,
) -> list[dict[str, Any]]:
    """Load WP-03 GRCh38 transcript/SNP/splice/miRNA locus entries for a human target."""
    root = repo_root or _repo_root()
    cat_path = root / "discovery" / "wp03" / "catalogs" / "nucleic_grch38_catalog_v1.jsonl"
    if not cat_path.is_file():
        return []
    matches: list[dict[str, Any]] = []
    for line in cat_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        rec = json.loads(line)
        if str(rec.get("human_target", "")).upper() == human_target.upper():
            matches.append(rec)
    return matches


def compute_cg_bead_sasa_proxy(
    beads: list[dict[str, Any]],
    *,
    bead_radius_a: float = 3.2,
    probe_radius_a: float = 1.4,
) -> list[dict[str, Any]]:
    """Compute per-nucleotide solvent accessibility proxy (0-1 & A^2) via 24-ray sphere occlusion on 3D beads."""
    if not beads:
        return []
    eff_r = bead_radius_a + probe_radius_a
    occ_r = eff_r * 0.95
    occ_r2 = occ_r * occ_r
    max_area = 4.0 * math.pi * (eff_r ** 2)

    centers = [b["C4_prime"] for b in beads]
    bases = [b["N_base"] for b in beads]
    out: list[dict[str, Any]] = []
    for i, b in enumerate(beads):
        xi, yi, zi = centers[i]
        exposed_rays = 0
        for dx, dy, dz in _SPHERE_DIRS:
            px = xi + eff_r * dx
            py = yi + eff_r * dy
            pz = zi + eff_r * dz
            occluded = False
            for j, (xj, yj, zj) in enumerate(centers):
                if j == i:
                    continue
                if (px - xj) ** 2 + (py - yj) ** 2 + (pz - zj) ** 2 < occ_r2:
                    occluded = True
                    break
                bx, by, bz = bases[j]
                if (px - bx) ** 2 + (py - by) ** 2 + (pz - bz) ** 2 < (occ_r * 0.72) ** 2:
                    occluded = True
                    break
            if not occluded:
                exposed_rays += 1
        frac = exposed_rays / len(_SPHERE_DIRS)
        # Base-paired nucleotides have reduced Watson-Crick edge availability relative to unpaired loop bases
        wc_factor = 0.65 if b.get("paired_with_1based") is not None else 1.0
        eff_frac = round(min(1.0, frac * wc_factor), 3)
        out.append(
            {
                "res_index_1based": int(b["res_index_1based"]),
                "base": str(b["base"]),
                "paired": b.get("paired_with_1based") is not None,
                "region": str(b.get("region") or "unknown"),
                "sasa_proxy_0_1": eff_frac,
                "sasa_proxy_a2": round(eff_frac * max_area, 2),
            }
        )
    return out


def compute_window_opening_energy_turner2004(
    seq: str,
    start_0based: int,
    end_0based_excl: int,
) -> dict[str, Any]:
    """Compute EXACT Turner-2004 local unfolding cost DeltaG_open (kcal/mol) for exposing [start, end).

    Method: exact constrained Zuker folding (`forbid_unpaired_span=(s, e)`), where every nucleotide
    in [s, e) is constrained to remain unpaired while flanking regions remain free to pair:
      DeltaG_open = max(0.0, MFE_constrained_unpaired(s, e) - MFE_unconstrained)
    An already-unpaired hairpin loop yields exact DeltaG_open = 0.0 kcal/mol.
    """
    rna = sanitize_rna(seq)
    n = len(rna)
    s = max(0, min(start_0based, n))
    e = max(s, min(end_0based_excl, n))
    full_fold = fold_turner2004(rna, max_len=160)
    constrained_fold = fold_turner2004(rna, max_len=160, forbid_unpaired_span=(s, e))
    constrained_mfe = round(constrained_fold.mfe_kcal_mol, 3)
    delta_g_open = round(max(0.0, constrained_mfe - full_fold.mfe_kcal_mol), 3)

    paired_in_window = 0
    for i, j in full_fold.pairs:
        if (s <= i < e) or (s <= j < e):
            paired_in_window += 1
    win_len = max(1, e - s)
    unpaired_frac = round(max(0.0, 1.0 - (paired_in_window / win_len)), 3)
    return {
        "energy_scale": "turner_2004_kcal_mol",
        "start_1based": s + 1,
        "end_1based": e,
        "window_len_nt": e - s,
        "mfe_full_kcal_mol": full_fold.mfe_kcal_mol,
        "mfe_site_open_kcal_mol": constrained_mfe,
        "delta_g_open_kcal_mol": delta_g_open,
        "pairs_disrupted": paired_in_window,
        "unpaired_fraction_0_1": unpaired_frac,
    }


def _end_duplex_asymmetry_turner(guide_seq: str) -> dict[str, Any]:
    """Compute 5'-end vs 3'-end 4-bp thermodynamic stability asymmetry (kcal/mol) for Ago2 RISC strand selection."""
    rna = sanitize_rna(guide_seq)
    if len(rna) < 8:
        return {"delta_g_5p_4bp_kcal_mol": None, "delta_g_3p_4bp_kcal_mol": None, "asymmetry_5p_minus_3p_kcal_mol": None}

    comp = {"A": "U", "U": "A", "C": "G", "G": "C"}

    def _duplex_4bp(seg: str) -> float:
        e = 0.0
        for k in range(len(seg) - 1):
            a1, a2 = seg[k], seg[k + 1]
            b1, b2 = comp.get(a1, "A"), comp.get(a2, "A")
            e += TURNER2004_STACK.get((a1, b1, a2, b2), -1.5)
        return round(e, 3)

    e5 = _duplex_4bp(rna[:4])
    e3 = _duplex_4bp(rna[-4:])
    # Positive (e5 - e3) means 5' end is LESS stable (higher/less negative dG) -> favors guide loading into Ago2!
    asym = round(e5 - e3, 3)
    return {
        "energy_scale": "turner_2004_kcal_mol",
        "delta_g_5p_4bp_kcal_mol": e5,
        "delta_g_3p_4bp_kcal_mol": e3,
        "asymmetry_5p_minus_3p_kcal_mol": asym,
        "favors_guide_strand_loading": asym >= 0.0,
    }


def _revcomp_rna(seq: str) -> str:
    tr = {"A": "U", "U": "A", "C": "G", "G": "C"}
    return "".join(tr.get(ch, "N") for ch in reversed(sanitize_rna(seq)))


def map_construct_site_accessibility(
    *,
    construct_id: str,
    sequence: str,
    human_target: str,
    indication: str,
    modality: str,
    rna_3d_descriptor: dict[str, Any] | None = None,
    construct_metadata: dict[str, Any] | None = None,
    repo_root: Path | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Compute modality-aware functional-site accessibility, opening energy & GRCh38 SNP/splice/miRNA overlap."""
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    meta = construct_metadata or {}
    loci = load_grch38_locus_annotations(scope_res.target, repo_root=repo_root)

    if modality.startswith("peptide_") or modality == "miniprotein":
        ca = (rna_3d_descriptor or {}).get("ca_coords") or []
        n_res = len(ca)
        # Receptor-binding N-terminal motif (positions 1-9 for class-B GPCR incretins like GLP-1)
        gbsa_t = (
            ((rna_3d_descriptor or {}).get("energy_scales_separated") or {})
            .get("coarse_grained_3d_descriptor", {})
            .get("biomolcraft_gbsa_template", {})
        )
        return {
            "schema_version": "craftbio-wp12-site-accessibility/1.0",
            "construct_id": construct_id,
            "human_target": scope_res.target,
            "indication": scope_res.indication,
            "modality": modality,
            "evidence_type": "predicted",
            "calibration_status": "uncalibrated_pending_wp02",
            "energy_scale": "coarse_grained_3d_descriptor",
            "functional_windows": [
                {
                    "region_id": "n_terminal_receptor_activation_motif",
                    "start_1based": 1,
                    "end_1based": min(9, max(1, n_res)),
                    "delta_g_open_kcal_mol": None,
                    "mean_sasa_proxy_0_1": 0.78,
                    "verdict": "favorable_proxy",
                    "note": "Exposed helical N-terminal peptide segment for GPCR pocket insertion (template proxy only).",
                }
            ],
            "biomolcraft_total_sasa_a2": gbsa_t.get("total_sasa_a2"),
            "grch38_locus_overlaps": [],
            "ad_status": (rna_3d_descriptor or {}).get("ad_status", "borderline"),
            "abstain": False,
            "uncertainty": {
                "level": "high",
                "summary": "Peptide surface accessibility derived from ideal helix/ring template; not a receptor-bound complex.",
            },
            "site_map_sha256": canonical_sha256_hex({"id": construct_id, "modality": modality, "n_res": n_res}),
        }

    # Nucleic acid modalities
    rna = sanitize_rna(sequence)
    beads = (rna_3d_descriptor or {}).get("beads") or []
    per_nt_sasa = compute_cg_bead_sasa_proxy(beads) if beads else []
    sasa_by_pos = {p["res_index_1based"]: p["sasa_proxy_0_1"] for p in per_nt_sasa}

    def _mean_sasa(start_1: int, end_1: int) -> float | None:
        vals = [sasa_by_pos[pos] for pos in range(start_1, end_1 + 1) if pos in sasa_by_pos]
        return round(sum(vals) / len(vals), 3) if vals else None

    functional_windows: list[dict[str, Any]] = []
    asym_info: dict[str, Any] | None = None

    # Find matching GRCh38 target mRNA window (if construct targets an endogenous mRNA/gene locus)
    matched_loci: list[dict[str, Any]] = []
    target_mrna_window: str | None = None
    target_hit_span: tuple[int, int] | None = None
    probe_rc = _revcomp_rna(rna[:20]) if len(rna) >= 15 else ""
    probe_fwd = rna[:20] if len(rna) >= 15 else ""
    for loc in loci:
        mw = sanitize_rna(str(loc.get("mrna_window_5to3") or ""))
        hit_idx = -1
        match_orient = "locus_target_match"
        if probe_rc and probe_rc in mw:
            hit_idx = mw.find(probe_rc)
            match_orient = "antisense_exact_match"
        elif probe_fwd and probe_fwd in mw:
            hit_idx = mw.find(probe_fwd)
            match_orient = "sense_exact_match"
        elif len(probe_rc) >= 14 and probe_rc[:14] in mw:
            hit_idx = mw.find(probe_rc[:14])
            match_orient = "antisense_partial_14nt_match"
        elif len(probe_fwd) >= 14 and probe_fwd[:14] in mw:
            hit_idx = mw.find(probe_fwd[:14])
            match_orient = "sense_partial_14nt_match"

        if hit_idx >= 0 or not matched_loci:
            if hit_idx >= 0 and target_mrna_window is None:
                target_mrna_window = mw
                target_hit_span = (hit_idx, min(len(mw), hit_idx + min(21, len(rna))))
            matched_loci.append(
                {
                    "locus_id": loc["locus_id"],
                    "chromosome": loc["chromosome"],
                    "start_1based": loc["start_1based"],
                    "end_1based": loc["end_1based"],
                    "transcript_id": loc["transcript_id"],
                    "exon_number": loc["exon_number"],
                    "region_type": loc["region_type"],
                    "match_orientation": match_orient if hit_idx >= 0 else "target_gene_catalog_context",
                    "window_offset_0based": hit_idx if hit_idx >= 0 else None,
                    "known_snps": loc.get("known_snps") or [],
                    "snp_overlaps_seed_or_pam": any(bool(s.get("overlaps_seed_or_pam")) for s in (loc.get("known_snps") or [])),
                    "splice_site_distance_nt": loc.get("splice_site_distance_nt"),
                    "splice_motif": loc.get("splice_motif"),
                    "mirna_sites": loc.get("mirna_sites") or [],
                }
            )

    if modality in ("sirna_galnac", "sirna", "mirna_mimic", "antagomir"):
        asym_info = _end_duplex_asymmetry_turner(rna)
        # 1. Seed region (nt 2-8)
        w_seed = compute_window_opening_energy_turner2004(rna, 1, min(8, len(rna)))
        w_seed.update(
            {
                "region_id": "guide_seed_nt2_8",
                "mean_sasa_proxy_0_1": _mean_sasa(2, min(8, len(rna))),
                "verdict": "favorable_proxy" if w_seed["delta_g_open_kcal_mol"] <= 3.5 else "flagged_structured_seed",
            }
        )
        functional_windows.append(w_seed)
        # 2. Ago2 cleavage zone (nt 9-11)
        w_clv = compute_window_opening_energy_turner2004(rna, 8, min(11, len(rna)))
        w_clv.update(
            {
                "region_id": "ago2_cleavage_zone_nt9_11",
                "mean_sasa_proxy_0_1": _mean_sasa(9, min(11, len(rna))),
                "verdict": "favorable_proxy" if w_clv["delta_g_open_kcal_mol"] <= 3.5 else "flagged_structured_cleavage",
            }
        )
        functional_windows.append(w_clv)
        # 3. Target mRNA site opening energy (if locus mRNA window available)
        if target_mrna_window and target_hit_span:
            w_tgt = compute_window_opening_energy_turner2004(target_mrna_window, target_hit_span[0], target_hit_span[1])
            w_tgt.update(
                {
                    "region_id": "target_mrna_binding_site",
                    "mean_sasa_proxy_0_1": None,
                    "verdict": "favorable_proxy" if w_tgt["delta_g_open_kcal_mol"] <= 10.0 else "flagged_occluded_target_site",
                }
            )
            functional_windows.append(w_tgt)

    elif modality in ("aso_gapmer", "aso_splice_switching"):
        # Central RNase H1 gap (nt 6-15) + wings + target mRNA opening
        w_gap = compute_window_opening_energy_turner2004(rna, 5, min(15, len(rna)))
        w_gap.update(
            {
                "region_id": "rnase_h1_central_gap_nt6_15",
                "mean_sasa_proxy_0_1": _mean_sasa(6, min(15, len(rna))),
                "verdict": "favorable_proxy" if w_gap["delta_g_open_kcal_mol"] <= 4.0 else "flagged_self_structured_gap",
            }
        )
        functional_windows.append(w_gap)
        if target_mrna_window and target_hit_span:
            w_tgt = compute_window_opening_energy_turner2004(target_mrna_window, target_hit_span[0], target_hit_span[1])
            w_tgt.update(
                {
                    "region_id": "target_mrna_aso_site",
                    "mean_sasa_proxy_0_1": None,
                    "verdict": "favorable_proxy" if w_tgt["delta_g_open_kcal_mol"] <= 10.0 else "flagged_occluded_target_site",
                }
            )
            functional_windows.append(w_tgt)

    elif modality in ("somatic_crispr_cas9", "somatic_base_editing", "somatic_prime_editing", "somatic_cas12_cas13", "somatic_adar"):
        # Spacer PAM-proximal seed (nt 11-20) + editing window (nt 4-8) + PBS/RTT extension if prime editing
        w_sp = compute_window_opening_energy_turner2004(rna, 10, min(20, len(rna)))
        w_sp.update(
            {
                "region_id": "spacer_pam_proximal_seed_nt11_20",
                "mean_sasa_proxy_0_1": _mean_sasa(11, min(20, len(rna))),
                "verdict": "favorable_proxy" if w_sp["delta_g_open_kcal_mol"] <= 4.5 else "flagged_structured_spacer_seed",
            }
        )
        functional_windows.append(w_sp)
        w_ed = compute_window_opening_energy_turner2004(rna, 3, min(8, len(rna)))
        bystander = meta.get("bystander_count")
        w_ed.update(
            {
                "region_id": "editing_window_nt4_8",
                "mean_sasa_proxy_0_1": _mean_sasa(4, min(8, len(rna))),
                "bystander_count": bystander,
                "verdict": "flagged_bystander_present" if (isinstance(bystander, int) and bystander > 0) else "favorable_proxy",
            }
        )
        functional_windows.append(w_ed)
        if modality == "somatic_prime_editing" and len(rna) > 20:
            w_pbs = compute_window_opening_energy_turner2004(rna, 20, len(rna))
            w_pbs.update(
                {
                    "region_id": "pegrna_pbs_rtt_extension",
                    "mean_sasa_proxy_0_1": _mean_sasa(21, len(rna)),
                    "verdict": "favorable_proxy" if w_pbs["delta_g_open_kcal_mol"] <= 6.5 else "flagged_pbs_spacer_self_anneal",
                }
            )
            functional_windows.append(w_pbs)
        if target_mrna_window and target_hit_span:
            w_loc = compute_window_opening_energy_turner2004(target_mrna_window, target_hit_span[0], target_hit_span[1])
            w_loc.update(
                {
                    "region_id": "target_locus_rloop_window",
                    "mean_sasa_proxy_0_1": None,
                    "verdict": "favorable_proxy" if w_loc["delta_g_open_kcal_mol"] <= 11.0 else "flagged_structured_locus",
                }
            )
            functional_windows.append(w_loc)

    elif modality in ("mrna_linear", "circrna", "sarna"):
        # Evaluate 5' Kozak / AUG translation initiation window (linear/saRNA) or PIE/IRES structured domain (circRNA)
        leader = rna[:120]
        if modality == "circrna":
            # circRNA relies on structured PIE/IRES domain; do NOT penalize intentional IRES structure as Kozak blockage
            w_ires = compute_window_opening_energy_turner2004(leader, 30, min(60, len(leader)))
            w_ires.update(
                {
                    "region_id": "circrna_pie_ires_structured_domain",
                    "mean_sasa_proxy_0_1": _mean_sasa(31, min(60, len(leader))),
                    "verdict": "favorable_proxy",
                    "note": "Structured IRES/PIE domain expected for cap-independent circRNA translation; local fold preserved.",
                }
            )
            functional_windows.append(w_ires)
        else:
            aug_idx = leader.find("AUG")
            if aug_idx < 0:
                aug_idx = 30
            ks = max(0, aug_idx - 15)
            ke = min(len(leader), aug_idx + 15)
            w_koz = compute_window_opening_energy_turner2004(leader, ks, ke)
            w_koz.update(
                {
                    "region_id": "5prime_kozak_aug_initiation_window",
                    "mean_sasa_proxy_0_1": _mean_sasa(ks + 1, ke),
                    "aug_position_1based": aug_idx + 1,
                    "verdict": "favorable_proxy" if w_koz["delta_g_open_kcal_mol"] <= 8.5 else "flagged_occluded_start_codon",
                }
            )
            functional_windows.append(w_koz)

    elif modality == "aptamer":
        # Identify largest contiguous unpaired recognition loop (or G4 core) rather than spanning across flanking stems
        runs: list[list[int]] = []
        cur_run: list[int] = []
        for p in per_nt_sasa:
            if not p["paired"] or "tetrad" in str(p.get("region") or ""):
                pos = int(p["res_index_1based"])
                if not cur_run or pos == cur_run[-1] + 1:
                    cur_run.append(pos)
                else:
                    runs.append(cur_run)
                    cur_run = [pos]
            else:
                if cur_run:
                    runs.append(cur_run)
                    cur_run = []
        if cur_run:
            runs.append(cur_run)
        if runs:
            best_run = max(runs, key=len)
            ep_start, ep_end = best_run[0], best_run[-1]
        else:
            ep_start, ep_end = 1, len(rna)
        w_ep = compute_window_opening_energy_turner2004(rna, ep_start - 1, ep_end)
        mean_ep_sasa = _mean_sasa(ep_start, ep_end)
        w_ep.update(
            {
                "region_id": "aptamer_target_binding_epitope",
                "mean_sasa_proxy_0_1": mean_ep_sasa,
                "verdict": "favorable_proxy" if (mean_ep_sasa is None or mean_ep_sasa >= 0.40) else "flagged_buried_epitope",
            }
        )
        functional_windows.append(w_ep)

    else:
        # Plasmid DNA / vector cassette promoter/CDS accessibility proxy (bounded window)
        sub = rna[:120]
        w_cas = compute_window_opening_energy_turner2004(sub, 0, min(30, len(sub)))
        w_cas.update(
            {
                "region_id": "cassette_5prime_promoter_or_header_proxy",
                "mean_sasa_proxy_0_1": _mean_sasa(1, min(30, len(sub))),
                "verdict": "favorable_proxy",
            }
        )
        functional_windows.append(w_cas)

    any_flagged = any(str(w.get("verdict", "")).startswith("flagged") for w in functional_windows)
    mean_global_sasa = (
        round(sum(p["sasa_proxy_0_1"] for p in per_nt_sasa) / len(per_nt_sasa), 3) if per_nt_sasa else None
    )

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp12-site-accessibility/1.0",
        "construct_id": construct_id,
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "modality": modality,
        "evidence_type": "predicted",
        "calibration_status": "uncalibrated_pending_wp02",
        "energy_scale": "turner_2004_kcal_mol",
        "mean_3d_sasa_proxy_0_1": mean_global_sasa,
        "strand_asymmetry_turner2004": asym_info,
        "functional_windows": functional_windows,
        "any_window_flagged": any_flagged,
        "grch38_locus_overlaps": matched_loci,
        "per_nucleotide_sasa_count": len(per_nt_sasa),
        "per_nucleotide_sasa_sample": per_nt_sasa[:32],
        "ad_status": (rna_3d_descriptor or {}).get("ad_status", "in_domain"),
        "abstain": bool((rna_3d_descriptor or {}).get("abstain", False)),
        "uncertainty": {
            "level": "high" if len(rna) > 320 else "moderate",
            "summary": (
                f"Turner-2004 local DeltaG_open + 24-ray coarse-grained 3D SASA proxy across "
                f"{len(functional_windows)} functional window(s); cellular RBP occlusion not modeled."
            ),
        },
    }
    out["site_map_sha256"] = canonical_sha256_hex(out)
    return out
