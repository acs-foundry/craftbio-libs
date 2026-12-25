"""WP-12 Coarse-Grained 3D RNA Descriptor & Peptide 3D Template Builder (Scale-Separated).

// SCOPE-GUARD:
// - Enforces WP-01 `(human_target, indication)` allowlist on every assessment.
// - Strictly separates three scales: `turner_2004_kcal_mol` (WP-05/WP-11), `biomolcraft_inhouse_2d`,
//   and `coarse_grained_3d_descriptor` (this module). NEVER presents 2D energy as 3D energy.
// - Every structural output is explicitly labeled `evidence_type="predicted"` and
//   `calibration_status="uncalibrated_pending_wp02"`.
// - Constructs > 320 nt abstain from full-length 3D folding (`abstain=True`, `ad_status="out_of_domain"`)
//   and instead evaluate bounded functional windows with explicit `windowed_domain_proxy_only=True`.
"""

from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_interop.adapters import CanonicalRnaFoldingAdapter
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_rna.turner2004 import detect_g_quadruplex, fold_turner2004, sanitize_rna

MAX_FULL_3D_RNA_NT: int = 320
MAX_WINDOW_FOLD_NT: int = 120
A_FORM_RISE_A: float = 2.81
A_FORM_TWIST_RAD: float = math.radians(32.7)
A_FORM_C4_RADIUS_A: float = 8.9
A_FORM_P_RADIUS_A: float = 9.8
A_FORM_BASE_RADIUS_A: float = 4.2
G4_TETRAD_RISE_A: float = 3.40
G4_C4_RADIUS_A: float = 7.4
G4_P_RADIUS_A: float = 8.6
G4_BASE_RADIUS_A: float = 3.8

UNPARAMETERIZED_RNA_MOD_TOKENS: tuple[str, ...] = (
    "m1psi",
    "pseudouridine",
    "2'-ome",
    "2'-f",
    "2'-moe",
    "lna",
    "ps",
    "phosphorothioate",
    "tevopreq1",
    "pseudoknot",
    "circrna",
    "inverted_dt",
)

NONCANONICAL_PEPTIDE_TOKENS: tuple[str, ...] = (
    "[aib]",
    "[meh]",
    "[dh]",
    "[dt]",
    "[da]",
    "n_methyl",
    "d_amino",
    "cyclization",
    "macrocycl",
    "staple",
    "lipopeptide",
    "c16",
    "c18",
)


def _extract_canonical_peptide_aa(seq_or_helm: str) -> tuple[str, list[str]]:
    """Extract canonical 1-letter AA string from plain sequence or HELM notation + flag noncanonical tokens."""
    s = (seq_or_helm or "").strip()
    noncanon: list[str] = []
    if s.startswith("PEPTIDE1{"):
        inner = s.split("PEPTIDE1{", 1)[1].split("}", 1)[0]
        tokens = [t.strip() for t in inner.split(".") if t.strip()]
        aa_chars: list[str] = []
        for tok in tokens:
            tl = tok.lower()
            if tok in ("[am]", "[ac]"):
                noncanon.append(tok)
                continue
            if tok.startswith("[") and tok.endswith("]"):
                noncanon.append(tok)
                # Map known modified monomer to nearest canonical backbone proxy for 3D C-alpha template
                if "aib" in tl:
                    aa_chars.append("A")
                elif len(tok) >= 4 and tok[-2].isalpha() and tok[-2].upper() in "ACDEFGHIKLMNPQRSTVWY":
                    aa_chars.append(tok[-2].upper())
                else:
                    aa_chars.append("A")
            elif len(tok) == 1 and tok.upper() in "ACDEFGHIKLMNPQRSTVWY":
                aa_chars.append(tok.upper())
        if "$PEPTIDE1,PEPTIDE1," in s:
            noncanon.append("macrocyclic_bond")
        return "".join(aa_chars), noncanon
    clean = "".join(ch for ch in s.upper() if ch in "ACDEFGHIKLMNPQRSTVWY")
    return clean, noncanon


def _detect_mod_limitations(mods_text: str, modality: str, seq_text: str) -> list[str]:
    low = f"{mods_text} {modality} {seq_text}".lower()
    hits: list[str] = []
    if modality.startswith("peptide_") or modality == "miniprotein":
        for tok in NONCANONICAL_PEPTIDE_TOKENS:
            if tok in low:
                hits.append(tok)
    else:
        for tok in UNPARAMETERIZED_RNA_MOD_TOKENS:
            if tok in low:
                hits.append(tok)
    return sorted(set(hits))


def _probe_biomolcraft_2d_scale(seq_rna: str) -> dict[str, Any]:
    """Optional live check of BiomolCraft's distinct 2D stacking scale (AD <= 320 nt)."""
    if len(seq_rna) > MAX_FULL_3D_RNA_NT:
        return {
            "scale": "biomolcraft_inhouse_2d",
            "available": True,
            "abstain": True,
            "ad_status": "out_of_domain",
            "reason": f"Length {len(seq_rna)} nt exceeds BiomolCraft 320 nt 2D applicability domain.",
        }
    exe = shutil.which("biomolcraft-cli")
    if not exe:
        return {
            "scale": "biomolcraft_inhouse_2d",
            "available": False,
            "abstain": True,
            "ad_status": "unknown",
            "reason": "biomolcraft-cli not installed on PATH",
        }
    try:
        proc = subprocess.run(
            [exe, "rna-fold", "--seq", seq_rna, "--json"],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            data = json.loads(proc.stdout)
            return {
                "scale": "biomolcraft_inhouse_2d",
                "available": True,
                "abstain": False,
                "ad_status": "in_domain",
                "mfe_inhouse_2d_score": data.get("mfe_kcal_mol", data.get("mfe")),
                "g4_count": len(data.get("g_quadruplexes") or []),
                "note": "BiomolCraft in-house 2D scale (NOT Turner-2004 kcal/mol; NOT 3D energy).",
            }
    except Exception as exc:
        return {
            "scale": "biomolcraft_inhouse_2d",
            "available": True,
            "abstain": True,
            "ad_status": "unknown",
            "reason": f"biomolcraft-cli rna-fold error: {exc}",
        }
    return {
        "scale": "biomolcraft_inhouse_2d",
        "available": True,
        "abstain": True,
        "ad_status": "unknown",
        "reason": "biomolcraft-cli rna-fold non-zero exit",
    }


def _build_cg_rna_beads(
    seq: str,
    pairs: list[tuple[int, int]],
    g4_motifs: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], str]:
    """Generate deterministic 3-bead/nt (P, C4', N_base) coarse-grained 3D coordinates.

    Geometry rules (deterministic, physics-motivated coarse-grained descriptor):
    - G-quadruplex core (if detected and unpaired/dominant): stacked planar G-tetrads
      with 3.4 A rise, 4-fold Hoogsteen symmetry (C4' radius 7.4 A, P radius 8.6 A, base 3.8 A),
      and lateral/propeller loop arcs.
    - Stem/hairpin/single-strand (default): A-form RNA double-helix coordinates for paired
      stems (rise 2.81 A/bp, twist 32.7 deg/bp, C4' radius 8.9 A, P radius 9.8 A, antiparallel
      partner offset 150 deg), smooth semicircular arcs for hairpin loops, and helical
      continuation for unpaired flanks/internal loops.
    """
    n = len(seq)
    pair_map: dict[int, int] = {}
    for i, j in pairs:
        if 0 <= i < n and 0 <= j < n:
            pair_map[i] = j
            pair_map[j] = i

    g4_positions: set[int] = set()
    for m in g4_motifs:
        st = int(m.get("start_0based", m.get("start", 0)))
        en = int(m.get("end_0based", m.get("end", st + len(str(m.get("motif", ""))))))
        for idx in range(max(0, st), min(n, en)):
            g4_positions.add(idx)

    topology = "single_stranded_helix"
    if g4_motifs and len(g4_positions) >= 12:
        topology = "g_quadruplex_stacked_tetrad_descriptor"
    elif pairs:
        topology = "a_form_stem_loop_descriptor"

    beads: list[dict[str, Any]] = []

    if topology == "g_quadruplex_stacked_tetrad_descriptor":
        # Partition G-runs into 4 columns around a central K+ axis + connecting loop arcs
        g4_sorted = sorted(g4_positions)
        g_runs: list[list[int]] = []
        cur: list[int] = []
        for idx in g4_sorted:
            if seq[idx] == "G":
                if not cur or idx == cur[-1] + 1:
                    cur.append(idx)
                else:
                    if len(cur) >= 2:
                        g_runs.append(cur)
                    cur = [idx]
            else:
                if len(cur) >= 2:
                    g_runs.append(cur)
                cur = []
        if len(cur) >= 2:
            g_runs.append(cur)

        tetrad_assign: dict[int, tuple[int, int]] = {}  # idx -> (col 0..3, tier 0..k-1)
        for col, run in enumerate(g_runs[:4]):
            for tier, idx in enumerate(run[:4]):
                tetrad_assign[idx] = (col, tier)

        g4_first = g4_sorted[0]
        g4_last = g4_sorted[-1]
        for idx, base in enumerate(seq):
            if idx in tetrad_assign:
                col, tier = tetrad_assign[idx]
                angle = col * (math.pi / 2.0) + tier * math.radians(28.0)
                z = tier * G4_TETRAD_RISE_A
                p_xyz = (
                    round(G4_P_RADIUS_A * math.cos(angle), 3),
                    round(G4_P_RADIUS_A * math.sin(angle), 3),
                    round(z - 0.5, 3),
                )
                c4_xyz = (
                    round(G4_C4_RADIUS_A * math.cos(angle), 3),
                    round(G4_C4_RADIUS_A * math.sin(angle), 3),
                    round(z, 3),
                )
                b_xyz = (
                    round(G4_BASE_RADIUS_A * math.cos(angle), 3),
                    round(G4_BASE_RADIUS_A * math.sin(angle), 3),
                    round(z, 3),
                )
                conf = 68.0
                region = f"g4_tetrad_tier_{tier + 1}"
            elif g4_first < idx < g4_last:
                # Propeller/lateral loop sitting cleanly outside G4 core radius
                frac = (idx - g4_first) / max(1, g4_last - g4_first)
                angle = frac * 2.0 * math.pi + 0.35
                rad_c4 = G4_C4_RADIUS_A + 4.8
                z = (idx % 3) * G4_TETRAD_RISE_A + 1.2
                p_xyz = (round((rad_c4 + 1.1) * math.cos(angle), 3), round((rad_c4 + 1.1) * math.sin(angle), 3), round(z - 0.4, 3))
                c4_xyz = (round(rad_c4 * math.cos(angle), 3), round(rad_c4 * math.sin(angle), 3), round(z, 3))
                b_xyz = (round((rad_c4 - 2.2) * math.cos(angle), 3), round((rad_c4 - 2.2) * math.sin(angle), 3), round(z, 3))
                conf = 48.0
                region = "g4_loop"
            else:
                # Flanking stem or tail below/above G4 core
                rel = (idx - g4_first) if idx < g4_first else (idx - g4_last + 4)
                angle = rel * A_FORM_TWIST_RAD
                z = rel * A_FORM_RISE_A - (4.5 if idx < g4_first else 0.0)
                p_xyz = (round(A_FORM_P_RADIUS_A * math.cos(angle), 3), round(A_FORM_P_RADIUS_A * math.sin(angle), 3), round(z - 0.5, 3))
                c4_xyz = (round(A_FORM_C4_RADIUS_A * math.cos(angle), 3), round(A_FORM_C4_RADIUS_A * math.sin(angle), 3), round(z, 3))
                b_xyz = (round(A_FORM_BASE_RADIUS_A * math.cos(angle), 3), round(A_FORM_BASE_RADIUS_A * math.sin(angle), 3), round(z, 3))
                conf = 62.0 if idx in pair_map else 44.0
                region = "flanking_stem" if idx in pair_map else "flanking_tail"

            beads.append(
                {
                    "res_index_1based": idx + 1,
                    "base": base,
                    "paired_with_1based": (pair_map[idx] + 1) if idx in pair_map else None,
                    "region": region,
                    "confidence_0_100": conf,
                    "P": p_xyz,
                    "C4_prime": c4_xyz,
                    "N_base": b_xyz,
                }
            )
    else:
        # Build canonical A-form coordinates keyed by 5' stem steps so paired strands face cleanly
        # Assign each 5' stem base (i < j) a sequential helical rung index
        five_prime_paired = sorted(i for i, j in pairs if i < j)
        rung_of: dict[int, int] = {}
        for rung_idx, i in enumerate(five_prime_paired):
            rung_of[i] = rung_idx
            rung_of[pair_map[i]] = rung_idx

        max_rung = max(rung_of.values(), default=0)
        # Identify contiguous unpaired runs to place clean semicircular hairpin loops or flanking helices
        placed: dict[int, tuple[tuple[float, float, float], tuple[float, float, float], tuple[float, float, float], float, str]] = {}
        for i in range(n):
            if i in pair_map:
                j = pair_map[i]
                rung = rung_of[i]
                is_five = i < j
                theta = rung * A_FORM_TWIST_RAD + (0.0 if is_five else math.radians(150.0))
                z = rung * A_FORM_RISE_A
                p_xyz = (
                    round(A_FORM_P_RADIUS_A * math.cos(theta), 3),
                    round(A_FORM_P_RADIUS_A * math.sin(theta), 3),
                    round(z + (-0.55 if is_five else 0.55), 3),
                )
                c4_xyz = (
                    round(A_FORM_C4_RADIUS_A * math.cos(theta), 3),
                    round(A_FORM_C4_RADIUS_A * math.sin(theta), 3),
                    round(z, 3),
                )
                b_xyz = (
                    round(A_FORM_BASE_RADIUS_A * math.cos(theta), 3),
                    round(A_FORM_BASE_RADIUS_A * math.sin(theta), 3),
                    round(z, 3),
                )
                placed[i] = (p_xyz, c4_xyz, b_xyz, 74.0, "a_form_stem")

        # Place unpaired stretches smoothly between anchor endpoints or as flanking single-stranded helices
        i = 0
        while i < n:
            if i in placed:
                i += 1
                continue
            start = i
            while i < n and i not in placed:
                i += 1
            end = i - 1
            seg_len = end - start + 1
            left_anchor = start - 1 if start > 0 and (start - 1) in placed else None
            right_anchor = end + 1 if (end + 1) < n and (end + 1) in placed else None

            if left_anchor is not None and right_anchor is not None and pair_map.get(left_anchor) == right_anchor:
                # Hairpin loop bridging closing base pair (left_anchor, right_anchor)
                _, lc4, _, _, _ = placed[left_anchor]
                _, rc4, _, _, _ = placed[right_anchor]
                mx = 0.5 * (lc4[0] + rc4[0])
                my = 0.5 * (lc4[1] + rc4[1])
                mz = 0.5 * (lc4[2] + rc4[2])
                dx = rc4[0] - lc4[0]
                dy = rc4[1] - lc4[1]
                chord = math.hypot(dx, dy) or 1.0
                # Arch apex rises cleanly along +Z above closing base pair; extra loop length increases radius
                arch_h = max(4.2, 1.35 * seg_len)
                ux, uy = dx / chord, dy / chord
                nx, ny = -uy, ux
                for k, idx in enumerate(range(start, end + 1)):
                    t = (k + 1) / (seg_len + 1)
                    phi = math.pi * t
                    # Smooth 3D semicircle arching upward in +Z and slightly outward along normal
                    cx = lc4[0] + dx * t + nx * (2.6 * math.sin(phi))
                    cy = lc4[1] + dy * t + ny * (2.6 * math.sin(phi))
                    cz = mz + arch_h * math.sin(phi)
                    px = cx + nx * 1.15
                    py = cy + ny * 1.15
                    pz = cz + 0.9 * math.sin(phi)
                    bx = cx - nx * 2.1 + (mx - cx) * 0.2
                    by = cy - ny * 2.1 + (my - cy) * 0.2
                    bz = cz - 0.8
                    conf = 62.0 if seg_len == 4 else 52.0
                    placed[idx] = (
                        (round(px, 3), round(py, 3), round(pz, 3)),
                        (round(cx, 3), round(cy, 3), round(cz, 3)),
                        (round(bx, 3), round(by, 3), round(bz, 3)),
                        conf,
                        "hairpin_loop",
                    )
            else:
                # Flanking tail, bulge, or internal/multiloop segment: place cleanly outside stem envelope
                z_all = [v[1][2] for v in placed.values()] if placed else [0.0]
                z_min_stem = min(z_all)
                z_max_stem = max(z_all)
                is_internal = (left_anchor is not None) and (right_anchor is not None)
                is_5p_flank = (left_anchor is None) and (right_anchor is not None)
                if is_internal:
                    # Bulge/internal loop arches smoothly outside stem cylinder (r_c4 = 14.5 A)
                    z_start = placed[left_anchor][1][2]  # type: ignore[index]
                    z_end = placed[right_anchor][1][2]  # type: ignore[index]
                    for k, idx in enumerate(range(start, end + 1)):
                        t = (k + 1) / (seg_len + 1)
                        theta = (idx * A_FORM_TWIST_RAD) + math.radians(75.0)
                        z = z_start + (z_end - z_start) * t + (k * 1.1)
                        rc4 = A_FORM_C4_RADIUS_A + 5.6
                        rp = rc4 + 1.1
                        rb = rc4 - 2.4
                        placed[idx] = (
                            (round(rp * math.cos(theta), 3), round(rp * math.sin(theta), 3), round(z - 0.4, 3)),
                            (round(rc4 * math.cos(theta), 3), round(rc4 * math.sin(theta), 3), round(z, 3)),
                            (round(rb * math.cos(theta), 3), round(rb * math.sin(theta), 3), round(z, 3)),
                            48.0,
                            "internal_or_bulge_loop",
                        )
                elif is_5p_flank:
                    # Extend cleanly below z_min_stem
                    for k, idx in enumerate(range(start, end + 1)):
                        step = seg_len - k
                        theta = -step * A_FORM_TWIST_RAD
                        z = z_min_stem - step * A_FORM_RISE_A - 1.5
                        placed[idx] = (
                            (round(A_FORM_P_RADIUS_A * math.cos(theta), 3), round(A_FORM_P_RADIUS_A * math.sin(theta), 3), round(z - 0.4, 3)),
                            (round(A_FORM_C4_RADIUS_A * math.cos(theta), 3), round(A_FORM_C4_RADIUS_A * math.sin(theta), 3), round(z, 3)),
                            (round(A_FORM_BASE_RADIUS_A * math.cos(theta), 3), round(A_FORM_BASE_RADIUS_A * math.sin(theta), 3), round(z, 3)),
                            46.0,
                            "unpaired_flank",
                        )
                else:
                    # 3' flank or fully single-stranded RNA: extend cleanly above z_max_stem (or from 0)
                    base_z = (z_max_stem + 3.2) if placed else 0.0
                    for k, idx in enumerate(range(start, end + 1)):
                        theta = (max_rung + k + 1) * A_FORM_TWIST_RAD
                        z = base_z + k * A_FORM_RISE_A
                        placed[idx] = (
                            (round(A_FORM_P_RADIUS_A * math.cos(theta), 3), round(A_FORM_P_RADIUS_A * math.sin(theta), 3), round(z - 0.4, 3)),
                            (round(A_FORM_C4_RADIUS_A * math.cos(theta), 3), round(A_FORM_C4_RADIUS_A * math.sin(theta), 3), round(z, 3)),
                            (round(A_FORM_BASE_RADIUS_A * math.cos(theta), 3), round(A_FORM_BASE_RADIUS_A * math.sin(theta), 3), round(z, 3)),
                            46.0,
                            "unpaired_flank",
                        )

        for idx, base in enumerate(seq):
            p_xyz, c4_xyz, b_xyz, conf, region = placed[idx]
            beads.append(
                {
                    "res_index_1based": idx + 1,
                    "base": base,
                    "paired_with_1based": (pair_map[idx] + 1) if idx in pair_map else None,
                    "region": region,
                    "confidence_0_100": conf,
                    "P": p_xyz,
                    "C4_prime": c4_xyz,
                    "N_base": b_xyz,
                }
            )

    # Deterministic coarse-grained steric overlap relaxation (relieves any multi-stem/loop C4' pair < 3.6 A)
    min_sep = 3.6
    for _ in range(8):
        moved = False
        nb = len(beads)
        for i in range(nb):
            ci = beads[i]["C4_prime"]
            for j in range(i + 2, nb):
                cj = beads[j]["C4_prime"]
                dx = cj[0] - ci[0]
                dy = cj[1] - ci[1]
                dz = cj[2] - ci[2]
                dist = math.sqrt(dx * dx + dy * dy + dz * dz)
                if dist < min_sep:
                    moved = True
                    if dist < 1e-6:
                        ux, uy, uz = 0.0, 0.0, 1.0
                    else:
                        ux, uy, uz = dx / dist, dy / dist, dz / dist
                    push = 0.52 * (min_sep - dist)
                    for key in ("P", "C4_prime", "N_base"):
                        pi = beads[i][key]
                        pj = beads[j][key]
                        beads[i][key] = (round(pi[0] - ux * push, 3), round(pi[1] - uy * push, 3), round(pi[2] - uz * push, 3))
                        beads[j][key] = (round(pj[0] + ux * push, 3), round(pj[1] + uy * push, 3), round(pj[2] + uz * push, 3))
                    ci = beads[i]["C4_prime"]
        if not moved:
            break

    return beads, topology


def _geometry_metrics_from_beads(beads: list[dict[str, Any]]) -> dict[str, Any]:
    """Compute radius of gyration, end-to-end distance, and coarse-grained steric clash audit."""
    if not beads:
        return {
            "n_nucleotides": 0,
            "radius_of_gyration_a": 0.0,
            "end_to_end_distance_a": 0.0,
            "min_nonbonded_c4_distance_a": None,
            "coarse_clash_count_lt_2p5a": 0,
            "mean_confidence_0_100": 0.0,
        }
    c4s = [b["C4_prime"] for b in beads]
    n = len(c4s)
    cx = sum(p[0] for p in c4s) / n
    cy = sum(p[1] for p in c4s) / n
    cz = sum(p[2] for p in c4s) / n
    rg = math.sqrt(sum((p[0] - cx) ** 2 + (p[1] - cy) ** 2 + (p[2] - cz) ** 2 for p in c4s) / n)
    ree = math.sqrt(
        (c4s[-1][0] - c4s[0][0]) ** 2
        + (c4s[-1][1] - c4s[0][1]) ** 2
        + (c4s[-1][2] - c4s[0][2]) ** 2
    )
    min_d: float | None = None
    clashes = 0
    for i in range(n):
        xi, yi, zi = c4s[i]
        for j in range(i + 2, n):
            xj, yj, zj = c4s[j]
            d = math.sqrt((xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2)
            if min_d is None or d < min_d:
                min_d = d
            if d < 2.5:
                clashes += 1
    mean_conf = sum(float(b["confidence_0_100"]) for b in beads) / n
    return {
        "n_nucleotides": n,
        "radius_of_gyration_a": round(rg, 3),
        "end_to_end_distance_a": round(ree, 3),
        "min_nonbonded_c4_distance_a": round(min_d, 3) if min_d is not None else None,
        "coarse_clash_count_lt_2p5a": clashes,
        "mean_confidence_0_100": round(mean_conf, 2),
    }


def beads_to_pdb_text(
    beads: list[dict[str, Any]],
    *,
    title: str,
    chain_id: str = "A",
) -> str:
    """Serialize 3-bead/nt coarse-grained RNA coordinates to valid standard PDB format."""
    lines = [
        f"TITLE     {title[:70]}",
        "REMARK   1 COARSE-GRAINED 3-BEAD/NT (P, C4', N_BASE) PREDICTED DESCRIPTOR ONLY",
        "REMARK   2 NOT AN ALL-ATOM EXPERIMENTAL STRUCTURE; B-FACTOR = HEURISTIC CONFIDENCE",
    ]
    serial = 1
    for b in beads:
        res_seq = int(b["res_index_1based"])
        base = str(b["base"]).upper()
        bf = float(b["confidence_0_100"])
        n_atom = "N9" if base in ("A", "G") else "N1"
        for atom_name, key, elem in ((" P  ", "P", "P"), (" C4'", "C4_prime", "C"), (f" {n_atom:<3}", "N_base", "N")):
            x, y, z = b[key]
            lines.append(
                f"ATOM  {serial:5d} {atom_name} {base:>3s} {chain_id:1s}{res_seq:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{bf:6.2f}          {elem:>2s}"
            )
            serial += 1
    lines.append("END")
    return "\n".join(lines) + "\n"


def _select_long_rna_windows(seq: str, modality: str) -> list[dict[str, Any]]:
    """Partition an RNA construct > 320 nt into bounded <= 120 nt functional windows."""
    n = len(seq)
    win = MAX_WINDOW_FOLD_NT
    windows: list[dict[str, Any]] = []
    # 1. 5' leader / UTR / Kozak / start window
    w1_end = min(n, win)
    windows.append(
        {
            "window_id": "5prime_leader_kozak_or_pie",
            "start_1based": 1,
            "end_1based": w1_end,
            "subsequence": seq[0:w1_end],
            "biological_role": "5'-UTR / Kozak translation initiation or PIE/IRES leader accessibility",
        }
    )
    # 2. Central CDS / IRES / subgenomic core window
    mid_start = max(0, (n // 2) - (win // 2))
    mid_end = min(n, mid_start + win)
    windows.append(
        {
            "window_id": "central_cds_or_ires_core",
            "start_1based": mid_start + 1,
            "end_1based": mid_end,
            "subsequence": seq[mid_start:mid_end],
            "biological_role": f"Central structured domain proxy ({modality})",
        }
    )
    # 3. 3' terminal / 3'UTR / poly(A) junction window
    w3_start = max(0, n - win)
    windows.append(
        {
            "window_id": "3prime_utr_or_junction",
            "start_1based": w3_start + 1,
            "end_1based": n,
            "subsequence": seq[w3_start:n],
            "biological_role": "3'-UTR / poly(A) junction / circularization junction stability proxy",
        }
    )
    return windows


def predict_rna_3d_descriptor(
    *,
    sequence: str,
    human_target: str,
    indication: str,
    modality: str = "aptamer",
    modifications_summary: str = "",
    construct_id: str = "RNA-CONSTRUCT",
    probe_biomolcraft: bool = False,
    include_pdb_text: bool = True,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Build a scale-separated 3D coarse-grained RNA descriptor with AD, abstention & uncertainty."""
    # // SCOPE-GUARD: Enforce WP-01 allowlist before any structural computation
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    rna = sanitize_rna(sequence)
    if not rna:
        raise ValueError("Empty RNA/DNA sequence after sanitization.")

    mod_limits = _detect_mod_limitations(modifications_summary, modality, sequence)
    n = len(rna)

    # Strict scale separation record (WP-11 CanonicalRnaFoldingAdapter for Turner-2004)
    if n > MAX_FULL_3D_RNA_NT:
        # Full-length 3D ABSTENTION (> 320 nt) + bounded functional windows
        windows_raw = _select_long_rna_windows(rna, modality)
        window_results: list[dict[str, Any]] = []
        for w in windows_raw:
            t_res = fold_turner2004(w["subsequence"], max_len=MAX_WINDOW_FOLD_NT)
            beads, topo = _build_cg_rna_beads(t_res.sequence, t_res.pairs, t_res.g_quadruplex_motifs)
            geom = _geometry_metrics_from_beads(beads)
            window_results.append(
                {
                    "window_id": w["window_id"],
                    "start_1based": w["start_1based"],
                    "end_1based": w["end_1based"],
                    "biological_role": w["biological_role"],
                    "length_nt": len(w["subsequence"]),
                    "turner_2004_kcal_mol": t_res.mfe_kcal_mol,
                    "dot_bracket": t_res.dot_bracket,
                    "paired_fraction_pct": t_res.paired_fraction_pct,
                    "g4_motif_count": len(t_res.g_quadruplex_motifs),
                    "topology_class": topo,
                    "geometry": geom,
                }
            )
        ad_notes = [
            f"Construct length {n} nt exceeds full-length 3D AD limit ({MAX_FULL_3D_RNA_NT} nt); full-length 3D abstained.",
            f"Evaluated {len(window_results)} bounded <= {MAX_WINDOW_FOLD_NT} nt functional windows (windowed_domain_proxy_only=True).",
            "Long-range (>120 nt) tertiary/base-pair contacts, pseudoknots, and Mg2+ folding are NOT modeled.",
        ]
        if mod_limits:
            ad_notes.append(f"Unparameterized modified chemistries/motifs detected: {mod_limits}.")

        bm_2d = (
            _probe_biomolcraft_2d_scale(rna)
            if probe_biomolcraft
            else {
                "scale": "biomolcraft_inhouse_2d",
                "abstain": True,
                "ad_status": "out_of_domain",
                "reason": f"Length {n} nt > {MAX_FULL_3D_RNA_NT} nt BiomolCraft AD limit.",
            }
        )
        out: dict[str, Any] = {
            "schema_version": "craftbio-wp12-rna-3d-descriptor/1.0",
            "construct_id": construct_id,
            "human_target": scope_res.target,
            "indication": scope_res.indication,
            "modality": modality,
            "evidence_type": "predicted",
            "calibration_status": "uncalibrated_pending_wp02",
            "method": "craftbio_struct.rna_3d (3-bead/nt coarse-grained descriptor guided by Turner-2004 2D)",
            "method_version": "1.0.0",
            "full_length_nt": n,
            "full_length_3d_abstain": True,
            "windowed_domain_proxy_only": True,
            "ad_status": "out_of_domain",
            "abstain": True,
            "unparameterized_modifications": mod_limits,
            "energy_scales_separated": {
                "turner_2004_kcal_mol": {
                    "engine": "craftbio_rna.turner2004",
                    "scope": "bounded_windows_only",
                    "window_mfe_kcal_mol": {w["window_id"]: w["turner_2004_kcal_mol"] for w in window_results},
                },
                "biomolcraft_inhouse_2d": bm_2d,
                "coarse_grained_3d_descriptor": {
                    "engine": "craftbio_struct.rna_3d",
                    "status": "abstained_full_length_windowed_proxy",
                    "note": "Coarse-grained geometric descriptor only; NOT an all-atom 3D energy.",
                },
            },
            "windows": window_results,
            "pdb_text": None,
            "pdb_sha256": None,
            "uncertainty": {
                "level": "unquantified",
                "summary": (
                    f"Full-length 3D folding abstained ({n} nt > {MAX_FULL_3D_RNA_NT} nt AD limit); "
                    "only local <=120 nt functional windows modeled without long-range tertiary contacts, Mg2+, or m1Psi DeltaG."
                ),
                "applicability_domain_status": "out_of_domain",
            },
            "limitations": ad_notes,
        }
        out["descriptor_sha256"] = canonical_sha256_hex(out)
        return out

    # Full-length <= 320 nt: run WP-11 CanonicalRnaFoldingAdapter (Turner-2004) + coarse-grained 3D build
    t_env = CanonicalRnaFoldingAdapter.fold_turner2004(
        sequence=rna,
        target=scope_res.target,
        indication=scope_res.indication,
        modality=modality,
        allowlist_path=allowlist_path,
    )
    t_res = fold_turner2004(rna, max_len=max(160, min(n, MAX_FULL_3D_RNA_NT)))
    beads, topo = _build_cg_rna_beads(t_res.sequence, t_res.pairs, t_res.g_quadruplex_motifs)
    geom = _geometry_metrics_from_beads(beads)
    pdb_text = beads_to_pdb_text(
        beads,
        title=f"{construct_id} ({scope_res.target}/{scope_res.indication}, {topo})",
    )
    pdb_sha = canonical_sha256_hex({"pdb_text": pdb_text})

    bm_2d = (
        _probe_biomolcraft_2d_scale(rna)
        if probe_biomolcraft
        else {
            "scale": "biomolcraft_inhouse_2d",
            "available": True,
            "probed": False,
            "note": "BiomolCraft 2D scale kept strictly separate from Turner-2004 kcal/mol and 3D coarse-grained geometry.",
        }
    )

    ad_status = "borderline" if (mod_limits or t_res.truncated) else "in_domain"
    abstain = bool(t_res.truncated)
    conf_penalty = min(22.0, 6.0 * len(mod_limits))
    adj_conf = round(max(20.0, geom["mean_confidence_0_100"] - conf_penalty), 2)

    limitations = [
        "Coarse-grained 3-bead/nt (P, C4', N_base) geometric descriptor guided by Turner-2004 2D pairings; NOT all-atom de novo tertiary prediction (FARFAR2/AlphaFold3/Boltz-2).",
        "Pseudoknots and explicit Mg2+/K+ tertiary coordination are NOT modeled.",
    ]
    if mod_limits:
        limitations.append(
            f"Unparameterized chemical modifications/motifs ({', '.join(mod_limits)}) are not parameterized in Turner-2004 or coarse-grained coordinates -> ad_status='borderline'."
        )
    if t_res.truncated:
        limitations.append(f"Sequence truncated from {n} nt to {t_res.folded_len} nt for Zuker folding -> abstain=True.")

    out = {
        "schema_version": "craftbio-wp12-rna-3d-descriptor/1.0",
        "construct_id": construct_id,
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "modality": modality,
        "evidence_type": "predicted",
        "calibration_status": "uncalibrated_pending_wp02",
        "method": "craftbio_struct.rna_3d (3-bead/nt coarse-grained descriptor guided by Turner-2004 2D)",
        "method_version": "1.0.0",
        "full_length_nt": n,
        "full_length_3d_abstain": abstain,
        "windowed_domain_proxy_only": False,
        "ad_status": ad_status,
        "abstain": abstain,
        "topology_class": topo,
        "unparameterized_modifications": mod_limits,
        "turner_2004_canonical_envelope_sha256": t_env["content_sha256"],
        "energy_scales_separated": {
            "turner_2004_kcal_mol": {
                "engine": "craftbio_rna.turner2004",
                "mfe_kcal_mol": t_res.mfe_kcal_mol,
                "dot_bracket": t_res.dot_bracket,
                "paired_fraction_pct": t_res.paired_fraction_pct,
                "max_stem_bp": t_res.max_stem_bp,
                "hairpin_count": t_res.hairpin_count,
                "g_quadruplex_motifs": t_res.g_quadruplex_motifs,
            },
            "biomolcraft_inhouse_2d": bm_2d,
            "coarse_grained_3d_descriptor": {
                "engine": "craftbio_struct.rna_3d",
                "representation": "3-bead/nt PDB (P, C4', N9/N1)",
                "adjusted_confidence_0_100": adj_conf,
                "geometry": geom,
                "note": "Geometric descriptor only; NEVER conflated with Turner-2004 kcal/mol or BiomolCraft 2D stacking scale.",
            },
        },
        "base_pairs_1based": [[i + 1, j + 1] for i, j in t_res.pairs],
        "beads": beads,
        "pdb_text": pdb_text if include_pdb_text else None,
        "pdb_sha256": pdb_sha,
        "uncertainty": {
            "level": "high" if mod_limits else "moderate",
            "summary": (
                f"Coarse-grained 3D RNA descriptor ({topo}, Rg={geom['radius_of_gyration_a']} A, "
                f"clashes={geom['coarse_clash_count_lt_2p5a']}, adj_conf={adj_conf}/100); predicted only, uncalibrated_pending_wp02."
            ),
            "applicability_domain_status": ad_status,
        },
        "limitations": limitations,
    }
    out["descriptor_sha256"] = canonical_sha256_hex({k: v for k, v in out.items() if k != "pdb_text"})
    return out


def predict_peptide_3d_descriptor(
    *,
    sequence_or_helm: str,
    human_target: str,
    indication: str,
    modality: str = "peptide_linear",
    modifications_summary: str = "",
    construct_id: str = "PEP-CONSTRUCT",
    use_biomolcraft_cli: bool = True,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Build a 3D peptide backbone descriptor (BiomolCraft alpha-helix/GBSA/ANM or deterministic C-alpha fallback)."""
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    aa, helm_noncanon = _extract_canonical_peptide_aa(sequence_or_helm)
    if len(aa) < 4:
        raise ValueError(f"Peptide '{construct_id}' has < 4 canonical amino-acid backbone positions.")

    mod_limits = sorted(set(helm_noncanon + _detect_mod_limitations(modifications_summary, modality, sequence_or_helm)))
    is_cyclic = "cycl" in f"{modality} {modifications_summary} {sequence_or_helm}".lower()

    # Deterministic C-alpha ideal alpha-helix (or cyclic ring) coordinates
    n = len(aa)
    ca_coords: list[tuple[float, float, float]] = []
    if is_cyclic:
        # Cyclic backbone ring of radius R = n * 3.8 / (2*pi)
        r_ring = max(3.5, (n * 3.8) / (2.0 * math.pi))
        for i in range(n):
            ang = (2.0 * math.pi * i) / n
            ca_coords.append((round(r_ring * math.cos(ang), 3), round(r_ring * math.sin(ang), 3), round(0.4 * math.sin(2 * ang), 3)))
        topo = "coarse_cyclic_ring_descriptor"
    else:
        # Canonical alpha-helix: 3.6 res/turn (100 deg), rise 1.5 A/res, radius 2.3 A
        for i in range(n):
            ang = math.radians(100.0 * i)
            ca_coords.append((round(2.3 * math.cos(ang), 3), round(2.3 * math.sin(ang), 3), round(1.5 * i, 3)))
        topo = "alpha_helix_template_descriptor"

    cx = sum(p[0] for p in ca_coords) / n
    cy = sum(p[1] for p in ca_coords) / n
    cz = sum(p[2] for p in ca_coords) / n
    rg = round(math.sqrt(sum((p[0] - cx) ** 2 + (p[1] - cy) ** 2 + (p[2] - cz) ** 2 for p in ca_coords) / n), 3)
    ree = round(
        math.sqrt(
            (ca_coords[-1][0] - ca_coords[0][0]) ** 2
            + (ca_coords[-1][1] - ca_coords[0][1]) ** 2
            + (ca_coords[-1][2] - ca_coords[0][2]) ** 2
        ),
        3,
    )

    biomol_gbsa: dict[str, Any] = {"invoked": False}
    exe = shutil.which("biomolcraft-cli") if use_biomolcraft_cli else None
    if exe and not is_cyclic and len(aa) <= 80:
        try:
            with tempfile.TemporaryDirectory(prefix="cb_wp12_pep_") as td:
                pdb_p = Path(td) / "pep.pdb"
                p1 = subprocess.run(
                    [exe, "build", "--kind", "helix", "--seq", aa, "--out-pdb", str(pdb_p)],
                    capture_output=True,
                    text=True,
                    timeout=10,
                    check=False,
                )
                if p1.returncode == 0 and pdb_p.is_file():
                    p2 = subprocess.run(
                        [exe, "gbsa", "--pdb", str(pdb_p), "--json"],
                        capture_output=True,
                        text=True,
                        timeout=10,
                        check=False,
                    )
                    if p2.returncode == 0 and p2.stdout.strip():
                        gd = json.loads(p2.stdout)
                        ce = gd.get("complex_energy") or {}
                        dp = gd.get("dipole") or {}
                        biomol_gbsa = {
                            "invoked": True,
                            "tool": "biomolcraft-cli 1.3.0 (build helix + gbsa)",
                            "total_sasa_a2": ce.get("total_sasa_a2"),
                            "net_charge_e": dp.get("net_charge_e"),
                            "dipole_magnitude_debye": dp.get("dipole_magnitude_debye"),
                            "gbsa_total_kcal_uncalibrated": ce.get("total_kcal"),
                            "note": "Canonical L-aa ideal helix GB/SA template; does NOT parameterize non-canonical peptide chemistries.",
                        }
        except Exception as exc:
            biomol_gbsa = {"invoked": False, "reason": str(exc)}

    ad_status = "borderline" if mod_limits else "in_domain"
    conf = round(max(25.0, 68.0 - 7.0 * len(mod_limits)), 2)
    limitations = [
        "Template-based peptide 3D backbone descriptor (ideal alpha-helix or macrocyclic ring); NOT a GPCR co-folded complex.",
        "AdmetCraft QSAR and SeqCraft solubility remain HARD-EXCLUDED on peptides (WP-02 FAIL).",
    ]
    if mod_limits:
        limitations.append(
            f"Non-canonical peptide chemistry ({', '.join(mod_limits)}) is outside canonical L-aa template AD -> ad_status='borderline'."
        )

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp12-peptide-3d-descriptor/1.0",
        "construct_id": construct_id,
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "modality": modality,
        "evidence_type": "predicted",
        "calibration_status": "uncalibrated_pending_wp02",
        "method": "craftbio_struct.rna_3d.predict_peptide_3d_descriptor + BiomolCraft helix/GBSA template",
        "method_version": "1.0.0",
        "canonical_backbone_length_aa": n,
        "canonical_aa_proxy": aa,
        "topology_class": topo,
        "ad_status": ad_status,
        "abstain": False,
        "unparameterized_modifications": mod_limits,
        "energy_scales_separated": {
            "turner_2004_kcal_mol": None,
            "biomolcraft_inhouse_2d": None,
            "coarse_grained_3d_descriptor": {
                "radius_of_gyration_a": rg,
                "end_to_end_distance_a": ree,
                "adjusted_confidence_0_100": conf,
                "biomolcraft_gbsa_template": biomol_gbsa,
            },
        },
        "ca_coords": ca_coords,
        "uncertainty": {
            "level": "high" if mod_limits else "moderate",
            "summary": (
                f"Peptide 3D template descriptor ({topo}, n={n} aa, Rg={rg} A, adj_conf={conf}/100); "
                "predicted only, requires co-folding/SPR/NMR/cryo-EM."
            ),
            "applicability_domain_status": ad_status,
        },
        "limitations": limitations,
    }
    out["descriptor_sha256"] = canonical_sha256_hex(out)
    return out


def validate_reference_rna_motifs(*, allowlist_path: Any = None) -> dict[str, Any]:
    """Validate coarse-grained 3D RNA builder against canonical UUCG hairpin and synthetic benign G4 motifs."""
    # Synthetic benign motifs evaluated against allowlisted human targets solely as geometric self-checks
    hairpin = predict_rna_3d_descriptor(
        sequence="GGGCUUCGGCCC",
        human_target="FGF21",
        indication="MASLD",
        modality="mrna_linear",
        construct_id="REF-UUCG-HAIRPIN-SYNTH",
        include_pdb_text=True,
        allowlist_path=allowlist_path,
    )
    g4 = predict_rna_3d_descriptor(
        sequence="GGGUAGGGUAGGGUAGGG",
        human_target="VEGFA",
        indication="diabetes",
        modality="aptamer",
        construct_id="REF-G4-SYNTH",
        include_pdb_text=True,
        allowlist_path=allowlist_path,
    )
    hp_t = hairpin["energy_scales_separated"]["turner_2004_kcal_mol"]
    hp_g = hairpin["energy_scales_separated"]["coarse_grained_3d_descriptor"]["geometry"]
    g4_t = g4["energy_scales_separated"]["turner_2004_kcal_mol"]
    g4_g = g4["energy_scales_separated"]["coarse_grained_3d_descriptor"]["geometry"]

    checks = {
        "uucg_hairpin_4bp_stem": hp_t["max_stem_bp"] == 4 and hp_t["dot_bracket"] == "((((....))))",
        "uucg_hairpin_negative_mfe": hp_t["mfe_kcal_mol"] < -4.0,
        "uucg_hairpin_zero_cg_clashes": hp_g["coarse_clash_count_lt_2p5a"] == 0,
        "uucg_hairpin_compact_rg": 6.0 <= hp_g["radius_of_gyration_a"] <= 16.0,
        "g4_motif_detected": len(g4_t["g_quadruplex_motifs"]) >= 1,
        "g4_topology_selected": g4["topology_class"] == "g_quadruplex_stacked_tetrad_descriptor",
        "g4_zero_cg_clashes": g4_g["coarse_clash_count_lt_2p5a"] == 0,
    }
    return {
        "all_reference_checks_passed": all(checks.values()),
        "checks": checks,
        "uucg_hairpin_summary": {
            "dot_bracket": hp_t["dot_bracket"],
            "turner_mfe_kcal_mol": hp_t["mfe_kcal_mol"],
            "geometry": hp_g,
            "pdb_sha256": hairpin["pdb_sha256"],
        },
        "g4_summary": {
            "topology_class": g4["topology_class"],
            "g4_motifs": g4_t["g_quadruplex_motifs"],
            "geometry": g4_g,
            "pdb_sha256": g4["pdb_sha256"],
        },
    }
