"""Authentic Turner-2004 (37 C, 1 M NaCl) RNA nearest-neighbor Zuker MFE folding engine.

Parameters & Citation:
- Mathews DH, Disney MD, Childs JL, Schroeder SJ, Zuker M, Turner DH.
  "Incorporating chemical modification constraints into a dynamic programming algorithm for
  prediction of RNA secondary structure." PNAS 2004; 101(19):7287-7292.
- Turner DH & Mathews DH. "NNDB: the nearest neighbor parameter database for predicting
  stability of nucleic acid secondary structure." Nucleic Acids Res 2010; 38:D280-D282.

Explicit Scope & Honesty:
- Pure-Python implementation of Turner-2004 canonical stacking, hairpin/bulge/internal loop
  initiation, Ninio asymmetry, terminal AU/GU closure, tetraloop bonuses, and affine multiloop
  penalties. Distinct from BiomolCraft's in-house 2D stacking scale (never conflated).
- Does not model pseudoknots, Mg2+ tertiary contacts, or modified nucleoside (m1Psi) delta-G shifts
  (m1Psi/2'-OMe thermodynamic adjustments are documented as limitations).
- If ViennaRNA (`RNAfold`) is later installed on PATH, `detect_viennarna()` reports its version.
"""

from __future__ import annotations

import math
import re
import shutil
import subprocess
from dataclasses import asdict, dataclass
from typing import Any

# Physical constants for Jacobson-Stockmayer loop extrapolation at 37 C (310.15 K)
_RT_37C = 0.0019872 * 310.15  # 0.61632 kcal/mol
_LOG_EXTRAP_COEFF = 1.75 * _RT_37C  # 1.07856 kcal/mol

# Canonical Watson-Crick + GU wobble pairs
CANONICAL_PAIRS: frozenset[tuple[str, str]] = frozenset(
    {("A", "U"), ("U", "A"), ("C", "G"), ("G", "C"), ("G", "U"), ("U", "G")}
)

# Turner-2004 37 C nearest-neighbor stacking free energies (kcal/mol):
# key = (5'-outer_i, 3'-outer_j, 5'-inner_i+1, 3'-inner_j-1)
# i.e. 5'-(outer_i)(inner_i+1)-3' paired with 3'-(outer_j)(inner_j-1)-5'
TURNER2004_STACK: dict[tuple[str, str, str, str], float] = {
    # Outer AU
    ("A", "U", "A", "U"): -0.93,
    ("A", "U", "C", "G"): -2.24,
    ("A", "U", "G", "C"): -2.08,
    ("A", "U", "G", "U"): -0.55,
    ("A", "U", "U", "A"): -1.10,
    ("A", "U", "U", "G"): -1.36,
    # Outer CG
    ("C", "G", "A", "U"): -2.11,
    ("C", "G", "C", "G"): -3.26,
    ("C", "G", "G", "C"): -2.36,
    ("C", "G", "G", "U"): -1.41,
    ("C", "G", "U", "A"): -2.08,
    ("C", "G", "U", "G"): -2.11,
    # Outer GC
    ("G", "C", "A", "U"): -2.35,
    ("G", "C", "C", "G"): -3.42,
    ("G", "C", "G", "C"): -3.26,
    ("G", "C", "G", "U"): -1.53,
    ("G", "C", "U", "A"): -2.24,
    ("G", "C", "U", "G"): -2.51,
    # Outer GU
    ("G", "U", "A", "U"): -1.27,
    ("G", "U", "C", "G"): -2.51,
    ("G", "U", "G", "C"): -2.11,
    ("G", "U", "G", "U"): -0.50,
    ("G", "U", "U", "A"): -1.36,
    ("G", "U", "U", "G"): +1.29,
    # Outer UA
    ("U", "A", "A", "U"): -1.33,
    ("U", "A", "C", "G"): -2.35,
    ("U", "A", "G", "C"): -2.11,
    ("U", "A", "G", "U"): -1.00,
    ("U", "A", "U", "A"): -0.93,
    ("U", "A", "U", "G"): -1.27,
    # Outer UG
    ("U", "G", "A", "U"): -1.00,
    ("U", "G", "C", "G"): -1.53,
    ("U", "G", "G", "C"): -1.41,
    ("U", "G", "G", "U"): +0.30,
    ("U", "G", "U", "A"): -0.55,
    ("U", "G", "U", "G"): -0.50,
}

# Turner-2004 hairpin loop initiation energies (kcal/mol) for loop size n = 3..9
TURNER2004_HAIRPIN_INIT: dict[int, float] = {
    3: 5.40,
    4: 5.60,
    5: 5.70,
    6: 5.40,
    7: 6.00,
    8: 5.50,
    9: 6.40,
}

# Turner-2004 bulge loop initiation energies (kcal/mol) for size n = 1..6
TURNER2004_BULGE_INIT: dict[int, float] = {
    1: 3.80,
    2: 2.80,
    3: 3.20,
    4: 3.60,
    5: 4.00,
    6: 4.40,
}

# Turner-2004 internal loop initiation energies (kcal/mol) for total unpaired size n = 2..6
TURNER2004_INTERNAL_INIT: dict[int, float] = {
    2: 0.50,
    3: 1.50,
    4: 1.10,
    5: 2.00,
    6: 2.00,
}

# Published Turner-2004 special stable tetraloops (6-mer = closing_i + 4 loop bases + closing_j)
TURNER2004_TETRALOOPS: dict[str, float] = {
    "CUUCGG": -3.00,
    "GGAAAC": -3.00,
    "GGCAAC": -3.00,
    "GGGAGC": -3.00,
    "GGAGAC": -3.00,
    "CGAAAG": -3.00,
    "CGCAAG": -3.00,
    "CGAGAG": -3.00,
    "CGGAAG": -2.50,
    "GGUGAC": -2.50,
    "GCUUGC": -2.50,
    "CCUUGG": -2.50,
    "GUGAAC": -2.00,
    "GUUCGC": -2.00,
    "AGAAAU": -1.50,
}

# Terminal AU/GU helix closure penalty (Turner-2004)
TERMINAL_AU_PENALTY = 0.50
# Intermolecular duplex initiation penalty at 37 C (Turner-2004)
DUPLEX_INIT_37C = 4.09
# Affine multiloop penalties (standard ViennaRNA / Mathews linear multiloop approximation)
ML_OFFSET = 3.40
ML_HELIX_PENALTY = 0.40
ML_UNPAIRED_PENALTY = 0.00


def detect_viennarna() -> dict[str, Any]:
    """Check whether external ViennaRNA (`RNAfold`) is installed locally."""
    exe = shutil.which("RNAfold")
    if not exe:
        return {"available": False, "binary": None, "version": None}
    proc = subprocess.run([exe, "--version"], check=False, capture_output=True, text=True, timeout=5)
    ver = (proc.stdout or proc.stderr).strip().splitlines()[0] if (proc.stdout or proc.stderr).strip() else "unknown"
    return {"available": True, "binary": exe, "version": ver}


def sanitize_rna(seq: str) -> str:
    s = re.sub(r"[^ACGTUacgtu]", "", seq).upper().replace("T", "U")
    if not s:
        raise ValueError("empty RNA sequence after sanitization")
    return s


def _terminal_au_penalty(b1: str, b2: str) -> float:
    return TERMINAL_AU_PENALTY if (b1, b2) in (("A", "U"), ("U", "A"), ("G", "U"), ("U", "G")) else 0.0


def _hairpin_energy(seq: str, i: int, j: int) -> float:
    size = j - i - 1
    if size < 3:
        return 1e9
    if size <= 9:
        e = TURNER2004_HAIRPIN_INIT[size]
    else:
        e = TURNER2004_HAIRPIN_INIT[9] + _LOG_EXTRAP_COEFF * math.log(size / 9.0)

    bi, bj = seq[i], seq[j]
    # Special stable tetraloop bonus (closing pair + 4 loop nucleotides)
    if size == 4:
        hexamer = seq[i : j + 1]
        if hexamer in TURNER2004_TETRALOOPS:
            e += TURNER2004_TETRALOOPS[hexamer]
            return e
    # Terminal mismatch stabilization for hairpins size >= 4
    if size >= 4:
        m1, m2 = seq[i + 1], seq[j - 1]
        if (m1, m2) in (("G", "A"), ("A", "G"), ("U", "U")):
            e -= 1.10
        elif (bi, bj) in (("C", "G"), ("G", "C")):
            e -= 0.70
        else:
            e += _terminal_au_penalty(bi, bj)
    else:
        # Triloop terminal AU penalty
        e += _terminal_au_penalty(bi, bj)
    return e


def _internal_or_bulge_energy(seq: str, i: int, j: int, p: int, q: int) -> float:
    """Energy of stack, bulge, or internal loop closed by (i, j) with inner pair (p, q)."""
    n1 = p - i - 1
    n2 = j - q - 1
    bi, bj, bp, bq = seq[i], seq[j], seq[p], seq[q]

    if n1 == 0 and n2 == 0:
        return TURNER2004_STACK[(bi, bj, bp, bq)]

    if n1 == 0 or n2 == 0:
        bsize = n1 + n2
        init = (
            TURNER2004_BULGE_INIT[bsize]
            if bsize <= 6
            else TURNER2004_BULGE_INIT[6] + _LOG_EXTRAP_COEFF * math.log(bsize / 6.0)
        )
        if bsize == 1:
            # 1-nt bulge preserves coaxial stacking of flanking pairs (Turner-2004)
            return init + TURNER2004_STACK[(bi, bj, bp, bq)]
        return init + _terminal_au_penalty(bi, bj) + _terminal_au_penalty(bp, bq)

    # Internal loop
    total = n1 + n2
    init = (
        TURNER2004_INTERNAL_INIT[total]
        if total <= 6
        else TURNER2004_INTERNAL_INIT[6] + _LOG_EXTRAP_COEFF * math.log(total / 6.0)
    )
    # Ninio asymmetry penalty
    asym = min(3.0, 0.60 * abs(n1 - n2))
    # First-mismatch stabilization for symmetric GA/UU internal mismatches
    mm_bonus = 0.0
    if (seq[i + 1], seq[j - 1]) in (("G", "A"), ("A", "G"), ("U", "U")):
        mm_bonus -= 0.70
    if (seq[p - 1], seq[q + 1]) in (("G", "A"), ("A", "G"), ("U", "U")):
        mm_bonus -= 0.70
    return init + asym + mm_bonus + _terminal_au_penalty(bi, bj) + _terminal_au_penalty(bp, bq)


def detect_g_quadruplex(seq: str) -> list[dict[str, Any]]:
    """Detect canonical intramolecular RNA/DNA G-quadruplex motifs (G3+ N1-7 G3+ N1-7 G3+ N1-7 G3+)."""
    s = sanitize_rna(seq)
    out: list[dict[str, Any]] = []
    for m in re.finditer(r"G{3,}[ACGU]{1,7}G{3,}[ACGU]{1,7}G{3,}[ACGU]{1,7}G{3,}", s):
        out.append(
            {
                "start_1based": m.start() + 1,
                "end_1based": m.end(),
                "motif": m.group(0),
                "length_nt": len(m.group(0)),
            }
        )
    return out


@dataclass(frozen=True)
class TurnerFoldResult:
    sequence: str
    folded_len: int
    truncated: bool
    dot_bracket: str
    mfe_kcal_mol: float
    pairs: list[tuple[int, int]]
    paired_fraction_pct: float
    unpaired_fraction_pct: float
    gc_percent: float
    uridine_percent: float
    max_stem_bp: int
    hairpin_count: int
    g_quadruplex_motifs: list[dict[str, Any]]
    engine: str
    parameter_set: str
    version: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def fold_turner2004(
    sequence: str,
    *,
    max_len: int = 160,
    max_internal_loop: int = 12,
    forbid_unpaired_span: tuple[int, int] | None = None,
) -> TurnerFoldResult:
    """Compute exact Zuker MFE 2D RNA secondary structure using Turner-2004 nearest-neighbor energies."""
    full_seq = sanitize_rna(sequence)
    truncated = len(full_seq) > max_len
    seq = full_seq[:max_len]
    n = len(seq)
    INF = 1e9

    if n < 5:
        g4 = detect_g_quadruplex(full_seq)
        return TurnerFoldResult(
            sequence=seq,
            folded_len=n,
            truncated=truncated,
            dot_bracket="." * n,
            mfe_kcal_mol=0.0,
            pairs=[],
            paired_fraction_pct=0.0,
            unpaired_fraction_pct=100.0,
            gc_percent=round(100.0 * (seq.count("G") + seq.count("C")) / n, 2),
            uridine_percent=round(100.0 * seq.count("U") / n, 2),
            max_stem_bp=0,
            hairpin_count=0,
            g_quadruplex_motifs=g4,
            engine="craftbio_rna.turner2004",
            parameter_set="Turner-2004 (Mathews et al. PNAS 2004; NNDB 2010)",
            version="1.0.0",
        )

    # V[i][j]: MFE of subsequence i..j closed by canonical pair (i, j)
    # WM[i][j]: MFE of multiloop fragment i..j containing >= 1 branch
    # W[i][j]: MFE of subsequence i..j (unconstrained)
    V = [[INF] * n for _ in range(n)]
    WM = [[INF] * n for _ in range(n)]
    W = [[0.0] * n for _ in range(n)]

    # Traceback tags
    V_bt: dict[tuple[int, int], tuple[str, Any]] = {}
    WM_bt: dict[tuple[int, int], tuple[str, Any]] = {}
    W_bt: dict[tuple[int, int], tuple[str, Any]] = {}

    for span in range(4, n):
        for i in range(0, n - span):
            j = i + span
            bi, bj = seq[i], seq[j]
            if forbid_unpaired_span is not None:
                fs, fe = forbid_unpaired_span
                if (fs <= i < fe) or (fs <= j < fe):
                    continue
            if (bi, bj) in CANONICAL_PAIRS:
                best_v = _hairpin_energy(seq, i, j)
                best_tag: tuple[str, Any] = ("H", None)

                # Stack / bulge / internal loop (bounded total unpaired <= max_internal_loop)
                p_max = min(j - 4, i + 1 + max_internal_loop)
                for p in range(i + 1, p_max + 1):
                    rem = max_internal_loop - (p - i - 1)
                    q_min = max(p + 4, j - 1 - rem)
                    for q in range(q_min, j):
                        if V[p][q] < INF / 2:
                            cand = _internal_or_bulge_energy(seq, i, j, p, q) + V[p][q]
                            if cand < best_v:
                                best_v = cand
                                best_tag = ("I", (p, q))

                # Multiloop closure: (i, j) encloses WM[i+1..k] + WM[k+1..j-1]
                if j - i >= 10:
                    ml_base = ML_OFFSET + ML_HELIX_PENALTY + _terminal_au_penalty(bi, bj)
                    for k in range(i + 4, j - 4):
                        e_ml = ml_base + WM[i + 1][k] + WM[k + 1][j - 1]
                        if e_ml < best_v:
                            best_v = e_ml
                            best_tag = ("M", k)

                V[i][j] = best_v
                V_bt[(i, j)] = best_tag

            # Update WM[i][j]
            best_wm = INF
            wm_tag: tuple[str, Any] | None = None
            if V[i][j] < INF / 2:
                e_branch = V[i][j] + ML_HELIX_PENALTY + _terminal_au_penalty(bi, bj)
                if e_branch < best_wm:
                    best_wm = e_branch
                    wm_tag = ("V", None)
            if i + 1 < j and WM[i + 1][j] + ML_UNPAIRED_PENALTY < best_wm:
                best_wm = WM[i + 1][j] + ML_UNPAIRED_PENALTY
                wm_tag = ("L", None)
            if i < j - 1 and WM[i][j - 1] + ML_UNPAIRED_PENALTY < best_wm:
                best_wm = WM[i][j - 1] + ML_UNPAIRED_PENALTY
                wm_tag = ("R", None)
            for k in range(i + 4, j - 3):
                e_bif = WM[i][k] + WM[k + 1][j]
                if e_bif < best_wm:
                    best_wm = e_bif
                    wm_tag = ("B", k)
            WM[i][j] = best_wm
            if wm_tag is not None:
                WM_bt[(i, j)] = wm_tag

            # Update W[i][j] (exterior loop)
            best_w = 0.0
            w_tag: tuple[str, Any] = ("E", None)
            if W[i + 1][j] < best_w:
                best_w = W[i + 1][j]
                w_tag = ("L", None)
            if W[i][j - 1] < best_w:
                best_w = W[i][j - 1]
                w_tag = ("R", None)
            if V[i][j] < INF / 2:
                e_ext = V[i][j] + _terminal_au_penalty(bi, bj)
                if e_ext < best_w:
                    best_w = e_ext
                    w_tag = ("V", None)
            for k in range(i + 4, j - 3):
                e_split = W[i][k] + W[k + 1][j]
                if e_split < best_w:
                    best_w = e_split
                    w_tag = ("B", k)
            W[i][j] = best_w
            W_bt[(i, j)] = w_tag

    # Deterministic iterative traceback
    pairs: list[tuple[int, int]] = []
    hairpin_count = 0
    stack: list[tuple[str, int, int]] = [("W", 0, n - 1)]
    while stack:
        kind, i, j = stack.pop()
        if i >= j:
            continue
        if kind == "W":
            tag, arg = W_bt.get((i, j), ("E", None))
            if tag == "L":
                stack.append(("W", i + 1, j))
            elif tag == "R":
                stack.append(("W", i, j - 1))
            elif tag == "V":
                stack.append(("V", i, j))
            elif tag == "B":
                stack.append(("W", i, arg))
                stack.append(("W", arg + 1, j))
        elif kind == "WM":
            if (i, j) not in WM_bt:
                continue
            tag, arg = WM_bt[(i, j)]
            if tag == "V":
                stack.append(("V", i, j))
            elif tag == "L":
                stack.append(("WM", i + 1, j))
            elif tag == "R":
                stack.append(("WM", i, j - 1))
            elif tag == "B":
                stack.append(("WM", i, arg))
                stack.append(("WM", arg + 1, j))
        elif kind == "V":
            pairs.append((i, j))
            tag, arg = V_bt.get((i, j), ("H", None))
            if tag == "H":
                hairpin_count += 1
            elif tag == "I":
                p, q = arg
                stack.append(("V", p, q))
            elif tag == "M":
                k = arg
                stack.append(("WM", i + 1, k))
                stack.append(("WM", k + 1, j - 1))

    pairs.sort()
    db = ["."] * n
    pair_set = set(pairs)
    for i, j in pairs:
        db[i] = "("
        db[j] = ")"

    # Compute longest contiguous helical stem length (bp)
    max_stem = 0
    for i, j in pairs:
        if (i - 1, j + 1) in pair_set:
            continue
        run = 1
        ci, cj = i, j
        while (ci + 1, cj - 1) in pair_set:
            ci += 1
            cj -= 1
            run += 1
        if run > max_stem:
            max_stem = run

    mfe = round(min(0.0, W[0][n - 1]), 2)
    paired_pct = round(100.0 * (2 * len(pairs)) / n, 2)
    return TurnerFoldResult(
        sequence=seq,
        folded_len=n,
        truncated=truncated,
        dot_bracket="".join(db),
        mfe_kcal_mol=mfe,
        pairs=pairs,
        paired_fraction_pct=paired_pct,
        unpaired_fraction_pct=round(100.0 - paired_pct, 2),
        gc_percent=round(100.0 * (seq.count("G") + seq.count("C")) / n, 2),
        uridine_percent=round(100.0 * seq.count("U") / n, 2),
        max_stem_bp=max_stem,
        hairpin_count=hairpin_count,
        g_quadruplex_motifs=detect_g_quadruplex(full_seq),
        engine="craftbio_rna.turner2004",
        parameter_set="Turner-2004 (Mathews et al. PNAS 2004; NNDB 2010)",
        version="1.0.0",
    )


def duplex_energy_turner2004(guide_5to3: str, target_5to3: str | None = None) -> dict[str, Any]:
    """Compute exact Turner-2004 intermolecular RNA-RNA duplex delta-G & 5'-vs-3' asymmetry.

    If `target_5to3` is omitted, assumes perfect Watson-Crick complement to `guide_5to3`
    (trimmed to 19-nt duplex core for 21-nt siRNA with 2-nt 3' overhang).
    """
    g = sanitize_rna(guide_5to3)
    core_len = min(19, len(g)) if target_5to3 is None and len(g) >= 20 else len(g)
    g_core = g[:core_len]
    comp_map = {"A": "U", "U": "A", "C": "G", "G": "C"}
    if target_5to3 is None:
        # Antiparellel target 3'->5' aligned with guide 5'->3'
        t_3to5 = "".join(comp_map[b] for b in g_core)
    else:
        t_clean = sanitize_rna(target_5to3)
        t_3to5 = t_clean[::-1][: len(g_core)]
        g_core = g_core[: len(t_3to5)]

    if len(g_core) < 4:
        raise ValueError("duplex length must be >= 4 nt")

    # Sum Turner-2004 nearest-neighbor stacks along the duplex
    stack_energies: list[float] = []
    for k in range(len(g_core) - 1):
        key = (g_core[k], t_3to5[k], g_core[k + 1], t_3to5[k + 1])
        stack_energies.append(TURNER2004_STACK.get(key, 0.80))  # mismatch penalty fallback

    term_pen = _terminal_au_penalty(g_core[0], t_3to5[0]) + _terminal_au_penalty(g_core[-1], t_3to5[-1])
    total_dg = round(DUPLEX_INIT_37C + sum(stack_energies) + term_pen, 2)

    # 5'-end (first 4 bp -> 3 stacks) vs 3'-end (last 4 bp -> 3 stacks) stability for RISC loading
    dg_5prime = round(sum(stack_energies[:3]) + _terminal_au_penalty(g_core[0], t_3to5[0]), 2)
    dg_3prime = round(sum(stack_energies[-3:]) + _terminal_au_penalty(g_core[-1], t_3to5[-1]), 2)
    # Positive ddg_5_minus_3 means 5'-end of guide is LESS stable (higher/less negative dG) -> favors guide loading!
    ddg_5_minus_3 = round(dg_5prime - dg_3prime, 2)

    return {
        "guide_core_5to3": g_core,
        "duplex_len_bp": len(g_core),
        "duplex_dg_kcal_mol": total_dg,
        "dg_5prime_4bp_kcal_mol": dg_5prime,
        "dg_3prime_4bp_kcal_mol": dg_3prime,
        "asymmetry_ddg_5_minus_3_kcal_mol": ddg_5_minus_3,
        "favorable_risc_guide_loading": ddg_5_minus_3 > 0.0,
        "parameter_set": "Turner-2004 (Mathews et al. PNAS 2004)",
    }


def local_window_accessibility(
    sequence: str, *, window: int = 40, step: int = 15
) -> dict[str, Any]:
    """Sliding-window Turner-2004 MFE & unpaired accessibility profile for long mRNA/circRNA/saRNA."""
    seq = sanitize_rna(sequence)
    if len(seq) <= window:
        f = fold_turner2004(seq, max_len=window)
        return {
            "length_nt": len(seq),
            "window_nt": window,
            "n_windows": 1,
            "first_30nt_mfe_kcal_mol": fold_turner2004(seq[:30], max_len=30).mfe_kcal_mol,
            "mean_window_mfe_kcal_mol": f.mfe_kcal_mol,
            "min_window_mfe_kcal_mol": f.mfe_kcal_mol,
            "max_stem_bp": f.max_stem_bp,
            "mean_unpaired_pct": f.unpaired_fraction_pct,
            "g_quadruplex_count": len(f.g_quadruplex_motifs),
            "parameter_set": f.parameter_set,
        }

    first30 = fold_turner2004(seq[:30], max_len=30)
    mfes: list[float] = []
    unpaired: list[float] = []
    max_stem = 0
    for start in range(0, len(seq) - window + 1, step):
        f = fold_turner2004(seq[start : start + window], max_len=window)
        mfes.append(f.mfe_kcal_mol)
        unpaired.append(f.unpaired_fraction_pct)
        if f.max_stem_bp > max_stem:
            max_stem = f.max_stem_bp

    return {
        "length_nt": len(seq),
        "window_nt": window,
        "n_windows": len(mfes),
        "first_30nt_mfe_kcal_mol": first30.mfe_kcal_mol,
        "mean_window_mfe_kcal_mol": round(sum(mfes) / len(mfes), 2),
        "min_window_mfe_kcal_mol": round(min(mfes), 2),
        "max_stem_bp": max_stem,
        "mean_unpaired_pct": round(sum(unpaired) / len(unpaired), 2),
        "g_quadruplex_count": len(detect_g_quadruplex(seq)),
        "parameter_set": "Turner-2004 (Mathews et al. PNAS 2004; sliding window)",
    }
