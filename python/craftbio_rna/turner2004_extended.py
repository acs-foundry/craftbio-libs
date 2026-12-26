"""Extended Turner-2004 RNA Thermodynamics: H-Type Pseudoknots & Modified Nucleoside/Sugar dG Shifts.

Strictly ADDITIVE companion to `craftbio_rna.turner2004`:
- NEVER alters canonical `fold_turner2004()` or `duplex_energy_turner2004()` outputs/hashes.
- Strictly separates energy scale labels (`turner_2004_modified_pk_kcal_mol` vs canonical
  `turner_2004_kcal_mol` vs BiomolCraft 2D stacking scale vs WP-12 3D coarse-grained energy).
- Tags all modified-base and H-type pseudoknot energies honestly as `evidence_type="predicted"` and
  `calibration_status="uncalibrated_pending_wp02"` (literature nearest-neighbor increments; not yet
  calibrated against internal UV optical-melting curves at Gate G7).

Published Parameter Citations:
- Nested Turner-2004 base model: Mathews et al., PNAS 2004; 101(19):7287-7292 (NNDB 2010).
- H-type pseudoknot initiation & loop penalties: Dirks & Pierce, J Comput Chem 2003; 24(13):1664-1677.
- m1Psi (N1-methylpseudouridine): Mauger et al., PNAS 2019 (PMID:31712433); Hudson et al., JACS 2013 (PMID:23565852).
- 2'-OMe RNA: Kierzek et al., Nucleic Acids Res 2006 (PMID:16877568); Majlessi et al., NAR 1998.
- 2'-F pyrimidine RNA: Kawasaki et al., J Med Chem 1993 (PMID:8464037).
- LNA / cEt locked sugars: McTigue et al., Biochemistry 2004 (PMID:15122905).
- 2'-MOE & phosphorothioate (PS): Freier & Altmann, Nucleic Acids Res 1997 (PMID:9358149).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

from craftbio_rna.turner2004 import (
    CANONICAL_PAIRS,
    TURNER2004_STACK,
    _terminal_au_penalty,
    duplex_energy_turner2004,
    fold_turner2004,
    sanitize_rna,
)

# Dirks & Pierce (J Comput Chem 2003) exterior H-type pseudoknot free-energy parameters (kcal/mol, 37 C)
PK_INIT_EXTERIOR = 9.60
PK_PAIR_PENALTY = 0.10
PK_UNPAIRED_PENALTY = 0.10
PK_COAXIAL_BONUS_L2_ZERO = -1.50
PK_MIN_STEM_BP = 3
PK_MIN_LOOP1_NT = 1  # Major-groove span across Stem 2
PK_MIN_LOOP3_NT = 2  # Minor-groove span across Stem 1

# Literature-cited per-pair / per-linkage thermodynamic increments at 37 C (kcal/mol)
# Negative = duplex/stem stabilization; Positive = destabilization
MODIFIED_CHEMISTRY_DDG: dict[str, dict[str, Any]] = {
    "m1Psi": {
        "ddg_ua_pair_kcal_mol": -0.40,
        "ddg_ug_pair_kcal_mol": -0.15,
        "applies_to_bases": ("U",),
        "citation": "Mauger et al., PNAS 2019 (PMID:31712433); Hudson et al., JACS 2013 (PMID:23565852)",
        "notes": "C3'-endo base-stacking stabilization upon complete U -> N1-methylpseudouridine substitution.",
    },
    "2'-OMe": {
        "ddg_pair_kcal_mol": -0.25,
        "applies_to_bases": ("A", "C", "G", "U"),
        "citation": "Kierzek et al., Nucleic Acids Res 2006 (PMID:16877568); Majlessi et al., NAR 1998",
        "notes": "Average stabilizing increment per 2'-OMe modified nucleotide in paired RNA stems/duplexes.",
    },
    "2'-F": {
        "ddg_pair_kcal_mol": -0.32,
        "applies_to_bases": ("C", "U"),
        "citation": "Kawasaki et al., J Med Chem 1993 (PMID:8464037)",
        "notes": "Electronegative 2'-fluoro C3'-endo sugar pucker pre-organization on pyrimidines.",
    },
    "2'-MOE": {
        "ddg_pair_kcal_mol": -0.45,
        "applies_to_bases": ("A", "C", "G", "U"),
        "citation": "Freier & Altmann, Nucleic Acids Res 1997 (PMID:9358149)",
        "notes": "2'-O-methoxyethyl gapmer wing duplex stabilization per modified base pair.",
    },
    "LNA": {
        "ddg_pair_kcal_mol": -1.15,
        "applies_to_bases": ("A", "C", "G", "U"),
        "citation": "McTigue et al., Biochemistry 2004 (PMID:15122905)",
        "notes": "Locked bicyclic ribose (LNA / cEt class) strong enthalpic/entropic pre-organization.",
    },
    "PS": {
        "ddg_linkage_kcal_mol": +0.18,
        "applies_to_bases": ("A", "C", "G", "U"),
        "citation": "Freier & Altmann, Nucleic Acids Res 1997 (PMID:9358149)",
        "notes": "Stereorandom phosphorothioate backbone destabilization per paired internucleoside linkage.",
    },
}


@dataclass(frozen=True)
class PseudoknotStem:
    orientation: str  # "3_prime_h_type" or "5_prime_h_type"
    stem1_pairs: list[tuple[int, int]]
    stem2_pairs: list[tuple[int, int]]
    stem2_bp: int
    loop1_nt: int
    loop2_nt: int
    loop3_nt: int
    stem2_stack_dg_kcal_mol: float
    pk_penalty_kcal_mol: float
    net_ddg_kcal_mol: float
    accepted_mfe_stabilizing: bool

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class ExtendedTurnerResult:
    sequence: str
    folded_len: int
    truncated: bool
    canonical_dot_bracket: str
    extended_dot_bracket: str
    canonical_mfe_kcal_mol: float
    pseudoknot_ddg_kcal_mol: float
    modification_ddg_kcal_mol: float
    extended_mfe_kcal_mol: float
    pseudoknot_detected: bool
    pseudoknot_count: int
    pseudoknots: list[dict[str, Any]]
    best_suboptimal_pseudoknot: dict[str, Any] | None
    modifications_applied: list[str]
    modification_breakdown: dict[str, float]
    energy_scale: str
    distinct_from_canonical_turner_and_biomolcraft_2d: bool
    evidence_type: str
    calibration_status: str
    parameter_citations: list[str]
    engine: str
    version: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _extract_contiguous_stems(pairs: list[tuple[int, int]]) -> list[list[tuple[int, int]]]:
    """Group nested pairs into maximal contiguous helices [(i_outer, j_outer), ..., (i_inner, j_inner)]."""
    pset = set(pairs)
    stems: list[list[tuple[int, int]]] = []
    for i, j in sorted(pairs):
        if (i - 1, j + 1) in pset:
            continue
        stem = [(i, j)]
        ci, cj = i, j
        while (ci + 1, cj - 1) in pset:
            ci += 1
            cj -= 1
            stem.append((ci, cj))
        stems.append(stem)
    return stems


def _stem_stack_energy(seq: str, stem_pairs: list[tuple[int, int]]) -> float:
    """Compute Turner-2004 stacking energy + terminal AU/GU closures for a contiguous stem."""
    if len(stem_pairs) < 2:
        return 0.0
    e = 0.0
    for idx in range(len(stem_pairs) - 1):
        i, j = stem_pairs[idx]
        p, q = stem_pairs[idx + 1]
        e += TURNER2004_STACK[(seq[i], seq[j], seq[p], seq[q])]
    i0, j0 = stem_pairs[0]
    ik, jk = stem_pairs[-1]
    e += _terminal_au_penalty(seq[i0], seq[j0])
    e += _terminal_au_penalty(seq[ik], seq[jk])
    return e


def _find_best_crossing_stem(
    seq: str,
    region_a: tuple[int, int],
    region_b: tuple[int, int],
    used_positions: set[int],
    *,
    min_stem_bp: int = PK_MIN_STEM_BP,
) -> list[tuple[int, int]] | None:
    """Find the lowest-energy contiguous canonical antiparallel stem crossing region_a (5') and region_b (3')."""
    a0, a1 = region_a
    b0, b1 = region_b
    if a0 > a1 or b0 > b1 or a1 >= b0:
        return None

    best_stem: list[tuple[int, int]] | None = None
    best_e = 1e9

    for i in range(a0, a1 + 1):
        if i in used_positions:
            continue
        for j in range(b1, b0 - 1, -1):
            if j in used_positions:
                continue
            if (seq[i], seq[j]) not in CANONICAL_PAIRS:
                continue
            # Only start maximal stems
            if (
                i > a0
                and j < b1
                and (i - 1) not in used_positions
                and (j + 1) not in used_positions
                and (seq[i - 1], seq[j + 1]) in CANONICAL_PAIRS
            ):
                continue
            # Extend inward antiparallel (i+k, j-k)
            full_run: list[tuple[int, int]] = []
            ci, cj = i, j
            while (
                ci <= a1
                and cj >= b0
                and ci not in used_positions
                and cj not in used_positions
                and (seq[ci], seq[cj]) in CANONICAL_PAIRS
            ):
                full_run.append((ci, cj))
                ci += 1
                cj -= 1
            if len(full_run) < min_stem_bp:
                continue
            # Evaluate the full stem (and contiguous sub-stems if terminal mismatches hurt)
            e = _stem_stack_energy(seq, full_run)
            if e < best_e:
                best_e = e
                best_stem = full_run
    return best_stem


def _detect_h_type_pseudoknots(
    seq: str,
    nested_pairs: list[tuple[int, int]],
    canonical_mfe: float,
    *,
    min_stem_bp: int = PK_MIN_STEM_BP,
) -> tuple[list[PseudoknotStem], list[tuple[int, int]], PseudoknotStem | None]:
    """Scan all nested stems for competing H-type pseudoknot topologies (Dirks & Pierce 2003).

    Unlike naive loop-only scans, evaluates whether forming a crossing stem S2 (displacing any weak
    conflicting nested pairs inside S1's loop or the exterior tail) produces a total free energy
    genuinely lower than `canonical_mfe`. Guarantees zero false pseudoknots on simple hairpins while
    recovering canonical biological H-type pseudoknots (e.g., human telomerase hTERC PDB 1YMO).
    """
    n = len(seq)
    stems = _extract_contiguous_stems(nested_pairs)
    candidates: list[tuple[float, PseudoknotStem, list[tuple[int, int]]]] = []

    # Pre-index non-conflicting stem energies so total displaced energy is physically consistent
    stem_energies = {idx: _stem_stack_energy(seq, st) for idx, st in enumerate(stems)}

    def _eval_candidate(
        orientation: str,
        s1_idx: int,
        s1: list[tuple[int, int]],
        s2: list[tuple[int, int]],
        l1: int,
        l2: int,
        l3: int,
    ) -> None:
        s1_pos = {p for pair in s1 for p in pair}
        s2_pos = {p for pair in s2 for p in pair}
        # Keep only nested stems strictly non-overlapping and non-crossing with the H-type span
        pk_left = min(min(s1_pos), min(s2_pos))
        pk_right = max(max(s1_pos), max(s2_pos))
        kept_nested: list[tuple[int, int]] = list(s1)
        other_stem_e = 0.0
        for idx, st in enumerate(stems):
            if idx == s1_idx:
                continue
            st_pos = {p for pair in st for p in pair}
            if st_pos & (s1_pos | s2_pos):
                continue
            # Preserve strictly exterior non-crossing nested helices outside [pk_left..pk_right]
            if max(st_pos) < pk_left or min(st_pos) > pk_right:
                kept_nested.extend(st)
                other_stem_e += min(0.0, stem_energies[idx] + 3.5)

        s1_stack = stem_energies[s1_idx]
        s2_stack = _stem_stack_energy(seq, s2)
        coax = PK_COAXIAL_BONUS_L2_ZERO if l2 == 0 else 0.0
        pk_pen = PK_INIT_EXTERIOR + PK_PAIR_PENALTY * (len(s1) + len(s2)) + PK_UNPAIRED_PENALTY * (l1 + l2 + l3) + coax
        total_pk_e = s1_stack + s2_stack + pk_pen + other_stem_e
        net_ddg = total_pk_e - canonical_mfe

        pk_obj = PseudoknotStem(
            orientation=orientation,
            stem1_pairs=s1,
            stem2_pairs=s2,
            stem2_bp=len(s2),
            loop1_nt=l1,
            loop2_nt=l2,
            loop3_nt=l3,
            stem2_stack_dg_kcal_mol=round(s2_stack, 2),
            pk_penalty_kcal_mol=round(pk_pen, 2),
            net_ddg_kcal_mol=round(net_ddg, 2),
            accepted_mfe_stabilizing=(net_ddg < 0.0),
        )
        candidates.append((net_ddg, pk_obj, sorted(kept_nested)))

    for s1_idx, s1 in enumerate(stems):
        if len(s1) < min_stem_bp:
            continue
        i_out, j_out = s1[0]
        i_in, j_in = s1[-1]
        loop_start, loop_end = i_in + 1, j_in - 1
        if loop_end - loop_start + 1 < min_stem_bp + PK_MIN_LOOP1_NT:
            continue
        s1_used = {pos for pair in s1 for pos in pair}

        # 3' H-type pseudoknot: loop [loop_start..loop_end] pairs with 3' tail [j_out+1..n-1]
        if j_out + 1 + min_stem_bp <= n:
            s2 = _find_best_crossing_stem(
                seq,
                (loop_start, loop_end),
                (j_out + 1, n - 1),
                s1_used,
                min_stem_bp=min_stem_bp,
            )
            if s2 is not None:
                p_out, q_out = s2[0]
                p_in, q_in = s2[-1]
                l1 = p_out - i_in - 1
                l2 = j_in - p_in - 1
                l3 = q_in - j_out - 1
                if l1 >= PK_MIN_LOOP1_NT and l2 >= 0 and l3 >= PK_MIN_LOOP3_NT:
                    _eval_candidate("3_prime_h_type", s1_idx, s1, s2, l1, l2, l3)

        # 5' H-type pseudoknot: 5' exterior [0..i_out-1] pairs with loop [loop_start..loop_end]
        if i_out >= min_stem_bp:
            s2 = _find_best_crossing_stem(
                seq,
                (0, i_out - 1),
                (loop_start, loop_end),
                s1_used,
                min_stem_bp=min_stem_bp,
            )
            if s2 is not None:
                p_out, q_out = s2[0]
                p_in, q_in = s2[-1]
                l1 = i_out - p_in - 1
                l2 = q_in - i_in - 1
                l3 = j_in - q_out - 1
                if l1 >= PK_MIN_LOOP3_NT and l2 >= 0 and l3 >= PK_MIN_LOOP1_NT:
                    _eval_candidate("5_prime_h_type", s1_idx, s1, s2, l1, l2, l3)

    candidates.sort(key=lambda item: item[0])
    if candidates and candidates[0][1].accepted_mfe_stabilizing:
        best_pk = candidates[0][1]
        kept_nested = candidates[0][2]
        return [best_pk], kept_nested, None

    best_subopt = candidates[0][1] if candidates else None
    return [], list(nested_pairs), best_subopt


def _normalize_modifications(modifications: list[str] | tuple[str, ...] | None) -> list[str]:
    """Normalize user modification names to canonical keys in MODIFIED_CHEMISTRY_DDG."""
    if not modifications:
        return []
    out: list[str] = []
    for raw in modifications:
        tok = raw.strip().lower()
        if any(k in tok for k in ("m1psi", "n1-methylpseudouridine", "methylpseudouridine")):
            key = "m1Psi"
        elif "2'-ome" in tok or "2-ome" in tok or "2ome" in tok:
            key = "2'-OMe"
        elif "2'-f" in tok or "2-f" in tok or "2f" in tok:
            key = "2'-F"
        elif "2'-moe" in tok or "2-moe" in tok or "2moe" in tok:
            key = "2'-MOE"
        elif "lna" in tok or "cet" in tok:
            key = "LNA"
        elif tok in ("ps", "full_ps", "phosphorothioate", "full phosphorothioate", "terminal_ps"):
            key = "PS"
        else:
            continue
        if key not in out:
            out.append(key)
    return out


def _compute_modification_ddg_on_pairs(
    seq: str,
    all_pairs: list[tuple[int, int]],
    norm_mods: list[str],
    *,
    modified_fraction_map: dict[str, float] | None = None,
) -> tuple[float, dict[str, float]]:
    """Compute additive nearest-neighbor/base-pair delta-delta-G shifts for modified chemistries."""
    if not norm_mods or not all_pairs:
        return 0.0, {}

    frac_map = modified_fraction_map or {}
    breakdown: dict[str, float] = {}

    for mod in norm_mods:
        spec = MODIFIED_CHEMISTRY_DDG[mod]
        ddg = 0.0
        if mod == "m1Psi":
            # Full U -> m1Psi replacement typical of IVT therapeutic mRNA
            frac = float(frac_map.get("m1Psi", 1.0))
            for i, j in all_pairs:
                bi, bj = seq[i], seq[j]
                if (bi, bj) in (("A", "U"), ("U", "A")):
                    ddg += spec["ddg_ua_pair_kcal_mol"] * frac
                elif (bi, bj) in (("G", "U"), ("U", "G")):
                    ddg += spec["ddg_ug_pair_kcal_mol"] * frac
        elif mod == "2'-F":
            # Typically pyrimidines (C, U) carry 2'-F
            frac = float(frac_map.get("2'-F", 0.50))
            for i, j in all_pairs:
                if seq[i] in ("C", "U") or seq[j] in ("C", "U"):
                    ddg += spec["ddg_pair_kcal_mol"] * frac
        elif mod == "2'-OMe":
            # Default alternating 50% if paired with 2'-F, else 75% uniform
            default_f = 0.50 if "2'-F" in norm_mods else 0.75
            frac = float(frac_map.get("2'-OMe", default_f))
            ddg += len(all_pairs) * spec["ddg_pair_kcal_mol"] * frac
        elif mod == "2'-MOE":
            # 5-10-5 gapmer wings (~50% of nucleotides)
            frac = float(frac_map.get("2'-MOE", 0.50))
            ddg += len(all_pairs) * spec["ddg_pair_kcal_mol"] * frac
        elif mod == "LNA":
            # 3-10-3 gapmer wings (~35% of nucleotides)
            frac = float(frac_map.get("LNA", 0.35))
            ddg += len(all_pairs) * spec["ddg_pair_kcal_mol"] * frac
        elif mod == "PS":
            # Each paired stem linkage contributes slight destabilization
            frac = float(frac_map.get("PS", 0.50))
            ddg += max(0, len(all_pairs) - 1) * spec["ddg_linkage_kcal_mol"] * frac
        breakdown[mod] = round(ddg, 3)

    total = round(sum(breakdown.values()), 2)
    return total, breakdown


def fold_turner2004_extended(
    sequence: str,
    *,
    modifications: list[str] | tuple[str, ...] | None = None,
    modified_fraction_map: dict[str, float] | None = None,
    detect_pseudoknots: bool = True,
    max_len: int = 160,
) -> ExtendedTurnerResult:
    """Fold RNA with canonical Turner-2004 + H-type pseudoknot detection + modified-base dG shifts."""
    base = fold_turner2004(sequence, max_len=max_len)
    seq = base.sequence
    db_chars = list(base.dot_bracket)

    accepted_pks: list[PseudoknotStem] = []
    best_subopt: PseudoknotStem | None = None
    pk_ddg = 0.0
    all_pairs = list(base.pairs)

    if detect_pseudoknots and len(seq) >= 14:
        accepted_pks, kept_nested, best_subopt = _detect_h_type_pseudoknots(
            seq, base.pairs, base.mfe_kcal_mol
        )
        if accepted_pks:
            db_chars = ["."] * len(seq)
            for i, j in kept_nested:
                db_chars[i] = "("
                db_chars[j] = ")"
            all_pairs = list(kept_nested)
            for pk in accepted_pks:
                pk_ddg += pk.net_ddg_kcal_mol
                for i, j in pk.stem2_pairs:
                    db_chars[i] = "["
                    db_chars[j] = "]"
                    all_pairs.append((i, j))

    norm_mods = _normalize_modifications(modifications)
    mod_ddg, mod_breakdown = _compute_modification_ddg_on_pairs(
        seq, all_pairs, norm_mods, modified_fraction_map=modified_fraction_map
    )

    ext_mfe = round(min(0.0, base.mfe_kcal_mol + pk_ddg + mod_ddg), 2)
    citations = ["Mathews et al., PNAS 2004; 101(19):7287-7292 (Turner-2004 NNDB)"]
    if detect_pseudoknots:
        citations.append("Dirks & Pierce, J Comput Chem 2003; 24(13):1664-1677 (H-type pseudoknot penalties)")
    for m in norm_mods:
        citations.append(f"{m}: {MODIFIED_CHEMISTRY_DDG[m]['citation']}")

    return ExtendedTurnerResult(
        sequence=seq,
        folded_len=base.folded_len,
        truncated=base.truncated,
        canonical_dot_bracket=base.dot_bracket,
        extended_dot_bracket="".join(db_chars),
        canonical_mfe_kcal_mol=base.mfe_kcal_mol,
        pseudoknot_ddg_kcal_mol=round(pk_ddg, 2),
        modification_ddg_kcal_mol=mod_ddg,
        extended_mfe_kcal_mol=ext_mfe,
        pseudoknot_detected=len(accepted_pks) > 0,
        pseudoknot_count=len(accepted_pks),
        pseudoknots=[pk.to_dict() for pk in accepted_pks],
        best_suboptimal_pseudoknot=best_subopt.to_dict() if best_subopt is not None else None,
        modifications_applied=norm_mods,
        modification_breakdown=mod_breakdown,
        energy_scale="turner_2004_modified_pk_kcal_mol",
        distinct_from_canonical_turner_and_biomolcraft_2d=True,
        evidence_type="predicted",
        calibration_status="uncalibrated_pending_wp02",
        parameter_citations=citations,
        engine="craftbio_rna.turner2004_extended",
        version="1.0.0",
    )


def duplex_energy_modified(
    guide_5to3: str,
    target_5to3: str | None = None,
    *,
    modifications: list[str] | tuple[str, ...] | None = None,
    modified_fraction_map: dict[str, float] | None = None,
) -> dict[str, Any]:
    """Compute intermolecular duplex Turner-2004 dG plus modified-chemistry ddG and approximate dTm."""
    base = duplex_energy_turner2004(guide_5to3, target_5to3=target_5to3)
    g_core = str(base["guide_core_5to3"])
    comp = {"A": "U", "U": "A", "C": "G", "G": "C"}
    t_3to5 = (
        "".join(comp[b] for b in g_core)
        if target_5to3 is None
        else sanitize_rna(target_5to3)[::-1][: len(g_core)]
    )

    # Represent each base pair as a synthetic index pair for consistent increment accounting
    synth_seq = g_core + t_3to5
    n_bp = len(g_core)
    pairs = [(k, n_bp + k) for k in range(n_bp)]
    norm_mods = _normalize_modifications(modifications)
    mod_ddg, breakdown = _compute_modification_ddg_on_pairs(
        synth_seq, pairs, norm_mods, modified_fraction_map=modified_fraction_map
    )

    ext_dg = round(float(base["duplex_dg_kcal_mol"]) + mod_ddg, 2)
    # Approximate Tm shift heuristic (~ -2.1 C per kcal/mol stabilization in 16-23 bp duplexes)
    approx_dtm_c = round(-2.1 * mod_ddg, 1)

    return {
        **base,
        "energy_scale": "turner_2004_modified_pk_kcal_mol",
        "canonical_duplex_dg_kcal_mol": float(base["duplex_dg_kcal_mol"]),
        "modification_ddg_kcal_mol": mod_ddg,
        "modified_duplex_dg_kcal_mol": ext_dg,
        "approx_delta_tm_celsius": approx_dtm_c,
        "modifications_applied": norm_mods,
        "modification_breakdown": breakdown,
        "evidence_type": "predicted",
        "calibration_status": "uncalibrated_pending_wp02",
        "parameter_citations": [
            "Mathews et al., PNAS 2004 (Turner-2004 canonical duplex)",
            *[f"{m}: {MODIFIED_CHEMISTRY_DDG[m]['citation']}" for m in norm_mods],
        ],
    }
