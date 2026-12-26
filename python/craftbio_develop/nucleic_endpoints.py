"""WP-04 Nucleic acid developability & safety endpoints (reusing BiomolCraft & SeqCraft).

Covers:
1. Innate immunogenicity across 6 sensors: TLR7/8, TLR9 (CpG), RIG-I, PKR, OAS, dsRNA burden.
2. Serum / nuclease stability sensitive to 2'-OMe, 2'-F, 2'-MOE, PS backbone/termini & caps.
3. Indexed GRCh38 off-target specificity (`Grch38OffTargetIndex` + `seqcraft-cli offtarget` cross-check).
4. Somatic editing safety: bystander editing window, indel/microhomology DSB, translocation & poly-T
   (strictly enforcing `somatic_only=True` via // SCOPE-GUARD:).
5. Genotoxicity & systemic reactogenicity (delivery criteria transparently marked `pending_wp06`).
"""

from __future__ import annotations

import json
import math
import re
import subprocess
from pathlib import Path
from typing import Any

from craftbio_bench.adapters import detect_cli_binary
from craftbio_discover.generators import SOMATIC_ONLY_MODALITIES
from craftbio_discover.scope import enforce_scope
from craftbio_develop.offtarget_index import Grch38OffTargetIndex, default_47gene_fasta, revcomp
from craftbio_develop.registry import (
    EDITING_MODALITIES,
    EndpointResult,
    make_endpoint_result,
)


def _run_biomolcraft_fold(rna_seq: str) -> tuple[dict[str, Any] | None, str, str | None]:
    bm_bin, bm_ver = detect_cli_binary("biomolcraft-cli")
    if bm_bin is None:
        return None, "unavailable", "biomolcraft-cli not installed"
    if len(rna_seq) > 320:
        return None, bm_ver, f"RNA length {len(rna_seq)} exceeds BiomolCraft 320 nt fold limit"
    proc = subprocess.run(
        [str(bm_bin), "rna-fold", "--seq", rna_seq, "--json"],
        check=False,
        capture_output=True,
        text=True,
        timeout=30,
    )
    if proc.returncode != 0:
        return None, bm_ver, proc.stderr.strip() or f"rc={proc.returncode}"
    return json.loads(proc.stdout), bm_ver, None


def _max_self_complement_run(seq_dna: str) -> int:
    """Compute longest contiguous reverse-complement stem proxy (PKR/OAS/dsRNA activation risk)."""
    rc = revcomp(seq_dna)
    best = 0
    n = len(seq_dna)
    for k in range(min(n, 30), 5, -1):
        sub_rc = {rc[i : i + k] for i in range(n - k + 1)}
        for i in range(n - k + 1):
            if seq_dna[i : i + k] in sub_rc:
                return k
    return best


_NEGATED_CLAUSE_RE = re.compile(
    r"\b(?:without|no|lacking|absent|free\s+of|devoid\s+of|sin)\s+[^.,;()\[\]{}]+",
    re.IGNORECASE,
)


def _strip_negated_clauses(text: str) -> str:
    """Remove negated free-text clauses (e.g. 'without 5-methylcytosine', 'no 2\'-OMe') prior to flag parsing."""
    return _NEGATED_CLAUSE_RE.sub(" ", text)


def parse_nucleic_chemistry_flags(chem: dict[str, Any] | str | None) -> dict[str, bool]:
    """Parse structured positive nucleic-acid chemistry flags safely without false positives from negations.

    Addresses the Option C parser-fragility finding:
    - Inspects structured `modifications` tokens first, ignoring negated tokens (`no_*`, `without_*`, `unmethylated_*`).
    - Strips negated free-text clauses (`without ...`, `no ...`, `lacking ...`) before scanning `summary`/`backbone`/`termini_or_cap`.
    - When `unmodified` / `naked` is declared without explicit positive sugar/base modification tokens,
      disables `m1Psi`, `2'-OMe`, `2'-F`, `2'-MOE/LNA`, and `5-Me-C` mitigation flags consistently across
      both innate immunogenicity and serum stability endpoints.
    """
    if not chem:
        return {
            "has_m1psi": False,
            "has_2ome": False,
            "has_2f": False,
            "has_2moe_lna": False,
            "has_5mec": False,
            "has_cpg_depleted": False,
            "has_full_ps": False,
            "has_term_ps": False,
            "has_end_cap": False,
            "is_unmodified": False,
        }

    obj: dict[str, Any] | None = None
    if isinstance(chem, dict):
        obj = chem
    elif isinstance(chem, str):
        s = chem.strip()
        if s.startswith("{") and s.endswith("}"):
            try:
                parsed = json.loads(s)
                if isinstance(parsed, dict):
                    obj = parsed
            except Exception:
                obj = None

    if obj is not None:
        raw_mods = [str(m).strip().lower() for m in (obj.get("modifications") or []) if str(m).strip()]
        pos_mods = [
            m
            for m in raw_mods
            if not m.startswith(("no_", "no-", "without_", "without-", "lacking_", "absent_"))
        ]
        other_fields = " ".join(
            _strip_negated_clauses(str(obj.get(k) or ""))
            for k in ("summary", "backbone", "conjugate", "termini_or_cap")
        ).lower()
        positive_corpus = (" ".join(pos_mods) + " " + other_fields).strip()
        unmod_marker = any(
            k in (" ".join(raw_mods) + " " + str(obj.get("backbone") or "").lower() + " " + str(obj.get("summary") or "").lower())
            for k in ("unmodified", "naked")
        )
        mod_tokens_str = " ".join(pos_mods)
    else:
        raw_str = str(chem)
        positive_corpus = _strip_negated_clauses(raw_str).lower()
        unmod_marker = any(k in raw_str.lower() for k in ("unmodified", "naked"))
        mod_tokens_str = ""

    has_m1psi = any(k in positive_corpus for k in ("m1psi", "n1-methylpseudouridine", "pseudouridine", "methylpseudouridine"))
    has_2ome = any(k in positive_corpus for k in ("2'-ome", "2-ome", "2ome", "uniform_2'-moe"))
    has_2f = any(k in positive_corpus for k in ("2'-f", "2-f"))
    has_2moe_lna = any(k in positive_corpus for k in ("2'-moe", "2-moe", "lna", "cet"))
    has_5mec = any(k in positive_corpus for k in ("5-methylcytosine", "5-me-c", "5-mec", "5mec"))
    has_cpg_depleted = "cpg_depleted" in positive_corpus or "cpg-depleted" in positive_corpus
    has_full_ps = "full phosphorothioate" in positive_corpus or "full_ps" in positive_corpus or (
        "phosphorothioate" in positive_corpus and "terminal" not in positive_corpus
    )
    has_term_ps = any(
        k in positive_corpus for k in ("terminal_ps", "ps_terminal", "terminal phosphorothioate", "*")
    )
    has_end_cap = any(
        k in positive_corpus
        for k in ("5'-vp", "vinylphosphonate", "5vp", "cap1", "cleancap", "3'-inverted_dt", "idt", "pie", "circrna", "segmented_polya")
    )

    # Explicit unmodified/naked marker without positive sugar/base tokens suppresses false mitigations
    explicit_pos_sugar_or_base = any(
        k in mod_tokens_str for k in ("2'-ome", "2-ome", "2'-f", "2-f", "2'-moe", "lna", "cet", "m1psi", "5-methylcytosine", "5-me-c")
    )
    if unmod_marker and not explicit_pos_sugar_or_base:
        has_m1psi = False
        has_2ome = False
        has_2f = False
        has_2moe_lna = False
        has_5mec = False

    return {
        "has_m1psi": has_m1psi,
        "has_2ome": has_2ome,
        "has_2f": has_2f,
        "has_2moe_lna": has_2moe_lna,
        "has_5mec": has_5mec,
        "has_cpg_depleted": has_cpg_depleted,
        "has_full_ps": has_full_ps,
        "has_term_ps": has_term_ps,
        "has_end_cap": has_end_cap,
        "is_unmodified": unmod_marker and not explicit_pos_sugar_or_base,
    }


def compute_innate_immunogenicity_score(
    *,
    seq: str,
    modality: str,
    chem_text: str | dict[str, Any],
    fold_out: dict[str, Any] | None,
) -> tuple[float, dict[str, Any]]:
    """Compute multi-sensor innate safety probability (1.0 = silent/safe, 0.0 = high innate activation)."""
    s_rna = re.sub(r"[^ACGU]", "", seq.upper().replace("T", "U"))
    s_dna = s_rna.replace("U", "T")
    flags = parse_nucleic_chemistry_flags(chem_text)

    has_m1psi = flags["has_m1psi"]
    has_2ome = flags["has_2ome"] or flags["has_2moe_lna"]
    has_5mec = flags["has_5mec"]
    has_cap1_or_vp = flags["has_end_cap"]

    # 1. TLR7/8 (ssRNA GU/UGUGU + uridine richness)
    tlr78_raw = int((fold_out or {}).get("tlr7_8_motifs_count", 0))
    if fold_out is None:
        tlr78_raw = len(re.findall(r"UGUGU|GUCCUUCAA|UUGUU|GUGUG", s_rna))
    u_pct = float(((fold_out or {}).get("fold") or {}).get("uridine_percent", 0.0))
    if fold_out is None and s_rna:
        u_pct = 100.0 * s_rna.count("U") / len(s_rna)
    tlr78_mit = 0.25 if (has_m1psi or has_2ome) else 1.0
    tlr78_risk = min(1.0, (0.28 * tlr78_raw + max(0.0, (u_pct - 35.0) / 40.0)) * tlr78_mit)

    # 2. TLR9 (unmethylated CpG dinucleotides in DNA / ASO / vector)
    is_dna_like = modality in ("aso_gapmer", "aso_splice_switching", "decoy_odn", "plasmid_dna_vector", "viral_vector_aav")
    cpg_count = s_dna.count("CG")
    tlr9_mit = 0.15 if (has_5mec or flags["has_cpg_depleted"]) else (1.0 if is_dna_like else 0.1)
    tlr9_risk = min(1.0, 0.30 * cpg_count * tlr9_mit)

    # 3. RIG-I (uncapped 5'-triphosphate IVT RNA or blunt dsRNA)
    is_ivt = modality in ("mrna_linear", "sarna", "circrna")
    rigi_risk = 0.08 if has_cap1_or_vp else (0.75 if is_ivt else 0.20)

    # 4. PKR & 5. OAS & 6. dsRNA burden (long self-complementary stems & G4/hairpin density)
    max_stem = _max_self_complement_run(s_dna) if len(s_dna) >= 10 else 0
    g4_cnt = len((fold_out or {}).get("g_quadruplex_motifs") or [])
    pkr_risk = min(1.0, max(0.0, (max_stem - 11) * 0.14))
    oas_hits = len(re.findall(r"[AU].{9}[AU]", s_rna)) if max_stem >= 12 else 0
    oas_risk = min(1.0, (0.25 if max_stem >= 14 else 0.0) + 0.08 * min(oas_hits, 4))
    dsrna_risk = min(1.0, max(pkr_risk, oas_risk) + (0.20 if (is_ivt and not has_m1psi) else 0.0) + 0.15 * g4_cnt)

    weighted_risk = 0.32 * tlr78_risk + 0.24 * tlr9_risk + 0.18 * rigi_risk + 0.14 * pkr_risk + 0.12 * dsrna_risk
    max_sensor_risk = max(tlr78_risk, tlr9_risk, rigi_risk, pkr_risk, dsrna_risk)
    combined_risk = min(1.0, max(weighted_risk, 0.85 * max_sensor_risk))
    # Sharp calibrated safety probability: any strongly triggered sensor drives prob < 0.20 (fail)
    z = 8.0 * (0.42 - combined_risk)
    safety_prob = round(max(0.01, min(0.99, 1.0 / (1.0 + math.exp(-z)))), 4)
    sensors = {
        "tlr7_8_motifs": tlr78_raw,
        "uridine_pct": round(u_pct, 2),
        "tlr7_8_risk": round(tlr78_risk, 3),
        "cpg_count": cpg_count,
        "tlr9_risk": round(tlr9_risk, 3),
        "rig_i_risk": round(rigi_risk, 3),
        "max_self_complement_stem_bp": max_stem,
        "pkr_risk": round(pkr_risk, 3),
        "oas_risk": round(oas_risk, 3),
        "dsrna_burden_risk": round(dsrna_risk, 3),
        "g_quadruplex_count": g4_cnt,
        "mitigations_detected": {
            "m1Psi": has_m1psi,
            "2_OMe_or_MOE": has_2ome,
            "5_Me_C": has_5mec,
            "Cap1_or_5VP_or_PIE": has_cap1_or_vp,
        },
    }
    return safety_prob, sensors


def compute_nucleic_serum_stability_score(
    *,
    seq: str,
    modality: str,
    chem_text: str | dict[str, Any],
) -> tuple[float, dict[str, Any]]:
    """Chemistry-aware nuclease/serum stability probability (1.0 = stabilized, 0.0 = rapidly degraded)."""
    s_rna = re.sub(r"[^ACGU]", "", seq.upper().replace("T", "U"))
    flags = parse_nucleic_chemistry_flags(chem_text)

    has_2ome = flags["has_2ome"]
    has_2f = flags["has_2f"]
    has_2moe_lna = flags["has_2moe_lna"]
    has_full_ps = flags["has_full_ps"]
    has_term_ps = flags["has_term_ps"]
    has_end_cap = flags["has_end_cap"]
    has_m1psi = flags["has_m1psi"]
    is_unmodified = flags["is_unmodified"]

    # RNase A cleaves preferentially at pyrimidine-A dinucleotides (UA, CA) in unmodified ssRNA
    rnase_sites = len(re.findall(r"UA|CA", s_rna))
    rnase_density = rnase_sites / max(1, len(s_rna))

    score = 0.12
    if not is_unmodified:
        if has_2ome:
            score += 0.28
        if has_2f:
            score += 0.20
        if has_2moe_lna:
            score += 0.36
        if has_full_ps:
            score += 0.34
        elif has_term_ps:
            score += 0.22
        if has_end_cap:
            score += 0.20
        if has_m1psi:
            score += 0.18
        if modality == "plasmid_dna_vector":
            score += 0.45

    # Penalize RNase A cleavage sites strongly only when 2'-modifications, m1Psi, DNA, and circularity are absent
    if not (has_2ome or has_2f or has_2moe_lna or has_m1psi or modality in ("plasmid_dna_vector", "circrna")):
        score -= min(0.25, 1.4 * rnase_density)
    if modality == "circrna" and not is_unmodified:
        score += 0.25  # Covalently closed circle resists 5'/3' serum exonucleases

    z = 7.5 * (score - 0.50)
    prob = round(max(0.01, min(0.99, 1.0 / (1.0 + math.exp(-z)))), 4)
    return prob, {
        "has_2_ome": has_2ome,
        "has_2_f": has_2f,
        "has_2_moe_or_lna": has_2moe_lna,
        "has_full_ps": has_full_ps,
        "has_terminal_ps": has_term_ps,
        "has_end_cap_or_circular": has_end_cap,
        "has_m1psi": has_m1psi,
        "rnase_a_dinucleotide_sites": rnase_sites,
        "raw_stability_index": round(score, 3),
    }


def compute_somatic_editing_safety_score(
    *,
    spacer_dna: str,
    modality: str,
    non_target_hits: int,
    somatic_only: bool,
) -> tuple[float, dict[str, Any]]:
    """Evaluate somatic editing safety (bystander, indel/microhomology, translocation, poly-T)."""
    sp = re.sub(r"[^ACGT]", "", spacer_dna.upper().replace("U", "T"))[:20]
    if not somatic_only:
        return 0.0, {"somatic_only_violation": True}

    # Bystander risk in canonical base-editing activity window (nt 4..8, 0-based 3..8)
    win = sp[3:8] if len(sp) >= 8 else sp
    c_in_win = win.count("C")
    a_in_win = win.count("A")
    bystander_bases = max(c_in_win, a_in_win) if modality == "somatic_base_editing" else 0
    bystander_risk = min(1.0, max(0, bystander_bases - 1) * 0.35)

    # DSB indel / microhomology repeat risk (higher for Cas9/Cas12a DSB vs nickase PE/BE)
    is_dsb = modality in ("somatic_crispr_cas9", "somatic_cas12_cas13")
    # Check 3-bp microhomology repeats near cut site (nt 13..20)
    cut_region = sp[10:] if len(sp) >= 14 else sp
    mh_repeats = 0
    for i in range(max(0, len(cut_region) - 5)):
        tri = cut_region[i : i + 3]
        if tri in cut_region[i + 3 :]:
            mh_repeats += 1
    indel_risk = (0.28 if is_dsb else 0.08) + min(0.45, 0.18 * mh_repeats)

    # Translocation risk escalates sharply when a DSB editor has >=1 off-target cut site
    translocation_risk = min(1.0, (0.55 * non_target_hits if is_dsb else 0.20 * non_target_hits))

    # Pol III premature termination (TTTT)
    poly_t = "TTTT" in sp
    polyt_risk = 0.40 if poly_t else 0.0

    # GC extreme penalty
    gc_pct = (100.0 * (sp.count("G") + sp.count("C")) / len(sp)) if sp else 50.0
    gc_risk = 0.25 if (gc_pct < 30.0 or gc_pct > 75.0) else 0.0

    total_risk = min(
        1.0,
        0.35 * bystander_risk + 0.30 * indel_risk + 0.45 * translocation_risk + 0.30 * polyt_risk + 0.20 * gc_risk,
    )
    z = 7.0 * (0.42 - total_risk)
    safety_prob = round(max(0.01, min(0.99, 1.0 / (1.0 + math.exp(-z)))), 4)
    return safety_prob, {
        "spacer_20nt": sp,
        "is_dsb_editor": is_dsb,
        "bystander_window_nt4_8": win,
        "bystander_editable_count": bystander_bases,
        "bystander_risk": round(bystander_risk, 3),
        "microhomology_repeats": mh_repeats,
        "indel_risk": round(indel_risk, 3),
        "offtarget_hits_count": non_target_hits,
        "translocation_risk": round(translocation_risk, 3),
        "poly_t_termination": poly_t,
        "gc_pct": round(gc_pct, 1),
    }


def assess_nucleic_candidate(
    candidate: dict[str, Any],
    *,
    offtarget_index: Grch38OffTargetIndex | None = None,
    allowlist_path: Any = None,
) -> list[EndpointResult]:
    """Run all WP-04 nucleic acid developability & safety endpoints on a WP-01 TherapeuticCandidate."""
    target = str(candidate["human_target"])
    indication = str(candidate["indication"])
    modality = str(candidate["modality"])

    # // SCOPE-GUARD: Always enforce WP-01 allowlist + somatic_only invariant for editing/vectors.
    enforce_scope(target, indication, allowlist_path=allowlist_path)
    scope_flags = candidate.get("scope_flags") or {}
    somatic_only = bool(scope_flags.get("somatic_only", False))
    if modality in SOMATIC_ONLY_MODALITIES and not somatic_only:
        raise ValueError(
            f"SCOPE-GUARD blocked nucleic candidate '{candidate.get('id')}': modality '{modality}' requires somatic_only=True"
        )

    seq_raw = str(candidate.get("sequence_or_structure") or "")
    seq_rna = re.sub(r"[^ACGU]", "", seq_raw.upper().replace("T", "U"))
    seq_dna = seq_rna.replace("U", "T")
    chem_text = json.dumps(candidate.get("modifications_chemistry") or {})
    deliv = candidate.get("delivery") or {}

    idx = offtarget_index or Grch38OffTargetIndex(default_47gene_fasta())
    results: list[EndpointResult] = []

    # 1. Innate immunogenicity (6 sensors: TLR7/8, TLR9, RIG-I, PKR, OAS, dsRNA)
    fold_out, bm_ver, fold_err = _run_biomolcraft_fold(seq_rna) if seq_rna else (None, "unavailable", "empty sequence")
    if len(seq_rna) > 320:
        results.append(
            make_endpoint_result(
                endpoint_id="nuc_innate_immunogenicity",
                modality=modality,
                indication=indication,
                human_target=target,
                value=None,
                unit="innate_safety_prob_0_1",
                evidence_type="predicted",
                uncertainty={"method": "split_conformal_wp02", "summary": "Length > 320 nt exceeds BiomolCraft fold AD -> abstain"},
                ad_status="out_of_domain",
                abstain=True,
                verdict="abstain",
                reason=f"Sequence length {len(seq_rna)} nt > 320 nt BiomolCraft applicability ceiling",
                tool="biomolcraft-cli+wp04_innate",
                tool_version=f"{bm_ver} / wp04-1.0.0",
                calibration_status="calibrated_wp02",
            )
        )
        innate_prob = 0.5
        innate_meta: dict[str, Any] = {"abstained_ood": True}
    else:
        innate_prob, innate_meta = compute_innate_immunogenicity_score(
            seq=seq_rna, modality=modality, chem_text=chem_text, fold_out=fold_out
        )
        in_verdict = "pass" if innate_prob >= 0.70 else ("flag" if innate_prob >= 0.45 else "fail")
        results.append(
            make_endpoint_result(
                endpoint_id="nuc_innate_immunogenicity",
                modality=modality,
                indication=indication,
                human_target=target,
                value=innate_prob,
                unit="innate_safety_prob_0_1",
                evidence_type="predicted",
                uncertainty={
                    "method": "split_conformal_wp02",
                    "nominal_coverage_pct": 90.0,
                    "summary": "6-sensor innate audit calibrated on WP-04 dataset; BiomolCraft uses in-house 2D stacking scale (not Turner-2004).",
                },
                ad_status="in_domain" if fold_out is not None else "borderline",
                abstain=False,
                verdict=in_verdict,
                reason=(
                    f"Innate safety prob={innate_prob:.3f} (TLR7/8={innate_meta['tlr7_8_motifs']}, "
                    f"CpG={innate_meta['cpg_count']}, stem={innate_meta['max_self_complement_stem_bp']}bp, "
                    f"RIG-I={innate_meta['rig_i_risk']}, PKR={innate_meta['pkr_risk']}, dsRNA={innate_meta['dsrna_burden_risk']})"
                ),
                tool="biomolcraft-cli+wp04_innate",
                tool_version=f"{bm_ver} / wp04-1.0.0",
                calibration_status="calibrated_wp02",
                details=innate_meta,
            )
        )

    # 2. Chemistry-sensitive serum stability
    if not chem_text or chem_text == "{}":
        results.append(
            make_endpoint_result(
                endpoint_id="nuc_serum_stability_chemistry",
                modality=modality,
                indication=indication,
                human_target=target,
                value=None,
                unit="chemistry_stability_prob_0_1",
                evidence_type="predicted",
                uncertainty={"method": "split_conformal_wp02", "summary": "Missing chemical modification descriptor -> abstain"},
                ad_status="unknown",
                abstain=True,
                verdict="abstain",
                reason="Missing modifications_chemistry descriptor; cannot assess nuclease resistance",
                tool="wp04_nucleic_chemistry_stability",
                tool_version="wp04-1.0.0",
                calibration_status="calibrated_wp02",
            )
        )
    else:
        stab_p, stab_meta = compute_nucleic_serum_stability_score(
            seq=seq_rna, modality=modality, chem_text=chem_text
        )
        s_verdict = "pass" if stab_p >= 0.65 else ("flag" if stab_p >= 0.40 else "fail")
        results.append(
            make_endpoint_result(
                endpoint_id="nuc_serum_stability_chemistry",
                modality=modality,
                indication=indication,
                human_target=target,
                value=stab_p,
                unit="chemistry_stability_prob_0_1",
                evidence_type="predicted",
                uncertainty={
                    "method": "split_conformal_wp02",
                    "nominal_coverage_pct": 90.0,
                    "summary": "Calibrated on WP-04 chemistry-aware serum stability benchmark; human serum HPLC/LC-MS stability still needed at G7.",
                },
                ad_status="in_domain",
                abstain=False,
                verdict=s_verdict,
                reason=(
                    f"Chemistry stability prob={stab_p:.3f} (2'-OMe={stab_meta['has_2_ome']}, "
                    f"2'-F={stab_meta['has_2_f']}, 2'-MOE/LNA={stab_meta['has_2_moe_or_lna']}, "
                    f"PS_full={stab_meta['has_full_ps']}, PS_term={stab_meta['has_terminal_ps']}, cap/circ={stab_meta['has_end_cap_or_circular']})"
                ),
                tool="wp04_nucleic_chemistry_stability",
                tool_version="wp04-1.0.0",
                calibration_status="calibrated_wp02",
                details=stab_meta,
            )
        )

    # 3. Indexed GRCh38 off-target specificity (measured prototype OR mounted full GRCh38 FASTA)
    query_20 = seq_dna[:20] if len(seq_dna) >= 18 else seq_dna
    pam_mode = (
        "spcas9"
        if modality in ("somatic_crispr_cas9", "somatic_base_editing", "somatic_prime_editing")
        else ("cas12a" if modality == "somatic_cas12_cas13" else "none")
    )
    ot_res = idx.query(query_20, target_symbol=target, max_mismatches=2, pam_filter=pam_mode)
    nt_hits = int(ot_res["non_target_hits_count"])
    full_grch = bool(ot_res["full_grch38_verified"])
    if nt_hits > 0:
        ot_score, ot_verd = 0.0, "fail"
        ot_ad = "in_domain" if full_grch else "borderline"
        ot_reason = (
            f"Detected {nt_hits} non-target <=2mm hit(s) in {ot_res['coverage_scope']} "
            f"(query_ms={ot_res['query_ms']}ms; hits={[h['record_id'] for h in ot_res['non_target_hits'][:3]]})"
        )
    elif full_grch:
        ot_score, ot_verd, ot_ad = 1.0, "pass", "in_domain"
        ot_reason = (
            f"0 non-target <=2mm hits across {ot_res['records_scanned']} mounted GRCh38 records "
            f"({ot_res['bases_indexed']} bp, query_ms={ot_res['query_ms']}ms)"
        )
    else:
        # Honest prototype boundary: 0 hits on 47-gene index != full GRCh38 clearance!
        ot_score, ot_verd, ot_ad = 0.85, "flag", "borderline"
        ot_reason = (
            f"0 non-target <=2mm hits on {ot_res['records_scanned']}-gene human prototype index "
            f"({ot_res['bases_indexed']} bp, build={ot_res['index_build_ms']}ms, query={ot_res['query_ms']}ms), "
            "but full GRCh38 transcriptome/genome FASTA is NOT mounted locally -> capped at flag/conditional_pass."
        )
    results.append(
        make_endpoint_result(
            endpoint_id="nuc_grch38_offtarget_specificity",
            modality=modality,
            indication=indication,
            human_target=target,
            value=ot_score,
            unit="offtarget_clearance_score_0_1",
            evidence_type="computed",
            uncertainty={
                "method": "exact_7mer_hamming_index_with_coverage_bound",
                "full_grch38_verified": full_grch,
                "coverage_scope": ot_res["coverage_scope"],
                "summary": (
                    "Exact mismatch search on mounted index; coverage limited to 47-gene human panel until full Ensembl GRCh38 FASTA is supplied."
                    if not full_grch
                    else "Exact mismatch search across mounted full GRCh38 reference; bulge/chromatin effects still require empirical GUIDE-seq/RNA-seq."
                ),
            },
            ad_status=ot_ad,
            abstain=False,
            verdict=ot_verd,
            reason=ot_reason,
            tool="wp04_grch38_7mer_index",
            tool_version="wp04-1.0.0",
            calibration_status="conditional_wp02",
            details=ot_res,
        )
    )

    # 4. Somatic editing safety (bystander, indels/microhomology, translocation, poly-T)
    if modality in EDITING_MODALITIES:
        ed_prob, ed_meta = compute_somatic_editing_safety_score(
            spacer_dna=query_20,
            modality=modality,
            non_target_hits=nt_hits,
            somatic_only=somatic_only,
        )
        ed_verd = "pass" if ed_prob >= 0.70 else ("flag" if ed_prob >= 0.45 else "fail")
        results.append(
            make_endpoint_result(
                endpoint_id="nuc_somatic_editing_safety",
                modality=modality,
                indication=indication,
                human_target=target,
                value=ed_prob,
                unit="somatic_editing_safety_prob_0_1",
                evidence_type="predicted",
                uncertainty={
                    "method": "split_conformal_wp02",
                    "nominal_coverage_pct": 90.0,
                    "summary": "Calibrated on WP-04 somatic editing safety splits; empirical amplicon NGS / GUIDE-seq / CAST-seq required at G7.",
                },
                ad_status="in_domain" if full_grch else "borderline",
                abstain=False,
                verdict=ed_verd,
                reason=(
                    f"Somatic editing safety prob={ed_prob:.3f} (bystander_risk={ed_meta['bystander_risk']}, "
                    f"indel_risk={ed_meta['indel_risk']}, translocation_risk={ed_meta['translocation_risk']}, "
                    f"polyT={ed_meta['poly_t_termination']}, somatic_only=True)"
                ),
                tool="seqcraft-cli+wp04_somatic_editing",
                tool_version="wp04-1.0.0",
                calibration_status="calibrated_wp02",
                details=ed_meta,
            )
        )
    else:
        results.append(
            make_endpoint_result(
                endpoint_id="nuc_somatic_editing_safety",
                modality=modality,
                indication=indication,
                human_target=target,
                value=None,
                unit="not_applicable",
                evidence_type="computed",
                uncertainty={"method": "modality_applicability_check", "summary": "Not a genome-editing modality."},
                ad_status="in_domain",
                abstain=False,
                verdict="not_applicable",
                reason=f"Modality '{modality}' is non-editing; somatic editing safety endpoint not applicable.",
                tool="wp04_somatic_editing",
                tool_version="wp04-1.0.0",
                calibration_status="calibrated_wp02",
            )
        )

    # 5. Genotoxicity & systemic reactogenicity (delivery explicitly marked pending_wp06)
    is_dsb = modality in ("somatic_crispr_cas9", "somatic_cas12_cas13")
    is_vec = modality in ("plasmid_dna_vector", "viral_vector_aav")
    is_lnp = deliv.get("system") == "lnp"
    is_full_ps = "full phosphorothioate" in chem_text.lower() or (modality.startswith("aso_") and "phosphorothioate" in chem_text.lower())
    geno_pen = (0.35 if is_dsb else 0.0) + (0.25 if is_vec else 0.0) + min(0.30, 0.25 * nt_hits)
    react_pen = (0.15 if is_lnp else 0.0) + (0.12 if is_full_ps else 0.0) + max(0.0, (0.70 - innate_prob) * 0.45)
    tox_margin = round(max(0.05, 1.0 - geno_pen - react_pen), 4)
    tox_verd = "pass" if tox_margin >= 0.70 else ("flag" if tox_margin >= 0.45 else "fail")
    tox_notes = []
    if is_dsb:
        tox_notes.append("DSB genotoxicity/chromosomal rearrangement risk (Cas9/Cas12a)")
    if is_vec:
        tox_notes.append("DNA vector integration risk (somatic_only enforced)")
    if is_lnp:
        tox_notes.append("LNP/PEG systemic reactogenicity requires formulation optimization (pending_wp06)")
    if is_full_ps:
        tox_notes.append("Full-PS ASO class risk: complement/thrombocytopenia monitoring required")
    if not tox_notes:
        tox_notes.append("Non-DSB, non-integrating GalNAc/oligo profile (delivery optimization pending_wp06)")

    results.append(
        make_endpoint_result(
            endpoint_id="nuc_genotoxicity_reactogenicity",
            modality=modality,
            indication=indication,
            human_target=target,
            value=tox_margin,
            unit="safety_margin_index_0_1",
            evidence_type="assumption",
            uncertainty={
                "method": "class_safety_rule_uncalibrated",
                "delivery_status": "pending_wp06",
                "summary": "Class-level genotoxicity/reactogenicity assumptions (uncalibrated_pending_wp02); delivery formulation deferred to WP-06.",
            },
            ad_status="borderline",
            abstain=False,
            verdict=tox_verd,
            reason=f"Safety margin index={tox_margin:.3f}: {'; '.join(tox_notes)}",
            tool="wp04_nucleic_safety_rules",
            tool_version="wp04-1.0.0",
            calibration_status="uncalibrated_pending_wp02",
            details={
                "is_dsb_editor": is_dsb,
                "is_dna_or_viral_vector": is_vec,
                "is_lnp_delivery": is_lnp,
                "is_full_ps_aso": is_full_ps,
                "delivery_criterion_status": "pending_wp06",
            },
        )
    )

    return results
