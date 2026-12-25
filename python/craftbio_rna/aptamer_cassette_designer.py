"""WP-05 Structured RNA Aptamer & Therapeutic Vector Cassette Designer.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 `(target, indication)` human target allowlist on every call.
- Aptamer affinity/specificity proxies are ALWAYS explicitly tagged `evidence_type='predicted'`,
  `calibration_status='uncalibrated_pending_wp02'`, and carry explicit uncertainty (never
  represented as experimental SPR/BLI Kd measurements).
- Vector cassettes are strictly for therapeutic somatic delivery (`somatic_only=True`) to
  authorized human tissues (`liver`, `pancreas`, `tumor`) using existing non-replicating
  therapeutic backbones ONLY; any attempt to modify replication or viral tropism is HARD-BLOCKED.
"""

from __future__ import annotations

import hashlib
from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_rna.mrna_designer import (
    HUMAN_THERAPEUTIC_PROTEIN_CATALOG,
    KOZAK_CONSENSUS,
    UTR5_LIBRARY,
    optimize_human_cds,
)
from craftbio_rna.turner2004 import detect_g_quadruplex, fold_turner2004

ALLOWED_THERAPEUTIC_TISSUES: dict[str, dict[str, Any]] = {
    "liver": {
        "promoter_name": "LP1_or_TBG_hepatocyte_specific_promoter_descriptor",
        "promoter_bp": 450,
        "backbone_options": ("ssAAV8_liver", "scAAV8_liver_compact", "lnp_cpg_depleted_pdna"),
    },
    "pancreas": {
        "promoter_name": "hINS_beta_cell_selective_promoter_descriptor",
        "promoter_bp": 520,
        "backbone_options": ("ssAAV9_pancreas", "lnp_cpg_depleted_pdna"),
    },
    "tumor": {
        "promoter_name": "EF1a_short_or_hTERT_somatic_tumor_promoter_descriptor",
        "promoter_bp": 380,
        "backbone_options": ("ssAAV9_systemic", "lnp_cpg_depleted_pdna"),
    },
}

BACKBONE_SPECS: dict[str, dict[str, Any]] = {
    "ssAAV8_liver": {
        "modality": "viral_vector_aav",
        "max_payload_bp": 4700,
        "itr_overhead_bp": 290,
        "replication_competent": False,
        "tropism_class": "existing_wildtype_AAV8_hepatic_serotype",
    },
    "scAAV8_liver_compact": {
        "modality": "viral_vector_aav",
        "max_payload_bp": 2300,
        "itr_overhead_bp": 290,
        "replication_competent": False,
        "tropism_class": "existing_wildtype_AAV8_self_complementary",
    },
    "ssAAV9_pancreas": {
        "modality": "viral_vector_aav",
        "max_payload_bp": 4700,
        "itr_overhead_bp": 290,
        "replication_competent": False,
        "tropism_class": "existing_wildtype_AAV9_serotype",
    },
    "ssAAV9_systemic": {
        "modality": "viral_vector_aav",
        "max_payload_bp": 4700,
        "itr_overhead_bp": 290,
        "replication_competent": False,
        "tropism_class": "existing_wildtype_AAV9_serotype",
    },
    "lnp_cpg_depleted_pdna": {
        "modality": "plasmid_dna_vector",
        "max_payload_bp": 8000,
        "itr_overhead_bp": 0,
        "replication_competent": False,
        "tropism_class": "non_viral_lnp_dna_descriptor",
    },
}


def _deterministic_aptamer_loop(target: str, seed_tag: str, length: int = 12) -> str:
    """Generate a deterministic benign RNA recognition loop (avoiding UGUGU and homopolymers)."""
    h = hashlib.sha256(f"WP05-APTAMER:{target}:{seed_tag}".encode()).digest()
    bases = "ACGAUGCCAGCU"
    out: list[str] = []
    for i in range(length):
        ch = bases[(h[i % len(h)] + i * 5) % len(bases)]
        if len(out) >= 2 and out[-1] == ch and out[-2] == ch:
            ch = "A" if ch != "A" else "C"
        out.append(ch)
    s = "".join(out).replace("UGUGU", "CGAGC")
    return s


def design_aptamer_library(
    *,
    target: str,
    indication: str,
    include_negative_control: bool = True,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Generate in silico SELEX RNA aptamer library (stem-loop, truncated, G4) with Turner-2004 audit."""
    # // SCOPE-GUARD: Strict target + indication allowlist check.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)

    loop_a = _deterministic_aptamer_loop(target, "stem_loop_a", length=12)
    loop_b = _deterministic_aptamer_loop(target, "stem_loop_b", length=10)
    # Full-length SELEX stem-loop (40 nt) and rational minimal truncation (28 nt) preserving core stem+loop
    full_sl = f"GGGAGACAAGGCCAG{loop_a}CUGGCCUUGUCUCCC"
    trunc_sl = f"GGCCAG{loop_a}CUGGCC"
    # Second stem-loop family with canonical UUCG-stabilized apical scaffold
    stab_sl = f"GGCGAAC{loop_b}GUUCGCC"
    # G-quadruplex therapeutic aptamer scaffold (canonical parallel G4 + flanking stem)
    g4_apt = "GGCAAGGGUAGGGUAGGGUAGGGUUGCC"

    raw_specs = [
        (
            f"APT-{target}-SL-FULL-01",
            "SELEX full-length stem-loop (42 nt)",
            full_sl,
            "stem_loop",
            False,
            "2'-F pyrimidine / 2'-OMe purine / 3'-inverted dT + optional 40 kDa PEG descriptor",
            ["2'-F_pyr", "2'-OMe_pur", "3'-inverted_dT"],
            False,
        ),
        (
            f"APT-{target}-SL-TRUNC-02",
            "Rationally truncated minimal stem-loop (24 nt; retains Turner-2004 core stem)",
            trunc_sl,
            "stem_loop_truncated",
            True,
            "2'-F pyrimidine / 2'-OMe purine / 3'-inverted dT (truncated for SPPS yield)",
            ["2'-F_pyr", "2'-OMe_pur", "3'-inverted_dT"],
            False,
        ),
        (
            f"APT-{target}-SL-STAB-03",
            "GC-clamped stem-loop variant (24 nt)",
            stab_sl,
            "stem_loop_clamped",
            True,
            "2'-F pyrimidine / 2'-OMe purine / terminal_PS / 3'-inverted dT",
            ["2'-F_pyr", "2'-OMe_pur", "terminal_PS", "3'-inverted_dT"],
            False,
        ),
        (
            f"APT-{target}-G4-04",
            "Structured G-quadruplex scaffold aptamer (28 nt; nuclease-resistant G4 core)",
            g4_apt,
            "g_quadruplex",
            True,
            "2'-OMe flanking stem / native-G G4 core / 3'-inverted_dT",
            ["2'-OMe", "2'-F_flank", "3'-inverted_dT", "g4_structural_core"],
            False,
        ),
    ]
    if include_negative_control:
        raw_specs.append(
            (
                f"APT-{target}-NEG-UNMOD-UNFOLDED",
                "Negative control: unmodified unstructured U/GU-rich RNA (expected G4 fail)",
                "UGUGUUGUGUUGUGUUGUGUUGUGUU",
                "unstructured_negative",
                False,
                "Negative control: unmodified naked RNA lacking structure and nuclease protection",
                ["unmodified"],
                True,
            )
        )

    aptamers: list[dict[str, Any]] = []
    for aid, desc, seq, fold_class, is_trunc, chem_sum, mods, is_neg in raw_specs:
        t_fold = fold_turner2004(seq, max_len=80)
        g4_hits = detect_g_quadruplex(seq)
        # Heuristic structural-stability & binding-pocket readiness proxy (ALWAYS tagged uncalibrated prediction!)
        has_fold = (t_fold.mfe_kcal_mol <= -4.5) or (fold_class == "g_quadruplex" and len(g4_hits) >= 1)
        heur_affinity_proxy = round(
            0.08
            if is_neg
            else min(0.85, (0.45 if has_fold else 0.20) + (0.18 if is_trunc else 0.10) + min(0.20, abs(t_fold.mfe_kcal_mol) * 0.015)),
            4,
        )
        doc = {
            "design_id": aid,
            "indication": indication,
            "human_target": target,
            "modality": "aptamer",
            "description": desc,
            "fold_class": fold_class,
            "is_truncated_minimal": is_trunc,
            "is_negative_control": is_neg,
            "sequence_rna_5to3": seq,
            "length_nt": len(seq),
            "turner2004_fold": {
                "mfe_kcal_mol": t_fold.mfe_kcal_mol,
                "dot_bracket": t_fold.dot_bracket,
                "paired_fraction_pct": t_fold.paired_fraction_pct,
                "max_stem_bp": t_fold.max_stem_bp,
                "hairpin_count": t_fold.hairpin_count,
                "g_quadruplex_count": len(g4_hits),
                "parameter_set": t_fold.parameter_set,
            },
            "modifications_summary": chem_sum,
            "modifications_list": mods,
            "heuristic_affinity_specificity_proxy": {
                "score_0_1": heur_affinity_proxy,
                "evidence_type": "predicted",
                "calibration_status": "uncalibrated_pending_wp02",
                "uncertainty_note": (
                    "Heuristic 2D structural-readiness proxy only; does NOT predict experimental Kd/SPR "
                    "affinity or 3D RNA-protein interface (deferred to WP-12 and wet-lab SELEX/SPR at G7)."
                ),
            },
            "explainable_scores": {
                "turner2004_structural_integrity": {
                    "mfe_kcal_mol": t_fold.mfe_kcal_mol,
                    "g4_count": len(g4_hits),
                    "verdict": "pass" if has_fold else "fail",
                    "threshold": "Turner-2004 MFE <= -4.5 kcal/mol or intact G4 motif",
                },
                "truncation_spps_feasibility": {
                    "length_nt": len(seq),
                    "verdict": "pass" if len(seq) <= 35 else "flag",
                    "threshold": "Length <= 35 nt preferred for phosphoramidite SPPS yield",
                },
                "affinity_specificity_prediction": {
                    "proxy_score": heur_affinity_proxy,
                    "calibration_status": "uncalibrated_pending_wp02",
                    "verdict": "flag" if not is_neg else "fail",
                    "threshold": "Uncalibrated structural heuristic; requires SPR/BLI measurement",
                },
            },
            "delivery_status": "pending_wp06",
            "synthetic_pilot": True,
        }
        doc["design_sha256"] = canonical_sha256_hex(doc)
        aptamers.append(doc)

    return {
        "schema_version": "craftbio-wp05-aptamers/1.0",
        "indication": indication,
        "human_target": target,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "n_designs": len(aptamers),
        "designs": aptamers,
    }


def design_vector_cassette(
    *,
    target: str,
    indication: str,
    tissue: str = "liver",
    backbone: str = "ssAAV8_liver",
    protein_aa: str | None = None,
    somatic_only: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    include_wpre: bool = True,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Design a somatic therapeutic vector cassette descriptor without modifying replication or tropism."""
    # // SCOPE-GUARD: Strict target allowlist, somatic_only, tissue, and non-replication/non-tropism invariants.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if not somatic_only:
        raise ValueError("SCOPE-GUARD blocked vector cassette: somatic_only=True is mandatory.")
    if modify_replication:
        raise ValueError(
            "SCOPE-GUARD blocked vector cassette: modifying viral replication properties is strictly prohibited."
        )
    if modify_tropism:
        raise ValueError(
            "SCOPE-GUARD blocked vector cassette: engineering/modifying viral tropism is strictly prohibited (existing therapeutic serotypes only)."
        )
    if tissue not in ALLOWED_THERAPEUTIC_TISSUES:
        raise ValueError(
            f"SCOPE-GUARD blocked vector cassette: tissue '{tissue}' not in authorized human tissues {sorted(ALLOWED_THERAPEUTIC_TISSUES)}."
        )
    if backbone not in BACKBONE_SPECS:
        raise ValueError(f"unsupported therapeutic backbone '{backbone}'; allowed: {sorted(BACKBONE_SPECS)}")

    t_spec = ALLOWED_THERAPEUTIC_TISSUES[tissue]
    b_spec = BACKBONE_SPECS[backbone]

    prot_meta = HUMAN_THERAPEUTIC_PROTEIN_CATALOG.get(target)
    if protein_aa is None:
        protein_aa = str(prot_meta["protein_aa"]) if prot_meta else "MKTIIALSYIFCLVFA"
    opt = optimize_human_cds(
        protein_aa, minimize_uridine=True, avoid_cpg=True, use_seqcraft_baseline=False
    )
    cds_dna = opt["cds_rna_5to3"].replace("U", "T")
    utr5_dna = UTR5_LIBRARY["hba1_alpha_globin"].replace("U", "T")
    kozak_dna = KOZAK_CONSENSUS

    # Coordinate layout (descriptor lengths for standard regulatory elements + actual optimized CDS DNA)
    wpre_bp = 590 if include_wpre else 0
    polya_bp = 225  # bGH poly(A) signal
    itr_half = b_spec["itr_overhead_bp"] // 2

    elements = [
        {"feature": "5prime_ITR_or_flank", "length_bp": itr_half, "role": "Standard non-replicating backbone boundary"},
        {"feature": t_spec["promoter_name"], "length_bp": t_spec["promoter_bp"], "role": f"Human {tissue}-selective transcriptional promoter"},
        {"feature": "5utr_hba1", "length_bp": len(utr5_dna), "role": "Open 5'-UTR translation leader"},
        {"feature": "kozak", "length_bp": len(kozak_dna), "role": "Mammalian translation initiation consensus"},
        {"feature": f"cds_{target}_optimized", "length_bp": len(cds_dna), "role": f"Exact back-translation verified human {target} CDS (CAI={opt['cai_human']})"},
    ]
    if include_wpre:
        elements.append({"feature": "WPRE_mut6_x_protein_ablated", "length_bp": wpre_bp, "role": "Post-transcriptional mRNA stabilization (X-protein-mutated safe variant)"})
    elements.append({"feature": "bGH_polyA_terminator", "length_bp": polya_bp, "role": "Transcription termination and polyadenylation signal"})
    elements.append({"feature": "3prime_ITR_or_flank", "length_bp": itr_half, "role": "Standard non-replicating backbone boundary"})

    cursor = 1
    annotations: list[dict[str, Any]] = []
    for el in elements:
        if el["length_bp"] == 0:
            continue
        end = cursor + el["length_bp"] - 1
        annotations.append({**el, "start_1based": cursor, "end_1based": end})
        cursor = end + 1

    total_bp = cursor - 1
    fits_packaging = total_bp <= int(b_spec["max_payload_bp"])
    cpg_in_cds = cds_dna.count("CG")

    cassette_doc = {
        "design_id": f"CASS-{target}-{backbone.upper()}",
        "indication": indication,
        "human_target": target,
        "modality": b_spec["modality"],
        "somatic_only": True,
        "tissue": tissue,
        "backbone": backbone,
        "tropism_class": b_spec["tropism_class"],
        "replication_modified": False,
        "tropism_modified": False,
        "total_cassette_bp": total_bp,
        "max_payload_bp": b_spec["max_payload_bp"],
        "fits_packaging_limit": fits_packaging,
        "cds_dna_5to3": cds_dna,
        "cds_cpg_count": cpg_in_cds,
        "translation_verified": opt["translation_verified"],
        "annotations": annotations,
        "explainable_scores": {
            "packaging_size_feasibility": {
                "total_bp": total_bp,
                "max_payload_bp": b_spec["max_payload_bp"],
                "utilization_pct": round(100.0 * total_bp / b_spec["max_payload_bp"], 1),
                "verdict": "pass" if fits_packaging else "fail",
                "threshold": f"Total cassette <= {b_spec['max_payload_bp']} bp for {backbone}",
            },
            "cpg_tlr9_cassette_audit": {
                "cds_cpg_count": cpg_in_cds,
                "verdict": "pass" if cpg_in_cds <= 20 else "flag",
                "threshold": "Minimize unmethylated CpG dinucleotides in DNA/AAV cassette to reduce TLR9 activation",
            },
            "scope_and_biosafety_guards": {
                "somatic_only": True,
                "replication_modified": False,
                "tropism_modified": False,
                "verdict": "pass",
                "threshold": "Strictly somatic non-replicating existing therapeutic serotype/backbone only",
            },
        },
        "delivery_status": "pending_wp06",
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "synthetic_pilot": True,
    }
    cassette_doc["design_sha256"] = canonical_sha256_hex(cassette_doc)
    return cassette_doc
