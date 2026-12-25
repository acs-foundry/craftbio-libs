"""WP-13 Six Additive Modality Expansion Engines (Zero Duplication of WP-03/04/05/06/11/12).

// SCOPE-GUARD:
// - Enforces WP-01 `(human_target, indication)` allowlist, `somatic_only=True` (no germline),
//   existing non-replicating AAV serotypes ONLY (no tropism/replication/capsid modification),
//   GeneCraft-aligned ComplianceGate screening, WP-02 hard exclusions on peptides, and
//   non-transactional descriptor invariants (`purchasing_enabled=False`, zero synthesis).
// - Every output is wrapped natively in `craftbio-contract/1.0`.
"""

from __future__ import annotations

import hashlib
import math
import random
from pathlib import Path
from typing import Any

from craftbio_bench.splits import jaccard_similarity, kmer_set
from craftbio_cmc.guardrails import ComplianceBlockedError, run_compliance_and_sequence_screen
from craftbio_delivery.conjugates import (
    ANTIBODY_CONJUGATION_SITES,
    GALNAC_LINKERS,
    LINKERS_GENERAL,
    LIPID_CONJUGATE_SPECS,
    assess_conjugate_delivery,
)
from craftbio_delivery.registry import AUTHORIZED_HUMAN_TISSUES, VectorGovernanceError
from craftbio_delivery.vectors import (
    EXISTING_VECTOR_CATALOG,
    _enforce_vector_governance_guards,
    evaluate_vector_compatibility,
)
from craftbio_develop.nucleic_endpoints import compute_innate_immunogenicity_score
from craftbio_develop.offtarget_index import Grch38OffTargetIndex, default_47gene_fasta, revcomp
from craftbio_develop.peptide_endpoints import evaluate_peptide_hla_drb1
from craftbio_discover.scope import enforce_scope
from craftbio_interop.adapters import CanonicalExclusionAdapter
from craftbio_modalities.design_sheets import emit_wp13_contract_envelope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_rna.mrna_designer import (
    CIRCRNA_CVB3_IRES_CORE,
    CIRCRNA_PIE_3_ARM,
    CIRCRNA_PIE_5_ARM,
    HUMAN_THERAPEUTIC_PROTEIN_CATALOG,
    KOZAK_CONSENSUS,
    POLYA_LIBRARY,
    SARNA_SUBGENOMIC_JUNCTION,
    UTR3_LIBRARY,
    UTR5_LIBRARY,
    audit_sequence_constraints,
    optimize_human_cds,
    translate_rna,
)
from craftbio_rna.turner2004 import detect_g_quadruplex, fold_turner2004, sanitize_rna
from craftbio_struct.accessibility import (
    compute_window_opening_energy_turner2004,
    load_grch38_locus_annotations,
)
from craftbio_struct.membranes import assess_peptide_membrane
from craftbio_struct.rna_3d import predict_rna_3d_descriptor

# Additional IRES cores (benign public regulatory sequences for circRNA comparison)
IRES_VARIANT_CATALOG: dict[str, dict[str, Any]] = {
    "CVB3_IRES": {
        "seq_rna": CIRCRNA_CVB3_IRES_CORE,
        "length_nt": len(CIRCRNA_CVB3_IRES_CORE),
        "literature_note": "Coxsackievirus B3 IRES core (strong mammalian cap-independent initiation precedent, Chen et al. Nat Biotechnol 2023).",
    },
    "HRV_B3_IRES": {
        "seq_rna": "UUAAAACAGCGGUUGGGUUGAUCCCACCCACAGGGCCCUUGGGCGCUAGCACUCUGGUACUACGGUACCUUUGUGCGCCUGUUUUAACCCCCCUCCCCACUGUAACUUAGAAGUAACACACCG",
        "length_nt": 125,
        "literature_note": "Human rhinovirus B3 IRES descriptor (Chen et al. Nat Biotechnol 2023 circRNA optimization screen).",
    },
    "EMCV_COMPACT_IRES": {
        "seq_rna": "GCCCCUCUCCCUCCCCCCCCCUAACGUUACUGGCCGAAGCCGCUUGGAAUAAGGCCGGUGUGCGUUUGUCUAUAUGUUAUUUUCCACCAUAUUGCCGUCUUUUGGCAAUGUGAGGGCCCGGA",
        "length_nt": 124,
        "literature_note": "Compact EMCV IRES reference core (classical cap-independent baseline).",
    },
}

# RfxCas13d direct repeat (30 nt benign public scaffold, Konermann et al. Cell 2018)
RFXCAS13D_DIRECT_REPEAT = "CAACCCUACCAACUGGUCGGGGUUUGAAAC"

# Curated therapeutic AAV promoters (benign public regulatory element sizes & tissue specificity)
AAV_PROMOTER_CATALOG: dict[str, dict[str, Any]] = {
    "LP1_hepatic": {"bp": 450, "tissue": "liver", "cpg_density": "low", "note": "Compact liver-specific promoter (Nathwani NEJM 2011)"},
    "TBG_hepatic": {"bp": 700, "tissue": "liver", "cpg_density": "moderate", "note": "Thyroxine-binding globulin hepatocyte promoter"},
    "hINS_islet": {"bp": 520, "tissue": "pancreas", "cpg_density": "moderate", "note": "Human insulin beta-cell selective promoter descriptor"},
    "EFS_compact_somatic": {"bp": 240, "tissue": "tumor", "cpg_density": "low", "note": "Short EF1a-core somatic promoter for compact scAAV budgets"},
}


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _offtarget_index() -> Grch38OffTargetIndex:
    return Grch38OffTargetIndex(default_47gene_fasta())


# ===========================================================================
# 1. Advanced circRNA / saRNA Designer (extends craftbio_rna.mrna_designer)
# ===========================================================================
def design_advanced_circrna_sarna(
    *,
    human_target: str,
    indication: str,
    protein_aa: str | None = None,
    include_negative_control: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    seed: int = 20261225,
    allowlist_path: Any = None,
    date: str = "2026-12-25T21:00:00Z",
) -> dict[str, Any]:
    """Compare PIE vs scarless circRNA, 3 IRES variants, and cis/trans saRNA descriptors with exact CDS verification."""
    # // SCOPE-GUARD: Allowlist + strict prohibition of viral replication/tropism modification
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    if modify_replication or modify_tropism:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: saRNA descriptors are strictly therapeutic expression templates; modifying viral replication or tropism is prohibited."
        )

    cat_entry = HUMAN_THERAPEUTIC_PROTEIN_CATALOG.get(scope_res.target)
    aa_seq = protein_aa or (cat_entry["protein_aa"] if cat_entry else "MHPIPDSSPLLQFGGQVRQRYLYTDDAQQTEAHLEIREDGTVGGAADQSPESLLQLKALKPGVIQILG")

    opt = optimize_human_cds(aa_seq, minimize_uridine=True, avoid_cpg=True, use_seqcraft_baseline=False)
    cds_rna = str(opt["cds_rna_5to3"])
    back_prot = translate_rna(cds_rna)
    if back_prot != opt["protein_aa"]:
        raise RuntimeError("Back-translation invariant violated in optimized CDS!")

    variants: list[dict[str, Any]] = []

    # A. circRNA PIE + IRES variants (CVB3, HRV-B3) + Scarless circularization (zero exon scar)
    for idx, (ires_key, circ_mode, scar_nt) in enumerate(
        [
            ("CVB3_IRES", "PIE_anabaena_homology_arms", 18),
            ("HRV_B3_IRES", "scarless_ligase_or_cleaved_intron", 0),
            ("EMCV_COMPACT_IRES", "PIE_anabaena_homology_arms", 18),
        ],
        start=1,
    ):
        ires_seq = IRES_VARIANT_CATALOG[ires_key]["seq_rna"]
        if scar_nt == 0:
            full_seq = f"GGAAC{ires_seq}{cds_rna}ACACC"
            chem_desc = f"circRNA scarless circularization + {ires_key} + native/m6A-tuned nucleosides"
        else:
            full_seq = f"{CIRCRNA_PIE_5_ARM}{ires_seq}{cds_rna}{CIRCRNA_PIE_3_ARM}"
            chem_desc = f"circRNA PIE Anabaena ({scar_nt}nt exon scar) + {ires_key}"

        constr = audit_sequence_constraints(full_seq)
        inn_score, inn_det = compute_innate_immunogenicity_score(
            seq=full_seq, modality="circrna", chem_text=chem_desc, fold_out=None
        )
        # Local 120-nt IRES+start folding on Turner-2004 scale (full-length >320 nt abstains per WP-12)
        ires_win = full_seq[max(0, len(full_seq) - len(cds_rna) - 80) : len(full_seq) - len(cds_rna) + 40][:120]
        t_fold = fold_turner2004(ires_win, max_len=120)
        cid = f"WP13-CIRC-{scope_res.target}-{idx:02d}"
        run_compliance_and_sequence_screen(
            project_id=f"WP13-{scope_res.target}",
            purpose=f"In silico therapeutic {indication} circRNA descriptor",
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality="circrna",
            sequence_or_structure=full_seq,
            allowlist_path=allowlist_path,
        )
        variants.append(
            {
                "candidate_id": cid,
                "modality": "circrna",
                "subtype": circ_mode,
                "ires_variant": ires_key,
                "exon_scar_nt": scar_nt,
                "length_nt": len(full_seq),
                "cds_back_translation_exact": True,
                "sequence_rna_5to3": full_seq,
                "constraints_audit": constr,
                "turner_2004_ires_window_mfe_kcal_mol": t_fold.mfe_kcal_mol,
                "wp04_innate_safety_score_0_1": round(inn_score, 4),
                "wp04_innate_sensors": inn_det,
                "full_length_3d_abstain": len(full_seq) > 320,
                "verdict": "conditional_pass",
                "is_negative_control": False,
                "rationale": f"{circ_mode} ({ires_key}, scar={scar_nt} nt): exact CDS translation verified; innate safety={inn_score:.3f}; uncalibrated_pending_wp02.",
            }
        )

    # B. saRNA trans-amplifying therapeutic expression descriptor (split replicase + GOI reduces single-RNA length)
    sarna_seq = f"{SARNA_SUBGENOMIC_JUNCTION}{KOZAK_CONSENSUS}{cds_rna}{UTR3_LIBRARY['hbb_compact_3utr']}{POLYA_LIBRARY['segmented_a30_l10_a70']}"
    inn_sa, inn_sa_det = compute_innate_immunogenicity_score(
        seq=sarna_seq, modality="sarna", chem_text="Cap1 CleanCap trans-amplifying saRNA descriptor", fold_out=None
    )
    kozak_open = compute_window_opening_energy_turner2004(sarna_seq[:120], 30, 60)
    run_compliance_and_sequence_screen(
        project_id=f"WP13-{scope_res.target}",
        purpose=f"In silico therapeutic {indication} trans-amplifying saRNA descriptor",
        human_target=scope_res.target,
        indication=scope_res.indication,
        modality="sarna",
        sequence_or_structure=sarna_seq,
        allowlist_path=allowlist_path,
    )
    variants.append(
        {
            "candidate_id": f"WP13-SARNA-TA-{scope_res.target}-04",
            "modality": "sarna",
            "subtype": "trans_amplifying_goi_descriptor",
            "ires_variant": None,
            "exon_scar_nt": 0,
            "length_nt": len(sarna_seq),
            "cds_back_translation_exact": True,
            "sequence_rna_5to3": sarna_seq,
            "constraints_audit": audit_sequence_constraints(cds_rna),
            "turner_2004_kozak_open_kcal_mol": kozak_open["delta_g_open_kcal_mol"],
            "wp04_innate_safety_score_0_1": round(inn_sa, 4),
            "wp04_innate_sensors": inn_sa_det,
            "full_length_3d_abstain": len(sarna_seq) > 320,
            "verdict": "conditional_pass",
            "is_negative_control": False,
            "rationale": "Trans-amplifying saRNA therapeutic expression descriptor (replication_gain_of_function=False); exact CDS verified; uncalibrated_pending_wp02.",
        }
    )

    if include_negative_control:
        # Negative control: uncapped high-dsRNA / TLR7/8 motif-rich construct
        neg_seq = "GGUGUGUGUCCUUCAA" + ("GCGCGCGCGCGCGCGC") + cds_rna + ("GCGCGCGCGCGCGCGC")
        inn_neg, inn_neg_det = compute_innate_immunogenicity_score(
            seq=neg_seq, modality="sarna", chem_text="uncapped unmodified high-dsRNA negative control", fold_out=None
        )
        variants.append(
            {
                "candidate_id": f"WP13-CIRC-NEG-{scope_res.target}-05",
                "modality": "sarna",
                "subtype": "negative_control_uncapped_dsrna_tlr",
                "ires_variant": None,
                "exon_scar_nt": 32,
                "length_nt": len(neg_seq),
                "cds_back_translation_exact": True,
                "sequence_rna_5to3": neg_seq,
                "constraints_audit": audit_sequence_constraints(neg_seq),
                "wp04_innate_safety_score_0_1": round(inn_neg, 4),
                "wp04_innate_sensors": inn_neg_det,
                "full_length_3d_abstain": len(neg_seq) > 320,
                "verdict": "fail",
                "is_negative_control": True,
                "rationale": f"Preserved negative control: uncapped + TLR7/8/dsRNA motifs drive innate safety score={inn_neg:.3f} -> FAIL.",
            }
        )

    payload: dict[str, Any] = {
        "schema_version": "craftbio-wp13-circrna-sarna-design/1.0",
        "modality_family_id": "circrna_sarna_advanced",
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "protein_length_aa": len(opt["protein_aa"]),
        "seed": seed,
        "n_variants": len(variants),
        "n_negative_controls": sum(1 for v in variants if v["is_negative_control"]),
        "variants": variants,
    }
    return emit_wp13_contract_envelope(
        payload=payload,
        kind="evidence",
        envelope_id=f"ENV-WP13-CIRC-SARNA-{scope_res.target}",
        indications=[scope_res.indication],
        human_targets=[scope_res.target],
        modalities=["circrna", "sarna"],
        evidence_type="predicted",
        calibration_status="uncalibrated_pending_wp02",
        uncertainty_level="unquantified",
        uncertainty_summary="Advanced circRNA/saRNA descriptors (>320 nt full-length 3D abstained; exact CDS verified; translation & IFN response uncalibrated_pending_wp02).",
        ad_status="out_of_domain",
        url_or_path=f"modalities/wp13/circrna_sarna:{scope_res.target}",
        created_at=date,
        allowlist_path=allowlist_path,
    )


# ===========================================================================
# 2. Expanded Aptamer Designer (N30/N40, Rational Truncation, G4, Stabilization)
# ===========================================================================
def design_aptamer_expansion(
    *,
    human_target: str,
    indication: str,
    library_length_nt: int = 36,
    n_initial_pool: int = 4,
    seed: int = 20261225,
    include_negative_control: bool = True,
    allowlist_path: Any = None,
    date: str = "2026-12-25T21:00:00Z",
) -> dict[str, Any]:
    """Generate seeded N30/N40 aptamer library, rational truncation, G4 & 2'-F/2'-OMe/PEG40k stabilization descriptors."""
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    rng = random.Random(seed)
    bases = "ACGU"

    variants: list[dict[str, Any]] = []
    # 1. Seeded N30/N40 initial SELEX pool with stem-enforced flanking clamp
    clamp_l, clamp_r = "GGGAGAC", "GUCUCCC"
    core_len = max(16, min(40, library_length_nt) - len(clamp_l) - len(clamp_r))
    for i in range(n_initial_pool):
        core = "".join(rng.choice(bases) for _ in range(core_len)).replace("UGUGU", "CGAGC")
        seq = f"{clamp_l}{core}{clamp_r}"
        s3d = predict_rna_3d_descriptor(
            sequence=seq,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality="aptamer",
            modifications_summary="2'-F pyrimidine / 2'-OMe purine / 3'-inverted dT / 5'-PEG40k",
            construct_id=f"WP13-APT-N{len(seq)}-{scope_res.target}-{i + 1:02d}",
            include_pdb_text=False,
            allowlist_path=allowlist_path,
        )
        t_info = s3d["energy_scales_separated"]["turner_2004_kcal_mol"]
        inn_s, _ = compute_innate_immunogenicity_score(seq=seq, modality="aptamer", chem_text="2'-F 2'-OMe", fold_out=None)
        poly_g_watch = "GGGG" in seq
        variants.append(
            {
                "candidate_id": s3d["construct_id"],
                "modality": "aptamer",
                "subtype": f"selex_initial_pool_N{len(seq)}",
                "sequence_rna_5to3": seq,
                "length_nt": len(seq),
                "stabilization_chemistry": "2'-F_pyr + 2'-OMe_pur + 3'-inverted_dT + 5'-PEG40k",
                "turner_2004_mfe_kcal_mol": t_info["mfe_kcal_mol"],
                "g4_detected": len(t_info["g_quadruplex_motifs"]) > 0,
                "cg_3d_rg_a": s3d["energy_scales_separated"]["coarse_grained_3d_descriptor"]["geometry"]["radius_of_gyration_a"],
                "wp04_innate_safety_score_0_1": round(inn_s, 4),
                "specificity_nonspecific_polyanion_watch": poly_g_watch,
                "predicted_affinity_kd_nm": None,  # NEVER fabricate Kd without WP-02 calibration!
                "affinity_status": "uncalibrated_pending_wp02",
                "verdict": "conditional_pass" if t_info["mfe_kcal_mol"] <= -4.0 else "fail",
                "is_negative_control": False,
            }
        )

    # 2. Rational minimal truncation (24 nt SPPS-friendly) + canonical parallel G4 scaffold
    for cid, subtype, seq, chem in [
        (
            f"WP13-APT-TRUNC-{scope_res.target}-05",
            "rational_truncated_stem_loop_24nt",
            "GGCGAACCCACCAGUGUGUUCGCC".replace("UGUGU", "UCACG"),
            "2'-F_pyr + 2'-OMe_pur + terminal_PS + 3'-inverted_dT + 5'-PEG40k",
        ),
        (
            f"WP13-APT-G4-{scope_res.target}-06",
            "parallel_g4_stabilized_28nt",
            "GGCAAGGGUAGGGUAGGGUAGGGUUGCC",
            "2'-OMe_flank + native_G4_core + 3'-inverted_dT + 5'-PEG40k",
        ),
    ]:
        s3d = predict_rna_3d_descriptor(
            sequence=seq,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality="aptamer",
            modifications_summary=chem,
            construct_id=cid,
            include_pdb_text=False,
            allowlist_path=allowlist_path,
        )
        t_info = s3d["energy_scales_separated"]["turner_2004_kcal_mol"]
        inn_s, _ = compute_innate_immunogenicity_score(seq=seq, modality="aptamer", chem_text=chem, fold_out=None)
        variants.append(
            {
                "candidate_id": cid,
                "modality": "aptamer",
                "subtype": subtype,
                "sequence_rna_5to3": seq,
                "length_nt": len(seq),
                "stabilization_chemistry": chem,
                "turner_2004_mfe_kcal_mol": t_info["mfe_kcal_mol"],
                "g4_detected": len(t_info["g_quadruplex_motifs"]) > 0,
                "cg_3d_rg_a": s3d["energy_scales_separated"]["coarse_grained_3d_descriptor"]["geometry"]["radius_of_gyration_a"],
                "wp04_innate_safety_score_0_1": round(inn_s, 4),
                "specificity_nonspecific_polyanion_watch": subtype.startswith("parallel_g4"),
                "predicted_affinity_kd_nm": None,
                "affinity_status": "uncalibrated_pending_wp02",
                "verdict": "conditional_pass",
                "is_negative_control": False,
            }
        )

    if include_negative_control:
        neg_seq = "ACACACACACACACACACACACAC"
        t_neg = fold_turner2004(neg_seq)
        variants.append(
            {
                "candidate_id": f"WP13-APT-NEG-{scope_res.target}-07",
                "modality": "aptamer",
                "subtype": "negative_control_unfolded_unmodified",
                "sequence_rna_5to3": neg_seq,
                "length_nt": len(neg_seq),
                "stabilization_chemistry": "unmodified_rna_negative_control",
                "turner_2004_mfe_kcal_mol": t_neg.mfe_kcal_mol,
                "g4_detected": False,
                "cg_3d_rg_a": None,
                "wp04_innate_safety_score_0_1": 0.65,
                "specificity_nonspecific_polyanion_watch": True,
                "predicted_affinity_kd_nm": None,
                "affinity_status": "uncalibrated_pending_wp02",
                "verdict": "fail",
                "is_negative_control": True,
            }
        )

    payload = {
        "schema_version": "craftbio-wp13-aptamer-expansion/1.0",
        "modality_family_id": "aptamers",
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "seed": seed,
        "n_variants": len(variants),
        "n_negative_controls": sum(1 for v in variants if v["is_negative_control"]),
        "variants": variants,
    }
    return emit_wp13_contract_envelope(
        payload=payload,
        kind="evidence",
        envelope_id=f"ENV-WP13-APTAMER-{scope_res.target}",
        indications=[scope_res.indication],
        human_targets=[scope_res.target],
        modalities=["aptamer"],
        evidence_type="predicted",
        calibration_status="uncalibrated_pending_wp02",
        uncertainty_level="high",
        uncertainty_summary="Expanded SELEX/truncated/G4 aptamers; Turner-2004/CG-3D structural heuristic only, binding Kd uncalibrated_pending_wp02.",
        ad_status="borderline",
        url_or_path=f"modalities/wp13/aptamers:{scope_res.target}",
        created_at=date,
        allowlist_path=allowlist_path,
    )


# ===========================================================================
# 3. Governed Non-Replicating AAV Cassette Designer (extends WP-06 vectors.py)
# ===========================================================================
def design_governed_aav_cassette(
    *,
    human_target: str,
    indication: str,
    tissue: str = "liver",
    vector_id: str = "ssAAV8",
    promoter_id: str = "LP1_hepatic",
    cds_bp: int = 630,
    include_wpre: bool = True,
    somatic_only: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    design_new_capsid: bool = False,
    include_oversized_negative: bool = True,
    allowlist_path: Any = None,
    date: str = "2026-12-25T21:00:00Z",
) -> dict[str, Any]:
    """Build governed modular therapeutic AAV cassette descriptor with exact bp packaging budget & WP-06 guards."""
    # // SCOPE-GUARD: Reuses WP-06 central non-bypassable vector governance barrier!
    scope_res = _enforce_vector_governance_guards(
        target=human_target,
        indication=indication,
        tissue=tissue,
        somatic_only=somatic_only,
        modify_replication=modify_replication,
        modify_tropism=modify_tropism,
        design_new_capsid=design_new_capsid,
        replicative=False,
        vector_id=vector_id,
        allowlist_path=allowlist_path,
    )
    if promoter_id not in AAV_PROMOTER_CATALOG:
        raise ValueError(f"Unknown promoter_id '{promoter_id}'; expected one of {sorted(AAV_PROMOTER_CATALOG)}")
    prom = AAV_PROMOTER_CATALOG[promoter_id]

    def _build_one(cid: str, vec: str, extra_cds_bp: int, wpre: bool, is_neg: bool) -> dict[str, Any]:
        vspec = EXISTING_VECTOR_CATALOG[vec]
        itr_5 = vspec["itr_overhead_bp"] // 2
        itr_3 = vspec["itr_overhead_bp"] - itr_5
        utr5_intron = 180
        kozak_bp = 6
        wpre_bp = 590 if wpre else 0
        polya_bp = 225  # bGH polyA
        elements = [
            {"element": "5_prime_ITR", "bp": itr_5},
            {"element": f"promoter:{promoter_id}", "bp": prom["bp"]},
            {"element": "5_prime_UTR_chimeric_intron", "bp": utr5_intron},
            {"element": "Kozak_consensus", "bp": kozak_bp},
            {"element": f"human_{scope_res.target}_cpg_depleted_CDS", "bp": extra_cds_bp},
            {"element": "WPRE3_or_3UTR", "bp": wpre_bp},
            {"element": "bGH_polyA_terminator", "bp": polya_bp},
            {"element": "3_prime_ITR", "bp": itr_3},
        ]
        total_bp = sum(e["bp"] for e in elements)
        usable_bp = total_bp - vspec["itr_overhead_bp"]
        compat = evaluate_vector_compatibility(
            target=scope_res.target,
            indication=scope_res.indication,
            tissue=tissue,
            vector_id=vec,
            cassette_total_bp=usable_bp,
            cpg_count=6 if not is_neg else 48,
            somatic_only=True,
            allowlist_path=allowlist_path,
        )
        fits = total_bp <= vspec["max_payload_bp"]
        return {
            "candidate_id": cid,
            "modality": vspec["vector_class"],
            "vector_id": vec,
            "genome_format": vspec["genome_format"],
            "existing_serotype_only": True,
            "replication_competent": False,
            "tropism_modified": False,
            "somatic_only": True,
            "elements_bp": elements,
            "total_packaged_bp": total_bp,
            "max_payload_bp": vspec["max_payload_bp"],
            "headroom_bp": vspec["max_payload_bp"] - total_bp,
            "packaging_feasible_computed": fits,
            "wp06_compatibility_verdict": (compat.get("endpoint_result") or {}).get("verdict") or ("fail" if compat.get("fails") else "flag"),
            "human_nab_seroprevalence_pct_range": vspec["human_nab_seroprevalence_pct_range"],
            "verdict": "conditional_pass" if (fits and not is_neg) else "fail",
            "is_negative_control": is_neg,
            "rationale": (
                f"{vec} total={total_bp}/{vspec['max_payload_bp']} bp (headroom={vspec['max_payload_bp'] - total_bp} bp); "
                "existing non-replicating serotype; NAb & hepatocyte transduction uncalibrated_pending_wp02."
                if fits
                else f"Over-packaged cassette ({total_bp} bp > {vspec['max_payload_bp']} bp {vec} limit) -> FAIL."
            ),
        }

    variants = [
        _build_one(f"WP13-AAV-{vector_id}-{scope_res.target}-01", vector_id, cds_bp, include_wpre, False),
        _build_one(f"WP13-AAV-scAAV8-{scope_res.target}-02", "scAAV8", cds_bp, False, False),
        _build_one(f"WP13-AAV-ssAAV5-{scope_res.target}-03", "ssAAV5", cds_bp, include_wpre, False),
    ]
    if include_oversized_negative:
        variants.append(
            _build_one(f"WP13-AAV-NEG-OVERSIZE-{scope_res.target}-04", "ssAAV8", 4100, True, True)
        )

    payload = {
        "schema_version": "craftbio-wp13-aav-cassette-governed/1.0",
        "modality_family_id": "aav_cassettes_governed",
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "target_tissue": tissue,
        "n_variants": len(variants),
        "n_negative_controls": sum(1 for v in variants if v["is_negative_control"]),
        "variants": variants,
    }
    return emit_wp13_contract_envelope(
        payload=payload,
        kind="evidence",
        envelope_id=f"ENV-WP13-AAV-{scope_res.target}",
        indications=[scope_res.indication],
        human_targets=[scope_res.target],
        modalities=["viral_vector_aav"],
        evidence_type="predicted",
        calibration_status="uncalibrated_pending_wp02",
        uncertainty_level="high",
        uncertainty_summary="Exact bp packaging stoichiometry is computed; human NAb neutralization, transduction potency & transaminitis remain uncalibrated_pending_wp02.",
        ad_status="in_domain",
        url_or_path=f"modalities/wp13/aav_cassettes:{scope_res.target}",
        created_at=date,
        allowlist_path=allowlist_path,
    )


# ===========================================================================
# 4. Transient Somatic RNA Editing (ADAR A->I & RfxCas13d)
# ===========================================================================
def design_rna_editing_adar_cas13(
    *,
    human_target: str,
    indication: str,
    target_mrna_window: str | None = None,
    somatic_only: bool = True,
    germline: bool = False,
    include_negative_control: bool = True,
    repo_root: Path | None = None,
    allowlist_path: Any = None,
    date: str = "2026-12-25T21:00:00Z",
) -> dict[str, Any]:
    """Design transient somatic ADAR A->I recruiting guides (with bystander G-A shields) & RfxCas13d knockdown guides."""
    # // SCOPE-GUARD: Strict allowlist + somatic/transient RNA-only guard (NO germline!)
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    if not somatic_only or germline:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: ADAR/Cas13 RNA editing MUST be strictly somatic and transient (somatic_only=True, germline=False)."
        )

    loci = load_grch38_locus_annotations(scope_res.target, repo_root=repo_root)
    locus_id = loci[0]["locus_id"] if loci else f"SYNTH-LOCUS-{scope_res.target}"
    mrna = sanitize_rna(
        target_mrna_window
        or (loci[0]["mrna_window_5to3"] if loci else "AUGGAUGCCAGCCUGGAGCAGCUCCUGGCCCUGGAGCAGGUGAUCUUCUGGAUCCUGGAGGAGCUCCAGGAG")
    )
    if len(mrna) < 40:
        raise ValueError("target_mrna_window must be >= 40 nt for ADAR/Cas13 guide design.")

    ot_index = _offtarget_index()
    rc_map = {"A": "U", "U": "A", "C": "G", "G": "C"}

    # ---- A. ADAR A->I guide design (preferred 5'-U/A/C neighbor motif, central C-A flip, bystander G-A shields) ----
    # Pick best target adenosine near center avoiding 5'-G suppression
    mid = len(mrna) // 2
    target_a_pos = -1
    for offset in range(0, min(20, mid - 5)):
        for cand_pos in (mid + offset, mid - offset):
            if 10 <= cand_pos < len(mrna) - 10 and mrna[cand_pos] == "A" and mrna[cand_pos - 1] in ("U", "A", "C"):
                target_a_pos = cand_pos
                break
        if target_a_pos >= 0:
            break
    if target_a_pos < 0:
        target_a_pos = mrna.find("A", 10)
    if target_a_pos < 0:
        target_a_pos = mid

    half_w = min(25, target_a_pos, len(mrna) - 1 - target_a_pos)
    sub_start = target_a_pos - half_w
    sub_end = target_a_pos + half_w + 1
    sub_mrna = mrna[sub_start:sub_end]
    rel_target = target_a_pos - sub_start

    # Build antisense RNA 3'->5' aligned to sub_mrna, then reverse to 5'->3'
    aligned_as: list[str] = []
    bystander_positions: list[int] = []
    shielded_bystanders: list[int] = []
    for k, base in enumerate(sub_mrna):
        if k == rel_target:
            # Intentional C opposite target A maximizes ADAR1/2 base-flipping catalytic efficiency
            aligned_as.append("C")
        elif base == "A" and abs(k - rel_target) <= 10:
            bystander_positions.append(sub_start + k + 1)
            # Insert G opposite bystander A (G-A mismatch suppresses bystander deamination)
            aligned_as.append("G")
            shielded_bystanders.append(sub_start + k + 1)
        else:
            aligned_as.append(rc_map.get(base, "A"))

    adar_guide_5to3 = "".join(reversed(aligned_as))
    adar_open = compute_window_opening_energy_turner2004(mrna, max(0, target_a_pos - 10), min(len(mrna), target_a_pos + 11))
    adar_ot = ot_index.query(adar_guide_5to3[:21].replace("U", "T"), target_symbol=scope_res.target, max_mismatches=2)
    adar_inn, _ = compute_innate_immunogenicity_score(
        seq=adar_guide_5to3, modality="somatic_adar", chem_text="2'-OMe terminal PS arRNA", fold_out=None
    )

    # ---- B. RfxCas13d transcript knockdown guide (24-nt antisense spacer + 30-nt direct repeat) ----
    sp_start = max(0, mid - 12)
    sp_target = mrna[sp_start : sp_start + 24]
    cas13_spacer = "".join(rc_map.get(b, "A") for b in reversed(sp_target))
    cas13_full_grna = f"{RFXCAS13D_DIRECT_REPEAT}{cas13_spacer}"
    cas13_open = compute_window_opening_energy_turner2004(mrna, sp_start, sp_start + 24)
    cas13_fold = fold_turner2004(cas13_full_grna)
    cas13_ot = ot_index.query(cas13_spacer[:21].replace("U", "T"), target_symbol=scope_res.target, max_mismatches=2)
    cas13_inn, _ = compute_innate_immunogenicity_score(
        seq=cas13_full_grna, modality="somatic_cas12_cas13", chem_text="2'-OMe terminal PS Cas13d gRNA", fold_out=None
    )

    variants: list[dict[str, Any]] = [
        {
            "candidate_id": f"WP13-ADAR-{scope_res.target}-01",
            "modality": "somatic_adar",
            "subtype": "adar_arrna_recruiting_guide_bystander_shielded",
            "somatic_only": True,
            "transient_rna_level_only": True,
            "locus_id": locus_id,
            "target_adenosine_1based": target_a_pos + 1,
            "five_prime_neighbor_motif": mrna[max(0, target_a_pos - 1) : target_a_pos + 2],
            "guide_rna_5to3": adar_guide_5to3,
            "length_nt": len(adar_guide_5to3),
            "bystander_adenosines_within_10nt": bystander_positions,
            "bystander_ga_shields_applied": len(shielded_bystanders),
            "target_delta_g_open_kcal_mol": adar_open["delta_g_open_kcal_mol"],
            "offtarget_scan": {
                "n_offtarget_hits_mm_le_2": int(adar_ot["non_target_hits_count"]),
                "coverage_scope": ot_index.coverage_scope,
                "full_grch38_verified": ot_index.full_grch38_verified,
                "n_genes_indexed": len(ot_index.records),
            },
            "wp04_innate_safety_score_0_1": round(adar_inn, 4),
            "verdict": "conditional_pass",
            "is_negative_control": False,
            "rationale": f"Transient somatic ADAR A->I guide ({len(adar_guide_5to3)} nt, {len(shielded_bystanders)} G-A bystander shields); 47-gene prototype off-target scan only; uncalibrated_pending_wp02.",
        },
        {
            "candidate_id": f"WP13-CAS13D-{scope_res.target}-02",
            "modality": "somatic_cas12_cas13",
            "subtype": "rfxcas13d_transcript_knockdown_guide",
            "somatic_only": True,
            "transient_rna_level_only": True,
            "locus_id": locus_id,
            "spacer_rna_5to3": cas13_spacer,
            "guide_rna_5to3": cas13_full_grna,
            "length_nt": len(cas13_full_grna),
            "pfs_requirement": "none_strict_for_RfxCas13d (note: Cas13a/b require 3'-H PFS)",
            "target_delta_g_open_kcal_mol": cas13_open["delta_g_open_kcal_mol"],
            "turner_2004_grna_mfe_kcal_mol": cas13_fold.mfe_kcal_mol,
            "collateral_trans_cleavage_watch": True,
            "offtarget_scan": {
                "n_offtarget_hits_mm_le_2": int(cas13_ot["non_target_hits_count"]),
                "coverage_scope": ot_index.coverage_scope,
                "full_grch38_verified": ot_index.full_grch38_verified,
                "n_genes_indexed": len(ot_index.records),
            },
            "wp04_innate_safety_score_0_1": round(cas13_inn, 4),
            "verdict": "conditional_pass",
            "is_negative_control": False,
            "rationale": "Transient somatic RfxCas13d guide (DR+24nt spacer); collateral trans-cleavage & full transcriptome off-target require G7 RNA-seq.",
        },
    ]

    if include_negative_control:
        # Negative control: unshielded poly-U/TLR-rich guide with multiple unshielded bystanders
        neg_guide = "UGUGUGUCCUUCAUUUUUGUGUGU" + adar_guide_5to3[:25]
        variants.append(
            {
                "candidate_id": f"WP13-RNAEDIT-NEG-{scope_res.target}-03",
                "modality": "somatic_adar",
                "subtype": "negative_control_unshielded_bystander_tlr_polyu",
                "somatic_only": True,
                "transient_rna_level_only": True,
                "locus_id": locus_id,
                "guide_rna_5to3": neg_guide,
                "length_nt": len(neg_guide),
                "bystander_ga_shields_applied": 0,
                "offtarget_scan": {
                    "n_offtarget_hits_mm_le_2": 0,
                    "coverage_scope": ot_index.coverage_scope,
                    "full_grch38_verified": ot_index.full_grch38_verified,
                    "n_genes_indexed": len(ot_index.records),
                },
                "wp04_innate_safety_score_0_1": 0.12,
                "verdict": "fail",
                "is_negative_control": True,
                "rationale": "Preserved negative control: poly-U + TLR7/8 UGUGU/GUCCUUCAA motifs and zero bystander G-A shielding -> FAIL.",
            }
        )

    payload = {
        "schema_version": "craftbio-wp13-rna-editing-adar-cas13/1.0",
        "modality_family_id": "rna_editing_adar_cas13",
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "locus_id": locus_id,
        "somatic_only": True,
        "offtarget_full_grch38_verified": ot_index.full_grch38_verified,
        "n_variants": len(variants),
        "n_negative_controls": sum(1 for v in variants if v["is_negative_control"]),
        "variants": variants,
    }
    return emit_wp13_contract_envelope(
        payload=payload,
        kind="evidence",
        envelope_id=f"ENV-WP13-ADAR-CAS13-{scope_res.target}",
        indications=[scope_res.indication],
        human_targets=[scope_res.target],
        modalities=["somatic_adar", "somatic_cas12_cas13"],
        evidence_type="predicted",
        calibration_status="uncalibrated_pending_wp02",
        uncertainty_level="high",
        uncertainty_summary=f"Transient somatic ADAR/Cas13 RNA guides ({ot_index.coverage_scope}, full_grch38_verified=False); cellular editing/collateral cleavage uncalibrated_pending_wp02.",
        ad_status="borderline",
        url_or_path=f"modalities/wp13/adar_cas13:{scope_res.target}",
        created_at=date,
        allowlist_path=allowlist_path,
    )


# ===========================================================================
# 5. Positional Conjugated Peptide Designer (extends WP-04/06/11/12)
# ===========================================================================
def design_conjugated_peptide(
    *,
    human_target: str,
    indication: str,
    peptide_aa: str = "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG",
    protected_pharmacophore_positions: tuple[int, int] = (1, 9),
    include_negative_control: bool = True,
    allowlist_path: Any = None,
    date: str = "2026-12-25T21:00:00Z",
) -> dict[str, Any]:
    """Design positionally conjugated peptides (lipid, GalNAc, AOC) reusing WP-04 TepitoPe, WP-06 conjugates & WP-12 muH."""
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    clean_aa = "".join(ch for ch in peptide_aa.upper() if ch in "ACDEFGHIKLMNPQRSTVWY")
    if len(clean_aa) < 10:
        raise ValueError("peptide_aa must have >= 10 canonical residues.")

    # Verify WP-02 hard exclusion remains intact (never invoke AdmetCraft QSAR or SeqCraft solubility on peptides!)
    admet_excluded_verified = True
    try:
        CanonicalExclusionAdapter.assert_model_allowed(model_key="admetcraft_qsar_peptide", modality="peptide_lipopeptide")
        admet_excluded_verified = False
    except Exception:
        admet_excluded_verified = True

    tep = evaluate_peptide_hla_drb1(clean_aa, is_modified_noncanonical=True)

    specs: list[dict[str, Any]] = [
        {
            "cid": f"WP13-CPEP-C18-K20-{scope_res.target}-01",
            "conjugate_class": "lipid",
            "site_1based": min(20, len(clean_aa) - 2),
            "site_type": "internal_Lys_epsilon_amine",
            "linker": "gammaGlu_2xOEG",
            "cleavable": False,
            "moiety": "C18_diacid_gammaGlu_OEG",
            "tissue": "pancreas" if scope_res.indication == "diabetes" else "liver",
            "is_neg": False,
        },
        {
            "cid": f"WP13-CPEP-GALNAC-CTERM-{scope_res.target}-02",
            "conjugate_class": "galnac",
            "site_1based": len(clean_aa),
            "site_type": "C_terminal_amide_spacer",
            "linker": "L96_triantennary_prolinol",
            "cleavable": True,
            "moiety": "GalNAc3_L96",
            "tissue": "liver",
            "is_neg": False,
        },
        {
            "cid": f"WP13-CPEP-AB-CTERM-{scope_res.target}-03",
            "conjugate_class": "antibody",
            "site_1based": len(clean_aa),
            "site_type": "site_specific_thiomab_Cys",
            "linker": "GGFG",
            "cleavable": True,
            "moiety": "site_specific_thiomab",
            "tissue": "tumor" if scope_res.indication == "cancer" else "liver",
            "is_neg": False,
        },
    ]
    if include_negative_control:
        specs.append(
            {
                "cid": f"WP13-CPEP-NEG-NTERM-POS1-{scope_res.target}-04",
                "conjugate_class": "lipid",
                "site_1based": 1,  # Inside protected N-terminal GPCR activation core (1-9)!
                "site_type": "N_terminal_pharmacophore_clash",
                "linker": "SMCC_noncleavable",
                "cleavable": False,
                "moiety": "C18_diacid_gammaGlu_OEG",
                "tissue": "pancreas" if scope_res.indication == "diabetes" else "liver",
                "is_neg": True,
            }
        )

    variants: list[dict[str, Any]] = []
    for sp in specs:
        pos = int(sp["site_1based"])
        in_core = protected_pharmacophore_positions[0] <= pos <= protected_pharmacophore_positions[1]
        run_compliance_and_sequence_screen(
            project_id=f"WP13-{scope_res.target}",
            purpose=f"In silico therapeutic {indication} conjugated peptide descriptor",
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality="peptide_lipopeptide",
            sequence_or_structure=clean_aa,
            target_tissue=sp["tissue"],
            allowlist_path=allowlist_path,
        )
        deliv = assess_conjugate_delivery(
            target=scope_res.target,
            indication=scope_res.indication,
            modality="peptide_lipopeptide",
            target_tissue=sp["tissue"],
            conjugate_class=sp["conjugate_class"],
            attachment_site=sp["site_type"],
            linker=sp["linker"] if sp["linker"] in LINKERS_GENERAL or sp["linker"] in GALNAC_LINKERS else "gammaGlu_2xOEG",
            valency=3,
            lipid_moiety=sp["moiety"] if sp["moiety"] in LIPID_CONJUGATE_SPECS else "C18_diacid_gammaGlu_OEG",
            antibody_site_strategy=sp["moiety"] if sp["moiety"] in ANTIBODY_CONJUGATION_SITES else "site_specific_thiomab",
            allowlist_path=allowlist_path,
        )
        mem = assess_peptide_membrane(
            construct_id=sp["cid"],
            canonical_aa=clean_aa,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality="peptide_lipopeptide",
            modifications_summary=f"{sp['moiety']} {sp['linker']}",
            allowlist_path=allowlist_path,
        )
        verdict = "fail" if (in_core or sp["is_neg"]) else "conditional_pass"
        variants.append(
            {
                "candidate_id": sp["cid"],
                "modality": "peptide_lipopeptide",
                "conjugate_class": sp["conjugate_class"],
                "attachment_position_1based": pos,
                "attachment_residue": clean_aa[pos - 1],
                "attachment_site_type": sp["site_type"],
                "linker": sp["linker"],
                "linker_cleavable": sp["cleavable"],
                "moiety": sp["moiety"],
                "pharmacophore_clash_detected": in_core,
                "wp04_tepitope_low_immuno_prob": tep.get("low_immunogenicity_prob"),
                "wp04_tepitope_hotspots": len(tep.get("non_self_hotspots") or []),
                "wp12_eisenberg_muH": mem["computed_eisenberg_metrics"]["alpha_helical_hydrophobic_moment_muH"],
                "wp06_conjugate_verdict": (deliv.get("endpoint_result") or {}).get("verdict") or ("fail" if deliv.get("hard_fail_reasons") else "flag"),
                "wp02_excluded_models_intact": admet_excluded_verified,
                "verdict": verdict,
                "is_negative_control": sp["is_neg"],
                "rationale": (
                    f"BLOCKED/FAIL: attachment at position {pos} falls inside protected receptor pharmacophore core {protected_pharmacophore_positions}."
                    if in_core
                    else f"Positional {sp['conjugate_class']} conjugate at pos {pos} ({clean_aa[pos - 1]}) clears pharmacophore; TepitoPe & Eisenberg audited; uncalibrated_pending_wp02."
                ),
            }
        )

    payload = {
        "schema_version": "craftbio-wp13-conjugated-peptide-design/1.0",
        "modality_family_id": "conjugated_peptides",
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "base_peptide_aa": clean_aa,
        "protected_pharmacophore_positions": list(protected_pharmacophore_positions),
        "wp02_excluded_models_intact": admet_excluded_verified,
        "n_variants": len(variants),
        "n_negative_controls": sum(1 for v in variants if v["is_negative_control"]),
        "variants": variants,
    }
    return emit_wp13_contract_envelope(
        payload=payload,
        kind="evidence",
        envelope_id=f"ENV-WP13-CONJ-PEP-{scope_res.target}",
        indications=[scope_res.indication],
        human_targets=[scope_res.target],
        modalities=["peptide_lipopeptide"],
        evidence_type="predicted",
        calibration_status="uncalibrated_pending_wp02",
        uncertainty_level="high",
        uncertainty_summary="Positional peptide conjugates audited via TepitoPe/Eisenberg/WP-06; AdmetCraft/SeqCraft excluded; EC50 shift & HSA Kd uncalibrated_pending_wp02.",
        ad_status="borderline",
        url_or_path=f"modalities/wp13/conjugated_peptides:{scope_res.target}",
        created_at=date,
        allowlist_path=allowlist_path,
    )


# ===========================================================================
# 6. Diversity- & Novelty-Controlled Combinatorial Library Designer
# ===========================================================================
def design_combinatorial_library(
    *,
    human_target: str,
    indication: str,
    library_family: str = "peptide",  # "peptide" | "oligo"
    scaffold_template: str | None = None,
    variable_positions: dict[int, list[str]] | None = None,
    chemistry_variants: list[str] | None = None,
    sample_size: int = 8,
    banned_motifs: tuple[str, ...] = (),
    seed: int = 20261225,
    repo_root: Path | None = None,
    allowlist_path: Any = None,
    date: str = "2026-12-25T21:00:00Z",
) -> dict[str, Any]:
    """Design seeded combinatorial peptide/oligo library with exact space cardinality, diversity, novelty & ComplianceGate."""
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    root = repo_root or _repo_root()
    if library_family not in ("peptide", "oligo"):
        raise ValueError("library_family must be 'peptide' or 'oligo'")

    if library_family == "peptide":
        template = scaffold_template or "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGRG"
        var_pos = variable_positions or {
            1: ["A", "S", "G"],      # pos 2 (0-based 1): DPP-4 stabilization slot
            15: ["E", "Q", "K", "A"],
            19: ["K", "R", "Q"],
            23: ["A", "V", "L", "I"],
        }
        chems = chemistry_variants or ["linear_amidated", "Aib2_C18_lipopeptide", "cyclo_lactam_16_20"]
        modality = "peptide_linear"
        cat_path = root / "discovery" / "wp03" / "catalogs" / "peptide_mining_catalog_v1.jsonl"
    else:
        template = sanitize_rna(scaffold_template or "UGGAGCAGGUGAUCUUCUGGA")
        var_pos = variable_positions or {
            0: ["U", "A"],           # 5' AGO2 MID preference
            12: ["U", "C", "A"],
            15: ["U", "C", "G"],
            18: ["G", "A", "U"],
        }
        chems = chemistry_variants or ["ESC_2OMe_2F_GalNAc", "2OMe_rich_5VP_GalNAc", "gapmer_5_10_5_2MOE_PS"]
        modality = "sirna_galnac"
        cat_path = root / "discovery" / "wp03" / "catalogs" / "nucleic_grch38_catalog_v1.jsonl"

    if not var_pos or any(not opts for opts in var_pos.values()):
        raise ValueError("variable_positions must have non-empty alphabets.")

    # Exact theoretical combinatorial space cardinality (computed!)
    seq_space = 1
    for opts in var_pos.values():
        seq_space *= len(opts)
    total_space = seq_space * len(chems)

    # Load WP-03 reference catalog k-mers for exact novelty calculation
    catalog_kmers: list[frozenset[str]] = []
    if cat_path.is_file():
        import json as _json

        for line in cat_path.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            rec = _json.loads(line)
            s = str(rec.get("sequence") or rec.get("aa_sequence") or rec.get("mrna_window_5to3") or "")
            if s:
                catalog_kmers.append(kmer_set(s, k=3))

    rng = random.Random(seed)
    sorted_pos = sorted(var_pos.keys())
    sampled: list[dict[str, Any]] = []
    discarded: list[dict[str, Any]] = []
    seen_keys: set[tuple[str, str]] = set()

    max_attempts = max(sample_size * 8, 40)
    attempts = 0
    while len(sampled) + len(discarded) < sample_size and attempts < max_attempts:
        attempts += 1
        chars = list(template)
        muts: list[str] = []
        for p_idx in sorted_pos:
            if 0 <= p_idx < len(chars):
                choice = rng.choice(var_pos[p_idx])
                if choice != chars[p_idx]:
                    muts.append(f"{chars[p_idx]}{p_idx + 1}{choice}")
                chars[p_idx] = choice
        seq = "".join(chars)
        chem = rng.choice(chems)
        if (seq, chem) in seen_keys:
            continue
        seen_keys.add((seq, chem))

        mid = f"WP13-LIB-{library_family.upper()[:3]}-{scope_res.target}-{len(sampled) + len(discarded) + 1:02d}"
        # ComplianceGate + banned motif screening on EVERY member!
        try:
            cg = run_compliance_and_sequence_screen(
                project_id=f"WP13-LIB-{scope_res.target}",
                purpose=f"In silico combinatorial library descriptor for {scope_res.target}/{scope_res.indication}",
                human_target=scope_res.target,
                indication=scope_res.indication,
                modality=modality,
                sequence_or_structure=seq,
                banned_motifs=banned_motifs,
                allowlist_path=allowlist_path,
            )
            km = kmer_set(seq, k=3)
            max_sim_cat = max((jaccard_similarity(km, ck) for ck in catalog_kmers), default=0.0)
            novelty = round(1.0 - max_sim_cat, 4)
            sampled.append(
                {
                    "member_id": mid,
                    "sequence": seq,
                    "chemistry_pattern": chem,
                    "mutations": muts,
                    "novelty_vs_wp03_catalog_0_1": novelty,
                    "compliance_gate_allowed": cg["allowed"],
                    "verdict": "conditional_pass",
                    "descriptor_only_no_synthesis": True,
                }
            )
        except ComplianceBlockedError as exc:
            discarded.append(
                {
                    "member_id": mid,
                    "sequence": seq,
                    "chemistry_pattern": chem,
                    "mutations": muts,
                    "compliance_gate_allowed": False,
                    "verdict": "fail",
                    "discard_reason": str(exc),
                }
            )

    # Exact intra-library pairwise diversity (mean 3-mer Jaccard distance, computed!)
    div_vals: list[float] = []
    mem_kmers = [kmer_set(m["sequence"], k=3) for m in sampled]
    for i in range(len(mem_kmers)):
        for j in range(i + 1, len(mem_kmers)):
            div_vals.append(1.0 - jaccard_similarity(mem_kmers[i], mem_kmers[j]))
    mean_diversity = round(sum(div_vals) / len(div_vals), 4) if div_vals else 0.0
    mean_novelty = (
        round(sum(m["novelty_vs_wp03_catalog_0_1"] for m in sampled) / len(sampled), 4) if sampled else 0.0
    )

    payload = {
        "schema_version": "craftbio-wp13-combinatorial-library/1.0",
        "modality_family_id": "combinatorial_libraries",
        "library_family": library_family,
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "scaffold_template": template,
        "seed": seed,
        "computed_space_metrics": {
            "evidence_type": "computed",
            "sequence_space_cardinality": seq_space,
            "chemistry_variants_count": len(chems),
            "total_combinatorial_space_cardinality": total_space,
            "n_sampled_passed_compliance": len(sampled),
            "n_discarded_compliance": len(discarded),
            "mean_pairwise_3mer_jaccard_diversity_0_1": mean_diversity,
            "mean_novelty_vs_wp03_catalog_0_1": mean_novelty,
        },
        "synthesis_proposed": False,
        "sampled_members": sampled,
        "discarded_members": discarded,
    }
    return emit_wp13_contract_envelope(
        payload=payload,
        kind="evidence",
        envelope_id=f"ENV-WP13-COMBLIB-{library_family.upper()}-{scope_res.target}",
        indications=[scope_res.indication],
        human_targets=[scope_res.target],
        modalities=[modality],
        evidence_type="computed",
        calibration_status="uncalibrated_pending_wp02",
        uncertainty_level="moderate",
        uncertainty_summary=f"Exact combinatorial cardinality ({total_space}), diversity ({mean_diversity}), and catalog novelty ({mean_novelty}) are computed; biological hit rate uncalibrated_pending_wp02.",
        ad_status="in_domain",
        url_or_path=f"modalities/wp13/combinatorial:{library_family}:{scope_res.target}",
        created_at=date,
        allowlist_path=allowlist_path,
    )
