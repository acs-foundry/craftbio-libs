"""WP-03 Explainable Shortlist Builder, WP-01 Entity Exporter, and SHA-256 Ledger Writer.

Invariants:
- // SCOPE-GUARD: Enforces `(target, indication)` against WP-01 `human_target_allowlist.json`.
- Diversity & novelty-aware greedy selection (3-mer Jaccard novelty + near-duplicate filtering).
- Converts ALL candidates (selected AND discarded negatives) into valid WP-01 `TherapeuticCandidate`
  records, emits `ModelCard`, `GateDecision` G2 (Design Space) & G3 (Design/Generation), and logs
  every record (including discarded negatives) into an append-only WP-01 SHA-256 JSONL ledger.
- Never fabricates potency/activity metrics: preserves explicit WP-02 calibration/AD caveats and
  tags uncalibrated models as `uncalibrated_pending_wp02`.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from craftbio_bench.splits import jaccard_similarity, kmer_set
from craftbio_discover.connectors import evaluate_activity_ml_eligibility
from craftbio_discover.generators import (
    PEPTIDE_SCAN_MODES,
    SOMATIC_ONLY_MODALITIES,
    generate_nucleic_library,
    generate_peptide_library,
)
from craftbio_discover.mining import query_pathcraft_kg_context, repo_root
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_pnt.validator import validate_entity


def _default_tpp(indication: str, target: str, family: str) -> dict[str, Any]:
    if family == "peptide":
        return {
            "id": f"TPP-WP03-PEP-{target}-{indication.upper()}",
            "target_indication": indication,
            "route_of_administration": "Subcutaneous (SC) weekly or oral bRo5 macrocycle",
            "dosing_frequency": "QW (SC) or QD (oral macrocycle)",
            "potency_target": f"Functional EC50/IC50 <= 10 nM on human {target} (pending experimental assay)",
            "selectivity_target": f">= 100x over off-target human paralogs",
            "safety_margin_target": "No confident OutOfDomain toxicity alerts; protease-shielded core",
            "cmc_constraints": "SPPS-feasible <= 35 residues or macrocycle descriptor only (no synthesis placed)",
        }
    return {
        "id": f"TPP-WP03-NUC-{target}-{indication.upper()}",
        "target_indication": indication,
        "route_of_administration": "Subcutaneous GalNAc (hepatic) or somatic LNP IV",
        "dosing_frequency": "Q1M-Q3M (siRNA/ASO) or somatic single/repeat dose",
        "potency_target": f">= 70% mRNA knockdown / functional modulation of human {target} (pending assay)",
        "selectivity_target": "Zero <=2mm cross-target hits in reference panel; GRCh38 transcriptome scan required at G4",
        "safety_margin_target": "Minimal TLR7/8 and G-quadruplex motifs; somatic_only enforced for editing/vectors",
        "cmc_constraints": "Standard phosphoramidite / IVT descriptor only (no order or synthesis placed)",
    }


def _wp02_baseline_sha256() -> str | None:
    p = repo_root() / "benchmarks" / "wp02" / "baseline" / "baseline_results.json"
    if not p.is_file():
        return None
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
        return str(data.get("results_canonical_sha256") or "") or None
    except Exception:
        return None


def _score_peptide_candidate(
    cand: dict[str, Any], parent_kmers: frozenset[str]
) -> tuple[float, float, list[str]]:
    """Transparent deterministic score, novelty vs parent, and filter flags for a peptide."""
    if not cand.get("build_valid"):
        return 0.0, 0.0, ["build_failed"]
    gc = cand["genecraft"]
    shield = float(gc.get("protease_shield_ratio", 0.0))
    bro5 = float(gc.get("bro5_oral_score", 0.0))
    act_sites = int(gc.get("active_protease_sites", 0))
    mw = float(gc.get("average_mw") or 0.0)

    # Diversity/novelty against parent seed based on chemical notation/HELM k-mers
    cand_kmers = kmer_set(str(cand.get("helm") or cand.get("genecraft_spec")), k=3)
    novelty = round(1.0 - jaccard_similarity(cand_kmers, parent_kmers), 4)

    flags: list[str] = []
    if act_sites >= 4 and shield < 0.25:
        flags.append("high_protease_liability")
    if mw > 2500.0:
        flags.append("extreme_mw_gt_2500")
    if cand.get("transformation_mode") == "parent":
        flags.append("parent_reference_baseline")

    # Note: deliberately excludes AdmetCraft small-mol QSAR & SeqCraft linear solubility
    # because WP-02 demonstrated both fail on modified peptides.
    score = round(max(0.0, min(1.0, 0.55 * shield + 0.35 * bro5 + 0.10 * novelty)), 4)
    return score, novelty, flags


def _score_nucleic_candidate(cand: dict[str, Any]) -> tuple[float, list[str]]:
    """Transparent deterministic score and filter flags for a nucleic acid candidate."""
    mod = str(cand["modality"])
    flags: list[str] = []
    ot = cand.get("seqcraft_offtarget") or {}
    ot_hits = int(ot.get("non_target_hits_le_2mm", 0))
    if ot_hits > 0:
        flags.append(f"local_offtarget_hit_count_{ot_hits}")

    fold = cand.get("biomolcraft_rna_fold") or {}
    tlr_cnt = int(fold.get("tlr7_8_motifs_count", 0))
    g4_cnt = int(fold.get("g_quadruplex_count", 0))

    if mod in ("sirna_galnac", "sirna", "aso_gapmer", "aso_splice_switching"):
        bm = cand.get("biomolcraft_design_oligo") or {}
        base = float(bm.get("design_score", 0.0)) / 100.0
        if bm.get("tlr7_8_flag") or tlr_cnt >= 2:
            flags.append("tlr7_8_innate_risk")
        if bm.get("g4_flag") or g4_cnt >= 1:
            flags.append("g4_quadruplex_risk")
        penalty = min(0.75, 0.45 * ot_hits + 0.08 * tlr_cnt + 0.25 * g4_cnt)
        return round(max(0.0, min(1.0, base - penalty)), 4), flags

    if mod in ("somatic_crispr_cas9", "somatic_cas12_cas13", "somatic_base_editing", "somatic_prime_editing"):
        gd = cand.get("seqcraft_guide") or {}
        base = float(gd.get("design_score", 0.0))
        if int(gd.get("poly_t_run") or 0) >= 4:
            flags.append("poly_t_termination_risk")
        penalty = min(0.75, 0.45 * ot_hits)
        return round(max(0.0, min(1.0, base - penalty)), 4), flags

    if mod in ("mrna_linear", "circrna", "sarna"):
        has_kozak = bool(fold.get("has_kozak_aug"))
        first30 = float(fold.get("first_30nt_mfe_kcal_mol", -15.0))
        are_cnt = int(fold.get("au_rich_elements_count", 0))
        if not has_kozak and mod == "mrna_linear":
            flags.append("missing_kozak_aug")
        if tlr_cnt >= 2:
            flags.append("tlr7_8_innate_risk")
        if g4_cnt >= 1:
            flags.append("g4_quadruplex_risk")
        open_bonus = 0.25 if first30 >= -10.0 else max(0.0, 0.25 + (first30 + 10.0) * 0.025)
        motif_pen = min(0.30, 0.10 * tlr_cnt + 0.15 * g4_cnt + 0.05 * are_cnt)
        score = (0.45 if has_kozak else 0.15) + open_bonus + (0.30 - motif_pen)
        return round(max(0.0, min(1.0, score)), 4), flags

    if mod in ("mirna_mimic", "antagomir", "aptamer"):
        if tlr_cnt >= 2:
            flags.append("tlr7_8_innate_risk")
        if g4_cnt >= 1:
            flags.append("g4_quadruplex_risk")
        gc = float(fold.get("gc_percent", 50.0))
        gc_bonus = 0.5 if 35.0 <= gc <= 65.0 else 0.25
        mfe = float(fold.get("mfe_kcal_mol", 0.0))
        struct_bonus = 0.35 if (mod == "aptamer" and mfe <= -5.0) else 0.30
        pen = min(0.6, 0.40 * ot_hits + 0.10 * tlr_cnt + 0.20 * g4_cnt)
        return round(max(0.0, min(1.0, gc_bonus + struct_bonus - pen)), 4), flags

    # plasmid_dna_vector descriptor
    return 0.65, flags


def _make_model_card(
    *,
    mc_id: str,
    engine: str,
    version: str,
    dataset: dict[str, Any],
    applicability_domain: dict[str, Any],
    calibration_coverage: dict[str, Any],
    limits: list[str],
    author: str,
    date: str,
    source: str,
) -> dict[str, Any]:
    doc: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": mc_id,
        "engine": engine,
        "version": version,
        "dataset": dataset,
        "applicability_domain": applicability_domain,
        "calibration_coverage": calibration_coverage,
        "limits": limits,
        "gate_ref": "G3",
        "provenance": {
            "author": author,
            "date": date,
            "source": source,
            "sha256": "0" * 64,
            "tool": "craftbio-discover",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
    }
    doc["provenance"]["sha256"] = canonical_sha256_hex(
        {k: v for k, v in doc.items() if k != "provenance"}
    )
    return doc


def _to_wp01_therapeutic_candidate(
    *,
    cand: dict[str, Any],
    family: str,
    selected: bool,
    rank: int | None,
    score: float,
    novelty: float,
    filter_flags: list[str],
    reason: str,
    model_card_id: str,
    author: str,
    date: str,
    tool_label: str,
    tool_version: str,
) -> dict[str, Any]:
    """Convert an internal WP-03 peptide or nucleic record into a strict WP-01 TherapeuticCandidate."""
    cid = str(cand["candidate_local_id"])
    indication = str(cand["indication"])
    target = str(cand["human_target"])
    modality = str(cand.get("modality") or ("peptide_linear" if family == "peptide" else "sirna_galnac"))
    somatic_only = modality in SOMATIC_ONLY_MODALITIES

    if family == "peptide":
        seq_str = str(cand.get("helm") or cand.get("genecraft_spec"))
        seq_rep = "helm" if cand.get("helm") else "amino_acid"
        gc = cand.get("genecraft") or {}
        mode = str(cand.get("transformation_mode") or "scan")
        chem = {
            "summary": f"WP-03 GeneCraft {mode} peptide analog ({cand.get('mutation', 'variant')})",
            "backbone": "Macrocyclic peptide" if gc.get("is_cyclic") else "Linear / modified peptide backbone",
            "modifications": [f"mode:{mode}", f"mutation:{cand.get('mutation', 'none')}"],
        }
        deliv = {
            "system": "albumin_binding_acylation" if modality == "peptide_lipopeptide" else "free_peptide",
            "route": "Subcutaneous (SC) or oral bRo5 macrocycle",
            "target_tissue": f"Human {target} target compartment ({indication})",
        }
        missing_data = [
            "Target binding affinity (Kd/EC50) not predicted (GeneCraft/DockCraft co-fold unavailable offline)",
            "MHC-II peptide immunogenicity not exposed via CLI (deferred to WP-04)",
            "Experimental proteolytic half-life & permeability (deferred to G4-G7)",
        ]
        ad_status = "unknown"
        abstain = True
        unc_summary = (
            f"Score={score:.4f} (novelty={novelty:.3f}) uses deterministic GeneCraft protease/bRo5 heuristics "
            "(WP-02 conditional_pass without native AD; AdmetCraft small-mol QSAR flagged OutOfDomain/abstain)."
        )
    else:
        seq_str = str(cand["sequence_or_structure"])
        seq_rep = str(cand.get("sequence_representation") or "rna_5_to_3")
        chem = dict(cand["modifications_chemistry"])
        deliv = dict(cand["delivery"])
        grch = cand.get("grch38_locus") or {}
        missing_data = [
            "Experimental potency/IC50 or editing indel/bystander rate (uncalibrated_pending_wp02 / WP-05)",
            "Full GRCh38 transcriptome/genome-wide off-target scan (local 10-gene panel only in WP-03)",
            "Chemical modification stability & LNP/GalNAc biodistribution (deferred to WP-04/WP-06)",
        ]
        ad_status = "borderline" if cand.get("biomolcraft_rna_fold") else "unknown"
        abstain = not selected
        unc_summary = (
            f"Score={score:.4f} (novelty={novelty:.3f}) at {grch.get('chromosome')}:{grch.get('start_1based')}-"
            f"{grch.get('end_1based')} ({grch.get('transcript_id')}, exon {grch.get('exon_number')}); "
            "BiomolCraft uses in-house 2D stacking scale (not Turner-2004); potency uncalibrated_pending_wp02."
        )

    ev_payload = {
        "candidate_id": cid,
        "score": score,
        "novelty": novelty,
        "selected": selected,
        "rank": rank,
        "filter_flags": filter_flags,
        "reason": reason,
        "record_sha256": cand.get("record_sha256"),
    }
    ev_item = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"EV-WP03-{cid}",
        "indication": indication,
        "human_target": target,
        "type": "predicted",
        "value": score,
        "unit": "wp03_composite_triage_score_0_1",
        "source": f"wp03_discovery_shortlist:{family}:{target}:{indication}",
        "tool": tool_label,
        "tool_version": tool_version,
        "sha256": canonical_sha256_hex(ev_payload),
        "date": date,
        "interpretation": f"{'SELECTED rank #' + str(rank) if selected else 'DISCARDED (negative preserved)'}: {reason}",
        "model_card_ref": model_card_id,
        "gate_ref": "G3",
        "is_negative_result": not selected,
        "provenance_author": author,
        "uncertainty_note": unc_summary,
        "synthetic_pilot": bool(cand.get("synthetic_pilot", True)),
    }

    cand_doc: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": cid,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "sequence_or_structure": seq_str,
        "sequence_representation": seq_rep,
        "modifications_chemistry": chem,
        "mechanism": str(cand["mechanism"]),
        "delivery": deliv,
        "TPP": _default_tpp(indication, target, family),
        "stage": "stage_3",
        "gate_ref": "G3",
        "evidence": [ev_item],
        "uncertainty": {
            "level": "high" if not selected else "moderate",
            "applicability_domain_status": ad_status,
            "abstention_recommended": abstain,
            "summary": unc_summary,
            "missing_data": missing_data,
        },
        "next_action": {
            "action": (
                "Advance to WP-04 modality-specific developability, MHC/innate-immunity, and GRCh38 off-target triage"
                if selected
                else "Retain in WP-01 negative ledger as discarded design-space control; do not advance to G4"
            ),
            "falsification_criterion": (
                "Fail G4 if candidate shows unflagged off-target hit, high immunogenicity, or fails experimental assay"
                if selected
                else "Re-evaluate only if chemistry redesign removes recorded filter liability"
            ),
            "target_gate": "G4",
            "owner": "CraftBio Human Discovery Lead",
        },
        "scope_flags": {
            "in_silico_only": True,
            "descriptor_only": True,
            "human_target_confirmed": True,
            "human_approval_required": True,
            "somatic_only": somatic_only,
            "privacy_tier": "synthetic" if cand.get("synthetic_pilot", True) else "public_only",
            "compliance_gate_status": "allowed",
        },
        "provenance": {
            "author": author,
            "date": date,
            "source": str(cand.get("source_citation") or f"WP-03 {family} discovery pipeline"),
            "sha256": "0" * 64,
            "tool": "craftbio-discover",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": bool(cand.get("synthetic_pilot", True)),
        "notes": f"flags={filter_flags}; novelty={novelty:.3f}; reason={reason}",
    }
    cand_doc["provenance"]["sha256"] = canonical_sha256_hex(
        {k: v for k, v in cand_doc.items() if k != "provenance"}
    )
    return cand_doc


def build_discovery_shortlist(
    *,
    target: str,
    indication: str,
    family: str,
    out_dir: Path,
    top_k: int = 5,
    diversity_max_jaccard: float = 0.78,
    peptide_modes: list[str] | tuple[str, ...] = PEPTIDE_SCAN_MODES,
    peptide_seed_spec: str | None = None,
    nucleic_modalities: list[str] | tuple[str, ...] = ("sirna_galnac", "aso_gapmer"),
    max_per_bucket: int = 3,
    include_admet_domain_audit: bool = False,
    seed: int = 20261225,
    author: str = "CraftBio WP-03 Discovery Pipeline",
    date: str = "2026-12-25T12:00:00Z",
    allowlist_path: Path | None = None,
    manifest_path: Path | None = None,
    reference_fasta: Path | None = None,
) -> dict[str, Any]:
    """Run discovery -> generation -> diverse shortlist -> WP-01 validation -> SHA-256 ledger."""
    # // SCOPE-GUARD: Always enforce target + indication allowlist before anything executes.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    al = load_allowlist(allowlist_path)
    out_dir.mkdir(parents=True, exist_ok=True)
    ledger_path = out_dir / "shortlist_ledger.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()

    if family not in ("peptide", "nucleic"):
        raise ValueError(f"family must be 'peptide' or 'nucleic' (got '{family}')")

    # PathCraft target context (explicitly tagged uncalibrated_pending_wp02)
    pathcraft_ctx = query_pathcraft_kg_context(target)
    ml_gate = evaluate_activity_ml_eligibility(
        target=target,
        indication=indication,
        modality=family,
        labeled_dataset_path=None,
        allowlist_path=allowlist_path,
    )
    wp02_sha = _wp02_baseline_sha256()

    if family == "peptide":
        lib = generate_peptide_library(
            target=target,
            indication=indication,
            seed_spec=peptide_seed_spec,
            modes=peptide_modes,
            max_per_mode=max_per_bucket,
            include_admet_domain_audit=include_admet_domain_audit,
            seed=seed,
            allowlist_path=allowlist_path,
            manifest_path=manifest_path,
        )
        parent_kmers = kmer_set(str(lib["parent_seed_spec"]), k=3)
        raw_cands = lib["candidates"]
        tool_label = "genecraft-cli"
        tool_version = str(lib["tool_versions"].get("genecraft-cli") or "0.4.2")
        mc_id = f"MC-WP03-PEP-{target}"
        model_card = _make_model_card(
            mc_id=mc_id,
            engine="GeneCraft NRP/Peptide Combinatorial Triage (protease shielding + bRo5)",
            version=tool_version,
            dataset={
                "name": "WP-02 peptides_proteolysis_bro5_v1 + WP-03 peptide catalog v1.0.0",
                "version": "1.0.0",
                "source": "CraftBio WP-02/WP-03 public reference & synthetic peptide fixtures",
                "data_tier": "synthetic",
                "split_strategy": "scaffold_and_kmer_jaccard_cluster",
                **({"sha256": wp02_sha} if wp02_sha else {}),
            },
            applicability_domain={
                "modalities": ["peptide_linear", "peptide_cyclic", "peptide_stapled", "peptide_n_methylated", "peptide_d_amino", "peptide_lipopeptide"],
                "indications": [indication],
                "human_targets": [target],
                "description": "In silico peptide/NRP descriptors (protease shielding + bRo5 heuristics); no target-affinity head; AdmetCraft small-mol QSAR excluded due to WP-02 domain shift.",
                "out_of_domain_policy": "abstain",
            },
            calibration_coverage={
                "calibrated": False,
                "method": "WP-02 split-conformal diagnostic (protease ECE=0.017, bRo5 ECE=0.196); target potency uncalibrated_pending_wp02",
                "coverage_pct": 94.12,
                "ece": 0.195647,
                "abstention_rate": 0.0,
                "benchmark_ref": f"benchmarks/wp02/baseline/baseline_results.json#{wp02_sha or 'pending'}",
            },
            limits=[
                "Deterministic heuristics without native confidence intervals or target binding affinity",
                "SeqCraft linear solubility (WP-02 FAIL) and AdmetCraft small-mol QSAR (WP-02 FAIL) excluded from ranking",
                "MHC-II peptide immunogenicity deferred to WP-04",
            ],
            author=author,
            date=date,
            source=f"wp03_discovery:peptide:{target}:{indication}",
        )
    else:
        lib = generate_nucleic_library(
            target=target,
            indication=indication,
            modalities=nucleic_modalities,
            max_per_modality=max_per_bucket,
            seed=seed,
            reference_fasta=reference_fasta,
            allowlist_path=allowlist_path,
            manifest_path=manifest_path,
        )
        parent_kmers = frozenset()
        raw_cands = lib["candidates"]
        tool_label = "biomolcraft-cli+seqcraft-cli"
        tool_version = f"{lib['tool_versions'].get('biomolcraft-cli')} / {lib['tool_versions'].get('seqcraft-cli')}"
        mc_id = f"MC-WP03-NUC-{target}"
        model_card = _make_model_card(
            mc_id=mc_id,
            engine="BiomolCraft + SeqCraft Nucleic Acid Triage (2D accessibility + local off-target + PAM/motif QC)",
            version=tool_version,
            dataset={
                "name": "WP-02 nucleic benchmarks + WP-03 GRCh38 catalog v1.0.0",
                "version": "1.0.0",
                "source": "Ensembl GRCh38.p14 / NCBI RefSeq + CraftBio WP-02/WP-03 fixtures",
                "data_tier": "synthetic",
                "split_strategy": "gene_and_seed_cluster",
                **({"sha256": wp02_sha} if wp02_sha else {}),
            },
            applicability_domain={
                "modalities": sorted(set(nucleic_modalities)),
                "indications": [indication],
                "human_targets": [target],
                "description": "Human GRCh38 in-scope loci (RNA <= 320 nt for BiomolCraft fold; local 10-gene FASTA for SeqCraft off-target).",
                "out_of_domain_policy": "flag_and_warn",
            },
            calibration_coverage={
                "calibrated": False,
                "method": "WP-02 split-conformal diagnostic (siRNA/ASO triage F1=0.89, ECE=0.099); cellular potency uncalibrated_pending_wp02",
                "coverage_pct": 93.75,
                "ece": 0.09875,
                "abstention_rate": 0.0,
                "benchmark_ref": f"benchmarks/wp02/baseline/baseline_results.json#{wp02_sha or 'pending'}",
            },
            limits=[
                "BiomolCraft RNA folding uses an in-house 2D stacking scale (not Turner-2004)",
                "SeqCraft off-target scans only the 10-gene local panel (0 hits != genome-wide GRCh38 clearance)",
                "Cellular potency, chemical modification PK/PD, and LNP tropism deferred to WP-04..WP-06",
            ],
            author=author,
            date=date,
            source=f"wp03_discovery:nucleic:{target}:{indication}",
        )

    # 1. Score all candidates transparently
    scored: list[dict[str, Any]] = []
    for cand in raw_cands:
        if family == "peptide":
            sc_val, nov, flags = _score_peptide_candidate(cand, parent_kmers)
            km = kmer_set(str(cand.get("helm") or cand.get("genecraft_spec")), k=3)
        else:
            sc_val, flags = _score_nucleic_candidate(cand)
            km = kmer_set(str(cand.get("sequence_or_structure")), k=3)
            nov = 1.0  # updated dynamically against library below
        scored.append(
            {
                "candidate": cand,
                "score": sc_val,
                "novelty_vs_seed": nov,
                "filter_flags": flags,
                "kmers": km,
            }
        )

    # Sort descending by score, deterministic tie-breaker by candidate_local_id
    scored.sort(key=lambda item: (-item["score"], str(item["candidate"]["candidate_local_id"])))

    # 2. Diversity-aware selection preserving ALL discarded/negative candidates with explicit reasons
    hard_reject_prefixes = (
        "build_failed",
        "high_protease_liability",
        "extreme_mw_gt_2500",
        "local_offtarget_hit_",
        "tlr7_8_innate_risk",
        "g4_quadruplex_risk",
        "poly_t_termination_risk",
    )
    selected_kmers: list[frozenset[str]] = []
    evaluated_rows: list[dict[str, Any]] = []
    selected_count = 0

    for item in scored:
        cand = item["candidate"]
        flags = list(item["filter_flags"])
        hard_hits = [f for f in flags if f.startswith(hard_reject_prefixes)]
        max_sim = max(
            (jaccard_similarity(item["kmers"], sk) for sk in selected_kmers),
            default=0.0,
        )
        diversity_novelty = round(1.0 - max_sim, 4) if selected_kmers else item["novelty_vs_seed"]

        if hard_hits:
            selected = False
            rank = None
            reason = f"Filtered out by safety/developability rule(s): {', '.join(hard_hits)}"
        elif max_sim > diversity_max_jaccard:
            selected = False
            rank = None
            flags.append("low_diversity_near_duplicate")
            reason = (
                f"Discarded for shortlist diversity (3-mer Jaccard={max_sim:.2f} > "
                f"threshold {diversity_max_jaccard:.2f} vs higher-ranked selected candidate)"
            )
        elif selected_count >= top_k:
            selected = False
            rank = None
            flags.append("below_top_k_cutoff")
            reason = f"Passed filters (score={item['score']:.4f}) but ranked below shortlist top_k={top_k}"
        else:
            selected = True
            selected_count += 1
            rank = selected_count
            selected_kmers.append(item["kmers"])
            reason = (
                f"Selected rank #{rank} (score={item['score']:.4f}, diversity_novelty={diversity_novelty:.3f}, "
                "all modality safety/developability filters passed)"
            )

        evaluated_rows.append(
            {
                "candidate": cand,
                "selected": selected,
                "rank": rank,
                "score": item["score"],
                "novelty": diversity_novelty,
                "filter_flags": flags,
                "reason": reason,
            }
        )

    # 3. Record ModelCard + all TherapeuticCandidates (selected & discarded) + GateDecisions G2 & G3 in WP-01 ledger
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP03-MC-{target}-{family.upper()}",
        entity_type="ModelCard",
        payload=model_card,
        author=author,
        date=date,
        source=f"wp03_shortlist:{family}:{target}:{indication}",
        allowlist=al,
    )

    wp01_candidates: list[dict[str, Any]] = []
    selected_ids: list[str] = []
    discarded_ids: list[str] = []
    for row in evaluated_rows:
        wp01_c = _to_wp01_therapeutic_candidate(
            cand=row["candidate"],
            family=family,
            selected=row["selected"],
            rank=row["rank"],
            score=row["score"],
            novelty=row["novelty"],
            filter_flags=row["filter_flags"],
            reason=row["reason"],
            model_card_id=mc_id,
            author=author,
            date=date,
            tool_label=tool_label,
            tool_version=tool_version,
        )
        v = validate_entity(wp01_c, "TherapeuticCandidate", allowlist=al)
        if not v.valid:
            raise RuntimeError(
                f"Generated TherapeuticCandidate '{wp01_c['id']}' failed WP-01 validation: "
                + "; ".join(f"[{e.code}] {e.message}" for e in v.errors)
            )
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP03-CAND-{wp01_c['id']}",
            entity_type="TherapeuticCandidate",
            payload=wp01_c,
            author=author,
            date=date,
            source=f"wp03_shortlist:{family}:{target}:{indication}",
            allowlist=al,
        )
        # Also record top-level EvidenceItem so negative/discarded results are explicitly
        # indexed and counted by WP-01 `ledger verify` (Python & Rust).
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP03-EV-{wp01_c['id']}",
            entity_type="EvidenceItem",
            payload=wp01_c["evidence"][0],
            author=author,
            date=date,
            source=f"wp03_shortlist:{family}:{target}:{indication}",
            allowlist=al,
        )
        wp01_candidates.append(wp01_c)
        if row["selected"]:
            selected_ids.append(wp01_c["id"])
        else:
            discarded_ids.append(wp01_c["id"])

    # GateDecision G2 (Design space defined, diverse, traceable, scope allowlist enforced)
    g2_evidence = [mc_id] + [f"EV-WP03-{cid}" for cid in (selected_ids + discarded_ids)[:10]]
    g2_body = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"GD-WP03-G2-{target}-{family.upper()}",
        "gate": "G2",
        "decision": "pass" if len(wp01_candidates) > 0 else "fail",
        "criterion": "Design space mined/generated within WP-01 human target allowlist with SHA-256 provenance and diversity tracking",
        "evidence_refs": g2_evidence,
        "responsible": "CraftBio Human Discovery Lead",
        "date": date,
        "indication": indication,
        "human_target": target,
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp03_shortlist:{family}:{target}:{indication}",
            "tool": "craftbio-discover",
            "tool_version": "1.0.0",
        },
        "rationale": (
            f"Generated {len(wp01_candidates)} candidates for ({target}, {indication}) under allowlist v{scope_res.allowlist_version}; "
            f"PathCraft context tagged uncalibrated_pending_wp02; Activity ML gate={ml_gate['status']}."
        ),
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }
    g2_body["sha256"] = canonical_sha256_hex(g2_body)
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP03-G2-{target}-{family.upper()}",
        entity_type="GateDecision",
        payload=g2_body,
        author=author,
        date=date,
        source=f"wp03_shortlist:{family}:{target}:{indication}",
        allowlist=al,
    )

    # GateDecision G3 (Candidate design & shortlist with uncertainty and negatives preserved)
    g3_decision = "conditional_pass" if len(selected_ids) > 0 else "fail"
    g3_body = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"GD-WP03-G3-{target}-{family.upper()}",
        "gate": "G3",
        "decision": g3_decision,
        "criterion": "Diverse shortlist emitted with WP-01 TherapeuticCandidate compliance, uncertainty range, and all discarded negatives preserved",
        "evidence_refs": [f"EV-WP03-{cid}" for cid in (selected_ids + discarded_ids)],
        "responsible": "CraftBio Human Discovery Lead",
        "date": date,
        "indication": indication,
        "human_target": target,
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp03_shortlist:{family}:{target}:{indication}",
            "tool": "craftbio-discover",
            "tool_version": "1.0.0",
        },
        "rationale": (
            f"Selected {len(selected_ids)} diverse candidates; preserved {len(discarded_ids)} discarded/negative candidates in ledger. "
            "Conditional pass pending WP-04 developability/immunogenicity, GRCh38 transcriptome off-target scan, and experimental G7 validation."
        ),
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }
    g3_body["sha256"] = canonical_sha256_hex(g3_body)
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP03-G3-{target}-{family.upper()}",
        entity_type="GateDecision",
        payload=g3_body,
        author=author,
        date=date,
        source=f"wp03_shortlist:{family}:{target}:{indication}",
        allowlist=al,
    )

    ledger_ver = verify_ledger_file(ledger_path, allowlist=al)
    if not ledger_ver.valid:
        raise RuntimeError(f"WP-03 shortlist ledger failed verification: {ledger_ver.errors}")

    # 4. Write JSON, CSV, WP-01 candidates bundle, and readable Markdown report
    summary_rows = [
        {
            "candidate_id": r["candidate"]["candidate_local_id"],
            "indication": indication,
            "human_target": target,
            "modality": r["candidate"].get("modality"),
            "selected": r["selected"],
            "rank": r["rank"],
            "score": r["score"],
            "novelty": r["novelty"],
            "filter_flags": ";".join(r["filter_flags"]),
            "reason": r["reason"],
            "sequence_or_structure": r["candidate"].get("helm")
            or r["candidate"].get("sequence_or_structure")
            or r["candidate"].get("genecraft_spec"),
            "record_sha256": r["candidate"].get("record_sha256"),
        }
        for r in evaluated_rows
    ]

    summary_payload = {
        "schema_version": "craftbio-wp03-shortlist/1.0",
        "indication": indication,
        "human_target": target,
        "family": family,
        "seed": seed,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "wp02_baseline_sha256": wp02_sha,
        "pathcraft_context": pathcraft_ctx,
        "activity_ml_gate": ml_gate,
        "n_total": len(evaluated_rows),
        "n_selected": len(selected_ids),
        "n_discarded_negatives_preserved": len(discarded_ids),
        "selected_ids": selected_ids,
        "discarded_ids": discarded_ids,
        "model_card_id": mc_id,
        "gate_decisions": {"G2": g2_body["decision"], "G3": g3_body["decision"]},
        "ledger": {
            "path": ledger_path.name,
            "verified": ledger_ver.valid,
            "entries_checked": ledger_ver.entries_checked,
            "negative_results_preserved": ledger_ver.negative_results_preserved,
            "gate_decisions_preserved": ledger_ver.gate_decisions_preserved,
            "final_chain_sha256": ledger_ver.final_chain_sha256,
        },
        "candidates": summary_rows,
    }
    summary_payload["shortlist_canonical_sha256"] = canonical_sha256_hex(summary_payload)

    (out_dir / "shortlist_summary.json").write_text(
        json.dumps(summary_payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (out_dir / "candidates_wp01.json").write_text(
        json.dumps(wp01_candidates, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    with (out_dir / "shortlist.csv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()) if summary_rows else ["candidate_id"])
        writer.writeheader()
        for row in summary_rows:
            writer.writerow(row)

    _write_shortlist_markdown(out_dir / "shortlist_report.md", summary_payload)
    return summary_payload


def _write_shortlist_markdown(path: Path, summary: dict[str, Any]) -> None:
    lines = [
        f"# Shortlist WP-03 — `{summary['human_target']}` ({summary['indication']} / `{summary['family']}`)",
        "",
        f"- **Allowlist WP-01:** v`{summary['allowlist_version']}` (`{summary['allowlist_sha256']}`)",
        f"- **Candidatos totales:** `{summary['n_total']}` · **Seleccionados:** `{summary['n_selected']}` · **Descartes/negativos preservados:** `{summary['n_discarded_negatives_preserved']}`",
        f"- **Gates:** `G2 = {summary['gate_decisions']['G2']}` · `G3 = {summary['gate_decisions']['G3']}` · **ModelCard:** `{summary['model_card_id']}`",
        f"- **Activity ML Gate:** `{summary['activity_ml_gate']['status']}` (`{summary['activity_ml_gate']['calibration_status']}`)",
        f"- **PathCraft KG:** `calibration_status = {summary['pathcraft_context'].get('calibration_status')}`",
        f"- **Ledger WP-01:** `{summary['ledger']['path']}` (`verified={summary['ledger']['verified']}`, `entries={summary['ledger']['entries_checked']}`, `negatives={summary['ledger']['negative_results_preserved']}`, `chain={summary['ledger']['final_chain_sha256']}`)",
        "",
        "| Estado | Rank | ID | Modalidad | Score | Novelty | Filtros | Motivo de selección / descarte |",
        "| :--- | ---: | :--- | :--- | ---: | ---: | :--- | :--- |",
    ]
    for r in summary["candidates"]:
        st = "**SELECTED**" if r["selected"] else "discarded"
        rk = str(r["rank"]) if r["rank"] is not None else "—"
        lines.append(
            f"| {st} | {rk} | `{r['candidate_id']}` | `{r['modality']}` | {r['score']:.4f} | {r['novelty']:.3f} | `{r['filter_flags'] or 'none'}` | {r['reason']} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
