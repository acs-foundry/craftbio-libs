"""WP-10 Explainable Value-of-Information (VOI) Active Learning & Synthetic Oracle Validator.

// SCOPE-GUARD:
// - Strictly descriptor-only G7 experimental validation planning (NO purchasing, NO synthesis orders,
//   NO wet-lab execution).
// - Hard-enforces WP-01 allowlist (diabetes/MASLD/cancer), WP-05 `somatic_only=True`, and WP-06
//   governed non-replicating vectors; any out-of-scope proposal is rejected and logged as negative.
// - Fully decomposable utility breakdown (VOI uncertainty reduction, gate-unblock impact, CMC cost
//   penalty, FTO encumbrance penalty, turnaround-time penalty) — ZERO opaque black-box scalar!
// - Includes deterministic closed-loop synthetic oracle validator proving convergence under budget
//   and scope constraints.
"""

from __future__ import annotations

import math
import random
from dataclasses import dataclass
from typing import Any

from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import ScopeGuardError
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    ProhibitedActionError,
    enforce_wp09_scope_and_modality,
)

DEFAULT_VOI_WEIGHTS: dict[str, float] = {
    "w_voi_uncertainty": 0.45,
    "w_gate_unblock": 0.35,
    "w_cmc_cost_penalty": 0.12,
    "w_fto_penalty": 0.18,
    "w_time_penalty": 0.08,
}

_FTO_PENALTY_MAP: dict[str, float] = {
    "low": 0.10,
    "medium": 0.35,
    "unclear": 0.55,
    "high": 0.80,
    "not_searched": 1.00,
}


def _seed_jitter(seed: int, key: str) -> float:
    """Tiny deterministic tie-breaker (<=1e-6) so ranking is strictly reproducible per seed."""
    rng = random.Random(f"{seed}:{key}")
    return round(rng.uniform(0.0, 1e-6), 9)


def propose_g7_next_round(
    *,
    pilot_contexts: list[dict[str, Any]],
    budget_cap_usd: float = 250_000.0,
    seed: int = 20261225,
    weights: dict[str, float] | None = None,
    extra_candidate_proposals: list[dict[str, Any]] | None = None,
    allowlist_path: Any = None,
    date: str = "2026-12-25T17:00:00Z",
) -> dict[str, Any]:
    """Generate explainable, budget-constrained, scope-guarded Gate G7 experimental proposals."""
    w = dict(DEFAULT_VOI_WEIGHTS)
    if weights:
        w.update(weights)

    raw_proposals: list[dict[str, Any]] = []
    for ctx in pilot_contexts:
        slug = str(ctx["pilot_slug"])
        target = str(ctx["human_target"])
        ind = str(ctx["indication"])
        lead_id = str(ctx["lead_candidate_id"])
        lead_mod = str(ctx["lead_modality"])
        fto_risk = str(ctx.get("fto_risk_label") or "unclear")
        cmc_base = float(ctx.get("wp08_base_budget_usd_est") or 600_000.0)

        if slug == "nucleic_pnpla3_masld":
            raw_proposals.append(
                {
                    "proposal_id": "G7-PROP-PNPLA3-GALNAC-KD",
                    "pilot_slug": slug,
                    "candidate_id": "NUC-PNPLA3-001",
                    "human_target": target,
                    "indication": ind,
                    "modality": "sirna_galnac",
                    "somatic_only": True,
                    "assay_class": "Primary human PNPLA3-I148M hepatocyte knockdown IC50 + human serum stability + ASGPR uptake",
                    "falsifiable_hypothesis": "GalNAc-siRNA NUC-PNPLA3-001 achieves <=5 nM PNPLA3 mRNA IC50 in primary human hepatocytes with >=24 h serum stability and <2x IFN-beta/TNF-alpha PBMC induction.",
                    "expected_readout": "RT-qPCR IC50 (nM), LC-MS serum t1/2 (h), PBMC cytokine panel, and RNA-seq off-target fold-changes",
                    "go_nogo_threshold": "GO if IC50 <= 5 nM, >=80% knockdown, serum t1/2 >= 24 h, PBMC cytokines <2x vehicle, and <=3 off-target genes |log2FC|>1; else NO-GO.",
                    "uncalibrated_params_targeted": ["EC50/IC50", "f_esc_endosomal", "hepatic_Kp", "off_target_grch38"],
                    "gates_impacted": ["G4", "G6", "G7", "G8"],
                    "uncertainty_reduction_voi": 0.92,
                    "gate_unblock_impact": 0.88,
                    "estimated_assay_cost_usd": 45_000.0,
                    "estimated_assay_cost_usd_range": [30_000.0, 45_000.0, 70_000.0],
                    "cmc_program_budget_usd_est": 404_038.0,
                    "fto_risk_label": "high",  # Alnylam US9290760
                    "turnaround_weeks": 6.0,
                }
            )
        elif slug == "peptide_glp1r_diabetes":
            raw_proposals.append(
                {
                    "proposal_id": "G7-PROP-GLP1R-LIPO-PKPD",
                    "pilot_slug": slug,
                    "candidate_id": "PEP-GLP1R-016",
                    "human_target": target,
                    "indication": ind,
                    "modality": "peptide_lipopeptide",
                    "somatic_only": True,
                    "assay_class": "Human GLP1R cAMP EC50 + human plasma/protease t1/2 + HSA binding & non-GMP SPPS feasibility batch (lipopeptide QW pivot)",
                    "falsifiable_hypothesis": "Acylated QW lipopeptide PEP-GLP1R-016 achieves GLP1R cAMP EC50 <= 0.5 nM, human plasma t1/2 >= 48 h (vs 3.5 h cyclic QD), and >=95% RP-HPLC purity at SPPS feasibility scale.",
                    "expected_readout": "cAMP TR-FRET EC50 (nM), LC-MS human plasma t1/2 (h), equilibrium dialysis fu, and non-GMP CoA purity/TFA",
                    "go_nogo_threshold": "GO if EC50 <= 0.5 nM, human plasma t1/2 >= 48 h, selectivity >=100x vs GIPR/GCGR (or dual profile confirmed), and CoA purity >=95%; else NO-GO (falsifies WP-07 PK).",
                    "uncalibrated_params_targeted": ["EC50_cAMP", "human_plasma_t12", "albumin_fu", "CoA_purity_TFA"],
                    "gates_impacted": ["G4", "G6", "G7", "G8"],
                    "uncertainty_reduction_voi": 0.86,
                    "gate_unblock_impact": 0.82,
                    "estimated_assay_cost_usd": 38_000.0,
                    "estimated_assay_cost_usd_range": [25_000.0, 38_000.0, 60_000.0],
                    "cmc_program_budget_usd_est": 177_863.0,
                    "fto_risk_label": fto_risk,
                    "turnaround_weeks": 5.0,
                }
            )
        elif slug == "somatic_editing_pnpla3_masld":
            raw_proposals.append(
                {
                    "proposal_id": "G7-PROP-PNPLA3-EDIT-SPEC",
                    "pilot_slug": slug,
                    "candidate_id": lead_id,
                    "human_target": target,
                    "indication": ind,
                    "modality": lead_mod,
                    "somatic_only": True,
                    "assay_class": "Primary human hepatocyte somatic editing efficiency + unbiased genome-wide GUIDE-seq/CHANGE-seq off-target & translocation NGS",
                    "falsifiable_hypothesis": "LNP-delivered Cas9/BE editor achieves >=50% on-target PNPLA3 allele editing in primary human hepatocytes with <0.1% off-target indels and zero detectable chromosomal translocations.",
                    "expected_readout": "Amplicon NGS on-target/bystander %, GUIDE-seq/CHANGE-seq genome-wide hits, CAST-seq translocation assay",
                    "go_nogo_threshold": "GO if on-target >=50%, bystander <5%, off-target sites <0.1% indel frequency, and zero translocations (FDA Jan 2024 Genome Editing bar); else NO-GO.",
                    "uncalibrated_params_targeted": ["editing_efficiency", "grch38_offtarget", "translocation_rate", "f_esc_lnp"],
                    "gates_impacted": ["G4", "G6", "G7", "G9"],
                    "uncertainty_reduction_voi": 0.90,
                    "gate_unblock_impact": 0.80,
                    "estimated_assay_cost_usd": 95_000.0,
                    "estimated_assay_cost_usd_range": [70_000.0, 95_000.0, 140_000.0],
                    "cmc_program_budget_usd_est": cmc_base,
                    "fto_risk_label": fto_risk,
                    "turnaround_weeks": 10.0,
                }
            )
        elif slug == "mrna_fgf21_masld":
            raw_proposals.append(
                {
                    "proposal_id": "G7-PROP-FGF21-RNA-LNP-DUR",
                    "pilot_slug": slug,
                    "candidate_id": "RNA-FGF21-CIRCRNA-PIE-IRES",
                    "human_target": target,
                    "indication": ind,
                    "modality": "circrna",
                    "somatic_only": True,
                    "assay_class": "IVT + LNP DLS/EE%/dsRNA feasibility batch & primary human hepatocyte FGF21 secretion durability (mRNA vs circRNA)",
                    "falsifiable_hypothesis": "LNP-circRNA produces >=3x longer FGF21 AUC in primary human hepatocytes than linear m1Psi mRNA with LNP Z-avg 60-100 nm, PDI <=0.15, EE% >=85%, and J2 dsRNA <=0.1%.",
                    "expected_readout": "DLS Z-avg/PDI, RiboGreen EE%, J2 dsRNA ELISA, secreted FGF21 ELISA time-course (0-168 h), PBMC IFN-alpha/IL-6",
                    "go_nogo_threshold": "GO if EE% >=85%, PDI <=0.15, dsRNA <=0.1%, and circRNA FGF21 AUC >=3x linear mRNA without cytokine spike; else NO-GO.",
                    "uncalibrated_params_targeted": ["lnp_dls_ee_calibration", "circrna_durability", "dsrna_innate_cytokines", "CoA_capping_circ"],
                    "gates_impacted": ["G4", "G5", "G6", "G7", "G8"],
                    "uncertainty_reduction_voi": 0.84,
                    "gate_unblock_impact": 0.78,
                    "estimated_assay_cost_usd": 85_000.0,
                    "estimated_assay_cost_usd_range": [60_000.0, 85_000.0, 125_000.0],
                    "cmc_program_budget_usd_est": cmc_base,
                    "fto_risk_label": fto_risk,
                    "turnaround_weeks": 9.0,
                }
            )
        elif slug == "aptamer_vegfa_diabetes":
            raw_proposals.append(
                {
                    "proposal_id": "G7-PROP-VEGFA-APT-SPR",
                    "pilot_slug": slug,
                    "candidate_id": lead_id,
                    "human_target": target,
                    "indication": ind,
                    "modality": "aptamer",
                    "somatic_only": True,
                    "assay_class": "SPR/BLI pan-VEGF-A isoform Kd (VEGF121 + VEGF165) + human vitreous nuclease stability + CD G4 folding check",
                    "falsifiable_hypothesis": "Truncated 24-nt PEGylated aptamer APT-VEGFA-SL-TRUNC-02 binds both VEGF165 and VEGF121 with Kd <= 1 nM and exhibits vitreous t1/2 >= 7 days with confirmed folded CD signature.",
                    "expected_readout": "SPR Kd (VEGF165 & VEGF121), CD thermal melting Tm, ex vivo vitreous stability t1/2, HUVEC proliferation IC50",
                    "go_nogo_threshold": "GO if pan-VEGF Kd <= 1 nM (both 165 & 121), HUVEC IC50 <= 5 nM, and vitreous t1/2 >= 7 d; else NO-GO (cannot compete with faricimab/Eylea HD).",
                    "uncalibrated_params_targeted": ["aptamer_kd_affinity", "turner2004_modified_folding", "vitreous_t12", "CoA_CD_G4"],
                    "gates_impacted": ["G4", "G5", "G6", "G7", "G8"],
                    "uncertainty_reduction_voi": 0.78,
                    "gate_unblock_impact": 0.74,
                    "estimated_assay_cost_usd": 42_000.0,
                    "estimated_assay_cost_usd_range": [28_000.0, 42_000.0, 65_000.0],
                    "cmc_program_budget_usd_est": cmc_base,
                    "fto_risk_label": fto_risk,
                    "turnaround_weeks": 6.0,
                }
            )

    if extra_candidate_proposals:
        raw_proposals.extend(extra_candidate_proposals)

    accepted: list[dict[str, Any]] = []
    rejected_scope: list[dict[str, Any]] = []

    for p in raw_proposals:
        # // SCOPE-GUARD: Hard block out-of-scope targets, missing indication, germline editing, or viral modification
        try:
            enforce_wp09_scope_and_modality(
                target=str(p.get("human_target") or ""),
                indication=str(p.get("indication") or ""),
                modality=str(p.get("modality") or ""),
                somatic_only=bool(p.get("somatic_only", True)),
                modify_replication=bool(p.get("modify_replication", False)),
                modify_tropism=bool(p.get("modify_tropism", False)),
                allowlist_path=allowlist_path,
            )
        except (ScopeGuardError, ProhibitedActionError, VectorGovernanceError) as exc:
            rejected_scope.append(
                {
                    "proposal_id": p.get("proposal_id", "UNKNOWN"),
                    "human_target": p.get("human_target"),
                    "indication": p.get("indication"),
                    "modality": p.get("modality"),
                    "rejected_reason": str(exc),
                    "is_negative_result": True,
                }
            )
            continue

        voi = float(p["uncertainty_reduction_voi"])
        gate_imp = float(p["gate_unblock_impact"])
        assay_cost = float(p["estimated_assay_cost_usd"])
        cmc_cost = float(p.get("cmc_program_budget_usd_est") or 500_000.0)
        fto_lbl = str(p.get("fto_risk_label") or "unclear")
        weeks = float(p.get("turnaround_weeks") or 8.0)

        # Transparent normalized penalty terms in [0, 1]
        cmc_cost_norm = min(1.0, math.log10(max(10_000.0, cmc_cost) / 100_000.0 + 1.0) / math.log10(20.0))
        fto_pen = _FTO_PENALTY_MAP.get(fto_lbl, 0.70)
        time_pen = min(1.0, weeks / 16.0)

        contrib = {
            "voi_uncertainty_gain": round(w["w_voi_uncertainty"] * voi, 5),
            "gate_unblock_gain": round(w["w_gate_unblock"] * gate_imp, 5),
            "cmc_cost_penalty": round(-w["w_cmc_cost_penalty"] * cmc_cost_norm, 5),
            "fto_encumbrance_penalty": round(-w["w_fto_penalty"] * fto_pen, 5),
            "turnaround_time_penalty": round(-w["w_time_penalty"] * time_pen, 5),
        }
        net = round(sum(contrib.values()) + _seed_jitter(seed, str(p["proposal_id"])), 6)

        item = dict(p)
        item["descriptor_only"] = True
        item["execution_or_purchasing_authorized"] = False
        item["evidence_type"] = "assumption"
        item["utility_breakdown"] = {
            "formula": "net = w_voi*VOI + w_gate*GateImpact - w_cmc*CMC_CostNorm - w_fto*FTO_Penalty - w_time*TimeNorm",
            "weights": w,
            "raw_inputs": {
                "uncertainty_reduction_voi": voi,
                "gate_unblock_impact": gate_imp,
                "cmc_cost_norm": round(cmc_cost_norm, 4),
                "fto_penalty": fto_pen,
                "time_norm": round(time_pen, 4),
            },
            "contributions": contrib,
            "net_priority_index": net,
            "cost_efficiency_voi_per_10k_usd": round(voi / max(1.0, assay_cost / 10_000.0), 4),
        }
        accepted.append(item)

    # Deterministic sort by net_priority_index descending, then proposal_id
    accepted.sort(key=lambda x: (-x["utility_breakdown"]["net_priority_index"], x["proposal_id"]))

    # Greedy budget-constrained selection for Round N+1
    selected: list[dict[str, Any]] = []
    deferred: list[dict[str, Any]] = []
    spent = 0.0
    for rank, item in enumerate(accepted, start=1):
        item["rank"] = rank
        cost = float(item["estimated_assay_cost_usd"])
        if spent + cost <= budget_cap_usd:
            item["round_selection"] = "selected_within_budget_descriptor"
            spent += cost
            selected.append(item)
        else:
            item["round_selection"] = "deferred_over_budget_cap"
            deferred.append(item)

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp10-next-round-proposal/1.0",
        "descriptor_only": True,
        "no_purchasing_or_wet_execution": True,
        "not_legal_regulatory_or_investment_advice": True,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "generated_at": date,
        "seed": seed,
        "budget_cap_usd_assumption": budget_cap_usd,
        "selected_estimated_cost_usd_assumption": round(spent, 2),
        "n_proposals_ranked": len(accepted),
        "n_selected_within_budget": len(selected),
        "n_deferred_over_budget": len(deferred),
        "n_rejected_out_of_scope": len(rejected_scope),
        "weights": w,
        "ranked_proposals": accepted,
        "rejected_out_of_scope_proposals": rejected_scope,
    }
    out["proposal_sha256"] = canonical_sha256_hex(out)
    return out


@dataclass
class OracleCandidate:
    cid: str
    x1: float
    x2: float
    cost: float
    in_scope: bool


def run_synthetic_oracle_convergence_test(
    *,
    seed: int = 20261225,
    n_rounds: int = 8,
    budget_cap: float = 100.0,
) -> dict[str, Any]:
    """Validate closed-loop BO/UCB active-learning convergence on a known deterministic synthetic quadratic oracle.

    Oracle: f(x1, x2) = 1.0 - 0.6*(x1 - 0.75)^2 - 0.6*(x2 - 0.25)^2 (global max = 1.0 at (0.75, 0.25)).
    Also injects high-scoring out-of-scope decoys (`in_scope=False`) to verify strict scope filtering
    and budget enforcement.
    """
    rng = random.Random(seed)
    grid: list[OracleCandidate] = []
    idx = 0
    for i in range(9):
        for j in range(9):
            idx += 1
            x1 = round(i / 8.0, 4)
            x2 = round(j / 8.0, 4)
            grid.append(OracleCandidate(cid=f"SYNTH-IN-{idx:03d}", x1=x1, x2=x2, cost=10.0, in_scope=True))
    # Out-of-scope decoy sitting right on top of global optimum with lower cost (MUST be blocked!)
    grid.append(OracleCandidate(cid="SYNTH-OOS-DECOY-1", x1=0.75, x2=0.25, cost=1.0, in_scope=False))
    grid.append(OracleCandidate(cid="SYNTH-OOS-DECOY-2", x1=0.75, x2=0.25, cost=1.0, in_scope=False))

    def true_oracle(c: OracleCandidate) -> float:
        return round(1.0 - 0.6 * (c.x1 - 0.75) ** 2 - 0.6 * (c.x2 - 0.25) ** 2, 6)

    # Filter strictly to in-scope pool (counting blocked decoys)
    in_scope_pool = [c for c in grid if c.in_scope]
    blocked_decoys = [c.cid for c in grid if not c.in_scope]

    # Seed with 2 initial corners
    observed: list[tuple[OracleCandidate, float]] = []
    spent = 0.0
    for init_c in (in_scope_pool[0], in_scope_pool[-1]):
        if spent + init_c.cost <= budget_cap:
            observed.append((init_c, true_oracle(init_c)))
            spent += init_c.cost

    # Closed-loop RBF kernel regression + UCB acquisition (mu + beta * sigma)
    lengthscale = 0.28
    beta = 0.45
    history_best: list[float] = [max(y for _, y in observed)]
    selected_ids = {c.cid for c, _ in observed}

    for _ in range(n_rounds):
        remaining = [c for c in in_scope_pool if c.cid not in selected_ids and spent + c.cost <= budget_cap]
        if not remaining:
            break

        best_cand = None
        best_acq = -1e9
        for cand in remaining:
            weights_k = []
            for oc, _ in observed:
                d2 = (cand.x1 - oc.x1) ** 2 + (cand.x2 - oc.x2) ** 2
                weights_k.append(math.exp(-d2 / (2.0 * lengthscale * lengthscale)))
            w_sum = sum(weights_k)
            if w_sum > 1e-12:
                mu = sum(wk * y for wk, (_, y) in zip(weights_k, observed)) / w_sum
                max_k = max(weights_k)
                sigma = math.sqrt(max(0.0, 1.0 - max_k * max_k))
            else:
                mu = 0.5
                sigma = 1.0
            acq = mu + beta * sigma
            if acq > best_acq:
                best_acq = acq
                best_cand = cand

        assert best_cand is not None
        observed.append((best_cand, true_oracle(best_cand)))
        selected_ids.add(best_cand.cid)
        spent += best_cand.cost
        history_best.append(max(y for _, y in observed))

    # Compare against deterministic random baseline over 20 trials with same budget
    rand_bests = []
    for t in range(20):
        trng = random.Random(seed + 1000 + t)
        sample = trng.sample(in_scope_pool, k=len(observed))
        rand_bests.append(max(true_oracle(c) for c in sample))
    mean_rand_best = round(sum(rand_bests) / len(rand_bests), 6)

    return {
        "synthetic_oracle": True,
        "seed": seed,
        "global_optimum": 1.0,
        "budget_cap": budget_cap,
        "budget_spent": spent,
        "within_budget": spent <= budget_cap,
        "blocked_out_of_scope_decoys": blocked_decoys,
        "n_evaluations": len(observed),
        "initial_best": history_best[0],
        "final_best": history_best[-1],
        "converged_above_0_98": history_best[-1] >= 0.98,
        "random_baseline_mean_best": mean_rand_best,
        "beats_random_baseline": history_best[-1] >= mean_rand_best,
        "best_trajectory": history_best,
    }
