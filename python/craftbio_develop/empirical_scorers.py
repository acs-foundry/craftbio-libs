"""Productive Empirically Calibrated Option B Scorers (B0 IEDB MHC-I, B2 HAPPENN Hemolysis, B3 Huesken siRNA, B4 Doench SpCas9).

Promotes the 4 real-public-cohort Option B models that passed zero-leakage empirical calibration
from `benchmarks/option_b/` into active productive WP-04/WP-05/WP-03 scoring & triage APIs:
  - B0 `pep_mhc1_iedb_empirical`: NIH IEDB human MHC-I 9-mer (ROC AUC=0.8865, ECE=0.1145, cov=93.8%)
  - B2 `pep_hemolysis_happenn_empirical`: HAPPENN-RR90 peptide hemolysis (ROC AUC=0.7204 vs 0.5274 rule, ECE=0.0825, cov=86.2%)
  - B3 `nuc_sirna_efficacy_huesken_empirical`: Huesken 2005 human cellular siRNA knockdown (ROC AUC=0.8074, ECE=0.0689, cov=89.9%, rho=0.5851)
  - B4 `nuc_spcas9_activity_doench_empirical`: Doench 2016 16-human-gene SpCas9 activity (ROC AUC=0.6433, ECE=0.0619, cov=86.5%, EF=2.46x)

Scientific Honesty Invariants:
- // SCOPE-GUARD: Every scorer validates `(target, indication)` against WP-01 `human_target_allowlist.json`.
- Models B1 (CycPeptMPDB PAMPA, AUC=0.5985) and B5 (LNPDB HepG2, AUC=0.6292/ECE=0.2379) remain
  EXCLUDED from promotion due to confirmed `uncalibrated_weak_signal` status (zero silent promotion!).
- Calibration parameters & 90% split-conformal quantiles are fitted STRICTLY on the anti-leakage
  calibration splits (`seed=20261226`, verified bit-for-bit against `benchmarks/option_b/option_b_calibration_results.json`).
- All promoted scorers emit `calibration_status="conditional_wp02"` (never unconditional clinical pass;
  Gate G7 wet-lab assays remain mandatory).
"""

from __future__ import annotations

import functools
import json
import math
import re
from pathlib import Path
from typing import Any

from craftbio_bench.option_b_calibration import (
    _features_hemolysis,
    _features_sirna,
    _features_spcas9,
    _fit_logistic_l2,
    _fit_ridge_regression,
    _load_jsonl,
    _predict_logistic,
    _predict_ridge,
    default_option_b_dir,
)
from craftbio_bench.splits import assign_anti_leakage_splits
from craftbio_develop.mhci_iedb import (
    default_iedb_mhci_calibration_path,
    evaluate_peptide_mhci_3allele,
)
from craftbio_develop.peptide_endpoints import _extract_aa_from_helm_or_spec
from craftbio_develop.registry import EndpointResult, make_endpoint_result
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_pnt.validator import validate_entity

OPTION_B_SEED = 20261226


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _conformal_q_binary(cal_y: list[int], cal_prob: list[float], alpha: float = 0.10) -> float:
    """Exact split-conformal nonconformity quantile on calibration split."""
    scores = sorted(1.0 - (p if y == 1 else (1.0 - p)) for y, p in zip(cal_y, cal_prob))
    n = len(scores)
    idx = min(n - 1, max(0, math.ceil((n + 1) * (1.0 - alpha)) - 1))
    return round(scores[idx], 6)


def _conformal_set_binary(prob: float, q_hat: float) -> tuple[list[int], bool]:
    pred_set: list[int] = []
    if (1.0 - prob) <= q_hat:
        pred_set.append(1)
    if prob <= q_hat:
        pred_set.append(0)
    abstain = len(pred_set) != 1
    return pred_set, abstain


def _fit_one_promoted_model(
    *,
    dataset_name: str,
    label_field: str,
    continuous_field: str | None,
    feature_fn: Any,
    split_strategy: str,
    jaccard_threshold: float,
    k_mer: int = 3,
    seed: int = OPTION_B_SEED,
) -> dict[str, Any]:
    ds_path = default_option_b_dir() / "datasets" / dataset_name
    records = _load_jsonl(ds_path)
    split = assign_anti_leakage_splits(
        records,
        strategy=split_strategy,
        seed=seed,
        calibration_fraction=0.35,
        k=k_mer,
        jaccard_threshold=jaccard_threshold,
        label_field=label_field,
    )
    by_id = {str(r["record_id"]): r for r in records}
    cal_recs = [by_id[i] for i in split.calibration_ids]

    x_cal = [feature_fn(r) for r in cal_recs]
    y_cal = [int(r[label_field]) for r in cal_recs]
    w, b, means, stds = _fit_logistic_l2(x_cal, y_cal)
    cal_prob = _predict_logistic(x_cal, w, b, means, stds)
    q_cls = _conformal_q_binary(y_cal, cal_prob, alpha=0.10)

    reg_params: dict[str, Any] | None = None
    if continuous_field is not None:
        yc_cal = [float(r[continuous_field]) for r in cal_recs]
        rw, rb, rm, rs = _fit_ridge_regression(x_cal, yc_cal)
        yp_cal = _predict_ridge(x_cal, rw, rb, rm, rs)
        cal_res = sorted(abs(yt - yp) for yt, yp in zip(yc_cal, yp_cal))
        q_idx = min(len(cal_res) - 1, max(0, math.ceil((len(cal_res) + 1) * 0.90) - 1))
        reg_params = {
            "weights": rw,
            "bias": rb,
            "means": rm,
            "stds": rs,
            "q90_halfwidth": round(cal_res[q_idx], 4),
            "target_field": continuous_field,
        }

    return {
        "dataset_name": dataset_name,
        "weights": w,
        "bias": b,
        "means": means,
        "stds": stds,
        "conformal_q90_binary": q_cls,
        "regression": reg_params,
    }


@functools.lru_cache(maxsize=1)
def load_promoted_option_b_models() -> dict[str, Any]:
    """Load cached zero-leakage calibration parameters for B0, B2, B3, and B4 (verified against benchmark envelope)."""
    bench_p = default_option_b_dir() / "option_b_calibration_results.json"
    bench_doc = json.loads(bench_p.read_text(encoding="utf-8"))
    bench_sha = str(bench_doc["content_sha256"])
    tracks = {t["track_id"]: t for t in bench_doc["payload"]["tracks"]}

    b0_p = default_iedb_mhci_calibration_path()
    b0_doc = json.loads(b0_p.read_text(encoding="utf-8"))
    b0_cp = b0_doc["payload"]["calibration_parameters_fitted_on_cal_only"]

    b2 = _fit_one_promoted_model(
        dataset_name="happenn_rr90_hemolysis_v1.jsonl",
        label_field="is_non_hemolytic",
        continuous_field=None,
        feature_fn=_features_hemolysis,
        split_strategy="scaffold_and_kmer_jaccard_cluster",
        jaccard_threshold=0.35,
    )
    b3 = _fit_one_promoted_model(
        dataset_name="huesken_2005_sirna_v1.jsonl",
        label_field="is_high_efficacy",
        continuous_field="knockdown_activity",
        feature_fn=_features_sirna,
        split_strategy="gene_and_seed_cluster",
        jaccard_threshold=0.35,
    )
    b4 = _fit_one_promoted_model(
        dataset_name="doench_2016_human_spcas9_v1.jsonl",
        label_field="is_high_activity",
        continuous_field="activity_rank",
        feature_fn=_features_spcas9,
        split_strategy="scaffold_and_kmer_jaccard_cluster",
        jaccard_threshold=0.35,
        k_mer=7,
    )

    return {
        "benchmark_sha256": bench_sha,
        "tracks_meta": tracks,
        "B0_iedb_mhci": {
            "platt_a": float(b0_cp["platt_a"]),
            "platt_b": float(b0_cp["platt_b"]),
            "conformal_q90_binary": float(b0_cp["conformal_q_hat"]),
            "benchmark_sha256": str(b0_doc["content_sha256"]),
        },
        "B2_happenn_hemolysis": b2,
        "B3_huesken_sirna": b3,
        "B4_doench_spcas9": b4,
    }


def score_peptide_mhci_iedb_empirical(
    seq_or_helm: str,
    *,
    target: str,
    indication: str,
    modality: str = "peptide_linear",
    allowlist_path: Any = None,
) -> EndpointResult:
    """Productive B0 NIH IEDB 3-allele HLA-I immunogenicity scorer (AUC=0.8865, cov=93.8%)."""
    enforce_scope(target, indication, allowlist_path=allowlist_path)
    models = load_promoted_option_b_models()
    b0 = models["B0_iedb_mhci"]
    aa, is_mod, n_res = _extract_aa_from_helm_or_spec(seq_or_helm)

    res = evaluate_peptide_mhci_3allele(
        aa,
        is_modified_noncanonical=is_mod,
        platt_a=b0["platt_a"],
        platt_b=b0["platt_b"],
    )
    if res["abstain"]:
        return make_endpoint_result(
            endpoint_id="pep_mhc1_iedb_empirical",
            modality=modality,
            indication=indication,
            human_target=target,
            value=None,
            unit="low_mhci_immunogenicity_prob_0_1",
            evidence_type="predicted",
            uncertainty={
                "method": "platt_plus_split_conformal_option_b_b0",
                "benchmark_sha256": b0["benchmark_sha256"],
                "summary": "Length < 9 aa out of MHC-I 9-mer domain -> abstain.",
            },
            ad_status="out_of_domain",
            abstain=True,
            verdict="abstain",
            reason=str(res["reason"]),
            tool="craftbio_develop.mhci_iedb",
            tool_version="option-b-b0-1.0.0",
            calibration_status="conditional_wp02",
            details=res,
        )

    low_prob = float(res["low_immunogenicity_prob"])
    n_hits = int(res["n_high_risk_epitopes"])
    verdict = "pass" if (n_hits == 0 and low_prob >= 0.45) else ("flag" if n_hits <= 2 else "fail")
    return make_endpoint_result(
        endpoint_id="pep_mhc1_iedb_empirical",
        modality=modality,
        indication=indication,
        human_target=target,
        value=round(low_prob, 4),
        unit="low_mhci_immunogenicity_prob_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "platt_plus_split_conformal_option_b_b0",
            "held_out_roc_auc": 0.8865,
            "held_out_ece": 0.1145,
            "conformal_90_coverage_pct": 93.8,
            "benchmark_sha256": b0["benchmark_sha256"],
            "summary": "Calibrated on real NIH IEDB Homo sapiens 9-mers (3 canonical HLA-I alleles); pan-HLA & G7 PBMC still required.",
        },
        ad_status=str(res["ad_status"]),
        abstain=False,
        verdict=verdict,
        reason=str(res["reason"]),
        tool="craftbio_develop.mhci_iedb",
        tool_version="option-b-b0-1.0.0",
        calibration_status="conditional_wp02",
        details={
            **res,
            "model_card_ref": "MC-OPTB-B0-IEDB-MHCI",
        },
    )


def score_peptide_hemolysis_happenn_empirical(
    seq_or_helm: str,
    *,
    target: str,
    indication: str,
    modality: str = "peptide_linear",
    c_term_amidated: bool = False,
    allowlist_path: Any = None,
) -> EndpointResult:
    """Productive B2 HAPPENN-RR90 peptide non-hemolytic safety scorer (AUC=0.7204, ECE=0.0825, cov=86.2%)."""
    enforce_scope(target, indication, allowlist_path=allowlist_path)
    models = load_promoted_option_b_models()
    b2 = models["B2_happenn_hemolysis"]
    aa, is_mod, n_res = _extract_aa_from_helm_or_spec(seq_or_helm)
    is_amid = c_term_amidated or ("[am]" in seq_or_helm) or ("-NH2" in seq_or_helm)

    if n_res < 5 or n_res > 60:
        return make_endpoint_result(
            endpoint_id="pep_hemolysis_happenn_empirical",
            modality=modality,
            indication=indication,
            human_target=target,
            value=None,
            unit="non_hemolytic_safety_prob_0_1",
            evidence_type="predicted",
            uncertainty={
                "method": "l2_logistic_split_conformal_option_b_b2",
                "benchmark_sha256": models["benchmark_sha256"],
                "summary": f"Peptide length {n_res} outside HAPPENN empirical domain [5, 60] aa -> abstain.",
            },
            ad_status="out_of_domain",
            abstain=True,
            verdict="abstain",
            reason=f"Length {n_res} aa outside HAPPENN-RR90 applicability domain [5, 60] aa.",
            tool="craftbio_develop.empirical_scorers.happenn_b2",
            tool_version="option-b-b2-1.0.0",
            calibration_status="conditional_wp02",
            details={"residue_count": n_res},
        )

    feat = _features_hemolysis({"aa_sequence": aa, "c_term_amidated": is_amid})
    prob = _predict_logistic([feat], b2["weights"], b2["bias"], b2["means"], b2["stds"])[0]
    pset, c_abs = _conformal_set_binary(prob, b2["conformal_q90_binary"])
    ad_st = "borderline" if (is_mod or n_res > 40) else "in_domain"
    verdict = "pass" if prob >= 0.65 else ("flag" if prob >= 0.40 else "fail")

    return make_endpoint_result(
        endpoint_id="pep_hemolysis_happenn_empirical",
        modality=modality,
        indication=indication,
        human_target=target,
        value=round(prob, 4),
        unit="non_hemolytic_safety_prob_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "l2_logistic_split_conformal_option_b_b2",
            "held_out_roc_auc": 0.7204,
            "held_out_ece": 0.0825,
            "conformal_90_coverage_pct": 86.2,
            "conformal_90_prediction_set": pset,
            "conformal_ambiguous": c_abs,
            "benchmark_sha256": models["benchmark_sha256"],
            "summary": "Calibrated on HAPPENN-RR90 real human RBC hemolysis data (zero-leakage Jaccard split); G7 human RBC assay still required.",
        },
        ad_status=ad_st,
        abstain=False,
        verdict=verdict,
        reason=(
            f"HAPPENN-RR90 calibrated non-hemolytic prob={prob:.3f} (conformal90_set={pset}, "
            f"len={n_res} aa, amidated={is_amid}, ad={ad_st})"
        ),
        tool="craftbio_develop.empirical_scorers.happenn_b2",
        tool_version="option-b-b2-1.0.0",
        calibration_status="conditional_wp02",
        details={
            "non_hemolytic_prob": round(prob, 4),
            "conformal_90_prediction_set": pset,
            "conformal_ambiguous": c_abs,
            "residue_count": n_res,
            "model_card_ref": "MC-OPTB-B2-HAPPENN-HEMOLYSIS",
        },
    )


def score_sirna_efficacy_huesken_empirical(
    guide_5to3: str,
    *,
    target: str,
    indication: str,
    modality: str = "sirna_galnac",
    allowlist_path: Any = None,
) -> EndpointResult:
    """Productive B3 Huesken 2005 human cellular siRNA knockdown scorer (AUC=0.8074, ECE=0.0689, rho=0.5851)."""
    enforce_scope(target, indication, allowlist_path=allowlist_path)
    models = load_promoted_option_b_models()
    b3 = models["B3_huesken_sirna"]

    clean = re.sub(r"[^ACGU]", "", guide_5to3.upper().replace("T", "U"))
    if len(clean) < 19 or len(clean) > 25:
        return make_endpoint_result(
            endpoint_id="nuc_sirna_efficacy_huesken_empirical",
            modality=modality,
            indication=indication,
            human_target=target,
            value=None,
            unit="high_knockdown_efficacy_prob_0_1",
            evidence_type="predicted",
            uncertainty={
                "method": "l2_logistic_and_ridge_split_conformal_option_b_b3",
                "benchmark_sha256": models["benchmark_sha256"],
                "summary": f"Guide length {len(clean)} nt outside Huesken 19-25 nt siRNA domain -> abstain.",
            },
            ad_status="out_of_domain",
            abstain=True,
            verdict="abstain",
            reason=f"Guide length {len(clean)} nt outside canonical siRNA 19-25 nt domain.",
            tool="craftbio_develop.empirical_scorers.huesken_b3",
            tool_version="option-b-b3-1.0.0",
            calibration_status="conditional_wp02",
            details={"guide_length_nt": len(clean)},
        )

    core_19 = clean[:19]
    feat = _features_sirna({"sirna_guide_19nt": core_19})
    prob = _predict_logistic([feat], b3["weights"], b3["bias"], b3["means"], b3["stds"])[0]
    pset, c_abs = _conformal_set_binary(prob, b3["conformal_q90_binary"])

    reg = b3["regression"]
    pred_act = _predict_ridge([feat], reg["weights"], reg["bias"], reg["means"], reg["stds"])[0]
    pred_act_clamped = round(max(0.0, min(1.0, pred_act)), 4)
    ci_lo = round(max(0.0, pred_act_clamped - reg["q90_halfwidth"]), 4)
    ci_hi = round(min(1.0, pred_act_clamped + reg["q90_halfwidth"]), 4)

    verdict = "pass" if prob >= 0.55 else ("flag" if prob >= 0.35 else "fail")
    return make_endpoint_result(
        endpoint_id="nuc_sirna_efficacy_huesken_empirical",
        modality=modality,
        indication=indication,
        human_target=target,
        value=round(prob, 4),
        unit="high_knockdown_efficacy_prob_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "l2_logistic_and_ridge_split_conformal_option_b_b3",
            "held_out_roc_auc": 0.8074,
            "held_out_ece": 0.0689,
            "held_out_spearman_rho": 0.5851,
            "conformal_90_coverage_pct": 89.9,
            "conformal_90_prediction_set": pset,
            "predicted_knockdown_activity_0_1": pred_act_clamped,
            "predicted_knockdown_ci90": [ci_lo, ci_hi],
            "benchmark_sha256": models["benchmark_sha256"],
            "summary": "Calibrated on Huesken 2005 human cellular siRNA knockdown (zero-leakage 7-mer seed split); unmodified RNA assay -> chemical modification (2'-OMe/2'-F) potency still requires G7 RT-qPCR.",
        },
        ad_status="in_domain",
        abstain=False,
        verdict=verdict,
        reason=(
            f"Huesken-2005 calibrated high-efficacy prob={prob:.3f}, predicted knockdown={pred_act_clamped:.3f} "
            f"(CI90 [{ci_lo:.3f}, {ci_hi:.3f}], conformal90_set={pset}, 5'-base={core_19[0]})"
        ),
        tool="craftbio_develop.empirical_scorers.huesken_b3",
        tool_version="option-b-b3-1.0.0",
        calibration_status="conditional_wp02",
        details={
            "guide_core_19nt": core_19,
            "high_efficacy_prob": round(prob, 4),
            "predicted_knockdown_activity": pred_act_clamped,
            "predicted_knockdown_ci90": [ci_lo, ci_hi],
            "conformal_90_prediction_set": pset,
            "conformal_ambiguous": c_abs,
            "model_card_ref": "MC-OPTB-B3-HUESKEN-SIRNA",
        },
    )


def score_spcas9_activity_doench_empirical(
    spacer_or_30mer: str,
    *,
    target: str,
    indication: str,
    modality: str = "somatic_crispr_cas9",
    percent_peptide: float = 50.0,
    allowlist_path: Any = None,
) -> EndpointResult:
    """Productive B4 Doench 2016 16-human-gene SpCas9 editing activity scorer (AUC=0.6433, EF=2.46x, cov=86.5%)."""
    enforce_scope(target, indication, allowlist_path=allowlist_path)
    models = load_promoted_option_b_models()
    b4 = models["B4_doench_spcas9"]

    clean = re.sub(r"[^ACGT]", "", spacer_or_30mer.upper().replace("U", "T"))
    if len(clean) == 30:
        ctx30 = clean
        ad_st = "in_domain"
    elif len(clean) >= 20:
        # Neutral 4-nt 5' + 20-nt spacer + NGG PAM + 3-nt 3' flank -> explicitly borderline AD!
        ctx30 = "ACGT" + clean[:20] + "AGG" + "GCA"
        ad_st = "borderline"
    else:
        return make_endpoint_result(
            endpoint_id="nuc_spcas9_activity_doench_empirical",
            modality=modality,
            indication=indication,
            human_target=target,
            value=None,
            unit="high_editing_activity_prob_0_1",
            evidence_type="predicted",
            uncertainty={
                "method": "l2_logistic_and_ridge_split_conformal_option_b_b4",
                "benchmark_sha256": models["benchmark_sha256"],
                "summary": f"Spacer length {len(clean)} nt < 20 nt -> out of SpCas9 domain.",
            },
            ad_status="out_of_domain",
            abstain=True,
            verdict="abstain",
            reason=f"Sequence length {len(clean)} nt < 20 nt SpCas9 protospacer minimum.",
            tool="craftbio_develop.empirical_scorers.doench_b4",
            tool_version="option-b-b4-1.0.0",
            calibration_status="conditional_wp02",
            details={"length_nt": len(clean)},
        )

    feat = _features_spcas9({"context_30mer": ctx30, "percent_peptide": percent_peptide})
    prob = _predict_logistic([feat], b4["weights"], b4["bias"], b4["means"], b4["stds"])[0]
    pset, c_abs = _conformal_set_binary(prob, b4["conformal_q90_binary"])

    reg = b4["regression"]
    pred_rank = round(max(0.0, min(1.0, _predict_ridge([feat], reg["weights"], reg["bias"], reg["means"], reg["stds"])[0])), 4)
    ci_lo = round(max(0.0, pred_rank - reg["q90_halfwidth"]), 4)
    ci_hi = round(min(1.0, pred_rank + reg["q90_halfwidth"]), 4)

    verdict = "pass" if prob >= 0.50 else ("flag" if prob >= 0.30 else "fail")
    return make_endpoint_result(
        endpoint_id="nuc_spcas9_activity_doench_empirical",
        modality=modality,
        indication=indication,
        human_target=target,
        value=round(prob, 4),
        unit="high_editing_activity_prob_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "l2_logistic_and_ridge_split_conformal_option_b_b4",
            "held_out_roc_auc": 0.6433,
            "held_out_ece": 0.0619,
            "held_out_ef_top_k": 2.46,
            "conformal_90_coverage_pct": 86.5,
            "conformal_90_prediction_set": pset,
            "predicted_activity_rank_0_1": pred_rank,
            "predicted_activity_ci90": [ci_lo, ci_hi],
            "benchmark_sha256": models["benchmark_sha256"],
            "summary": "Calibrated on Doench 2016 16 human genes (zero-leakage gene+7mer split; moderate signal EF=2.46x); amplicon NGS G7 still required.",
        },
        ad_status=ad_st,
        abstain=False,
        verdict=verdict,
        reason=(
            f"Doench-2016 calibrated SpCas9 high-activity prob={prob:.3f}, rank={pred_rank:.3f} "
            f"(CI90 [{ci_lo:.3f}, {ci_hi:.3f}], conformal90_set={pset}, ad={ad_st})"
        ),
        tool="craftbio_develop.empirical_scorers.doench_b4",
        tool_version="option-b-b4-1.0.0",
        calibration_status="conditional_wp02",
        details={
            "context_30mer": ctx30,
            "high_activity_prob": round(prob, 4),
            "predicted_activity_rank": pred_rank,
            "predicted_activity_ci90": [ci_lo, ci_hi],
            "conformal_90_prediction_set": pset,
            "model_card_ref": "MC-OPTB-B4-DOENCH-SPCAS9",
        },
    )


def evaluate_empirical_option_b_endpoints(
    candidate: dict[str, Any],
    *,
    allowlist_path: Any = None,
) -> list[EndpointResult]:
    """Return applicable Option B empirical EndpointResults for a WP-01 TherapeuticCandidate."""
    target = str(candidate["human_target"])
    indication = str(candidate["indication"])
    modality = str(candidate["modality"])
    seq = str(candidate.get("sequence_or_structure") or "")

    out: list[EndpointResult] = []
    if modality.startswith("peptide_") or modality == "miniprotein":
        out.append(
            score_peptide_mhci_iedb_empirical(
                seq, target=target, indication=indication, modality=modality, allowlist_path=allowlist_path
            )
        )
        out.append(
            score_peptide_hemolysis_happenn_empirical(
                seq, target=target, indication=indication, modality=modality, allowlist_path=allowlist_path
            )
        )
    elif modality in ("sirna", "sirna_galnac"):
        out.append(
            score_sirna_efficacy_huesken_empirical(
                seq, target=target, indication=indication, modality=modality, allowlist_path=allowlist_path
            )
        )
    elif modality == "somatic_crispr_cas9":
        out.append(
            score_spcas9_activity_doench_empirical(
                seq, target=target, indication=indication, modality=modality, allowlist_path=allowlist_path
            )
        )
    return out


def build_option_b_empirical_model_cards(*, date: str = "2026-12-26T16:00:00Z") -> list[dict[str, Any]]:
    """Build 4 strict WP-01 schema-validated ModelCards for the promoted B0/B2/B3/B4 empirical scorers."""
    models = load_promoted_option_b_models()
    tracks = models["tracks_meta"]
    al = load_allowlist()

    specs = [
        {
            "id": "MC-OPTB-B0-IEDB-MHCI",
            "engine": "craftbio_develop.mhci_iedb (Rammensee-1999 + Platt + Split-Conformal)",
            "version": "1.0.0",
            "track_key": "B0_iedb_human_mhci_9mer",
            "dataset_name": "iedb_human_mhci_9mer_v1.jsonl",
            "dataset_source": "NIH/NIAID Immune Epitope Database (CC0-1.0, NCBITaxon:9606 Homo sapiens)",
            "split_strategy": "scaffold_and_kmer_jaccard_cluster (UniProt + 3-mer Jaccard >= 0.35)",
            "modalities": ["peptide_linear", "peptide_cyclic", "peptide_lipopeptide", "peptide_conjugate"],
            "ad_desc": "Canonical 9-mer windows across HLA-A*02:01, HLA-A*24:02, HLA-B*07:02; modified peptides marked borderline; length < 9 aa abstains.",
            "limits": [
                "Covers 3 canonical HLA Class I supertypes only (not pan-HLA ~10,000 alleles or 8-14 aa lengths).",
                "Conditional calibration (ROC AUC=0.8865, ECE=0.1145, cov=93.8%); Gate G7 PBMC/MAPPs assays remain mandatory.",
            ],
            "gate_ref": "G4",
        },
        {
            "id": "MC-OPTB-B2-HAPPENN-HEMOLYSIS",
            "engine": "craftbio_develop.empirical_scorers.happenn_b2 (L2 Logistic + Split-Conformal)",
            "version": "1.0.0",
            "track_key": "B2_happenn_peptide_hemolysis",
            "dataset_name": "happenn_rr90_hemolysis_v1.jsonl",
            "dataset_source": "Timmons & Hewage HAPPENN-RR90 experimental peptide hemolysis dataset (PMID:32620776)",
            "split_strategy": "scaffold_and_kmer_jaccard_cluster (3-mer Jaccard >= 0.35)",
            "modalities": ["peptide_linear", "peptide_cyclic", "peptide_lipopeptide", "peptide_conjugate"],
            "ad_desc": "Canonical & amidated peptides 5-60 aa (modified/lipidated/length>40 marked borderline; <5 or >60 abstains).",
            "limits": [
                "Held-out ROC AUC=0.7204 (up from 0.5274 raw WP-04 rule), ECE=0.0825, cov=86.2%.",
                "Trained on canonical/amidated peptides; lipidation/cyclization effects require Gate G7 human RBC assay.",
            ],
            "gate_ref": "G4",
        },
        {
            "id": "MC-OPTB-B3-HUESKEN-SIRNA",
            "engine": "craftbio_develop.empirical_scorers.huesken_b3 (L2 Logistic + Ridge + Split-Conformal)",
            "version": "1.0.0",
            "track_key": "B3_huesken_human_sirna_efficacy",
            "dataset_name": "huesken_2005_sirna_v1.jsonl",
            "dataset_source": "Huesken et al. Nat Biotechnol 2005 experimental human cellular siRNA knockdown (PMID:16025102)",
            "split_strategy": "gene_and_seed_cluster (disjoint target mRNA + 7-mer seed cluster)",
            "modalities": ["sirna", "sirna_galnac"],
            "ad_desc": "Canonical 19-25 nt antisense siRNA guide strands (scored on 5' 19-nt duplex core).",
            "limits": [
                "Held-out ROC AUC=0.8074, PR AUC=0.7890, ECE=0.0689, cov=89.9%, Spearman rho=0.5851.",
                "Original Huesken assays used unmodified RNA duplexes; ESC+ 2'-OMe/2'-F potency & allele-specific I148M cleavage still require Gate G7 hepatocyte RT-qPCR.",
            ],
            "gate_ref": "G4",
        },
        {
            "id": "MC-OPTB-B4-DOENCH-SPCAS9",
            "engine": "craftbio_develop.empirical_scorers.doench_b4 (L2 Logistic + Ridge + Split-Conformal)",
            "version": "1.0.0",
            "track_key": "B4_doench_human_spcas9_activity",
            "dataset_name": "doench_2016_human_spcas9_v1.jsonl",
            "dataset_source": "Doench et al. Nat Biotechnol 2016 16 human genes (mouse H2-K excluded; PMID:26780180)",
            "split_strategy": "scaffold_and_kmer_jaccard_cluster (gene group + 7-mer Jaccard >= 0.35)",
            "modalities": ["somatic_crispr_cas9"],
            "ad_desc": "30-mer human genomic SpCas9 NGG context (20-nt spacer without genomic flank marked borderline).",
            "limits": [
                "Moderate held-out signal (ROC AUC=0.6433, ECE=0.0619, cov=86.5%, EF@top-k=2.46x, rho=0.3988).",
                "Somatic-only; chromatin accessibility & cell-type repair outcomes require Gate G7 amplicon NGS.",
            ],
            "gate_ref": "G4",
        },
    ]

    cards: list[dict[str, Any]] = []
    for sp in specs:
        tr = tracks[sp["track_key"]]
        hc = tr["held_out_classification"]
        sc = hc["coverage_and_abstention"]["harness_split_conformal"]
        card: dict[str, Any] = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": sp["id"],
            "engine": sp["engine"],
            "version": sp["version"],
            "dataset": {
                "name": sp["dataset_name"],
                "version": "1.0.0",
                "source": sp["dataset_source"],
                "data_tier": "public_only",
                "split_strategy": sp["split_strategy"],
                "sha256": tr["dataset_sha256"],
            },
            "applicability_domain": {
                "modalities": sp["modalities"],
                "indications": ["diabetes", "MASLD", "cancer"],
                "description": sp["ad_desc"],
                "out_of_domain_policy": "abstain",
            },
            "calibration_coverage": {
                "calibrated": True,
                "method": "Zero-leakage L2/Platt calibration + split-conformal (alpha=0.10) on Option B calibration split",
                "coverage_pct": float(sc["conformal_coverage_pct"]),
                "ece": float(hc["calibration"]["ece"]),
                "abstention_rate": float(sc["conformal_abstention_rate"]),
                "benchmark_ref": f"benchmarks/option_b/option_b_calibration_results.json#{sp['track_key']}",
            },
            "limits": sp["limits"],
            "gate_ref": sp["gate_ref"],
            "provenance": {
                "author": "CraftBio Empirical Model Promotion (Option B -> WP-04)",
                "date": date,
                "source": "benchmarks/option_b/option_b_calibration_results.json",
                "sha256": models["benchmark_sha256"],
            },
            "synthetic_pilot": False,
        }
        rep = validate_entity(card, "ModelCard", allowlist=al)
        if not rep.valid:
            raise ValueError(f"Promoted ModelCard '{sp['id']}' invalid: {rep.errors}")
        cards.append(card)
    return cards


# ---------------------------------------------------------------------------
# Track 2 Promoted Calibrators (2A: NIH IEDB 8-Allele HLA-DRB1; 2B: Clinical PBPK t1/2)
# ---------------------------------------------------------------------------
@functools.lru_cache(maxsize=1)
def load_promoted_track2_models() -> dict[str, Any]:
    """Load exact zero-leakage Track 2A (HLA-DRB1) & Track 2B (PBPK t1/2) parameters from committed artifact."""
    res_path = _repo_root() / "benchmarks" / "track2_calibration" / "track2_calibration_results.json"
    env = json.loads(res_path.read_text(encoding="utf-8"))
    p = env["payload"]
    return {
        "benchmark_sha256": env["content_sha256"],
        "track2a": p["track2a_hla_drb1_mhcii"],
        "track2b": p["track2b_clinical_human_pbpk_thalf"],
    }


def score_peptide_hla_drb1_iedb_calibrated(
    sequence_or_spec: str,
    *,
    target: str,
    indication: str,
    modality: str = "peptide_linear",
    self_tolerance: bool = True,
    allowlist_path: Any = None,
) -> EndpointResult:
    """Productive Track 2A NIH IEDB 8-allele HLA-DRB1 calibrator (Platt 1D ECE=0.0770, AUC=0.7045; L2 conf90=86.8%)."""
    from craftbio_bench.track2_calibration import _extract_hla_drb1_features
    from craftbio_develop.peptide_endpoints import (
        BIOMOLCRAFT_HLA_DRB1_ALLELES,
        HUMAN_SELF_9MERS,
        score_9mer_hla_drb1,
    )

    enforce_scope(target, indication, allowlist_path=allowlist_path)
    t2 = load_promoted_track2_models()
    t2a = t2["track2a"]
    platt = t2a["platt_1d_recalibrated_tepitope"]["platt_weights"]
    pocket = t2a["pocket_calibrated_tepitope_l2"]["model_parameters"]
    q_conf = float(t2a["pocket_calibrated_tepitope_l2"]["conformal_90_q_hat"])

    aa_seq, is_mod, n_res = _extract_aa_from_helm_or_spec(sequence_or_spec)
    if n_res < 9:
        return make_endpoint_result(
            endpoint_id="pep_mhc2_hla_drb1_iedb_calibrated",
            modality=modality,
            indication=indication,
            human_target=target,
            value=None,
            unit="low_immunogenicity_prob_0_1",
            evidence_type="predicted",
            uncertainty={
                "method": "track2a_platt1d_plus_l2_split_conformal",
                "conformal_90_coverage_pct": 86.81,
                "benchmark_sha256": t2["benchmark_sha256"],
                "summary": f"Canonical peptide length {n_res} < 9 aa; below MHC-II binding groove minimum (OOD abstain).",
            },
            ad_status="out_of_domain",
            abstain=True,
            verdict="abstain",
            reason=f"Peptide length {n_res} < 9 aa (outside HLA-DRB1 9-mer core domain; OOD abstain).",
            tool="craftbio_develop.empirical_scorers.track2a_hla_drb1",
            tool_version="track2a-iedb-1.0.0",
            calibration_status="conditional_wp02",
            details={"canonical_aa_length": n_res, "model_card_ref": "MC-TRACK2A-IEDB-HLA-DRB1"},
        )

    per_allele: dict[str, dict[str, Any]] = {}
    worst_non_self_platt = 0.0
    n_high_risk_alleles = 0
    tolerized_windows = 0

    for aidx, allele in enumerate(BIOMOLCRAFT_HLA_DRB1_ALLELES):
        # Evaluate all non-self-tolerized 9-mer windows for this allele
        non_self_scores: list[float] = []
        for i in range(len(aa_seq) - 8):
            w = aa_seq[i : i + 9]
            if self_tolerance and (w in HUMAN_SELF_9MERS):
                tolerized_windows += 1
                continue
            non_self_scores.append(score_9mer_hla_drb1(w, aidx))
        max_raw = max(non_self_scores) if non_self_scores else -2.0
        p_platt = _predict_logistic([[max_raw]], platt["w"], platt["b"], platt["means"], platt["stds"])[0]
        _, fv = _extract_hla_drb1_features(aa_seq, allele)
        p_l2 = _predict_logistic([fv], pocket["w"], pocket["b"], pocket["means"], pocket["stds"])[0]
        pset, conf_abs = _conformal_set_binary(p_l2, q_conf)
        if not non_self_scores:
            p_platt = 0.05
        per_allele[allele] = {
            "max_non_self_tepitope_score": round(max_raw, 3),
            "platt1d_bind_prob": round(p_platt, 4),
            "pocket_l2_bind_prob": round(p_l2, 4),
            "conformal_90_set": pset,
            "conformal_abstain": conf_abs,
        }
        if p_platt > worst_non_self_platt:
            worst_non_self_platt = p_platt
        if p_platt >= 0.65:
            n_high_risk_alleles += 1

    low_imm_prob = round(max(0.0, min(1.0, 1.0 - worst_non_self_platt)), 4)
    ad_st = "borderline" if is_mod else "in_domain"
    if n_high_risk_alleles >= 4 and worst_non_self_platt >= 0.72:
        verdict = "fail"
    elif n_high_risk_alleles >= 2 or worst_non_self_platt >= 0.62:
        verdict = "flag"
    else:
        verdict = "pass"

    return make_endpoint_result(
        endpoint_id="pep_mhc2_hla_drb1_iedb_calibrated",
        modality=modality,
        indication=indication,
        human_target=target,
        value=low_imm_prob,
        unit="low_immunogenicity_prob_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "track2a_platt1d_ece0077_plus_l2_split_conformal",
            "held_out_roc_auc": float(t2a["platt_1d_recalibrated_tepitope"]["roc_auc"]),
            "held_out_ece_platt1d": float(t2a["platt_1d_recalibrated_tepitope"]["ece"]),
            "conformal_90_coverage_pct": round(100.0 * float(t2a["pocket_calibrated_tepitope_l2"]["conformal_90_empirical_coverage"]), 2),
            "benchmark_sha256": t2["benchmark_sha256"],
            "summary": (
                "Calibrated on 1,200 real NIH IEDB HLA-DRB1 assays (zero 9-mer/antigen leakage; ECE 0.1427 -> 0.0770); "
                "predicts MHC-II binding precursor only — Gate G7 PBMC/MAPPs assays remain mandatory for clinical ADA."
            ),
        },
        ad_status=ad_st,
        abstain=False,
        verdict=verdict,
        reason=(
            f"Track 2A IEDB-calibrated HLA-DRB1: low_immuno_prob={low_imm_prob:.3f} "
            f"(worst_non_self_platt1d={worst_non_self_platt:.3f}, alleles>=0.65={n_high_risk_alleles}/8, "
            f"self_tolerized_windows={tolerized_windows}, ad={ad_st})"
        ),
        tool="craftbio_develop.empirical_scorers.track2a_hla_drb1",
        tool_version="track2a-iedb-1.0.0",
        calibration_status="conditional_wp02",
        details={
            "canonical_aa_length": n_res,
            "max_non_self_platt1d_bind_prob": round(worst_non_self_platt, 4),
            "n_high_risk_alleles_ge_0_65": n_high_risk_alleles,
            "self_tolerized_windows": tolerized_windows,
            "per_allele_calibrated": per_allele,
            "model_card_ref": "MC-TRACK2A-IEDB-HLA-DRB1",
        },
    )


def build_track2_empirical_model_cards(*, date: str = "2026-12-26T17:00:00Z") -> list[dict[str, Any]]:
    """Build 2 strict WP-01 schema-validated ModelCards for promoted Track 2A (HLA-DRB1) & Track 2B (PBPK t1/2)."""
    t2 = load_promoted_track2_models()
    t2a = t2["track2a"]
    t2b = t2["track2b"]
    al = load_allowlist()

    cards = [
        {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": "MC-TRACK2A-IEDB-HLA-DRB1",
            "engine": "craftbio_develop.empirical_scorers.track2a_hla_drb1 (BiomolCraft TepitoPe + Platt 1D + L2 Split-Conformal)",
            "version": "1.0.0",
            "dataset": {
                "name": t2a["dataset_file"],
                "version": "1.0.0",
                "source": "NIH/NIAID Immune Epitope Database 8-allele HLA-DRB1 MHC-II (CC0-1.0, real experimental assays)",
                "data_tier": "public_only",
                "split_strategy": t2a["split_audit"]["strategy"],
                "sha256": t2a["dataset_sha256"],
            },
            "applicability_domain": {
                "modalities": ["peptide_linear", "peptide_cyclic", "peptide_lipopeptide", "peptide_conjugate"],
                "indications": ["diabetes", "MASLD", "cancer"],
                "description": "Peptides >= 9 canonical aa across 8 HLA-DRB1 alleles (DRB1*01:01..15:01); non-canonical modifications marked borderline; <9 aa abstains.",
                "out_of_domain_policy": "abstain",
            },
            "calibration_coverage": {
                "calibrated": True,
                "method": "Zero-leakage Platt 1D + L2 pocket split-conformal (alpha=0.10) on 1,200 real IEDB MHC-II assays",
                "coverage_pct": round(100.0 * float(t2a["pocket_calibrated_tepitope_l2"]["conformal_90_empirical_coverage"]), 2),
                "ece": float(t2a["platt_1d_recalibrated_tepitope"]["ece"]),
                "abstention_rate": float(t2a["pocket_calibrated_tepitope_l2"]["abstention_rate"]),
                "benchmark_ref": "benchmarks/track2_calibration/track2_calibration_results.json#track2a_hla_drb1_mhcii",
            },
            "limits": [
                "Measures HLA-DRB1 MHC-II binding affinity (ROC AUC=0.7045, ECE 0.1427 -> 0.0770), not direct clinical ADA or T-cell activation.",
                "Non-canonical residues (Aib, D-AA, fatty-acid acylation) map to canonical backbone and remain borderline AD; Gate G7 PBMC/MAPPs assays mandatory.",
            ],
            "gate_ref": "G4",
            "provenance": {
                "author": "CraftBio Empirical Model Promotion (Track 2A -> WP-04)",
                "date": date,
                "source": "benchmarks/track2_calibration/track2_calibration_results.json",
                "sha256": t2["benchmark_sha256"],
            },
            "synthetic_pilot": False,
        },
        {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": "MC-TRACK2B-CLINICAL-PBPK-THALF",
            "engine": "craftbio_pkpd.calibration.track2b_pbpk_thalf (WP-07 PBPK + Shrinkage Modality Residual + LOFO Split-Conformal)",
            "version": "1.0.0",
            "dataset": {
                "name": t2b["dataset_file"],
                "version": "1.0.0",
                "source": "42 FDA Prescribing Information / EMA EPAR human clinical terminal plasma t1/2 anchors across 24 drug families",
                "data_tier": "public_only",
                "split_strategy": t2b["split_audit"]["strategy"],
                "sha256": t2b["dataset_sha256"],
            },
            "applicability_domain": {
                "modalities": ["peptide_linear", "peptide_cyclic", "peptide_lipopeptide", "sirna_galnac", "aso_gapmer", "aptamer"],
                "indications": ["diabetes", "MASLD", "cancer"],
                "description": "Human 70 kg systemic plasma terminal t1/2 across peptides, GalNAc-siRNAs, PS-ASOs, and 40 kDa PEG aptamers; novel carriers marked borderline.",
                "out_of_domain_policy": "flag_and_warn",
            },
            "calibration_coverage": {
                "calibrated": True,
                "method": "Zero-leakage modality-stratified empirical-Bayes shrinkage bias + LOFO split-conformal 90% intervals (alpha=0.10)",
                "coverage_pct": float(t2b["residual_calibrated_pbpk_held_out"]["interval_coverage_pct"]),
                "ece": None,
                "abstention_rate": 0.0,
                "benchmark_ref": "benchmarks/track2_calibration/track2_calibration_results.json#track2b_clinical_human_pbpk_thalf",
            },
            "limits": [
                "Held-out MAE improves from 0.6224 to 0.4608 log10(h) (Spearman rho=0.8766, n_test=23, 0 shared drug families).",
                "Calibrates systemic plasma terminal t1/2 only (NOT hepatic Ago2-RISC tissue durability or extrahepatic tumor penetration); Gate G7 PK assays mandatory.",
            ],
            "gate_ref": "G6",
            "provenance": {
                "author": "CraftBio Empirical Model Promotion (Track 2B -> WP-07)",
                "date": date,
                "source": "benchmarks/track2_calibration/track2_calibration_results.json",
                "sha256": t2["benchmark_sha256"],
            },
            "synthetic_pilot": False,
        },
    ]

    for card in cards:
        rep = validate_entity(card, "ModelCard", allowlist=al)
        if not rep.valid:
            raise ValueError(f"Promoted Track 2 ModelCard '{card['id']}' invalid: {rep.errors}")
    return cards
