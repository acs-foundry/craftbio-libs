"""Comprehensive deterministic benchmark metrics for WP-02 (never AUC alone).

Computes:
- Calibration: Expected Calibration Error (ECE) & Brier score
- Coverage & Abstention: Split-conformal coverage %, abstention rate, singleton (informative) rate
- Applicability Domain breakdown: InDomain / Borderline / OutOfDomain / Undeclared
- Classification at operating threshold: Precision, Recall, F1, Specificity, Balanced Accuracy,
  ROC AUC, PR AUC (Average Precision)
- Regression: MAE, RMSE, Spearman rho, Pearson r, conformal interval coverage %
- Ranking / Enrichment: Top-k Precision, Enrichment Factor EF@k
- Deterministic fixed-seed bootstrap 95% confidence intervals
"""

from __future__ import annotations

import math
import random
from typing import Any


def expected_calibration_error(
    y_true: list[int], y_prob: list[float], *, n_bins: int = 10
) -> float:
    """Compute uniform-width Expected Calibration Error (ECE) in [0, 1]."""
    if not y_true:
        return 0.0
    n = len(y_true)
    ece = 0.0
    for b in range(n_bins):
        lo = b / n_bins
        hi = (b + 1) / n_bins
        idxs = [
            i
            for i, p in enumerate(y_prob)
            if (lo <= p < hi) or (b == n_bins - 1 and lo <= p <= hi)
        ]
        if not idxs:
            continue
        acc = sum(y_true[i] for i in idxs) / len(idxs)
        conf = sum(y_prob[i] for i in idxs) / len(idxs)
        ece += (len(idxs) / n) * abs(acc - conf)
    return round(ece, 6)


def brier_score(y_true: list[int], y_prob: list[float]) -> float:
    if not y_true:
        return 0.0
    return round(sum((p - y) ** 2 for y, p in zip(y_true, y_prob)) / len(y_true), 6)


def roc_auc(y_true: list[int], y_score: list[float]) -> float | None:
    """Exact rank-based ROC AUC handling ties cleanly; returns None if only 1 class is present."""
    pos = [s for y, s in zip(y_true, y_score) if y == 1]
    neg = [s for y, s in zip(y_true, y_score) if y == 0]
    if not pos or not neg:
        return None
    wins = 0.0
    for sp in pos:
        for sn in neg:
            if sp > sn:
                wins += 1.0
            elif sp == sn:
                wins += 0.5
    return round(wins / (len(pos) * len(neg)), 6)


def average_precision(y_true: list[int], y_score: list[float]) -> float | None:
    n_pos = sum(1 for y in y_true if y == 1)
    if n_pos == 0:
        return None
    order = sorted(range(len(y_true)), key=lambda i: (-y_score[i], i))
    tp = 0
    ap_sum = 0.0
    for rank, idx in enumerate(order, start=1):
        if y_true[idx] == 1:
            tp += 1
            ap_sum += tp / rank
    return round(ap_sum / n_pos, 6)


def threshold_classification_metrics(
    y_true: list[int], y_score: list[float], *, threshold: float = 0.5
) -> dict[str, float | int]:
    tp = fp = tn = fn = 0
    for y, s in zip(y_true, y_score):
        pred = 1 if s >= threshold else 0
        if pred == 1 and y == 1:
            tp += 1
        elif pred == 1 and y == 0:
            fp += 1
        elif pred == 0 and y == 0:
            tn += 1
        else:
            fn += 1
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    spec = tn / (tn + fp) if (tn + fp) > 0 else 0.0
    f1 = (2 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0
    bal_acc = 0.5 * (rec + spec)
    return {
        "operating_threshold": threshold,
        "tp": tp,
        "fp": fp,
        "tn": tn,
        "fn": fn,
        "precision": round(prec, 6),
        "recall": round(rec, 6),
        "specificity": round(spec, 6),
        "f1": round(f1, 6),
        "balanced_accuracy": round(bal_acc, 6),
    }


def top_k_enrichment(
    y_true: list[int], y_score: list[float], *, k: int = 5
) -> dict[str, float | int | None]:
    if not y_true:
        return {"k": k, "top_k_precision": None, "enrichment_factor_top_k": None}
    k_eff = min(max(1, k), len(y_true))
    order = sorted(range(len(y_true)), key=lambda i: (-y_score[i], i))
    top_hits = sum(y_true[i] for i in order[:k_eff])
    top_prec = top_hits / k_eff
    base_rate = sum(y_true) / len(y_true)
    ef = (top_prec / base_rate) if base_rate > 0 else None
    return {
        "k": k_eff,
        "top_k_hits": top_hits,
        "top_k_precision": round(top_prec, 6),
        "enrichment_factor_top_k": round(ef, 6) if ef is not None else None,
    }


def split_conformal_binary(
    cal_y: list[int],
    cal_p: list[float],
    test_y: list[int],
    test_p: list[float],
    *,
    alpha: float = 0.1,
) -> dict[str, float | int]:
    """Finite-sample Split-Conformal diagnostic for binary probability scores.

    Nonconformity score s(x, y) = 1 - p(y | x). Prediction set C(x) includes label y in {0, 1}
    iff 1 - p(y | x) <= q_hat. A set of size 2 ({0, 1}) represents abstention; size 1 is a
    confident singleton call; size 0 is an empty/out-of-domain abstention.
    """
    if not cal_y or not test_y:
        return {
            "alpha": alpha,
            "q_hat": 1.0,
            "conformal_coverage_pct": 0.0,
            "conformal_abstention_rate": 1.0,
            "conformal_singleton_rate": 0.0,
        }
    scores = sorted(
        (1.0 - p if y == 1 else p) for y, p in zip(cal_y, cal_p)
    )
    n_cal = len(scores)
    rank = min(n_cal, max(1, math.ceil((n_cal + 1) * (1.0 - alpha))))
    q_hat = scores[rank - 1]

    covered = 0
    abstained = 0
    singletons = 0
    for y, p in zip(test_y, test_p):
        pset: set[int] = set()
        if (1.0 - p) <= q_hat:
            pset.add(1)
        if p <= q_hat:
            pset.add(0)
        if y in pset:
            covered += 1
        if len(pset) == 1:
            singletons += 1
        else:
            abstained += 1

    n_test = len(test_y)
    return {
        "alpha": alpha,
        "q_hat": round(q_hat, 6),
        "conformal_coverage_pct": round(100.0 * covered / n_test, 2),
        "conformal_abstention_rate": round(abstained / n_test, 6),
        "conformal_singleton_rate": round(singletons / n_test, 6),
    }


def _average_ranks(values: list[float]) -> list[float]:
    n = len(values)
    indexed = sorted(enumerate(values), key=lambda pair: pair[1])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and indexed[j + 1][1] == indexed[i][1]:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for m in range(i, j + 1):
            ranks[indexed[m][0]] = avg
        i = j + 1
    return ranks


def pearson_r(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 2:
        return None
    mx = sum(xs) / len(xs)
    my = sum(ys) / len(ys)
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    dx = math.sqrt(sum((x - mx) ** 2 for x in xs))
    dy = math.sqrt(sum((y - my) ** 2 for y in ys))
    if dx == 0.0 or dy == 0.0:
        return None
    return round(num / (dx * dy), 6)


def spearman_rho(xs: list[float], ys: list[float]) -> float | None:
    if len(xs) < 2:
        return None
    return pearson_r(_average_ranks(xs), _average_ranks(ys))


def regression_metrics(
    y_true: list[float],
    y_pred: list[float],
    *,
    ci_low: list[float | None] | None = None,
    ci_high: list[float | None] | None = None,
) -> dict[str, float | int | None]:
    if not y_true:
        return {
            "n": 0,
            "mae": None,
            "rmse": None,
            "spearman_rho": None,
            "pearson_r": None,
            "interval_coverage_pct": None,
        }
    n = len(y_true)
    abs_errs = [abs(p - y) for y, p in zip(y_true, y_pred)]
    sq_errs = [(p - y) ** 2 for y, p in zip(y_true, y_pred)]
    mae = sum(abs_errs) / n
    rmse = math.sqrt(sum(sq_errs) / n)
    cov_pct: float | None = None
    if ci_low is not None and ci_high is not None:
        valid_pairs = [
            (y, lo, hi)
            for y, lo, hi in zip(y_true, ci_low, ci_high)
            if lo is not None and hi is not None
        ]
        if valid_pairs:
            cov_pct = round(
                100.0 * sum(1 for y, lo, hi in valid_pairs if lo <= y <= hi) / len(valid_pairs),
                2,
            )
    return {
        "n": n,
        "mae": round(mae, 6),
        "rmse": round(rmse, 6),
        "spearman_rho": spearman_rho(y_true, y_pred),
        "pearson_r": pearson_r(y_true, y_pred),
        "interval_coverage_pct": cov_pct,
    }


def applicability_domain_summary(ad_statuses: list[str]) -> dict[str, Any]:
    total = len(ad_statuses)
    counts = {"InDomain": 0, "Borderline": 0, "OutOfDomain": 0, "Undeclared": 0}
    for st in ad_statuses:
        if st in counts:
            counts[st] += 1
        else:
            counts["Undeclared"] += 1
    pct = {k: round(100.0 * v / total, 2) if total else 0.0 for k, v in counts.items()}
    return {"counts": counts, "pct": pct}


def bootstrap_ci(
    values_a: list[Any],
    values_b: list[Any],
    metric_fn: Any,
    *,
    seed: int = 20261225,
    n_resamples: int = 400,
) -> tuple[float | None, float | None]:
    """Deterministic percentile bootstrap 95% confidence interval."""
    n = len(values_a)
    if n < 2 or n_resamples < 10:
        return (None, None)
    rng = random.Random(seed)
    samples: list[float] = []
    for _ in range(n_resamples):
        idxs = [rng.randrange(n) for _ in range(n)]
        a_sub = [values_a[i] for i in idxs]
        b_sub = [values_b[i] for i in idxs]
        val = metric_fn(a_sub, b_sub)
        if val is not None and math.isfinite(val):
            samples.append(float(val))
    if len(samples) < 10:
        return (None, None)
    samples.sort()
    lo_idx = max(0, int(0.025 * len(samples)))
    hi_idx = min(len(samples) - 1, int(0.975 * len(samples)))
    return (round(samples[lo_idx], 6), round(samples[hi_idx], 6))


def evaluate_binary_track(
    *,
    cal_y: list[int],
    cal_prob: list[float],
    test_y: list[int],
    test_prob: list[float],
    test_ad_statuses: list[str],
    test_native_abstained: list[bool],
    test_native_covered: list[bool | None] | None = None,
    operating_threshold: float = 0.5,
    top_k: int = 5,
    conformal_alpha: float = 0.1,
    seed: int = 20261225,
    bootstrap_resamples: int = 400,
) -> dict[str, Any]:
    """Compute full WP-02 classification, calibration, abstention, AD, enrichment, and CIs."""
    thresh = threshold_classification_metrics(test_y, test_prob, threshold=operating_threshold)
    auc_val = roc_auc(test_y, test_prob)
    pr_val = average_precision(test_y, test_prob)
    ece_val = expected_calibration_error(test_y, test_prob)
    brier_val = brier_score(test_y, test_prob)
    enrich = top_k_enrichment(test_y, test_prob, k=top_k)
    conformal = split_conformal_binary(cal_y, cal_prob, test_y, test_prob, alpha=conformal_alpha)
    ad_summary = applicability_domain_summary(test_ad_statuses)

    n_test = len(test_y)
    native_abs_rate = round(sum(1 for a in test_native_abstained if a) / n_test, 6) if n_test else 0.0
    native_cov_pct: float | None = None
    if test_native_covered is not None:
        answered = [c for c in test_native_covered if c is not None]
        if answered:
            native_cov_pct = round(100.0 * sum(1 for c in answered if c) / len(answered), 2)

    # Answered-only (selective) accuracy when native abstention occurs
    sel_idxs = [i for i, a in enumerate(test_native_abstained) if not a]
    selective_precision = None
    if sel_idxs:
        sel_m = threshold_classification_metrics(
            [test_y[i] for i in sel_idxs],
            [test_prob[i] for i in sel_idxs],
            threshold=operating_threshold,
        )
        selective_precision = sel_m["precision"]

    brier_ci = bootstrap_ci(test_y, test_prob, brier_score, seed=seed, n_resamples=bootstrap_resamples)
    f1_ci = bootstrap_ci(
        test_y,
        test_prob,
        lambda yt, yp: threshold_classification_metrics(yt, yp, threshold=operating_threshold)["f1"],
        seed=seed + 1,
        n_resamples=bootstrap_resamples,
    )
    auc_ci = bootstrap_ci(test_y, test_prob, roc_auc, seed=seed + 2, n_resamples=bootstrap_resamples)

    return {
        "n_calibration": len(cal_y),
        "n_test": n_test,
        "calibration": {
            "ece": ece_val,
            "brier_score": brier_val,
            "brier_ci95": list(brier_ci),
        },
        "coverage_and_abstention": {
            "native_abstention_rate": native_abs_rate,
            "native_conformal_coverage_pct": native_cov_pct,
            "selective_precision_non_abstained": selective_precision,
            "harness_split_conformal": conformal,
        },
        "applicability_domain": ad_summary,
        "operating_threshold_metrics": {
            **thresh,
            "f1_ci95": list(f1_ci),
        },
        "ranking_and_enrichment": {
            "roc_auc": auc_val,
            "roc_auc_ci95": list(auc_ci),
            "pr_auc": pr_val,
            **enrich,
        },
    }
