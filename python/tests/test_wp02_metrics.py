"""WP-02 tests: calibration, coverage, abstention, AD, regression, enrichment, and bootstrap CIs."""

from __future__ import annotations

import pytest

from craftbio_bench.metrics import (
    applicability_domain_summary,
    average_precision,
    bootstrap_ci,
    brier_score,
    evaluate_binary_track,
    expected_calibration_error,
    regression_metrics,
    roc_auc,
    spearman_rho,
    split_conformal_binary,
    threshold_classification_metrics,
    top_k_enrichment,
)


def test_calibration_and_ranking_metrics_perfect_vs_miscalibrated() -> None:
    y_true = [1, 1, 1, 0, 0, 0]
    y_perfect = [0.99, 0.98, 0.97, 0.02, 0.01, 0.01]
    assert expected_calibration_error(y_true, y_perfect) < 0.03
    assert brier_score(y_true, y_perfect) < 0.001
    assert roc_auc(y_true, y_perfect) == 1.0
    assert average_precision(y_true, y_perfect) == 1.0

    # Overconfident wrong probabilities -> high ECE (|1.0-0.1|=0.9) and high Brier (0.9^2=0.81)
    y_wrong = [0.1, 0.1, 0.1, 0.9, 0.9, 0.9]
    assert expected_calibration_error(y_true, y_wrong) == pytest.approx(0.9, abs=1e-6)
    assert brier_score(y_true, y_wrong) == pytest.approx(0.81, abs=1e-6)
    assert roc_auc(y_true, y_wrong) == 0.0


def test_threshold_metrics_and_top_k_enrichment() -> None:
    y_true = [1, 1, 0, 0, 0, 0]
    y_score = [0.9, 0.8, 0.7, 0.3, 0.2, 0.1]
    tm = threshold_classification_metrics(y_true, y_score, threshold=0.5)
    assert tm["tp"] == 2
    assert tm["fp"] == 1
    assert tm["tn"] == 3
    assert tm["fn"] == 0
    assert tm["precision"] == pytest.approx(2 / 3, abs=1e-5)
    assert tm["recall"] == 1.0

    enr = top_k_enrichment(y_true, y_score, k=2)
    assert enr["top_k_hits"] == 2
    assert enr["top_k_precision"] == 1.0
    # Base rate = 2/6 = 1/3 -> EF@2 = 1.0 / (1/3) = 3.0
    assert enr["enrichment_factor_top_k"] == pytest.approx(3.0, abs=1e-5)


def test_split_conformal_and_full_binary_track_with_ood_abstention() -> None:
    cal_y = [1, 1, 0, 0, 1, 0]
    cal_p = [0.9, 0.85, 0.15, 0.1, 0.8, 0.2]
    test_y = [1, 1, 0, 0, 1, 0]
    test_p = [0.88, 0.52, 0.12, 0.48, 0.91, 0.09]

    conf = split_conformal_binary(cal_y, cal_p, test_y, test_p, alpha=0.1)
    assert 0.0 <= conf["conformal_coverage_pct"] <= 100.0
    assert 0.0 <= conf["conformal_abstention_rate"] <= 1.0
    assert conf["conformal_abstention_rate"] + conf["conformal_singleton_rate"] == pytest.approx(
        1.0, abs=1e-5
    )

    rep_a = evaluate_binary_track(
        cal_y=cal_y,
        cal_prob=cal_p,
        test_y=test_y,
        test_prob=test_p,
        test_ad_statuses=["OutOfDomain", "OutOfDomain", "Borderline", "Borderline", "InDomain", "Undeclared"],
        test_native_abstained=[True, True, True, False, False, False],
        test_native_covered=[True, True, True, True, True, False],
        operating_threshold=0.5,
        top_k=3,
        seed=20261225,
        bootstrap_resamples=200,
    )
    rep_b = evaluate_binary_track(
        cal_y=cal_y,
        cal_prob=cal_p,
        test_y=test_y,
        test_prob=test_p,
        test_ad_statuses=["OutOfDomain", "OutOfDomain", "Borderline", "Borderline", "InDomain", "Undeclared"],
        test_native_abstained=[True, True, True, False, False, False],
        test_native_covered=[True, True, True, True, True, False],
        operating_threshold=0.5,
        top_k=3,
        seed=20261225,
        bootstrap_resamples=200,
    )
    # Exact reproducibility for bootstrap CIs
    assert rep_a == rep_b
    assert rep_a["coverage_and_abstention"]["native_abstention_rate"] == 0.5
    assert rep_a["coverage_and_abstention"]["native_conformal_coverage_pct"] == pytest.approx(83.33, abs=0.02)
    assert rep_a["applicability_domain"]["counts"] == {
        "InDomain": 1,
        "Borderline": 2,
        "OutOfDomain": 2,
        "Undeclared": 1,
    }


def test_regression_metrics_and_interval_coverage() -> None:
    y_true = [-1.0, 0.0, 1.0, 2.0]
    y_pred = [-0.5, 0.5, 1.5, 2.5]
    # Monotonic perfect ranking (Spearman = 1.0), constant +0.5 bias (MAE=RMSE=0.5)
    reg = regression_metrics(
        y_true,
        y_pred,
        ci_low=[-1.2, -0.2, 1.2, 2.2],
        ci_high=[0.2, 1.2, 1.8, 2.8],
    )
    assert reg["mae"] == pytest.approx(0.5, abs=1e-6)
    assert reg["rmse"] == pytest.approx(0.5, abs=1e-6)
    assert reg["spearman_rho"] == pytest.approx(1.0, abs=1e-6)
    assert reg["pearson_r"] == pytest.approx(1.0, abs=1e-6)
    # y_true=[-1.0, 0.0] covered; [1.0, 2.0] below ci_low=[1.2, 2.2] -> 50% coverage
    assert reg["interval_coverage_pct"] == 50.0

    # Bootstrap CI determinism
    ci1 = bootstrap_ci(y_true, y_pred, lambda yt, yp: regression_metrics(yt, yp)["mae"], seed=42, n_resamples=100)
    ci2 = bootstrap_ci(y_true, y_pred, lambda yt, yp: regression_metrics(yt, yp)["mae"], seed=42, n_resamples=100)
    assert ci1 == ci2
    assert ci1 == (0.5, 0.5)


def test_ad_summary_unknown_status_falls_back_to_undeclared() -> None:
    ad = applicability_domain_summary(["InDomain", "UnknownLabel"])
    assert ad["counts"]["InDomain"] == 1
    assert ad["counts"]["Undeclared"] == 1
    assert ad["pct"]["InDomain"] == 50.0
    assert spearman_rho([1.0, 2.0, 3.0], [3.0, 2.0, 1.0]) == pytest.approx(-1.0, abs=1e-6)
