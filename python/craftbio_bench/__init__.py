"""WP-02 reproducible modality benchmark harness and blind prospective validation package."""

from craftbio_bench.metrics import (
    applicability_domain_summary,
    average_precision,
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
from craftbio_bench.prospective import (
    evaluate_blind_outcomes,
    lock_prospective_package,
    verify_prospective_package,
)
from craftbio_bench.runner import run_benchmark, verify_dataset_manifest
from craftbio_bench.splits import assign_anti_leakage_splits, verify_zero_leakage

__all__ = [
    "applicability_domain_summary",
    "assign_anti_leakage_splits",
    "average_precision",
    "brier_score",
    "evaluate_binary_track",
    "evaluate_blind_outcomes",
    "expected_calibration_error",
    "lock_prospective_package",
    "regression_metrics",
    "roc_auc",
    "run_benchmark",
    "spearman_rho",
    "split_conformal_binary",
    "threshold_classification_metrics",
    "top_k_enrichment",
    "verify_dataset_manifest",
    "verify_prospective_package",
    "verify_zero_leakage",
]
