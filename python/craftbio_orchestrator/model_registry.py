"""WP-10 Centralized ModelRegistry & Deterministic Drift Monitor.

// SCOPE-GUARD: Aggregates ALL real `ModelCard` records across WP-02..WP-09 SHA-256 ledgers and
// enriches them with verified held-out metrics from `craftbio-bench` baselines (WP-02, WP-04, WP-07).
// Strictly NEVER fabricates metrics: missing metrics remain explicit `null` with `missing_reason`.
// Drift alerts block unconditional `pass` promotion in downstream campaign gates.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex

# Tolerances for deterministic metric-degradation drift alerts
DRIFT_TOLERANCES: dict[str, float] = {
    "max_ece_increase": 0.05,
    "max_brier_increase": 0.05,
    "max_mae_relative_increase": 0.20,
    "max_coverage_drop_pp": 10.0,
    "max_abstention_increase": 0.15,
}

# Known applicability-domain ceilings (from WP-02..WP-05 verified findings)
AD_LIMITS: dict[str, int] = {
    "biomolcraft_2d_max_nt": 320,
    "peptide_developability_max_aa": 45,
}


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _load_json_if_exists(path: Path) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    return json.loads(path.read_text(encoding="utf-8"))


def _classify_model_status(
    *,
    model_id: str,
    calibrated: bool,
    benchmark_ref: str,
    track_decision: str | None = None,
    ece: float | None = None,
) -> str:
    """Map model card + real WP-02/WP-04 benchmark verdict to canonical WP-10 status."""
    mid = model_id.lower()
    bref = benchmark_ref.lower()
    if track_decision == "fail" or "excluded" in bref or "admetcraft-peptide" in mid or "seqcraft-peptide-solubility" in mid:
        return "excluded"
    if "not_evaluated" in bref or "mhc1" in mid:
        return "not_evaluated"
    if track_decision == "pass" and (ece is None or ece <= 0.08):
        return "calibrated_wp02"
    if track_decision in ("pass", "conditional_pass"):
        return "conditional_wp02"
    if calibrated and track_decision is None:
        return "conditional_wp02"
    if "uncalibrated_pending_wp02" in bref or not calibrated:
        return "uncalibrated_pending_wp02"
    return "conditional_wp02"


def _extract_track_metrics(track: dict[str, Any]) -> dict[str, Any]:
    """Extract real held-out metrics from a WP-02/WP-04 `baseline_results.json` track (null if absent)."""
    m = track.get("metrics") or {}
    cal = m.get("calibration") or {}
    cov = m.get("coverage_and_abstention") or {}
    conf = cov.get("harness_split_conformal") or {}
    disc = m.get("discrimination") or {}
    reg = m.get("regression") or {}
    ad = m.get("applicability_domain") or {}

    return {
        "ece": cal.get("ece"),
        "brier": cal.get("brier_score"),
        "coverage_pct": (
            conf.get("conformal_coverage_pct")
            if conf.get("conformal_coverage_pct") is not None
            else cov.get("native_conformal_coverage_pct")
        ),
        "abstention_rate": cov.get("native_abstention_rate"),
        "mae": reg.get("mae"),
        "rmse": reg.get("rmse"),
        "auc": disc.get("roc_auc"),
        "f1": disc.get("f1_at_threshold"),
        "spearman_rho": reg.get("spearman_rho"),
        "ad_pct": ad.get("pct"),
        "n_test": m.get("n_test"),
        "gate_decision": track.get("gate_decision"),
        "split_sha256": (track.get("split_audit") or {}).get("split_sha256"),
        "dataset_sha256": track.get("dataset_sha256"),
    }


def build_central_model_registry(
    *,
    repo_root: Path | None = None,
    date: str = "2026-12-25T17:00:00Z",
    include_post_wp10: bool = False,
) -> dict[str, Any]:
    """Scan WP-02..WP-09 (and optionally WP-12+ when `include_post_wp10=True`) ledgers to assemble ModelRegistry."""
    root = repo_root or _repo_root()

    # Load real held-out benchmark tracks from WP-02, WP-04, and WP-07
    wp02_base = _load_json_if_exists(root / "benchmarks" / "wp02" / "baseline" / "baseline_results.json") or {}
    wp04_base = _load_json_if_exists(root / "developability" / "wp04" / "calibration" / "baseline_results.json") or {}
    wp07_cal = _load_json_if_exists(root / "pkpd" / "wp07" / "calibration" / "baseline_pk_calibration.json") or {}

    track_by_norm: dict[str, dict[str, Any]] = {}
    for src in (wp02_base, wp04_base):
        for tr in src.get("tracks") or []:
            tid = str(tr.get("track_id") or "")
            key = tid.lower().replace("_", "-")
            track_by_norm[key] = tr

    wp07_tracks = {str(t.get("track_id")): t for t in (wp07_cal.get("tracks_evaluated") or [])}

    _WP02_TO_WP09_PREFIXES = (
        "benchmarks/",
        "discovery/",
        "developability/",
        "design/",
        "delivery/",
        "pkpd/",
        "cmc/",
        "regulatory/",
    )
    models_by_id: dict[str, dict[str, Any]] = {}
    ledger_files = sorted(root.rglob("*ledger*.jsonl"))
    for lf in ledger_files:
        rel = str(lf.relative_to(root))
        if rel.startswith("schemas/") or rel.startswith("orchestration/"):
            continue
        if not include_post_wp10 and not rel.startswith(_WP02_TO_WP09_PREFIXES):
            continue
        # Infer originating WP from directory
        wp_tag = "WP-02" if rel.startswith("benchmarks/") else (
            "WP-03" if rel.startswith("discovery/") else (
                "WP-04" if rel.startswith("developability/") else (
                    "WP-05" if rel.startswith("design/") else (
                        "WP-06" if rel.startswith("delivery/") else (
                            "WP-07" if rel.startswith("pkpd/") else (
                                "WP-08" if rel.startswith("cmc/") else (
                                    "WP-09" if rel.startswith("regulatory/") else (
                                        "WP-12" if rel.startswith("structure/") else (
                                            "WP-13" if rel.startswith("modalities/") else "WP-OTHER"
                                        )
                                    )
                                )
                            )
                        )
                    )
                )
            )
        )
        for line in lf.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            obj = json.loads(line)
            if obj.get("entity_type") != "ModelCard":
                continue
            mc = obj["payload"]
            mid = str(mc["id"])
            if mid in models_by_id:
                continue

            cal_cov = mc.get("calibration_coverage") or {}
            ds = mc.get("dataset") or {}
            ad = mc.get("applicability_domain") or {}
            bref = str(cal_cov.get("benchmark_ref") or "")

            # Match against real benchmark tracks (WP-02 / WP-04)
            matched_track = None
            mid_norm = mid.lower().replace("_", "-")
            for tkey, tr in track_by_norm.items():
                if tkey in mid_norm or mid_norm.endswith(tkey):
                    matched_track = tr
                    break

            if matched_track is not None:
                metrics = _extract_track_metrics(matched_track)
                endpoint = str(matched_track.get("endpoint") or mc.get("engine"))
                ds_sha = metrics.pop("dataset_sha256") or ds.get("sha256")
                tr_dec = metrics.pop("gate_decision")
                split_sha = metrics.pop("split_sha256")
                status = _classify_model_status(
                    model_id=mid,
                    calibrated=bool(cal_cov.get("calibrated")),
                    benchmark_ref=bref,
                    track_decision=tr_dec,
                    ece=metrics.get("ece"),
                )
                missing_reason = None
            elif mid == "MC-WP07-PBPK-HALFLIFE-CALIBRATION" and "wp07_pbpk_peptide_halflife_vs_wp02" in wp07_tracks:
                t7 = wp07_tracks["wp07_pbpk_peptide_halflife_vs_wp02"]
                hm = t7.get("held_out_test_metrics") or {}
                metrics = {
                    "ece": None,
                    "brier": None,
                    "coverage_pct": hm.get("interval_coverage_pct"),
                    "abstention_rate": hm.get("abstention_rate"),
                    "mae": hm.get("mae"),
                    "rmse": hm.get("rmse"),
                    "auc": None,
                    "f1": None,
                    "spearman_rho": hm.get("spearman_rho"),
                    "ad_pct": (hm.get("applicability_domain") or {}).get("pct"),
                    "n_test": hm.get("n"),
                }
                endpoint = "pbpk_plasma_halflife_log10_h"
                ds_sha = (wp07_cal.get("datasets") or {}).get("wp02_peptides_halflife_regression_v1", {}).get("sha256")
                split_sha = (t7.get("split_audit") or {}).get("split_sha256")
                status = "conditional_wp02"
                missing_reason = "Regression task (ECE/Brier/AUC/F1 N/A); cohort n=12-14 small so capped at conditional_wp02."
            else:
                metrics = {
                    "ece": cal_cov.get("ece"),
                    "brier": None,
                    "coverage_pct": cal_cov.get("coverage_pct"),
                    "abstention_rate": cal_cov.get("abstention_rate"),
                    "mae": None,
                    "rmse": None,
                    "auc": None,
                    "f1": None,
                    "spearman_rho": None,
                    "ad_pct": None,
                    "n_test": None,
                }
                endpoint = str(mc.get("engine") or mid)
                ds_sha = ds.get("sha256")
                split_sha = None
                status = _classify_model_status(
                    model_id=mid,
                    calibrated=bool(cal_cov.get("calibrated")),
                    benchmark_ref=bref,
                )
                missing_reason = (
                    "No labeled held-out benchmark dataset evaluated yet; null metrics preserved honestly without fabrication."
                    if not cal_cov.get("calibrated")
                    else "Calibrated via declared ModelCard metadata."
                )

            models_by_id[mid] = {
                "model_id": mid,
                "source_wp": wp_tag,
                "source_ledger": rel,
                "engine": mc.get("engine"),
                "endpoint": endpoint,
                "version": mc.get("version"),
                "modalities": list(ad.get("modalities") or []),
                "indications": list(ad.get("indications") or []),
                "dataset": {
                    "name": ds.get("name"),
                    "version": ds.get("version"),
                    "source": ds.get("source"),
                    "data_tier": ds.get("data_tier"),
                    "sha256": ds_sha,
                    "split_sha256": split_sha,
                },
                "calibration_method": cal_cov.get("method"),
                "benchmark_ref": bref,
                "metrics": metrics,
                "missing_metrics_reason": missing_reason,
                "applicability_domain": {
                    "description": ad.get("description"),
                    "out_of_domain_policy": ad.get("out_of_domain_policy"),
                },
                "limits": list(mc.get("limits") or []),
                "status": status,  # calibrated_wp02 | conditional_wp02 | uncalibrated_pending_wp02 | not_evaluated | excluded
                "model_card_sha256": obj.get("payload_sha256") or canonical_sha256_hex(mc),
            }

    # Explicitly register known missing / excluded suite models so zero blind spots exist
    explicit_gaps = [
        {
            "model_id": "MC-WP04-PEP-MHC1-NOT-EVALUATED",
            "source_wp": "WP-04",
            "source_ledger": "developability/wp04/README.md",
            "engine": "Peptide MHC-I Immunogenicity Endpoint (pep_mhc1_immunogenicity)",
            "endpoint": "pep_mhc1_immunogenicity",
            "version": "not_installed",
            "modalities": ["peptide_linear", "peptide_cyclic", "peptide_lipopeptide"],
            "indications": ["diabetes", "MASLD", "cancer"],
            "dataset": {"name": "None mounted", "version": "0.0.0", "source": "none", "data_tier": "public_only", "sha256": None, "split_sha256": None},
            "calibration_method": "none (endpoint declared not_evaluated)",
            "benchmark_ref": "not_evaluated",
            "metrics": {"ece": None, "brier": None, "coverage_pct": None, "abstention_rate": 1.0, "mae": None, "rmse": None, "auc": None, "f1": None, "spearman_rho": None, "ad_pct": None, "n_test": 0},
            "missing_metrics_reason": "No local calibrated MHC-I allele predictor installed; permanently blocks unconditional G4 pass.",
            "applicability_domain": {"description": "Out-of-scope / unimplemented; 100% abstention.", "out_of_domain_policy": "abstain"},
            "limits": ["No local MHC-I predictor; never simulated."],
            "status": "not_evaluated",
            "model_card_sha256": canonical_sha256_hex({"id": "MC-WP04-PEP-MHC1-NOT-EVALUATED"}),
        },
        {
            "model_id": "MC-WP03-PATHCRAFT-TARGET-MODALITY",
            "source_wp": "WP-03",
            "source_ledger": "benchmarks/wp02/CAPABILITY_MATRIX.md",
            "engine": "PathCraft Target-Modality Prioritization",
            "endpoint": "target_modality_prioritization",
            "version": "pathcraft-cli 1.4.0",
            "modalities": ["peptide_linear", "sirna_galnac", "aso_gapmer", "mrna_linear"],
            "indications": ["diabetes", "MASLD", "cancer"],
            "dataset": {"name": "PathCraft KG 32 public sources", "version": "1.4.0", "source": "PathCraft", "data_tier": "public_only", "sha256": None, "split_sha256": None},
            "calibration_method": "uncalibrated_pending_wp02 (no held-out target-modality benchmark)",
            "benchmark_ref": "uncalibrated_pending_wp02",
            "metrics": {"ece": None, "brier": None, "coverage_pct": None, "abstention_rate": None, "mae": None, "rmse": None, "auc": None, "f1": None, "spearman_rho": None, "ad_pct": None, "n_test": None},
            "missing_metrics_reason": "PathCraft target-modality recommender not yet benchmarked on held-out clinical outcomes.",
            "applicability_domain": {"description": "Human targets on WP-01 allowlist only.", "out_of_domain_policy": "abstain"},
            "limits": ["Marked uncalibrated_pending_wp02; cannot independently clear gates."],
            "status": "uncalibrated_pending_wp02",
            "model_card_sha256": canonical_sha256_hex({"id": "MC-WP03-PATHCRAFT-TARGET-MODALITY"}),
        },
    ]
    for g in explicit_gaps:
        models_by_id.setdefault(g["model_id"], g)

    models_list = [models_by_id[k] for k in sorted(models_by_id)]
    status_counts = {
        st: sum(1 for m in models_list if m["status"] == st)
        for st in ("calibrated_wp02", "conditional_wp02", "uncalibrated_pending_wp02", "not_evaluated", "excluded")
    }

    reg: dict[str, Any] = {
        "schema_version": "craftbio-wp10-model-registry/1.0",
        "registry_version": "1.0.0",
        "generated_at": date,
        "n_models": len(models_list),
        "status_counts": status_counts,
        "drift_tolerances": DRIFT_TOLERANCES,
        "ad_limits": AD_LIMITS,
        "models": models_list,
    }
    reg["registry_sha256"] = canonical_sha256_hex(reg)
    return reg


def evaluate_drift_alerts(
    *,
    registry: dict[str, Any],
    candidates: list[dict[str, Any]] | None = None,
    observed_benchmarks: dict[str, dict[str, Any]] | None = None,
    date: str = "2026-12-25T17:00:00Z",
) -> dict[str, Any]:
    """Evaluate dataset/version drift, metric degradation, AD boundary drift & novel-chemistry drift."""
    alerts: list[dict[str, Any]] = []
    idx = 0

    def _add(model_id: str, drift_type: str, severity: str, blocks: bool, reason: str) -> None:
        nonlocal idx
        idx += 1
        alerts.append(
            {
                "alert_id": f"DRIFT-{idx:03d}",
                "model_id": model_id,
                "drift_type": drift_type,
                "severity": severity,
                "blocks_unconditional_pass": blocks,
                "reason": reason,
            }
        )

    models_by_id = {m["model_id"]: m for m in registry.get("models") or []}

    # 1. Registry-inherent alerts: excluded & not_evaluated models + uncalibrated delivery/PKPD
    for m in registry.get("models") or []:
        if m["status"] == "excluded":
            _add(
                m["model_id"],
                "excluded_model_guard",
                "high",
                True,
                f"Model '{m['model_id']}' failed WP-02 benchmark and is hard-excluded from ranking/promotion.",
            )
        elif m["status"] == "not_evaluated":
            _add(
                m["model_id"],
                "missing_calibration_endpoint",
                "high",
                True,
                f"Endpoint '{m['endpoint']}' is not_evaluated (100% abstention); blocks unconditional G4/G10 pass.",
            )

    # 2. Metric degradation / dataset or tool version drift vs registered baseline
    for mid, obs in sorted((observed_benchmarks or {}).items()):
        base = models_by_id.get(mid)
        if not base:
            continue
        bm = base.get("metrics") or {}
        bds = (base.get("dataset") or {}).get("sha256")
        if obs.get("dataset_sha256") and bds and obs["dataset_sha256"] != bds:
            _add(
                mid,
                "dataset_hash_drift",
                "high",
                True,
                f"Dataset SHA-256 changed from {bds[:12]} to {str(obs['dataset_sha256'])[:12]}; re-calibration required.",
            )
        if obs.get("tool_version") and base.get("version") and obs["tool_version"] != base["version"]:
            _add(
                mid,
                "tool_version_drift",
                "medium",
                True,
                f"Tool version changed from '{base['version']}' to '{obs['tool_version']}'; re-benchmark required.",
            )
        if obs.get("ece") is not None and bm.get("ece") is not None:
            if float(obs["ece"]) - float(bm["ece"]) > DRIFT_TOLERANCES["max_ece_increase"]:
                _add(
                    mid,
                    "metric_degradation_ece",
                    "high",
                    True,
                    f"ECE degraded from {bm['ece']:.4f} to {float(obs['ece']):.4f} (> +{DRIFT_TOLERANCES['max_ece_increase']}).",
                )
        if obs.get("brier") is not None and bm.get("brier") is not None:
            if float(obs["brier"]) - float(bm["brier"]) > DRIFT_TOLERANCES["max_brier_increase"]:
                _add(
                    mid,
                    "metric_degradation_brier",
                    "high",
                    True,
                    f"Brier degraded from {bm['brier']:.4f} to {float(obs['brier']):.4f} (> +{DRIFT_TOLERANCES['max_brier_increase']}).",
                )
        if obs.get("mae") is not None and bm.get("mae") is not None and float(bm["mae"]) > 0.0:
            rel_inc = (float(obs["mae"]) - float(bm["mae"])) / float(bm["mae"])
            if rel_inc > DRIFT_TOLERANCES["max_mae_relative_increase"]:
                _add(
                    mid,
                    "metric_degradation_mae",
                    "high",
                    True,
                    f"MAE degraded by {rel_inc*100:.1f}% ({bm['mae']:.4f} -> {float(obs['mae']):.4f}; tolerance +{DRIFT_TOLERANCES['max_mae_relative_increase']*100:.0f}%).",
                )
        if obs.get("coverage_pct") is not None and bm.get("coverage_pct") is not None:
            if float(bm["coverage_pct"]) - float(obs["coverage_pct"]) > DRIFT_TOLERANCES["max_coverage_drop_pp"]:
                _add(
                    mid,
                    "metric_degradation_coverage",
                    "high",
                    True,
                    f"Conformal coverage dropped from {bm['coverage_pct']:.1f}% to {float(obs['coverage_pct']):.1f}% (> {DRIFT_TOLERANCES['max_coverage_drop_pp']} pp drop).",
                )

    # 3. Candidate Applicability Domain (AD) & Novel-Chemistry drift checks
    seen_ad_flags: set[tuple[str, str]] = set()
    for cand in candidates or []:
        cid = str(cand.get("id") or "UNKNOWN")
        mod = str(cand.get("modality") or "")
        seq = str(cand.get("sequence_or_structure") or "")
        chem_txt = json.dumps(cand.get("modifications_chemistry") or {}).lower()

        if mod in ("mrna_linear", "circrna", "sarna") and len(seq) > AD_LIMITS["biomolcraft_2d_max_nt"]:
            key = ("biomolcraft_ood", mod)
            if key not in seen_ad_flags:
                seen_ad_flags.add(key)
                _add(
                    "MC-WP05-MRNA_FGF21-FGF21",
                    "applicability_domain_length_ood",
                    "medium",
                    True,
                    f"Construct '{cid}' ({mod}, {len(seq)} nt) exceeds BiomolCraft 2D AD ceiling ({AD_LIMITS['biomolcraft_2d_max_nt']} nt); abstention active.",
                )
        if mod.startswith("peptide_"):
            # Count true monomer count for HELM (`PEPTIDE1{H.A.E...}`) vs plain AA strings
            if "{" in seq and "}" in seq:
                inner = seq.split("{", 1)[1].split("}", 1)[0]
                aa_len = len([tok for tok in inner.split(".") if tok.strip()])
            else:
                aa_len = len([ch for ch in seq if ch.isalpha()])
            if aa_len > AD_LIMITS["peptide_developability_max_aa"]:
                key = ("peptide_ood", cid)
                if key not in seen_ad_flags:
                    seen_ad_flags.add(key)
                    _add(
                        "MC-WP02-GENECRAFT-PEPTIDE-PROTEOLYSIS",
                        "applicability_domain_length_ood",
                        "medium",
                        True,
                        f"Peptide '{cid}' ({aa_len} aa) exceeds WP-04 peptide AD limit ({AD_LIMITS['peptide_developability_max_aa']} aa).",
                    )
        if any(tok in chem_txt for tok in ("m1psi", "m1ψ", "2'-ome", "2-ome", "lna")):
            key = ("novel_chem_turner", mod)
            if key not in seen_ad_flags:
                seen_ad_flags.add(key)
                _add(
                    "MC-WP05-MRNA_FGF21-FGF21",
                    "novel_chemistry_thermodynamic_gap",
                    "medium",
                    True,
                    f"Modality '{mod}' uses modified nucleosides/sugars (m1Psi/2'-OMe/LNA) lacking native Turner-2004 NN DeltaG parameters; blocks unconditional G5/G10 pass.",
                )

    report = {
        "schema_version": "craftbio-wp10-drift-report/1.0",
        "evaluated_at": date,
        "registry_sha256": registry["registry_sha256"],
        "n_alerts": len(alerts),
        "n_blocking_alerts": sum(1 for a in alerts if a["blocks_unconditional_pass"]),
        "any_blocking_drift": any(a["blocks_unconditional_pass"] for a in alerts),
        "alerts": alerts,
    }
    report["drift_report_sha256"] = canonical_sha256_hex(report)
    return report
