"""WP-10 Continuous Benchmark Wrapper & Governed Local Anonymized G7 Ingestion / Recalibration Loop.

// SCOPE-GUARD:
// - Reuses `craftbio_bench.runner.verify_dataset_manifest`, `craftbio_bench.splits.assign_anti_leakage_splits`,
//   and `craftbio_bench.metrics.regression_metrics` (NO duplicated metrics or split logic).
// - Reuses `craftbio_pkpd.omics_bridge` (`assert_privacy_safe_path`, `assert_no_pii_table`,
//   `ingest_local_pk_nca_table`, `ingest_local_dose_response_table`) to hard-block restricted private
//   folders and PII columns/patterns.
// - Strictly conditional recalibration: refuses to invent calibration when `n < min_clusters`
//   (`recalibration_status="insufficient_data"`), and preserves negative `AssayResult` records.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

from craftbio_bench.metrics import regression_metrics
from craftbio_bench.runner import verify_dataset_manifest
from craftbio_bench.splits import assign_anti_leakage_splits
from craftbio_discover.scope import enforce_scope
from craftbio_pkpd.omics_bridge import (
    assert_no_pii_table,
    assert_privacy_safe_path,
    ingest_local_dose_response_table,
    ingest_local_pk_nca_table,
)
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_pnt.validator import validate_entity

MIN_CLUSTERS_FOR_RECALIBRATION = 6


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def run_continuous_benchmark_check(
    *,
    history_path: Path,
    repo_root: Path | None = None,
    allowlist_path: Any = None,
    date: str = "2026-12-25T17:00:00Z",
) -> dict[str, Any]:
    """Verify WP-02/WP-04/WP-07 manifests & baseline metrics, detect regressions, and append to `benchmark_history.jsonl`."""
    root = repo_root or _repo_root()
    al = load_allowlist(allowlist_path)

    wp02_manifest = root / "benchmarks" / "wp02" / "datasets" / "manifest.json"
    wp04_manifest = root / "developability" / "wp04" / "datasets" / "manifest.json"
    wp07_manifest = root / "pkpd" / "wp07" / "datasets" / "manifest.json"

    manifest_checks: dict[str, Any] = {}
    for name, mpath in (
        ("wp02_datasets", wp02_manifest),
        ("wp04_datasets", wp04_manifest),
    ):
        if mpath.is_file():
            rep = verify_dataset_manifest(mpath, allowlist=al)
            manifest_checks[name] = {
                "valid": rep["valid"],
                "datasets_checked": len(rep.get("datasets") or []),
                "errors": rep.get("errors") or [],
                "manifest_sha256": hashlib.sha256(mpath.read_bytes()).hexdigest(),
            }
        else:
            manifest_checks[name] = {"valid": False, "datasets_checked": 0, "errors": ["manifest_missing"], "manifest_sha256": None}

    # Verify WP-07 PK dataset manifest (craftbio-wp07-pk-dataset-manifest/1.0)
    if wp07_manifest.is_file():
        m7 = json.loads(wp07_manifest.read_text(encoding="utf-8"))
        errs7: list[str] = []
        for entry in m7.get("datasets") or []:
            fpath = wp07_manifest.parent / entry["file"]
            if not fpath.is_file():
                errs7.append(f"missing '{entry['file']}'")
            elif hashlib.sha256(fpath.read_bytes()).hexdigest() != entry["sha256"]:
                errs7.append(f"sha256 mismatch on '{entry['file']}'")
        manifest_checks["wp07_datasets"] = {
            "valid": len(errs7) == 0,
            "datasets_checked": len(m7.get("datasets") or []),
            "errors": errs7,
            "manifest_sha256": hashlib.sha256(wp07_manifest.read_bytes()).hexdigest(),
        }
    else:
        manifest_checks["wp07_datasets"] = {"valid": False, "datasets_checked": 0, "errors": ["manifest_missing"], "manifest_sha256": None}

    # Harvest real held-out baseline metrics snapshot
    snapshots: dict[str, dict[str, Any]] = {}
    wp02_res = root / "benchmarks" / "wp02" / "baseline" / "baseline_results.json"
    if wp02_res.is_file():
        d2 = json.loads(wp02_res.read_text(encoding="utf-8"))
        for tr in d2.get("tracks") or []:
            m = tr.get("metrics") or {}
            snapshots[f"wp02:{tr['track_id']}"] = {
                "gate_decision": tr.get("gate_decision"),
                "ece": (m.get("calibration") or {}).get("ece"),
                "brier": (m.get("calibration") or {}).get("brier_score"),
                "mae": (m.get("regression") or {}).get("mae"),
                "coverage_pct": ((m.get("coverage_and_abstention") or {}).get("harness_split_conformal") or {}).get("conformal_coverage_pct"),
                "dataset_sha256": tr.get("dataset_sha256"),
            }
    wp07_res = root / "pkpd" / "wp07" / "calibration" / "baseline_pk_calibration.json"
    if wp07_res.is_file():
        d7 = json.loads(wp07_res.read_text(encoding="utf-8"))
        for tr in d7.get("tracks_evaluated") or []:
            hm = tr.get("held_out_test_metrics") or {}
            snapshots[f"wp07:{tr['track_id']}"] = {
                "gate_decision": "conditional_pass",
                "ece": None,
                "brier": None,
                "mae": hm.get("mae"),
                "coverage_pct": hm.get("interval_coverage_pct"),
                "dataset_sha256": (tr.get("split_audit") or {}).get("split_sha256"),
            }

    # Compare against prior record in history_path (if present) for regression detection
    regressions: list[dict[str, Any]] = []
    prev_entry: dict[str, Any] | None = None
    if history_path.is_file():
        lines = [ln for ln in history_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if lines:
            prev_entry = json.loads(lines[-1])
    if prev_entry:
        prev_snaps = prev_entry.get("track_snapshots") or {}
        for tid, cur in sorted(snapshots.items()):
            old = prev_snaps.get(tid)
            if not old:
                continue
            if cur.get("ece") is not None and old.get("ece") is not None and float(cur["ece"]) - float(old["ece"]) > 0.05:
                regressions.append({"track_id": tid, "metric": "ece", "prev": old["ece"], "curr": cur["ece"]})
            if cur.get("mae") is not None and old.get("mae") is not None and float(old["mae"]) > 0.0:
                if (float(cur["mae"]) - float(old["mae"])) / float(old["mae"]) > 0.20:
                    regressions.append({"track_id": tid, "metric": "mae", "prev": old["mae"], "curr": cur["mae"]})

    all_manifests_ok = all(v["valid"] for v in manifest_checks.values())
    record: dict[str, Any] = {
        "schema_version": "craftbio-wp10-benchmark-history/1.0",
        "evaluated_at": date,
        "all_manifests_valid": all_manifests_ok,
        "manifest_checks": manifest_checks,
        "n_tracks_tracked": len(snapshots),
        "n_regressions": len(regressions),
        "regressions": regressions,
        "track_snapshots": snapshots,
    }
    record["entry_sha256"] = canonical_sha256_hex(record)

    history_path.parent.mkdir(parents=True, exist_ok=True)
    with history_path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(record, sort_keys=True, ensure_ascii=False) + "\n")

    return record


def ingest_g7_measurements_and_reevaluate(
    *,
    records_path: Path,
    table_kind: str = "assay_results_jsonl",
    ledger_path: Path | None = None,
    seed: int = 20261225,
    allowlist_path: Any = None,
    date: str = "2026-12-25T17:00:00Z",
) -> dict[str, Any]:
    """Governed local anonymized G7 measurement ingestion, conditional recalibration & gate re-evaluation trigger.

    Supported `table_kind`:
    - `assay_results_jsonl`: WP-01 `AssayResult` records (with optional `predicted_value` / `cluster_id` metadata in sidecar)
    - `pk_nca_csv`: anonymized `omics-analyst` `la_pk_nca` table (`subject_id, group, time, conc`)
    - `dose_response_csv`: anonymized `omics-analyst` `la_dose_response` table (`compound, dose, response`)
    """
    # // SCOPE-GUARD: Strict privacy barrier blocking restricted local-only folders
    assert_privacy_safe_path(records_path)
    if not records_path.is_file():
        raise FileNotFoundError(f"G7 measurement file not found: {records_path}")

    al = load_allowlist(allowlist_path)
    file_sha = hashlib.sha256(records_path.read_bytes()).hexdigest()

    if table_kind == "pk_nca_csv":
        nca = ingest_local_pk_nca_table(records_path)
        return {
            "schema_version": "craftbio-wp10-g7-ingestion/1.0",
            "table_kind": table_kind,
            "source_file": records_path.name,
            "source_file_sha256": file_sha,
            "privacy_verified_no_pii": True,
            "evidence_type": "measured",
            "ingested_summary": nca,
            "recalibration_status": "insufficient_data",
            "recalibration_reason": f"Cohort summary has {nca['n_subjects']} subjects; >= {MIN_CLUSTERS_FOR_RECALIBRATION} distinct chemical/sequence clusters with paired predictions required for anti-leakage recalibration.",
            "affected_gates_marked_stale": ["G6", "G7", "G8", "G9", "G10"],
            "before_after_metrics": None,
        }
    if table_kind == "dose_response_csv":
        dr = ingest_local_dose_response_table(records_path)
        return {
            "schema_version": "craftbio-wp10-g7-ingestion/1.0",
            "table_kind": table_kind,
            "source_file": records_path.name,
            "source_file_sha256": file_sha,
            "privacy_verified_no_pii": True,
            "evidence_type": "measured",
            "ingested_summary": dr,
            "recalibration_status": "insufficient_data",
            "recalibration_reason": f"Dose-response summary covers {len(dr['curves'])} compound(s); >= {MIN_CLUSTERS_FOR_RECALIBRATION} distinct clusters required for anti-leakage recalibration.",
            "affected_gates_marked_stale": ["G4", "G6", "G7", "G8", "G9", "G10"],
            "before_after_metrics": None,
        }

    # Default: `assay_results_jsonl` (each line is a WP-01 AssayResult or envelope {assay_result, predicted_value, cluster_id})
    raw_lines = [ln for ln in records_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    ingested_valid: list[dict[str, Any]] = []
    negative_count = 0
    paired_points: list[dict[str, Any]] = []

    for idx, line in enumerate(raw_lines, start=1):
        obj = json.loads(line)
        # PII check on flattened string values
        flat_headers = list(obj.keys())
        assert_no_pii_table(flat_headers, [{k: str(v) for k, v in obj.items() if not isinstance(v, (dict, list))}])

        ar = obj["assay_result"] if "assay_result" in obj else obj
        enforce_scope(str(ar.get("human_target") or ""), str(ar.get("indication") or ""), allowlist_path=allowlist_path)
        vrep = validate_entity(ar, "AssayResult", allowlist=al)
        if not vrep.valid:
            raise ValueError(f"Line {idx} failed WP-01 AssayResult schema validation: {[e.message for e in vrep.errors]}")

        ingested_valid.append(ar)
        if ar.get("is_negative_result") is True:
            negative_count += 1

        if ledger_path is not None:
            append_ledger_entry(
                ledger_path,
                entry_id=f"WP10-G7-AR-{ar['id']}",
                entity_type="AssayResult",
                payload=ar,
                author="CraftBio WP-10 G7 Governed Ingestion",
                date=date,
                source=f"g7_local_anonymized:{records_path.name}",
                allowlist=al,
            )

        # Collect paired measured vs predicted values when provided in benchmark envelope
        if "predicted_value" in obj and obj["predicted_value"] is not None:
            paired_points.append(
                {
                    "record_id": ar["id"],
                    "human_target": ar["human_target"],
                    "indication": ar["indication"],
                    "aa_sequence": str(obj.get("sequence_proxy") or f"SYNTHSEQ{idx:03d}"),
                    "scaffold_group": str(obj.get("cluster_id") or f"CLUST-{idx:03d}"),
                    "measured": float(ar["value"]),
                    "predicted": float(obj["predicted_value"]),
                    "is_negative": bool(ar.get("is_negative_result")),
                }
            )

    # Conditional anti-leakage recalibration
    distinct_clusters = len({p["scaffold_group"] for p in paired_points})
    recal_status = "insufficient_data"
    recal_reason = (
        f"Ingested {len(ingested_valid)} WP-01 AssayResult(s) ({negative_count} negatives preserved), "
        f"with {distinct_clusters} distinct paired clusters (< {MIN_CLUSTERS_FOR_RECALIBRATION} minimum required for anti-leakage recalibration)."
    )
    before_after: dict[str, Any] | None = None

    if distinct_clusters >= MIN_CLUSTERS_FOR_RECALIBRATION:
        split = assign_anti_leakage_splits(
            paired_points,
            strategy="scaffold_and_kmer_jaccard_cluster",
            calibration_fraction=0.4,
            seed=seed,
        )
        cal_ids = set(split.calibration_ids)
        test_ids = set(split.test_ids)
        cal_pts = [p for p in paired_points if p["record_id"] in cal_ids]
        test_pts = [p for p in paired_points if p["record_id"] in test_ids]

        if len(cal_pts) >= 2 and len(test_pts) >= 2:
            # Before recalibration (raw predictions on held-out test split)
            y_true = [p["measured"] for p in test_pts]
            y_raw = [p["predicted"] for p in test_pts]
            raw_m = regression_metrics(y_true, y_raw)

            # Simple transparent affine bias correction fitted ONLY on calibration split (zero test leakage!)
            cal_bias = sum(p["measured"] - p["predicted"] for p in cal_pts) / len(cal_pts)
            cal_abs_res = sorted(abs((p["measured"] - (p["predicted"] + cal_bias))) for p in cal_pts)
            q_idx = min(len(cal_abs_res) - 1, int(math.ceil(0.9 * len(cal_abs_res))) - 1)
            q_hat = cal_abs_res[max(0, q_idx)]

            y_cal = [p["predicted"] + cal_bias for p in test_pts]
            cal_m = regression_metrics(y_true, y_cal)
            cov_90 = 100.0 * sum(1 for yt, yp in zip(y_true, y_cal) if abs(yt - yp) <= q_hat) / len(y_true)

            recal_status = "recalibrated_anti_leakage"
            recal_reason = (
                f"Fitted zero-leakage bias offset ({cal_bias:+.4f}) and conformal q_hat ({q_hat:.4f}) on "
                f"{len(cal_pts)} calibration clusters; evaluated on {len(test_pts)} held-out test clusters."
            )
            before_after = {
                "split_sha256": split.leakage_audit["split_sha256"],
                "zero_leakage_verified": split.leakage_audit["zero_leakage_verified"],
                "n_calibration": len(cal_pts),
                "n_test": len(test_pts),
                "before_raw_test_mae": raw_m["mae"],
                "before_raw_test_rmse": raw_m["rmse"],
                "after_recalibrated_test_mae": cal_m["mae"],
                "after_recalibrated_test_rmse": cal_m["rmse"],
                "after_conformal_90_coverage_pct": round(cov_90, 2),
                "conformal_q_hat": round(q_hat, 4),
                "fitted_bias_offset": round(cal_bias, 4),
            }

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp10-g7-ingestion/1.0",
        "table_kind": table_kind,
        "source_file": records_path.name,
        "source_file_sha256": file_sha,
        "privacy_verified_no_pii": True,
        "evidence_type": "measured",
        "n_assay_results_ingested": len(ingested_valid),
        "n_negative_results_preserved": negative_count,
        "recalibration_status": recal_status,
        "recalibration_reason": recal_reason,
        "before_after_metrics": before_after,
        "affected_gates_marked_stale": ["G4", "G6", "G7", "G8", "G9", "G10"],
        "reevaluation_note": (
            "Downstream gates G4/G6/G8/G9/G10 marked stale for automatic re-evaluation; "
            "even after recalibration on synthetic/small fixtures, unconditional pass requires full G7 cohort + human QA sign-off."
        ),
    }
    out["ingestion_sha256"] = canonical_sha256_hex(out)
    return out
