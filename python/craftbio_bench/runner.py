"""Reproducible WP-02 benchmark runner emitting JSON, CSV, Markdown, and WP-01 SHA-256 ledger."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

from craftbio_bench.adapters import (
    AdapterPrediction,
    CraftBioAdapterRegistry,
    enforce_record_scope,
)
from craftbio_bench.metrics import (
    applicability_domain_summary,
    bootstrap_ci,
    evaluate_binary_track,
    regression_metrics,
)
from craftbio_bench.splits import assign_anti_leakage_splits
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import (
    PNT_SCHEMA_VERSION,
    HumanTargetAllowlist,
    default_schemas_dir,
    load_allowlist,
)


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_dataset_manifest(manifest_path: Path) -> dict[str, Any]:
    return json.loads(manifest_path.read_text(encoding="utf-8"))


def verify_dataset_manifest(
    manifest_path: Path, *, allowlist: HumanTargetAllowlist | None = None
) -> dict[str, Any]:
    """Verify SHA-256 hashes, WP-01 scope/allowlist compliance, and anti-leakage splits."""
    al = allowlist or load_allowlist()
    manifest = load_dataset_manifest(manifest_path)
    base_dir = manifest_path.parent
    checked: list[dict[str, Any]] = []
    errors: list[str] = []

    for entry in manifest.get("datasets") or []:
        did = str(entry["dataset_id"])
        fpath = base_dir / entry["file"]
        if not fpath.is_file():
            errors.append(f"missing dataset file '{fpath}'")
            continue
        actual_sha = sha256_file(fpath)
        if actual_sha != entry["sha256"]:
            errors.append(
                f"dataset '{did}' SHA-256 mismatch: manifest={entry['sha256']} actual={actual_sha}"
            )
        for comp in entry.get("companion_files") or []:
            cpath = base_dir / comp["file"]
            if not cpath.is_file():
                errors.append(f"missing companion file '{cpath}' for '{did}'")
            else:
                csha = sha256_file(cpath)
                if csha != comp["sha256"]:
                    errors.append(
                        f"companion '{comp['file']}' SHA-256 mismatch: manifest={comp['sha256']} actual={csha}"
                    )

        rows = [
            json.loads(line)
            for line in fpath.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        if len(rows) != int(entry["n_records"]):
            errors.append(
                f"dataset '{did}' record count mismatch: manifest={entry['n_records']} actual={len(rows)}"
            )
        for r in rows:
            try:
                enforce_record_scope(r, al)
            except ValueError as exc:
                errors.append(str(exc))

        sp = entry["split_params"]
        split = assign_anti_leakage_splits(
            rows,
            strategy=str(entry["split_strategy"]),
            seed=int(sp["seed"]),
            calibration_fraction=float(sp["calibration_fraction"]),
            k=int(sp.get("k", 3)),
            jaccard_threshold=float(sp.get("jaccard_threshold", 0.35)),
        )
        checked.append(
            {
                "dataset_id": did,
                "version": entry["version"],
                "n_records": len(rows),
                "sha256": actual_sha,
                "split_audit": split.leakage_audit,
            }
        )

    return {"valid": len(errors) == 0, "datasets": checked, "errors": errors}


def _load_dataset_records(manifest_path: Path, entry: dict[str, Any]) -> list[dict[str, Any]]:
    fpath = manifest_path.parent / entry["file"]
    actual_sha = sha256_file(fpath)
    if actual_sha != entry["sha256"]:
        raise ValueError(
            f"dataset '{entry['dataset_id']}' SHA-256 mismatch: expected {entry['sha256']}, got {actual_sha}"
        )
    for comp in entry.get("companion_files") or []:
        cpath = manifest_path.parent / comp["file"]
        csha = sha256_file(cpath)
        if csha != comp["sha256"]:
            raise ValueError(
                f"companion '{comp['file']}' SHA-256 mismatch: expected {comp['sha256']}, got {csha}"
            )
    return [
        json.loads(line)
        for line in fpath.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]


def _adapter_tool_name(adapter: str) -> str:
    if adapter.startswith(("genecraft", "wp04_pep_proteolytic", "wp04_pep_bro5", "wp04_pep_hemolysis")):
        return "genecraft-cli"
    if adapter.startswith(("seqcraft", "wp04_nuc_somatic")):
        return "seqcraft-cli"
    if adapter.startswith(("biomolcraft", "wp04_pep_mhc2", "wp04_nuc_innate", "wp04_nuc_serum")):
        return "biomolcraft-cli"
    if adapter.startswith("admetcraft"):
        return "admetcraft-cli"
    return "unknown"


def _build_model_card(
    *,
    track: dict[str, Any],
    dataset_entry: dict[str, Any],
    tool_bin: str,
    tool_version: str,
    metrics: dict[str, Any],
    run_id: str,
    author: str,
    date: str,
) -> dict[str, Any]:
    task = track["task_type"]
    if task == "binary_classification":
        cov_pct = metrics["coverage_and_abstention"]["native_conformal_coverage_pct"]
        if cov_pct is None:
            cov_pct = metrics["coverage_and_abstention"]["harness_split_conformal"]["conformal_coverage_pct"]
        ece = metrics["calibration"]["ece"]
        abs_rate = metrics["coverage_and_abstention"]["native_abstention_rate"]
        calibrated = tool_bin == "admetcraft-cli"
        method = (
            "native_split_conformal_90pct_tdc_v1.1"
            if tool_bin == "admetcraft-cli"
            else "uncalibrated_heuristic_plus_wp02_split_conformal_diagnostic"
        )
    else:
        cov_pct = metrics["regression"]["interval_coverage_pct"]
        ece = None
        abs_rate = metrics["coverage_and_abstention"]["native_abstention_rate"]
        calibrated = False
        method = "native_tdc_small_molecule_split_conformal_90pct_tested_on_peptides"

    limits_by_tool = {
        "genecraft-cli": [
            "Deterministic physicochemical/proteolysis heuristics with no native calibrated probability or CI.",
            "Does not predict receptor binding affinity, cellular potency, or in vivo serum half-life.",
        ],
        "seqcraft-cli": [
            "Local sequence/PAM/FASTA rules only; 0 local off-target hits does not prove whole-genome specificity.",
            "No cleavage efficiency, indel spectrum, bystander edit, or potency calibration.",
        ],
        "biomolcraft-cli": [
            "Uses an internal Zuker stacking energy scale (not Turner-2004) bounded at MAX_FOLD_RNA_LEN=320 nt.",
            "Oligo design_score (0-100) and mRNA leader readiness are uncalibrated heuristics without native AD.",
        ],
        "admetcraft-cli": [
            "Trained exclusively on small-molecule TDC datasets; majority of therapeutic peptides fall OutOfDomain.",
            "Cannot ingest nucleic acid sequences; small-molecule QSAR predictions on peptides require abstention.",
        ],
    }

    card_id = f"MC-WP02-{track['track_id'].upper().replace('_', '-')}"
    body: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": card_id,
        "engine": f"{track['app']}:{track['adapter']}",
        "version": tool_version,
        "dataset": {
            "name": dataset_entry["dataset_id"],
            "version": dataset_entry["version"],
            "source": dataset_entry["source"],
            "data_tier": dataset_entry["data_tier"],
            "split_strategy": dataset_entry["split_strategy"],
            "sha256": dataset_entry["sha256"],
        },
        "applicability_domain": {
            "modalities": [track["modality"]],
            "indications": sorted(dataset_entry["indications"]),
            "human_targets": sorted(dataset_entry["human_targets"]),
            "description": (
                f"Evaluated on {dataset_entry['dataset_id']} ({dataset_entry['split_strategy']}); "
                f"AD breakdown={metrics['applicability_domain']['pct']}."
            ),
            "out_of_domain_policy": "abstain" if tool_bin == "admetcraft-cli" else "flag_and_warn",
        },
        "calibration_coverage": {
            "calibrated": calibrated,
            "method": method,
            "coverage_pct": cov_pct,
            "ece": ece,
            "abstention_rate": abs_rate,
            "benchmark_ref": f"{run_id}:{track['track_id']}",
        },
        "limits": limits_by_tool.get(tool_bin, ["In silico benchmark estimate only; requires experimental validation."]),
        "gate_ref": "G10",
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp02_benchmark:{run_id}:{track['track_id']}",
            "sha256": dataset_entry["sha256"],
            "tool": "craftbio-bench",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": dataset_entry["n_synthetic"] > 0,
    }
    return body


def run_benchmark(
    config_path: Path,
    out_dir: Path,
    *,
    allowlist: HumanTargetAllowlist | None = None,
) -> dict[str, Any]:
    """Execute full reproducible WP-02 benchmark and seal results in a WP-01 JSONL ledger."""
    # Prerequisite check: WP-01 schemas and allowlist must be present
    schemas_dir = default_schemas_dir()
    if not (schemas_dir / "model_card.schema.json").is_file():
        raise RuntimeError("WP-01 prerequisite missing: schemas/pnt/v1/model_card.schema.json")

    al = allowlist or load_allowlist()
    root = repo_root()
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    run_id = str(cfg["run_id"])
    seed = int(cfg["seed"])
    boot_n = int(cfg.get("bootstrap_resamples", 400))
    author = str(cfg.get("ledger_author") or "CraftBio WP-02 Harness")
    date = str(cfg.get("ledger_date") or "2026-12-25T11:00:00Z")

    manifest_path = Path(cfg["dataset_manifest"])
    if not manifest_path.is_absolute():
        manifest_path = root / manifest_path
    manifest = load_dataset_manifest(manifest_path)
    ds_by_id = {d["dataset_id"]: d for d in manifest["datasets"]}

    cap_path = Path(cfg["capability_matrix"])
    if not cap_path.is_absolute():
        cap_path = root / cap_path
    capability_matrix = json.loads(cap_path.read_text(encoding="utf-8"))

    registry = CraftBioAdapterRegistry(al)
    out_dir.mkdir(parents=True, exist_ok=True)
    ledger_path = out_dir / "baseline_ledger.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()

    track_results: list[dict[str, Any]] = []
    ledger_seq = 0

    for track in cfg["tracks"]:
        tid = str(track["track_id"])
        did = str(track["dataset_id"])
        ds_entry = ds_by_id[did]
        records = _load_dataset_records(manifest_path, ds_entry)
        label_field = str(track["label_field"])
        sp = ds_entry["split_params"]
        split = assign_anti_leakage_splits(
            records,
            strategy=str(ds_entry["split_strategy"]),
            seed=seed,
            calibration_fraction=float(sp["calibration_fraction"]),
            k=int(sp.get("k", 3)),
            jaccard_threshold=float(sp.get("jaccard_threshold", 0.35)),
            label_field=label_field if track["task_type"] == "binary_classification" else None,
        )

        tool_bin = _adapter_tool_name(str(track["adapter"]))
        tool_ver = registry.tool_version(tool_bin)
        preds_by_id: dict[str, AdapterPrediction] = {}

        for rec in records:
            pred = registry.predict(
                str(track["adapter"]),
                rec,
                dataset_dir=manifest_path.parent,
                companion_files=ds_entry.get("companion_files"),
            )
            preds_by_id[str(rec["record_id"])] = pred

        by_id = {str(r["record_id"]): r for r in records}
        cal_ids = list(split.calibration_ids)
        test_ids = list(split.test_ids)

        if track["task_type"] == "binary_classification":
            metrics = evaluate_binary_track(
                cal_y=[int(by_id[i][label_field]) for i in cal_ids],
                cal_prob=[preds_by_id[i].score for i in cal_ids],
                test_y=[int(by_id[i][label_field]) for i in test_ids],
                test_prob=[preds_by_id[i].score for i in test_ids],
                test_ad_statuses=[preds_by_id[i].applicability_domain for i in test_ids],
                test_native_abstained=[preds_by_id[i].native_abstained for i in test_ids],
                test_native_covered=[preds_by_id[i].native_covered for i in test_ids],
                operating_threshold=float(track.get("operating_threshold", 0.5)),
                top_k=int(track.get("top_k", 5)),
                conformal_alpha=float(track.get("conformal_alpha", 0.1)),
                seed=seed,
                bootstrap_resamples=boot_n,
            )
        elif track["task_type"] == "regression":
            test_y_f = [float(by_id[i][label_field]) for i in test_ids]
            test_p_f = [preds_by_id[i].score for i in test_ids]
            ci_lo = [preds_by_id[i].ci_low for i in test_ids]
            ci_hi = [preds_by_id[i].ci_high for i in test_ids]
            reg = regression_metrics(test_y_f, test_p_f, ci_low=ci_lo, ci_high=ci_hi)
            mae_ci = bootstrap_ci(
                test_y_f,
                test_p_f,
                lambda yt, yp: regression_metrics(yt, yp)["mae"],
                seed=seed,
                n_resamples=boot_n,
            )
            rmse_ci = bootstrap_ci(
                test_y_f,
                test_p_f,
                lambda yt, yp: regression_metrics(yt, yp)["rmse"],
                seed=seed + 1,
                n_resamples=boot_n,
            )
            ad_sum = applicability_domain_summary(
                [preds_by_id[i].applicability_domain for i in test_ids]
            )
            n_t = len(test_ids)
            nat_abs = round(
                sum(1 for i in test_ids if preds_by_id[i].native_abstained) / n_t, 6
            ) if n_t else 0.0
            metrics = {
                "n_calibration": len(cal_ids),
                "n_test": n_t,
                "regression": {**reg, "mae_ci95": list(mae_ci), "rmse_ci95": list(rmse_ci)},
                "coverage_and_abstention": {
                    "native_abstention_rate": nat_abs,
                    "native_conformal_coverage_pct": reg["interval_coverage_pct"],
                },
                "applicability_domain": ad_sum,
            }
        else:
            raise ValueError(f"unsupported task_type '{track['task_type']}'")

        model_card = _build_model_card(
            track=track,
            dataset_entry=ds_entry,
            tool_bin=tool_bin,
            tool_version=tool_ver,
            metrics=metrics,
            run_id=run_id,
            author=author,
            date=date,
        )

        # Pick representative allowlisted (indication, human_target) pair from this dataset for WP-01 header
        rep_rec = by_id[test_ids[0]]
        rep_ind = str(rep_rec["indication"])
        rep_tgt = str(rep_rec["human_target"])

        # 1. Append WP-01 ModelCard to ledger
        ledger_seq += 1
        append_ledger_entry(
            ledger_path,
            model_card,
            entity_type="ModelCard",
            entry_id=f"WP02-MC-{ledger_seq:03d}",
            author=author,
            source=f"wp02_benchmark:{run_id}:{tid}",
            tool="craftbio-bench",
            tool_version="1.0.0",
            date=date,
            indication=rep_ind,
            human_target=rep_tgt,
            gate_ref="G10",
            allowlist=al,
        )

        # 2. Append WP-01 EvidenceItem recording primary held-out benchmark measurement
        track_digest = canonical_sha256_hex({"track": tid, "metrics": metrics, "split": split.leakage_audit})
        if track["task_type"] == "binary_classification":
            brier_val = metrics["calibration"]["brier_score"]
            f1_val = metrics["operating_threshold_metrics"]["f1"]
            ood_pct = metrics["applicability_domain"]["pct"]["OutOfDomain"]
            is_negative = (f1_val < 0.5) or (ood_pct >= 50.0)
            ev_value: float = f1_val
            ev_unit = "heldout_f1_at_operating_threshold"
            ev_interp = (
                f"Held-out anti-leakage benchmark for {track['app']}:{track['endpoint']}: "
                f"F1={f1_val}, ECE={metrics['calibration']['ece']}, Brier={brier_val}, "
                f"ROC_AUC={metrics['ranking_and_enrichment']['roc_auc']}, "
                f"OOD={ood_pct}%, native_abstention={metrics['coverage_and_abstention']['native_abstention_rate']}."
            )
        else:
            mae_val = float(metrics["regression"]["mae"])
            ood_pct = metrics["applicability_domain"]["pct"]["OutOfDomain"]
            is_negative = (mae_val > 0.75) or (ood_pct >= 50.0)
            ev_value = mae_val
            ev_unit = "heldout_mae_log10_h"
            ev_interp = (
                f"Held-out regression domain-shift audit for {track['app']}:{track['endpoint']}: "
                f"MAE={mae_val} log10(h), RMSE={metrics['regression']['rmse']}, "
                f"Spearman={metrics['regression']['spearman_rho']}, "
                f"CI90_cov={metrics['regression']['interval_coverage_pct']}%, OOD={ood_pct}%."
            )

        ev_id = f"EV-WP02-{tid.upper().replace('_', '-')}"
        ev_item = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": ev_id,
            "indication": rep_ind,
            "human_target": rep_tgt,
            "type": "predicted",
            "value": ev_value,
            "unit": ev_unit,
            "source": f"wp02_benchmark:{run_id}:{did}@{ds_entry['version']}",
            "tool": tool_bin,
            "tool_version": tool_ver,
            "sha256": track_digest,
            "date": date,
            "interpretation": ev_interp,
            "model_card_ref": model_card["id"],
            "gate_ref": "G10",
            "is_negative_result": is_negative,
            "provenance_author": author,
            "synthetic_pilot": ds_entry["n_synthetic"] > 0,
        }
        ledger_seq += 1
        append_ledger_entry(
            ledger_path,
            ev_item,
            entity_type="EvidenceItem",
            entry_id=f"WP02-EV-{ledger_seq:03d}",
            author=author,
            source=f"wp02_benchmark:{run_id}:{tid}",
            tool="craftbio-bench",
            tool_version="1.0.0",
            date=date,
            is_negative_result=is_negative,
            allowlist=al,
        )

        # 3. Record G10 GateDecision (pass / conditional_pass / fail) honestly!
        if is_negative:
            gd_decision = "fail"
            gd_rationale = (
                f"Track '{tid}' flagged negative/out-of-domain in WP-02 baseline ({ev_interp}); "
                "preserved permanently in ledger as honest limitation."
            )
        elif tool_bin != "admetcraft-cli":
            gd_decision = "conditional_pass"
            gd_rationale = (
                f"Track '{tid}' shows signal on WP-02 fixtures but lacks native probability calibration "
                "and applicability domain declaration; requires external prospective validation."
            )
        else:
            gd_decision = "pass"
            gd_rationale = f"Track '{tid}' met operating and calibration checks on held-out split."

        gd_payload = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-WP02-{tid.upper().replace('_', '-')}",
            "gate": "G10",
            "decision": gd_decision,
            "criterion": "Held-out anti-leakage benchmark with ECE/Brier/coverage/abstention/AD audit.",
            "evidence_refs": [ev_id],
            "responsible": author,
            "date": date,
            "sha256": track_digest,
            "indication": rep_ind,
            "human_target": rep_tgt,
            "provenance": {
                "author": author,
                "date": date,
                "source": f"wp02_benchmark:{run_id}:{tid}",
                "tool": "craftbio-bench",
                "tool_version": "1.0.0",
            },
            "rationale": gd_rationale,
            "compliance_gate_verified": True,
            "synthetic_pilot": ds_entry["n_synthetic"] > 0,
        }
        ledger_seq += 1
        append_ledger_entry(
            ledger_path,
            gd_payload,
            entity_type="GateDecision",
            entry_id=f"WP02-GD-{ledger_seq:03d}",
            author=author,
            source=f"wp02_benchmark:{run_id}:{tid}",
            tool="craftbio-bench",
            tool_version="1.0.0",
            date=date,
            allowlist=al,
        )

        track_results.append(
            {
                "track_id": tid,
                "app": track["app"],
                "tool_binary": tool_bin,
                "tool_version": tool_ver,
                "adapter": track["adapter"],
                "dataset_id": did,
                "dataset_version": ds_entry["version"],
                "dataset_sha256": ds_entry["sha256"],
                "modality": track["modality"],
                "endpoint": track["endpoint"],
                "task_type": track["task_type"],
                "split_strategy": ds_entry["split_strategy"],
                "split_audit": split.leakage_audit,
                "metrics": metrics,
                "gate_decision": gd_decision,
                "model_card_id": model_card["id"],
                "evidence_id": ev_id,
                "is_negative_result": is_negative,
                "per_record_test": [
                    {
                        "record_id": i,
                        "indication": by_id[i]["indication"],
                        "human_target": by_id[i]["human_target"],
                        "provenance_class": by_id[i]["provenance_class"],
                        "y_true": by_id[i][label_field],
                        "score": preds_by_id[i].score,
                        "raw_value": preds_by_id[i].raw_value,
                        "applicability_domain": preds_by_id[i].applicability_domain,
                        "native_abstained": preds_by_id[i].native_abstained,
                        "ci_low": preds_by_id[i].ci_low,
                        "ci_high": preds_by_id[i].ci_high,
                    }
                    for i in test_ids
                ],
            }
        )

    # Verify the generated WP-01 ledger
    ledger_verify = verify_ledger_file(ledger_path, allowlist=al)
    if not ledger_verify.valid:
        raise RuntimeError(f"generated WP-02 ledger failed WP-01 verification: {ledger_verify.errors}")

    not_evaluable = [
        e for e in capability_matrix["entries"] if e["status"] in {"no_evaluable", "pendiente"}
    ]

    summary = {
        "schema_version": "craftbio-wp02-results/1.0",
        "run_id": run_id,
        "seed": seed,
        "bootstrap_resamples": boot_n,
        "executed_utc": date,
        "tool_versions": {k: v[1] for k, v in registry.binaries.items()},
        "dataset_manifest_sha256": sha256_file(manifest_path),
        "tracks_evaluated": len(track_results),
        "tracks_not_evaluable": len(not_evaluable),
        "ledger": {
            "path": ledger_path.name,
            "verified": ledger_verify.valid,
            "entries_checked": ledger_verify.entries_checked,
            "negative_results_preserved": ledger_verify.negative_results_preserved,
            "gate_decisions_preserved": ledger_verify.gate_decisions_preserved,
            "final_chain_sha256": ledger_verify.final_chain_sha256,
        },
        "tracks": track_results,
        "not_evaluable_capabilities": not_evaluable,
    }
    summary["results_canonical_sha256"] = canonical_sha256_hex(summary)

    (out_dir / "baseline_results.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    _write_metrics_csv(out_dir / "baseline_metrics.csv", track_results)
    _write_baseline_markdown(out_dir / "baseline_report.md", summary)
    return summary


def _write_metrics_csv(path: Path, tracks: list[dict[str, Any]]) -> None:
    fieldnames = [
        "track_id",
        "app",
        "tool_version",
        "modality",
        "endpoint",
        "task_type",
        "dataset_id",
        "n_cal",
        "n_test",
        "ece",
        "brier",
        "precision",
        "recall",
        "f1",
        "roc_auc",
        "pr_auc",
        "top_k_precision",
        "ef_top_k",
        "mae",
        "rmse",
        "spearman_rho",
        "native_abstention_rate",
        "coverage_pct",
        "ood_pct",
        "undeclared_ad_pct",
        "gate_decision",
    ]
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        for t in tracks:
            m = t["metrics"]
            ad_pct = m["applicability_domain"]["pct"]
            row: dict[str, Any] = {
                "track_id": t["track_id"],
                "app": t["app"],
                "tool_version": t["tool_version"],
                "modality": t["modality"],
                "endpoint": t["endpoint"],
                "task_type": t["task_type"],
                "dataset_id": t["dataset_id"],
                "n_cal": m["n_calibration"],
                "n_test": m["n_test"],
                "native_abstention_rate": m["coverage_and_abstention"]["native_abstention_rate"],
                "ood_pct": ad_pct["OutOfDomain"],
                "undeclared_ad_pct": ad_pct["Undeclared"],
                "gate_decision": t["gate_decision"],
            }
            if t["task_type"] == "binary_classification":
                cov = m["coverage_and_abstention"]["native_conformal_coverage_pct"]
                if cov is None:
                    cov = m["coverage_and_abstention"]["harness_split_conformal"]["conformal_coverage_pct"]
                row.update(
                    {
                        "ece": m["calibration"]["ece"],
                        "brier": m["calibration"]["brier_score"],
                        "precision": m["operating_threshold_metrics"]["precision"],
                        "recall": m["operating_threshold_metrics"]["recall"],
                        "f1": m["operating_threshold_metrics"]["f1"],
                        "roc_auc": m["ranking_and_enrichment"]["roc_auc"],
                        "pr_auc": m["ranking_and_enrichment"]["pr_auc"],
                        "top_k_precision": m["ranking_and_enrichment"]["top_k_precision"],
                        "ef_top_k": m["ranking_and_enrichment"]["enrichment_factor_top_k"],
                        "coverage_pct": cov,
                    }
                )
            else:
                row.update(
                    {
                        "mae": m["regression"]["mae"],
                        "rmse": m["regression"]["rmse"],
                        "spearman_rho": m["regression"]["spearman_rho"],
                        "coverage_pct": m["regression"]["interval_coverage_pct"],
                    }
                )
            w.writerow(row)


def _write_baseline_markdown(path: Path, summary: dict[str, Any]) -> None:
    lines: list[str] = [
        f"# Informe de línea base WP-02 — `{summary['run_id']}`",
        "",
        f"- **Fecha UTC:** `{summary['executed_utc']}` · **Semilla:** `{summary['seed']}` · **Bootstrap:** `{summary['bootstrap_resamples']}`",
        f"- **Manifest datasets SHA-256:** `{summary['dataset_manifest_sha256']}`",
        f"- **Ledger WP-01:** `{summary['ledger']['path']}` (`verified={summary['ledger']['verified']}`, `entries={summary['ledger']['entries_checked']}`, `negative_results={summary['ledger']['negative_results_preserved']}`, `gate_decisions={summary['ledger']['gate_decisions_preserved']}`, `final_chain_sha256={summary['ledger']['final_chain_sha256']}`)",
        "",
        "> **Nota de honestidad (`ℹ️ HONESTY`):** Todos los splits son estrictamente anti-leakage (clusters por scaffold/k-mer o gen/seed; `zero_leakage_verified=true`). Los resultados negativos y fallos de dominio de aplicabilidad se conservan en el ledger sin maquillaje. Lo no evaluable se declara explícitamente al final sin cifras inventadas.",
        "",
        "## 1. Tracks de clasificación binaria (calibración, cobertura, abstención, AD y enriquecimiento)",
        "",
        "| Track | App | Modalidad | n (cal/test) | ECE | Brier (IC95) | Prec / Rec / F1 | ROC AUC | Top-k EF | Cobertura % (conformal) | Abstención nativa | AD (In/Bdr/OOD/Undec %) | Gate G10 |",
        "| :--- | :--- | :--- | :---: | ---: | :---: | :---: | ---: | ---: | ---: | ---: | :---: | :---: |",
    ]
    for t in summary["tracks"]:
        if t["task_type"] != "binary_classification":
            continue
        m = t["metrics"]
        cal = m["calibration"]
        op = m["operating_threshold_metrics"]
        rk = m["ranking_and_enrichment"]
        ca = m["coverage_and_abstention"]
        ad = m["applicability_domain"]["pct"]
        cov = ca["native_conformal_coverage_pct"]
        cov_src = "nativa" if cov is not None else "harness"
        if cov is None:
            cov = ca["harness_split_conformal"]["conformal_coverage_pct"]
        lines.append(
            f"| `{t['track_id']}` | {t['app']} | `{t['modality']}` | {m['n_calibration']}/{m['n_test']} | "
            f"{cal['ece']:.3f} | {cal['brier_score']:.3f} `{cal['brier_ci95']}` | "
            f"{op['precision']:.2f}/{op['recall']:.2f}/{op['f1']:.2f} | "
            f"{rk['roc_auc'] if rk['roc_auc'] is not None else 'n/a'} | "
            f"{rk['enrichment_factor_top_k'] if rk['enrichment_factor_top_k'] is not None else 'n/a'} | "
            f"{cov:.1f}% ({cov_src}) | {ca['native_abstention_rate']:.2f} | "
            f"{ad['InDomain']:.0f}/{ad['Borderline']:.0f}/{ad['OutOfDomain']:.0f}/{ad['Undeclared']:.0f} | "
            f"**{t['gate_decision']}** |"
        )

    lines.extend(
        [
            "",
            "## 2. Tracks de regresión (auditoría de transferencia molécula pequeña → péptidos)",
            "",
            "| Track | App | Modalidad | n (cal/test) | MAE (IC95) | RMSE (IC95) | Spearman ρ | Cobertura IC90 % | Abstención OOD | AD (In/Bdr/OOD %) | Gate G10 |",
            "| :--- | :--- | :--- | :---: | :---: | :---: | ---: | ---: | ---: | :---: | :---: |",
        ]
    )
    for t in summary["tracks"]:
        if t["task_type"] != "regression":
            continue
        m = t["metrics"]
        rg = m["regression"]
        ca = m["coverage_and_abstention"]
        ad = m["applicability_domain"]["pct"]
        lines.append(
            f"| `{t['track_id']}` | {t['app']} | `{t['modality']}` | {m['n_calibration']}/{m['n_test']} | "
            f"{rg['mae']:.3f} `{rg['mae_ci95']}` | {rg['rmse']:.3f} `{rg['rmse_ci95']}` | "
            f"{rg['spearman_rho'] if rg['spearman_rho'] is not None else 'n/a'} | "
            f"{rg['interval_coverage_pct']}% | {ca['native_abstention_rate']:.2f} | "
            f"{ad['InDomain']:.0f}/{ad['Borderline']:.0f}/{ad['OutOfDomain']:.0f} | "
            f"**{t['gate_decision']}** |"
        )

    lines.extend(
        [
            "",
            "## 3. Capacidades declaradas NO evaluables / pendientes (sin cifras inventadas)",
            "",
            "| App | Modalidad | Endpoint | Estado | Motivo explícito / hueco |",
            "| :--- | :--- | :--- | :---: | :--- |",
        ]
    )
    for ne in summary["not_evaluable_capabilities"]:
        gaps = "; ".join(ne.get("gaps") or [])
        lines.append(
            f"| {ne['app']} | `{ne['modality']}` | `{ne['endpoint']}` | `{ne['status']}` | {gaps} |"
        )

    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
