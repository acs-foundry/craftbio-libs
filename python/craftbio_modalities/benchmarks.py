"""WP-13 Dedicated Anti-Leakage Benchmarks per Expanded Modality (Reusing `craftbio-bench`).

// SCOPE-GUARD:
// - Reuses `craftbio_bench.splits.assign_anti_leakage_splits` (`zero_leakage_verified=True`) and
//   `craftbio_bench.metrics.evaluate_binary_track` (ECE, Brier+CI95, split-conformal coverage %,
//   abstention rate, AD breakdown, Precision/Recall/F1+CI95, ROC AUC+CI95, PR AUC, top-k enrichment).
// - STRICT SCIENTIFIC HONESTY:
//   * No public/local experimental labeled datasets are mounted for these 6 expanded modalities.
//   * All 6 v1.0 datasets are explicitly tagged `synthetic_labeled_v1: true` and
//     `real_experimental_data: false` solely for anti-leakage harness & pipeline verification.
//   * In the updated WP-13 capability matrix, every expanded modality's real experimental
//     benchmark status is strictly `not_evaluated` (`calibration_status="uncalibrated_pending_wp02"`,
//     real experimental metrics = `null` with explicit `missing_reason`).
//   * NEVER alters historical WP-02 or WP-04 capability matrices!
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from craftbio_bench.metrics import evaluate_binary_track
from craftbio_bench.splits import assign_anti_leakage_splits
from craftbio_modalities.design_sheets import MODALITY_FAMILIES, emit_wp13_contract_envelope
from craftbio_pnt.canonical import canonical_sha256_hex

# Curated benign WP-01 allowlisted human targets across diabetes, MASLD & cancer for synthetic pipeline fixtures
_WP13_BENCH_TARGETS: tuple[tuple[str, str], ...] = (
    ("FGF21", "MASLD"),
    ("PNPLA3", "MASLD"),
    ("HSD17B13", "MASLD"),
    ("PCSK9", "MASLD"),
    ("GLP1R", "diabetes"),
    ("GIPR", "diabetes"),
    ("INS", "diabetes"),
    ("VEGFA", "diabetes"),
    ("TXNIP", "diabetes"),
    ("PTPN1", "diabetes"),
    ("KRAS", "cancer"),
    ("TP53", "cancer"),
)


def _build_synthetic_modality_records(modality_family: str) -> list[dict[str, Any]]:
    """Generate 18 deterministic benign `synthetic_labeled_v1` records across 12 distinct human target clusters."""
    records: list[dict[str, Any]] = []
    # Distinct sequences across 12 allowlisted human targets so gene_and_seed_cluster / scaffold_and_kmer yields >= 10 clean clusters
    base_motifs_rna = [
        "GGAUCGACUAGCUAGCUAGC",
        "CCUAGCUAGGAUCGAUCGAU",
        "AUGCGAUCGGAUCCUAGCUA",
        "CGGAUCCUAGCUAGGAUCGA",
        "UAGCUAGGAUCGAUCCUAGC",
        "GAUCCUAGCUAGGAUCGAUC",
        "ACGUACGUCCGGAAUUCCGG",
        "UUGGCCAAUUGGCCAACCGG",
        "CGAAUUCCGGAAUUCCGGAA",
        "GAUCGAUCUAGCUAGCUAGC",
        "CCGGUUAACCGGUUAACCGG",
        "AUCGAUCGGGAUCCUAGCUA",
    ]
    base_motifs_pep = [
        "HAEGTFTSDVSSYLEGQAAK",
        "YAEGTFISDYSIAMDKIHQQ",
        "HSQGTFTSDYSKYLDSRRAQ",
        "FVNQHLCGSHLVEALYLVCG",
        "GIVEQCCTSICSLYQLENYC",
        "MHPIPDSSPLLQFGGQVRQR",
        "MEEPQSDPSVEPPLSQETFS",
        "MLLLGAVLLLLALPGHDQET",
        "PSQGRSPSYASDVSSYLEGQ",
        "DTHFRTFRSHSDYRRIFVNW",
        "ETFSDLWKLLPENNVLSPLP",
        "IWIAQELRRIGDEFNAYYAR",
    ]

    for idx in range(18):
        target, ind = _WP13_BENCH_TARGETS[idx % len(_WP13_BENCH_TARGETS)]
        cluster_idx = idx % len(_WP13_BENCH_TARGETS)
        is_pos = 1 if (idx % 2 == 0) else 0
        # Deterministic realistic heuristic proxy score (imperfect on purpose so ECE/Brier/F1 are non-trivial!)
        h_byte = hashlib.sha256(f"WP13-SYNTH-BENCH:{modality_family}:{idx}".encode()).digest()[0]
        noise = ((h_byte / 255.0) - 0.5) * 0.36
        raw_prob = max(0.05, min(0.95, (0.76 if is_pos else 0.28) + noise))

        if modality_family in ("conjugated_peptides",):
            seq_field = "aa_sequence"
            seq_val = base_motifs_pep[cluster_idx] + ("K" if is_pos else "P")
            ad_status = "Borderline" if (idx % 3 == 0) else "InDomain"
            abstained = False
        elif modality_family == "circrna_sarna_advanced":
            seq_field = "rna_sequence"
            seq_val = base_motifs_rna[cluster_idx] + ("GCCACC" if is_pos else "UGUGU")
            ad_status = "OutOfDomain" if (idx % 4 == 0) else "Borderline"
            abstained = ad_status == "OutOfDomain"
        else:
            seq_field = "rna_sequence"
            seq_val = base_motifs_rna[cluster_idx] + ("CUGGCC" if is_pos else "ACACAC")
            ad_status = "Borderline" if (idx % 3 == 0) else "InDomain"
            abstained = False

        records.append(
            {
                "record_id": f"SYNTH-{modality_family[:6].upper()}-{idx + 1:03d}",
                "human_target": target,
                "indication": ind,
                "scaffold_group": f"SCAF-{modality_family[:4].upper()}-{cluster_idx + 1:02d}",
                seq_field: seq_val,
                "label": is_pos,
                "proxy_score_0_1": round(raw_prob, 4),
                "ad_status": ad_status,
                "native_abstained": abstained,
                "synthetic_labeled_v1": True,
                "real_experimental_data": False,
            }
        )
    return records


def run_wp13_benchmarks(
    *,
    out_bench_dir: Path,
    seed: int = 20261225,
    allowlist_path: Any = None,
    date: str = "2026-12-25T21:00:00Z",
) -> dict[str, Any]:
    """Generate 6 versioned anti-leakage WP-13 datasets, manifests, configs, craftbio-bench metrics & capability matrix."""
    datasets_dir = out_bench_dir / "datasets"
    datasets_dir.mkdir(parents=True, exist_ok=True)

    manifest_datasets: list[dict[str, Any]] = []
    config_tracks: list[dict[str, Any]] = []
    track_results: list[dict[str, Any]] = []
    capability_rows: list[dict[str, Any]] = []

    for mod_family in MODALITY_FAMILIES:
        records = _build_synthetic_modality_records(mod_family)
        ds_file = datasets_dir / f"{mod_family}_synthetic_v1.jsonl"
        content = "\n".join(json.dumps(r, ensure_ascii=False) for r in records) + "\n"
        ds_file.write_text(content, encoding="utf-8")
        ds_sha = hashlib.sha256(ds_file.read_bytes()).hexdigest()

        strategy = (
            "scaffold_and_kmer_jaccard_cluster"
            if mod_family in ("conjugated_peptides", "combinatorial_libraries")
            else "gene_and_seed_cluster"
        )
        split = assign_anti_leakage_splits(
            records,
            strategy=strategy,
            seed=seed,
            calibration_fraction=0.35,
            label_field="label",
        )
        assert split.leakage_audit["zero_leakage_verified"] is True

        by_id = {r["record_id"]: r for r in records}
        cal_recs = [by_id[rid] for rid in split.calibration_ids]
        test_recs = [by_id[rid] for rid in split.test_ids]

        # Run authentic WP-02 `craftbio_bench.metrics.evaluate_binary_track` (ECE, Brier, conformal, AD, F1, CI95!)
        smoke_metrics = evaluate_binary_track(
            cal_y=[int(r["label"]) for r in cal_recs],
            cal_prob=[float(r["proxy_score_0_1"]) for r in cal_recs],
            test_y=[int(r["label"]) for r in test_recs],
            test_prob=[float(r["proxy_score_0_1"]) for r in test_recs],
            test_ad_statuses=[str(r["ad_status"]) for r in test_recs],
            test_native_abstained=[bool(r["native_abstained"]) for r in test_recs],
            operating_threshold=0.5,
            top_k=min(5, len(test_recs)),
            conformal_alpha=0.1,
            seed=seed,
            bootstrap_resamples=200,
        )

        manifest_datasets.append(
            {
                "dataset_id": f"wp13_{mod_family}_synthetic_v1",
                "modality_family_id": mod_family,
                "path": f"datasets/{ds_file.name}",
                "version": "1.0.0",
                "sha256": ds_sha,
                "n_records": len(records),
                "source": "CraftBio WP-13 deterministic synthetic benign pipeline benchmark (WP-01 allowlisted targets only)",
                "license": "MIT OR Apache-2.0",
                "synthetic_labeled_v1": True,
                "real_experimental_data": False,
                "anti_leakage_strategy": strategy,
                "zero_leakage_verified": split.leakage_audit["zero_leakage_verified"],
                "split_sha256": split.leakage_audit["split_sha256"],
            }
        )

        config_tracks.append(
            {
                "track_id": f"wp13_{mod_family}_track",
                "modality_family_id": mod_family,
                "dataset_id": f"wp13_{mod_family}_synthetic_v1",
                "split_strategy": strategy,
                "seed": seed,
                "operating_threshold": 0.5,
                "conformal_alpha": 0.1,
                "synthetic_pipeline_check_only": True,
            }
        )

        track_results.append(
            {
                "track_id": f"wp13_{mod_family}_track",
                "modality_family_id": mod_family,
                "dataset_id": f"wp13_{mod_family}_synthetic_v1",
                "dataset_sha256": ds_sha,
                "synthetic_labeled_v1": True,
                "real_experimental_data": False,
                "split_strategy": strategy,
                "split_audit": split.leakage_audit,
                # Strictly separated: real experimental metrics are NULL (`not_evaluated`), NEVER substituted by synthetic numbers!
                "real_experimental_benchmark_status": "not_evaluated",
                "calibration_status": "uncalibrated_pending_wp02",
                "real_experimental_metrics": {
                    "ece": None,
                    "brier_score": None,
                    "conformal_coverage_pct": None,
                    "f1": None,
                    "mae": None,
                    "missing_reason": f"No labeled experimental dataset mounted for {mod_family}; requires G7 or curated public experimental cohort.",
                },
                "pipeline_synthetic_smoke_metrics_NOT_REAL_VALIDATION": smoke_metrics,
                "gate_decision_honest": "not_evaluated_pending_real_data",
            }
        )

        capability_rows.append(
            {
                "modality_family_id": mod_family,
                "design_sheet_present": True,
                "engine_module": f"craftbio_modalities.engines ({mod_family})",
                "anti_leakage_harness_verified": True,
                "split_strategy": strategy,
                "zero_leakage_verified": True,
                "dataset_tier": "synthetic_labeled_v1 (pipeline check ONLY)",
                "real_experimental_benchmark_status": "not_evaluated",
                "calibration_status": "uncalibrated_pending_wp02",
                "real_experimental_metrics_available": False,
                "missing_reason": f"Requires experimental labeled data for {mod_family} (Gate G7 / public cohort) before WP-02 calibration.",
            }
        )

    manifest_doc: dict[str, Any] = {
        "schema_version": "craftbio-wp13-benchmark-manifest/1.0",
        "version": "1.0.0",
        "generated_at": date,
        "honesty_notice": "All 6 WP-13 v1.0 datasets are `synthetic_labeled_v1` for anti-leakage harness verification ONLY. Real experimental calibration status remains `not_evaluated` / `uncalibrated_pending_wp02`.",
        "n_datasets": len(manifest_datasets),
        "datasets": manifest_datasets,
    }
    manifest_doc["manifest_sha256"] = canonical_sha256_hex(manifest_doc)
    (out_bench_dir / "manifest.json").write_text(json.dumps(manifest_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    cfg_doc: dict[str, Any] = {
        "schema_version": "craftbio-wp13-benchmark-config/1.0",
        "seed": seed,
        "harness": "craftbio-bench (WP-02 reused without duplication)",
        "tracks": config_tracks,
    }
    (out_bench_dir / "wp13_benchmark_config.json").write_text(json.dumps(cfg_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    res_payload: dict[str, Any] = {
        "schema_version": "craftbio-wp13-benchmark-results/1.0",
        "generated_at": date,
        "seed": seed,
        "manifest_sha256": manifest_doc["manifest_sha256"],
        "all_zero_leakage_verified": all(t["split_audit"]["zero_leakage_verified"] for t in track_results),
        "all_real_experimental_status_not_evaluated": all(
            t["real_experimental_benchmark_status"] == "not_evaluated" for t in track_results
        ),
        "tracks": track_results,
    }
    res_env = emit_wp13_contract_envelope(
        payload=res_payload,
        kind="evidence",
        envelope_id="ENV-WP13-BENCHMARKS-ALL6",
        indications=["MASLD", "cancer", "diabetes"],
        human_targets=[t for t, _ in _WP13_BENCH_TARGETS],
        modalities=["aptamer", "circrna", "peptide_lipopeptide", "sarna", "sirna_galnac", "somatic_adar", "somatic_cas12_cas13", "viral_vector_aav"],
        evidence_type="predicted",
        calibration_status="not_evaluated",
        uncertainty_level="unquantified",
        uncertainty_summary="Anti-leakage `craftbio-bench` splits & metrics verified on `synthetic_labeled_v1` fixtures; real experimental benchmark status is strictly `not_evaluated` (`uncalibrated_pending_wp02`).",
        ad_status="unknown",
        url_or_path="modalities/wp13/benchmarks/wp13_benchmark_results.json",
        created_at=date,
        allowlist_path=allowlist_path,
    )
    (out_bench_dir / "wp13_benchmark_results.json").write_text(json.dumps(res_env, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # Markdown report clearly separating pipeline synthetic smoke numbers from `not_evaluated` real status
    md_lines = [
        "# WP-13 Benchmarks Anti-Leakage por Modalidad Ampliada (`craftbio-bench`)",
        "",
        "> **AVISO DE HONESTIDAD CIENTÍFICA:** Los 6 datasets v1.0 son `synthetic_labeled_v1` (`real_experimental_data=false`) utilizados únicamente para verificar los splits anti-leakage y el harness `craftbio-bench`. El estado de validación experimental real es **`not_evaluated` / `uncalibrated_pending_wp02`** en las 6 modalidades; las cifras sintéticas de humo del harness **NO** son validación experimental ni desbloquean ningún gate.",
        "",
        "| Modalidad | Estrategia anti-leakage | Zero-leakage | Estado real | Smoke sintético ECE | Smoke sintético Brier | Smoke F1 | Smoke cobertura (%) | Abstención |",
        "| :--- | :--- | :---: | :---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for t in track_results:
        sm = t["pipeline_synthetic_smoke_metrics_NOT_REAL_VALIDATION"]
        md_lines.append(
            f"| `{t['modality_family_id']}` | `{t['split_strategy']}` | `{t['split_audit']['zero_leakage_verified']}` | **`{t['real_experimental_benchmark_status']}`** | {sm['calibration']['ece']:.3f} | {sm['calibration']['brier_score']:.3f} | {sm['operating_threshold_metrics']['f1']:.3f} | {sm['coverage_and_abstention']['harness_split_conformal']['conformal_coverage_pct']:.1f}% | {sm['coverage_and_abstention']['native_abstention_rate']:.2f} |"
        )
    (out_bench_dir / "wp13_benchmark_report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # Additive WP-13 Capability Matrix (never mutates WP-02 / WP-04 historical matrices!)
    cap_payload = {
        "schema_version": "craftbio-wp13-capability-matrix/1.0",
        "generated_at": date,
        "additive_extension_only": True,
        "historical_wp02_wp04_matrices_untouched": True,
        "n_modalities_added": len(capability_rows),
        "modalities": capability_rows,
    }
    cap_env = emit_wp13_contract_envelope(
        payload=cap_payload,
        kind="evidence",
        envelope_id="ENV-WP13-CAPABILITY-MATRIX",
        indications=["MASLD", "cancer", "diabetes"],
        human_targets=[t for t, _ in _WP13_BENCH_TARGETS],
        modalities=["aptamer", "circrna", "peptide_lipopeptide", "sarna", "sirna_galnac", "somatic_adar", "somatic_cas12_cas13", "viral_vector_aav"],
        evidence_type="computed",
        calibration_status="not_evaluated",
        uncertainty_level="unquantified",
        uncertainty_summary="Additive WP-13 capability matrix: all 6 expanded modalities have design sheets, engines & verified anti-leakage harness, with real experimental status=`not_evaluated`.",
        ad_status="unknown",
        url_or_path="modalities/wp13/capability_matrix_wp13.json",
        created_at=date,
        allowlist_path=allowlist_path,
    )

    return {
        "manifest": manifest_doc,
        "results_envelope": res_env,
        "capability_matrix_envelope": cap_env,
        "track_results": track_results,
    }
