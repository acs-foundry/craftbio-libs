"""WP-10 Tests: VOI Active Learning, Synthetic Oracle, Continuous Bench, G7 Ingestion, End-to-End Pilot & Read-Only MCP."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_orchestrator.active_learning import (
    propose_g7_next_round,
    run_synthetic_oracle_convergence_test,
)
from craftbio_orchestrator.cli import main as camp_cli_main
from craftbio_orchestrator.continuous_bench import (
    ingest_g7_measurements_and_reevaluate,
    run_continuous_benchmark_check,
)
from craftbio_orchestrator.mcp_status import build_craftbiod_tool_manifest, handle_mcp_request
from craftbio_orchestrator.state_machine import run_pilot_campaign_end_to_end
from craftbio_pkpd.omics_bridge import PrivacyViolationError
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_active_learning_voi_deterministic_decomposable_budget_and_scope_blocks() -> None:
    ctxs = [
        {"pilot_slug": "nucleic_pnpla3_masld", "human_target": "PNPLA3", "indication": "MASLD", "lead_candidate_id": "NUC-PNPLA3-007", "lead_modality": "somatic_crispr_cas9", "fto_risk_label": "high", "wp08_base_budget_usd_est": 835647.0},
        {"pilot_slug": "peptide_glp1r_diabetes", "human_target": "GLP1R", "indication": "diabetes", "lead_candidate_id": "PEP-GLP1R-012", "lead_modality": "peptide_cyclic", "fto_risk_label": "high", "wp08_base_budget_usd_est": 680164.0},
        {"pilot_slug": "aptamer_vegfa_diabetes", "human_target": "VEGFA", "indication": "diabetes", "lead_candidate_id": "APT-VEGFA-SL-TRUNC-02", "lead_modality": "aptamer", "fto_risk_label": "medium", "wp08_base_budget_usd_est": 603778.0},
    ]
    bad_extras = [
        {
            "proposal_id": "G7-OOS-BAD-TARGET",
            "pilot_slug": "bad",
            "candidate_id": "BAD-1",
            "human_target": "NONEXISTENT_GENE",
            "indication": "MASLD",
            "modality": "sirna_galnac",
            "uncertainty_reduction_voi": 0.99,
            "gate_unblock_impact": 0.99,
            "estimated_assay_cost_usd": 1000.0,
        },
        {
            "proposal_id": "G7-BAD-GERMLINE",
            "pilot_slug": "bad",
            "candidate_id": "BAD-2",
            "human_target": "PNPLA3",
            "indication": "MASLD",
            "modality": "somatic_crispr_cas9",
            "somatic_only": False,
            "uncertainty_reduction_voi": 0.99,
            "gate_unblock_impact": 0.99,
            "estimated_assay_cost_usd": 1000.0,
        },
        {
            "proposal_id": "G7-BAD-VECTOR-TROPISM",
            "pilot_slug": "bad",
            "candidate_id": "BAD-3",
            "human_target": "FGF21",
            "indication": "MASLD",
            "modality": "viral_vector_aav",
            "modify_tropism": True,
            "uncertainty_reduction_voi": 0.99,
            "gate_unblock_impact": 0.99,
            "estimated_assay_cost_usd": 1000.0,
        },
    ]
    p1 = propose_g7_next_round(pilot_contexts=ctxs, budget_cap_usd=90_000.0, seed=42, extra_candidate_proposals=bad_extras)
    p2 = propose_g7_next_round(pilot_contexts=ctxs, budget_cap_usd=90_000.0, seed=42, extra_candidate_proposals=bad_extras)

    assert p1["proposal_sha256"] == p2["proposal_sha256"]
    assert p1["n_rejected_out_of_scope"] == 3
    assert p1["selected_estimated_cost_usd_assumption"] <= 90_000.0
    assert p1["n_selected_within_budget"] == 2
    assert p1["n_deferred_over_budget"] == 1
    for item in p1["ranked_proposals"]:
        assert item["descriptor_only"] is True
        assert item["execution_or_purchasing_authorized"] is False
        assert set(item["utility_breakdown"]["contributions"].keys()) == {
            "voi_uncertainty_gain",
            "gate_unblock_gain",
            "cmc_cost_penalty",
            "fto_encumbrance_penalty",
            "turnaround_time_penalty",
        }


def test_synthetic_oracle_convergence_respects_budget_and_blocks_decoys() -> None:
    res = run_synthetic_oracle_convergence_test(seed=20261225, n_rounds=8, budget_cap=100.0)
    assert res["synthetic_oracle"] is True
    assert res["within_budget"] is True
    assert len(res["blocked_out_of_scope_decoys"]) == 2
    assert res["converged_above_0_98"] is True
    assert res["beats_random_baseline"] is True
    assert res["final_best"] > res["initial_best"]


def test_continuous_benchmark_and_g7_ingestion_privacy_and_recalibration(tmp_path: Path) -> None:
    # 1. Continuous benchmark check (zero regressions across consecutive identical runs)
    hist = tmp_path / "benchmark_history.jsonl"
    r1 = run_continuous_benchmark_check(history_path=hist)
    r2 = run_continuous_benchmark_check(history_path=hist)
    assert r1["all_manifests_valid"] is True
    assert r1["n_tracks_tracked"] >= 10
    assert r2["n_regressions"] == 0

    # 2. Privacy guard blocks restricted private folder paths
    with pytest.raises(PrivacyViolationError):
        ingest_g7_measurements_and_reevaluate(records_path=tmp_path / "_PRIVADO" / "secret.jsonl")

    # 3. Privacy guard blocks PII in G7 tables
    pii_csv = tmp_path / "bad_pk.csv"
    pii_csv.write_text("subject_id,email,group,time,conc\nS1,alice@clinic.org,G1,1,10\n", encoding="utf-8")
    with pytest.raises(PrivacyViolationError):
        ingest_g7_measurements_and_reevaluate(records_path=pii_csv, table_kind="pk_nca_csv")

    # 4. Small batch (<6 clusters) -> explicit `insufficient_data` (never fabricates calibration)
    def _make_ar(idx: int, measured: float, pred: float, neg: bool = False) -> dict:
        ar = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"AR-SYNTH-{idx:03d}",
            "indication": "MASLD",
            "human_target": "PNPLA3",
            "candidate_id": f"NUC-PNPLA3-{idx:03d}",
            "sample": {"sample_id": f"ANON-HEP-{idx:03d}", "matrix": "primary_human_hepatocyte", "species": "in_vitro_human_cell", "anonymized_local": True, "data_tier": "synthetic"},
            "protocol_ref": {"protocol_id": "PNT-SYNTH-G7", "protocol_version": "1.0.0", "protocol_sha256": "a" * 64},
            "batch": "BATCH-SYNTH-01",
            "metric": "log10_ic50_nM",
            "value": measured,
            "unit": "log10_nM",
            "replicate": {"replicate_id": f"REP-{idx}", "n_replicates": 3, "replicate_type": "biological"},
            "qc": {"passed": True, "flags": []},
            "significance": {"p_value": 0.01, "fdr": 0.02, "effect_size": -1.2, "test_method": "one_sample_t"},
            "gate_ref": "G7",
            "provenance": {"author": "Synthetic G7 Fixture", "date": "2026-12-25T17:00:00Z", "source": "test_fixture", "sha256": "b" * 64},
            "is_negative_result": neg,
            "synthetic_pilot": True,
        }
        return {
            "assay_result": ar,
            "predicted_value": pred,
            "cluster_id": f"CLUST-{idx:03d}",
            "sequence_proxy": f"ACDEFGHIKLMNPQRSTVWY"[idx % 5 : (idx % 5) + 12] + f"K{idx}M",
        }

    small_file = tmp_path / "g7_small.jsonl"
    small_file.write_text("\n".join(json.dumps(_make_ar(i, 0.5 + 0.1 * i, 0.9 + 0.1 * i, neg=(i == 1))) for i in range(3)) + "\n", encoding="utf-8")
    res_small = ingest_g7_measurements_and_reevaluate(records_path=small_file)
    assert res_small["recalibration_status"] == "insufficient_data"
    assert res_small["n_negative_results_preserved"] == 1

    # 5. Sufficient synthetic clustered batch (10 clusters with systematic +0.5 bias) -> real zero-leakage recalibration improves MAE & marks downstream gates stale!
    big_file = tmp_path / "g7_clustered.jsonl"
    ledger_out = tmp_path / "g7_ingested_ledger.jsonl"
    seqs = [
        "ACDEFGHIKLMN", "PQRSTVWYCCCC", "DDDDFFFFGGGG", "HHHHIIIIKKKK", "LLLLMMMMNNNN",
        "PPPPQQQQRRRR", "SSSSTTTTVVVV", "WWWWYYYYAAAA", "ACACDFDFGEGE", "HGHGIJIJKLKL",
    ]
    lines = []
    for i in range(10):
        rec = _make_ar(i + 1, measured=round(0.4 + 0.05 * i, 4), pred=round(0.9 + 0.05 * i, 4), neg=(i == 9))
        rec["sequence_proxy"] = seqs[i]
        lines.append(json.dumps(rec))
    big_file.write_text("\n".join(lines) + "\n", encoding="utf-8")

    res_big = ingest_g7_measurements_and_reevaluate(records_path=big_file, ledger_path=ledger_out)
    assert res_big["recalibration_status"] == "recalibrated_anti_leakage"
    ba = res_big["before_after_metrics"]
    assert ba["zero_leakage_verified"] is True
    assert ba["after_recalibrated_test_mae"] < ba["before_raw_test_mae"]
    assert res_big["n_negative_results_preserved"] == 1
    assert "G6" in res_big["affected_gates_marked_stale"]

    ver = verify_ledger_file(ledger_out)
    assert ver.valid is True
    assert ver.entries_checked == 10
    assert ver.negative_results_preserved == 1


def test_end_to_end_five_pilots_artifacts_reproducibility_rust_parity_and_readonly_mcp(tmp_path: Path) -> None:
    orch_root = REPO_ROOT / "orchestration" / "wp10"
    for fname in (
        "campaign_state.json",
        "gates_ledger.jsonl",
        "model_registry.json",
        "model_registry.md",
        "drift_report.json",
        "next_round_proposal.json",
        "next_round_proposal.md",
        "benchmark_history.jsonl",
        "craftbiod_registry_manifest.json",
        "handoff_wp11.json",
        "README.md",
        "ADR-0002-dbtl-orchestration-contract.md",
    ):
        assert (orch_root / fname).is_file(), f"Missing orchestration/wp10/{fname}"

    # Verify Python & Rust ledger parity on orchestration/wp10/gates_ledger.jsonl
    ledger_path = orch_root / "gates_ledger.jsonl"
    py_ver = verify_ledger_file(ledger_path)
    assert py_ver.valid is True
    assert py_ver.gate_decisions_preserved == 11
    assert py_ver.negative_results_preserved >= 2
    if RUST_BIN.is_file():
        proc = subprocess.run(
            [str(RUST_BIN), "ledger", "verify", str(ledger_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, proc.stderr
        assert f"final_chain_sha256={py_ver.final_chain_sha256}" in proc.stdout

    # Dry-run & reproducibility check
    dry = run_pilot_campaign_end_to_end(dry_run=True)
    assert dry["dry_run"] is True and dry["campaign_state"]["lifecycle_state"] == "next_round"

    rerun = run_pilot_campaign_end_to_end(out_dir=tmp_path / "wp10_rerun")
    assert rerun["ledger"]["final_chain_sha256"] == py_ver.final_chain_sha256

    # Read-only MCP JSON-RPC 2.0 server contract checks (tools/list, tools/call, resources/read, block unknown/write)
    init_r = handle_mcp_request({"jsonrpc": "2.0", "id": 1, "method": "initialize"}, campaign_dir=orch_root)
    assert init_r["result"]["serverInfo"]["name"] == "craftbio-campaign-readonly-mcp"

    tl = handle_mcp_request({"jsonrpc": "2.0", "id": 2, "method": "tools/list"}, campaign_dir=orch_root)
    assert len(tl["result"]["tools"]) == 5

    tc = handle_mcp_request(
        {"jsonrpc": "2.0", "id": 3, "method": "tools/call", "params": {"name": "campaign_status"}},
        campaign_dir=orch_root,
    )
    st_payload = json.loads(tc["result"]["content"][0]["text"])
    assert st_payload["read_only"] is True
    assert st_payload["guardrails"]["purchasing_enabled"] is False

    rr = handle_mcp_request(
        {"jsonrpc": "2.0", "id": 4, "method": "resources/read", "params": {"uri": "craftbio://campaign/drift"}},
        campaign_dir=orch_root,
    )
    dr_payload = json.loads(rr["result"]["contents"][0]["text"])
    assert dr_payload["read_only"] is True and dr_payload["any_blocking_drift"] is True

    bad_call = handle_mcp_request(
        {"jsonrpc": "2.0", "id": 5, "method": "tools/call", "params": {"name": "execute_purchase"}},
        campaign_dir=orch_root,
    )
    assert "error" in bad_call

    # Verify craftbio-daemon ToolManifest shape (is_private=False, allows_external_network=False)
    dm = build_craftbiod_tool_manifest(campaign_dir=orch_root)
    assert dm["tool_id"] == "craftbio-campaign"
    assert dm["is_private"] is False and dm["allows_external_network"] is False
    assert all(c["allows_external_network"] is False for c in dm["capabilities"])

    # CLI blocked flags exit with code 2
    assert camp_cli_main(["status", "--enable-purchasing"]) == 2
    assert camp_cli_main(["status", "--enable-wet-execution"]) == 2
    assert camp_cli_main(["status", "--enable-submission"]) == 2
