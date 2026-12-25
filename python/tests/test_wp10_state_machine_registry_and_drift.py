"""WP-10 Tests: CampaignState v1.2 State Machine, G0/G1/G5/G7/G10, Stale Propagation, ModelRegistry & Drift."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_discover.scope import ScopeGuardError
from craftbio_orchestrator.model_registry import build_central_model_registry, evaluate_drift_alerts
from craftbio_orchestrator.schema_v12 import validate_campaign_state
from craftbio_orchestrator.state_machine import CampaignOrchestrator, IllegalTransitionError

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_state_machine_transitions_fail_blocks_and_stale_propagation() -> None:
    orch = CampaignOrchestrator(campaign_id="CAMP-TEST-SM", title="Synthetic SM Test", dry_run=True)

    # Illegal transition without G1 evaluated must fail
    with pytest.raises(IllegalTransitionError):
        orch.transition("scoped")

    # Evaluate G0 & G1 -> transition to scoped allowed
    al_path = REPO_ROOT / "schemas" / "pnt" / "v1" / "human_target_allowlist.json"
    g0 = orch.evaluate_g0_provenance_and_privacy([al_path])
    assert g0["decision"] == "pass"

    pilots = [{"pilot_slug": "p1", "human_target": "PNPLA3", "indication": "MASLD"}]
    g1 = orch.evaluate_g1_scope_tpp(pilots)
    assert g1["decision"] == "pass"
    orch.transition("scoped")
    assert orch.lifecycle_state == "scoped"

    # Out-of-scope target in G1 must raise ScopeGuardError
    with pytest.raises(ScopeGuardError):
        orch.evaluate_g1_scope_tpp([{"pilot_slug": "bad", "human_target": "NONEXISTENT_GENE", "indication": "MASLD"}])

    # Advance through G2 -> G3 -> G4(conditional_pass) -> G6(fail)
    orch.record_gate(gate="G2", decision="conditional_pass", status="evaluated", evaluator="test", rationale="ok", evidence_sha256="a" * 64)
    orch.transition("discovered")
    orch.record_gate(gate="G3", decision="conditional_pass", status="evaluated", evaluator="test", rationale="ok", evidence_sha256="b" * 64)
    orch.transition("designed")
    orch.record_gate(gate="G4", decision="conditional_pass", status="evaluated", evaluator="test", rationale="ok", evidence_sha256="c" * 64)
    orch.transition("triaged")
    orch.record_gate(gate="G6", decision="fail", status="evaluated", evaluator="test", rationale="pk fail", evidence_sha256="d" * 64)

    # Forward transition triaged -> profiled MUST be blocked when G6 == fail
    with pytest.raises(IllegalTransitionError):
        orch.transition("profiled")

    # Changing upstream G2 decision marks G3, G4, G6 stale automatically!
    orch.record_gate(gate="G2", decision="pass", status="evaluated", evaluator="test", rationale="updated", evidence_sha256="e" * 64)
    assert set(["G3", "G4", "G6"]).issubset(set(orch.stale_gates))
    assert orch.gate_states["G4"]["stale"] is True
    assert orch.gate_states["G4"]["status"] == "stale_needs_reeval"

    # Stale G4 blocks rollback transition until re-evaluated
    orch.record_gate(gate="G4", decision="fail", status="evaluated", evaluator="test", rationale="reeval fail", evidence_sha256="f" * 64)
    assert "G4" not in orch.stale_gates
    orch.transition("designed", note="Explicit redesign rollback on G4=fail")
    assert orch.lifecycle_state == "designed"


def test_formal_g5_g7_g10_never_force_unconditional_pass() -> None:
    orch = CampaignOrchestrator(campaign_id="CAMP-TEST-G5710", title="G5/G7/G10 Honesty Test", dry_run=True)

    # G5 caps at conditional_pass when structural hypotheses are labeled predicted
    g5 = orch.evaluate_g5_structural_honesty(
        [{"id": "RNA-1", "modality": "mrna_linear", "uncertainty": {"summary": "Turner-2004 predicted; no pseudoknots"}}]
    )
    assert g5["decision"] == "conditional_pass"

    # G5 fails if structural candidate lacks uncertainty summary
    g5_bad = orch.evaluate_g5_structural_honesty([{"id": "RNA-2", "modality": "mrna_linear", "uncertainty": {}}])
    assert g5_bad["decision"] == "fail"

    # G7 holds at pending_experimental for descriptive falsifiable plan
    prop = {
        "seed": 1,
        "budget_cap_usd_assumption": 100_000.0,
        "n_proposals_ranked": 1,
        "n_selected_within_budget": 1,
        "proposal_sha256": "1" * 64,
        "ranked_proposals": [
            {
                "proposal_id": "G7-1",
                "falsifiable_hypothesis": "IC50 <= 5 nM",
                "go_nogo_threshold": "GO <= 5 nM",
                "descriptor_only": True,
            }
        ],
    }
    g7 = orch.evaluate_g7_experimental_plan(prop)
    assert g7["decision"] == "hold"
    assert g7["status"] == "pending_experimental"

    # G10 MUST cap at conditional_pass (NEVER pass) while uncalibrated models or blocking drift exist
    reg = {"status_counts": {"uncalibrated_pending_wp02": 1}, "registry_sha256": "2" * 64}
    drift = {"any_blocking_drift": True, "drift_report_sha256": "3" * 64}
    g10 = orch.evaluate_g10_dbtl_next_round(proposal=prop, registry=reg, drift_report=drift)
    assert g10["decision"] == "conditional_pass"


def test_central_model_registry_and_drift_detection() -> None:
    reg = build_central_model_registry()
    assert reg["n_models"] >= 45
    assert reg["status_counts"]["excluded"] == 3
    assert reg["status_counts"]["not_evaluated"] == 1
    assert reg["status_counts"]["conditional_wp02"] >= 15

    # Uncalibrated models preserve null metrics honestly (never fabricated)
    mhc1 = next(m for m in reg["models"] if m["model_id"] == "MC-WP04-PEP-MHC1-NOT-EVALUATED")
    assert mhc1["metrics"]["ece"] is None and mhc1["metrics"]["abstention_rate"] == 1.0

    # Synthetic metric degradation, dataset hash drift, version drift & OOD peptide > 45 aa
    drift = evaluate_drift_alerts(
        registry=reg,
        candidates=[
            {
                "id": "PEP-SYNTH-LONG",
                "modality": "peptide_linear",
                "sequence_or_structure": "A" * 52,
                "modifications_chemistry": {"summary": "linear"},
            },
            {
                "id": "RNA-SYNTH-LONG",
                "modality": "mrna_linear",
                "sequence_or_structure": "AUG" * 120,
                "modifications_chemistry": {"summary": "Cap1 m1Psi"},
            },
        ],
        observed_benchmarks={
            "MC-WP02-GENECRAFT-PEPTIDE-PROTEOLYSIS": {
                "dataset_sha256": "f" * 64,
                "tool_version": "genecraft-cli 9.9.9",
                "ece": 0.25,
                "brier": 0.18,
                "coverage_pct": 75.0,
            },
            "MC-WP07-PBPK-HALFLIFE-CALIBRATION": {
                "mae": 0.65,  # > +20% degradation over 0.3214
            },
        },
    )
    dtypes = {a["drift_type"] for a in drift["alerts"]}
    assert "dataset_hash_drift" in dtypes
    assert "tool_version_drift" in dtypes
    assert "metric_degradation_ece" in dtypes
    assert "metric_degradation_brier" in dtypes
    assert "metric_degradation_mae" in dtypes
    assert "metric_degradation_coverage" in dtypes
    assert "applicability_domain_length_ood" in dtypes
    assert "novel_chemistry_thermodynamic_gap" in dtypes
    assert drift["any_blocking_drift"] is True


def test_campaign_state_v12_schema_python_and_rust_parity() -> None:
    state_path = REPO_ROOT / "orchestration" / "wp10" / "campaign_state.json"
    assert state_path.is_file()
    doc = json.loads(state_path.read_text(encoding="utf-8"))

    rep = validate_campaign_state(doc)
    assert rep["valid"] is True, rep["errors"]

    # Mutating purchasing_enabled=True must be rejected in Python
    bad = json.loads(json.dumps(doc))
    bad["guardrails"]["purchasing_enabled"] = True
    assert validate_campaign_state(bad)["valid"] is False

    # Verify Rust CLI `craftbio-pnt validate --schema CampaignState` parity
    if RUST_BIN.is_file():
        proc = subprocess.run(
            [str(RUST_BIN), "validate", str(state_path), "--schema", "CampaignState"],
            capture_output=True,
            text=True,
            check=False,
        )
        assert proc.returncode == 0, proc.stderr
        assert "OK [CampaignState]" in proc.stdout
