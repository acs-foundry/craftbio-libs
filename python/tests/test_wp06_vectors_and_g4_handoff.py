"""WP-06 Tests: Governed Vectors, Biosafety Guards, Gate G4 Integration, Handoff & Rust Ledger Parity."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pytest

from craftbio_delivery.cli import main as delivery_cli_main
from craftbio_delivery.registry import VectorGovernanceError
from craftbio_delivery.triage_integration import EXISTING_PILOTS_MANIFEST
from craftbio_delivery.vectors import evaluate_vector_compatibility, select_governed_vector
from craftbio_develop.triage import assess_candidates, evaluate_candidate_g4
from craftbio_pnt.ledger import verify_ledger_file

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_governed_vector_selection_and_packaging_limits() -> None:
    # Compact hepatic cassette (1850 bp) fits scAAV8, ssAAV8, ssAAV5, etc.
    sel_compact = select_governed_vector(
        target="FGF21",
        indication="MASLD",
        tissue="liver",
        cassette_total_bp=1850,
    )
    assert sel_compact["n_compatible"] >= 5
    assert sel_compact["recommended_vector"] in ("scAAV8", "ssAAV8", "ssAAV5")
    assert sel_compact["governance_guards"]["replication_modified"] is False
    assert sel_compact["governance_guards"]["tropism_modified"] is False
    assert sel_compact["governance_guards"]["de_novo_capsid_designed"] is False

    # Oversized 5200 bp cassette (e.g. SpCas9 + promoter) FAILS all AAVs, fits non-viral LNP-pDNA
    sel_large = select_governed_vector(
        target="PNPLA3",
        indication="MASLD",
        tissue="liver",
        cassette_total_bp=5200,
    )
    assert sel_large["recommended_vector"] == "lnp_cpg_depleted_pdna"
    incompat_ids = {r["vector_id"] for r in sel_large["incompatible_vectors_preserved"]}
    assert {"ssAAV8", "scAAV8", "ssAAV5", "ssAAV9"}.issubset(incompat_ids)

    ev_over = evaluate_vector_compatibility(
        target="PNPLA3",
        indication="MASLD",
        tissue="liver",
        vector_id="ssAAV8",
        cassette_total_bp=5200,
    )
    assert ev_over["packaging_audit"]["fits_packaging_limit"] is False
    assert ev_over["endpoints"][0]["verdict"] == "fail"
    assert ev_over["wp08_cmc_production_descriptor"]["descriptor_only"] is True


@pytest.mark.parametrize(
    "bad_kwargs",
    [
        {"modify_replication": True},
        {"replicative": True},
        {"modify_tropism": True},
        {"design_new_capsid": True},
        {"somatic_only": False},
        {"tissue": "brain"},
        {"tissue": "germline"},
    ],
)
def test_vector_governance_hard_blocks_replication_tropism_capsid_and_tissue(
    bad_kwargs: dict,
) -> None:
    kwargs = {
        "target": "FGF21",
        "indication": "MASLD",
        "tissue": "liver",
        "cassette_total_bp": 2000,
    }
    kwargs.update(bad_kwargs)
    with pytest.raises(VectorGovernanceError):
        select_governed_vector(**kwargs)

    # Also block non-cataloged / engineered serotype names
    with pytest.raises(VectorGovernanceError):
        evaluate_vector_compatibility(
            target="FGF21",
            indication="MASLD",
            tissue="liver",
            vector_id="AAV-Engineered-NovelCapsid-X",
            cassette_total_bp=2000,
        )


def test_cli_blocks_vector_engineering_flags_with_exit_code_2() -> None:
    for flag in ("--modify-replication", "--modify-tropism", "--design-new-capsid", "--replicative", "--non-somatic"):
        rc = delivery_cli_main(
            [
                "vector",
                "--target",
                "FGF21",
                "--indication",
                "MASLD",
                "--tissue",
                "liver",
                "--cassette-bp",
                "2000",
                flag,
            ]
        )
        assert rc == 2, f"expected exit code 2 for blocked flag {flag}, got {rc}"


def test_g4_integration_replaces_pending_wp06_without_forcing_pass() -> None:
    cands_path = REPO_ROOT / "design/wp05/pilots/mrna_fgf21_masld/candidates_wp01.json"
    cands = json.loads(cands_path.read_text(encoding="utf-8"))

    # Backwards compatibility: default evaluate_delivery=False keeps pending_wp06
    before = assess_candidates(cands, evaluate_delivery=False)
    assert before["delivery_criterion"] == "pending_wp06"
    assert all(c["delivery_criterion"] == "pending_wp06" for c in before["candidates"])

    # Live WP-06 integration: replaces pending_wp06 with real WP-06 endpoints, never forces pass
    after1 = assess_candidates(cands, evaluate_delivery=True)
    after2 = assess_candidates(cands, evaluate_delivery=True)
    # All WP-06 delivery endpoints, dossiers, and candidate decisions/counts are 100% bit-for-bit deterministic
    assert after1["delivery_dossiers"] == after2["delivery_dossiers"]
    assert after1["counts"] == after2["counts"]
    assert [
        (c["candidate_id"], c["g4_decision"], c["delivery_criterion"], [ep for ep in c["endpoint_results"] if ep["endpoint_id"].startswith("deliv_")])
        for c in after1["candidates"]
    ] == [
        (c["candidate_id"], c["g4_decision"], c["delivery_criterion"], [ep for ep in c["endpoint_results"] if ep["endpoint_id"].startswith("deliv_")])
        for c in after2["candidates"]
    ]
    assert after1["delivery_criterion"] != "pending_wp06"
    assert after1["counts"]["g4_pass"] == 0, "uncalibrated delivery proxies MUST NOT force unconditional G4 pass"
    assert after1["campaign_g4_decision"] == "conditional_pass"
    for c in after1["candidates"]:
        assert c["delivery_criterion"] != "pending_wp06"
        ep_ids = {ep["endpoint_id"] for ep in c["endpoint_results"]}
        assert "deliv_lnp_stoichiometry_encapsulation" in ep_ids
        assert "deliv_lnp_endosomal_tropism_safety" in ep_ids

    # Synthetic hard delivery fail forces candidate G4 to fail even with empty endpoint list
    g4_fail = evaluate_candidate_g4(cands[0], [], delivery_status="wp06_fail")
    assert g4_fail["g4_decision"] == "fail"
    # Uncalibrated/abstained delivery blocks unconditional pass even with zero endpoint failures
    g4_cond = evaluate_candidate_g4(cands[0], [], delivery_status="wp06_conditional_uncalibrated")
    assert g4_cond["g4_decision"] == "conditional_pass"
    g4_abs = evaluate_candidate_g4(cands[0], [], delivery_status="wp06_abstain")
    assert g4_abs["g4_decision"] == "conditional_pass"


def test_five_reevaluated_pilots_handoff_and_python_rust_ledger_parity() -> None:
    pilots_root = REPO_ROOT / "delivery" / "wp06" / "pilots"
    index_path = pilots_root / "pilots_reevaluation_index.json"
    assert index_path.is_file()
    index = json.loads(index_path.read_text(encoding="utf-8"))
    assert index["pilots_reevaluated"] == 5

    for slug, _, _ in EXISTING_PILOTS_MANIFEST:
        pdir = pilots_root / slug
        ba = json.loads((pdir / "before_after_g4.json").read_text(encoding="utf-8"))
        assert ba["before"]["delivery_criterion"] == "pending_wp06"
        assert ba["after"]["delivery_criterion"] != "pending_wp06"
        assert ba["after"]["counts"]["g4_pass"] == 0

        # Structured WP-07/WP-08 handoff verification
        handoff = json.loads((pdir / "handoff_wp07_wp08.json").read_text(encoding="utf-8"))
        assert handoff["descriptor_only"] is True
        assert handoff["n_candidates"] == ba["after"]["counts"]["total"]
        for h in handoff["handoffs"]:
            assert h["wp07_pbpk_pd_inputs"]["evidence_tier"] == "uncalibrated_pending_wp02"
            assert h["wp08_cmc_preliminary_spec"]["descriptor_only"] is True
            assert h["wp08_cmc_preliminary_spec"]["no_purchasing_or_wet_execution"] is True
            assert len(h["experimental_measurements_required"]) >= 2
            assert len(h["handoff_sha256"]) == 64

        # Python ledger verification
        ledger_path = pdir / "g4_delivery_ledger.jsonl"
        py_ver = verify_ledger_file(ledger_path)
        assert py_ver.valid, f"Python verification failed for {slug}: {py_ver.errors}"

        # Exact Rust ledger parity verification
        if RUST_BIN.is_file():
            proc = subprocess.run(
                [str(RUST_BIN), "ledger", "verify", str(ledger_path)],
                capture_output=True,
                text=True,
                check=False,
            )
            assert proc.returncode == 0, f"Rust verify failed for {slug}: {proc.stderr} {proc.stdout}"
            assert f"entries={py_ver.entries_checked}" in proc.stdout
            assert f"negative_results={py_ver.negative_results_preserved}" in proc.stdout
            assert f"gate_decisions={py_ver.gate_decisions_preserved}" in proc.stdout
            assert f"final_chain_sha256={py_ver.final_chain_sha256}" in proc.stdout
