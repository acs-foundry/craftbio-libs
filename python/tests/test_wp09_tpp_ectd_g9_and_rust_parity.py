"""WP-09 Tests: Competitive TPP, Explainable Portfolio, eCTD Checklist, Gate G9 & Python/Rust Ledger Parity."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from craftbio_cmc.qc_coa import build_qc_specification
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_regulatory.ectd_checklist import build_ectd_module3_checklist
from craftbio_regulatory.gate_g9 import assess_candidate_regulatory_g9, run_all_five_pilots_wp09
from craftbio_regulatory.guardrails import assert_wp09_invariants

REPO_ROOT = Path(__file__).resolve().parents[2]
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"


def test_g9_negative_case_unavailable_sources_refuses_approval() -> None:
    cand = {
        "id": "NUC-PNPLA3-001",
        "indication": "MASLD",
        "human_target": "PNPLA3",
        "modality": "sirna_galnac",
        "modifications_chemistry": {"summary": "GalNAc-L96 2'-OMe/2'-F/PS"},
    }
    qc = build_qc_specification(
        target="PNPLA3", indication="MASLD", modality="sirna_galnac", delivery_route_class="galnac_conjugate"
    )
    ev = assess_candidate_regulatory_g9(
        candidate=cand,
        qc_spec=qc,
        upstream_g8_decision="conditional_pass",
        connector_mode="offline_snapshot",
        patent_snapshot_path=Path("/tmp/missing_wp09_patent_snapshot_999.json"),
    )
    assert ev["fto_risk_label"] == "not_searched"
    assert ev["g9_decision"] == "fail"
    assert any("not_searched" in r for r in ev["g9_reasons"])


def test_wp09_five_pilots_outputs_disclaimers_ectd_hashes_and_rust_ledger_parity(tmp_path: Path) -> None:
    # Verify committed-tree artifacts in regulatory/wp09/
    reg_root = REPO_ROOT / "regulatory" / "wp09"
    idx_path = reg_root / "pilots" / "pilots_g9_index.json"
    port_path = reg_root / "portfolio_comparison.json"
    ho10_path = reg_root / "handoff_wp10.json"

    assert idx_path.is_file() and port_path.is_file() and ho10_path.is_file()
    idx = json.loads(idx_path.read_text(encoding="utf-8"))
    port = json.loads(port_path.read_text(encoding="utf-8"))
    ho10 = json.loads(ho10_path.read_text(encoding="utf-8"))

    assert_wp09_invariants(idx)
    assert_wp09_invariants(port)
    assert_wp09_invariants(ho10)

    # Portfolio comparison must NEVER use an opaque single aggregate score
    assert port["opaque_single_aggregate_score_used"] is False
    assert port["n_pilots_compared"] == 5
    for prow in port["pilots"]:
        assert set(prow["sensitivity_scenarios"].keys()) == {"base", "optimista", "pesimista"}
        assert len(prow["criteria"]) == 6

    expected_pilots = [
        "peptide_glp1r_diabetes",
        "nucleic_pnpla3_masld",
        "mrna_fgf21_masld",
        "somatic_editing_pnpla3_masld",
        "aptamer_vegfa_diabetes",
    ]
    assert idx["pilots_evaluated"] == 5

    for slug in expected_pilots:
        pdir = reg_root / "pilots" / slug
        for fname in (
            "g9_report.md",
            "g9_matrix.csv",
            "g9_summary.json",
            "regulatory_guidance_map.json",
            "fto_landscape.json",
            "tpp_competitive.json",
            "ectd_module3_checklist.json",
            "g9_ledger.jsonl",
        ):
            assert (pdir / fname).is_file(), f"Missing {slug}/{fname}"

        # Mandatory disclaimer in Markdown report
        md_txt = (pdir / "g9_report.md").read_text(encoding="utf-8")
        assert "NOT LEGAL, REGULATORY, OR INVESTMENT ADVICE" in md_txt

        # Verify JSON invariants & honest Gate G9 (ZERO forced unconditional pass)
        summary = json.loads((pdir / "g9_summary.json").read_text(encoding="utf-8"))
        assert_wp09_invariants(summary)
        assert summary["campaign_g9_decision"] == "conditional_pass"
        assert summary["counts"]["g9_pass"] == 0
        assert summary["ledger"]["verified"] is True
        assert summary["ledger"]["negative_results_preserved"] >= 1

        # Verify eCTD checklist links actual WP-08 artifact hashes
        ectd = json.loads((pdir / "ectd_module3_checklist.json").read_text(encoding="utf-8"))
        assert_wp09_invariants(ectd)
        assert ectd["wp08_source_artifacts_verified"]["production_pnts.json"]["exists"] is True
        assert len(ectd["wp08_source_artifacts_verified"]["production_pnts.json"]["sha256"]) == 64
        assert ectd["module3_status_counts"]["requires_experimental_wp07_g7"] >= 4

        # Verify Python ledger and exact Rust CLI ledger parity
        ledger_path = pdir / "g9_ledger.jsonl"
        py_ver = verify_ledger_file(ledger_path)
        assert py_ver.valid is True
        assert py_ver.final_chain_sha256 == summary["ledger"]["final_chain_sha256"]
        if RUST_BIN.is_file():
            proc = subprocess.run(
                [str(RUST_BIN), "ledger", "verify", str(ledger_path)],
                capture_output=True,
                text=True,
                check=False,
            )
            assert proc.returncode == 0, proc.stderr
            assert f"final_chain_sha256={py_ver.final_chain_sha256}" in proc.stdout

    # Determinism / reproducibility test into tmp_path
    rerun = run_all_five_pilots_wp09(out_root=tmp_path / "wp09_rerun")
    assert rerun["index_sha256"] == idx["index_sha256"]
    assert rerun["portfolio_sha256"] == idx["portfolio_sha256"]
    assert rerun["wp10_handoff_sha256"] == idx["wp10_handoff_sha256"]


def test_ectd_checklist_standalone_handles_missing_wp08_dir_honestly() -> None:
    qc = build_qc_specification(target="GLP1R", indication="diabetes", modality="peptide_lipopeptide")
    from craftbio_regulatory.catalog import map_pending_wp09_qc_items
    from craftbio_regulatory.fto import run_preliminary_fto_screening

    gm = map_pending_wp09_qc_items(qc_spec=qc)
    fto = run_preliminary_fto_screening(
        candidate_id="PEP-SYNTH-001", target="GLP1R", indication="diabetes", modality="peptide_lipopeptide"
    )
    chk = build_ectd_module3_checklist(
        pilot_slug="standalone_no_wp08",
        target="GLP1R",
        indication="diabetes",
        lead_candidate_id="PEP-SYNTH-001",
        modality="peptide_lipopeptide",
        wp08_pilot_dir=None,
        wp07_handoff=None,
        guidance_map=gm,
        fto_result=fto,
    )
    assert chk["module3_status_counts"]["in_silico_only"] == 0
    assert chk["module3_status_counts"]["not_started"] >= 5
