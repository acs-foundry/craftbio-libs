"""WP-03 tests: catalog integrity, peptide & GRCh38 nucleic mining, external connectors/stubs, and ML gate."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from craftbio_discover.cli import main as discover_cli_main
from craftbio_discover.connectors import (
    CONNECTOR_REGISTRY,
    ConnectorUnavailableError,
    evaluate_activity_ml_eligibility,
    list_connectors,
    run_connector,
)
from craftbio_discover.mining import (
    default_catalog_manifest,
    mine_nucleic_loci,
    mine_peptides,
    verify_catalog_manifest,
)
from craftbio_discover.scope import ScopeGuardError


def test_catalog_manifest_valid_and_detects_tampering(tmp_path: Path) -> None:
    ver = verify_catalog_manifest()
    assert ver["valid"] is True, ver["errors"]
    assert len(ver["catalogs"]) == 2

    dst = tmp_path / "catalogs"
    shutil.copytree(default_catalog_manifest().parent, dst)
    pep_file = dst / "peptide_mining_catalog_v1.jsonl"
    pep_file.write_text(pep_file.read_text(encoding="utf-8") + " ", encoding="utf-8")

    tampered = verify_catalog_manifest(dst / "manifest.json")
    assert tampered["valid"] is False
    assert any("SHA-256 mismatch" in e for e in tampered["errors"])


@pytest.mark.needs_cli("genecraft-cli")
def test_mine_peptides_covers_sources_live_genecraft_and_pathcraft_uncalibrated_tag() -> None:
    res_diab = mine_peptides(indication="diabetes")
    assert res_diab["n_seeds"] >= 5
    sources = " ".join(s["source_db"] for s in res_diab["seeds"])
    assert "UniProt" in sources
    assert "MIBiG" in sources or "NORINE" in sources
    assert "Peptidomics_Synthetic" in sources

    # NRPS seed must include live GeneCraft BGC Stachelhaus audit marked uncalibrated_pending_wp02
    nrps_seed = next(s for s in res_diab["seeds"] if s["human_target"] == "DPP4")
    assert nrps_seed["genecraft_annotation"] is not None
    assert nrps_seed["nrps_stachelhaus_audit"]["calibration_status"] == "uncalibrated_pending_wp02"
    assert nrps_seed["pathcraft_context"]["calibration_status"] == "uncalibrated_pending_wp02"
    assert len(nrps_seed["record_sha256"]) == 64

    # Out-of-scope target/indication blocked
    with pytest.raises(ScopeGuardError):
        mine_peptides(indication="diabetes", target="OUT_OF_SCOPE_GENE")
    with pytest.raises(ScopeGuardError):
        mine_peptides(indication="neurology")


@pytest.mark.needs_cli("biomolcraft-cli")
def test_mine_nucleic_grch38_coordinates_isoforms_snps_mirna_and_accessibility() -> None:
    res_masld = mine_nucleic_loci(indication="MASLD", target="PNPLA3")
    assert res_masld["assembly"] == "GRCh38.p14"
    assert res_masld["n_loci"] >= 2

    ex3 = next(l for l in res_masld["loci"] if l["exon_number"] == 3)
    assert ex3["chromosome"] == "chr22"
    assert ex3["start_1based"] < ex3["end_1based"]
    assert "ENST" in ex3["transcript_id"]
    assert len(ex3["isoforms_covered"]) >= 1
    assert any(snp["rsid"] == "rs738409" and snp["overlaps_seed_or_pam"] for snp in ex3["known_snps"])
    assert ex3["accessibility_proxy"] is not None
    assert ex3["accessibility_proxy"]["scale_warning"] == "in_house_2d_stacking_scale_not_turner_2004"
    assert ex3["pathcraft_context"]["calibration_status"] == "uncalibrated_pending_wp02"

    # Splice-site locus (HSD17B13) & miRNA-site locus (TXNIP) & somatic oncology (KRAS)
    hsd = mine_nucleic_loci(indication="MASLD", target="HSD17B13")["loci"][0]
    assert hsd["region_type"] == "splice_junction"
    assert any(s["rsid"] == "rs72613567" for s in hsd["known_snps"])

    txnip = mine_nucleic_loci(indication="diabetes", target="TXNIP")["loci"][0]
    assert any("miR-17" in m["mirna"] for m in txnip["mirna_sites"])

    kras = mine_nucleic_loci(indication="cancer", target="KRAS")["loci"][0]
    assert any(s["rsid"] == "rs121913529" for s in kras["known_snps"])

    with pytest.raises(ScopeGuardError):
        mine_nucleic_loci(indication="diabetes", target="PNPLA3")


@pytest.mark.needs_cli("dockcraft-cli")
def test_external_connectors_honest_stubs_strict_mode_and_dry_run_bundle(tmp_path: Path) -> None:
    conns = list_connectors()
    names = {c["name"] for c in conns}
    assert names == set(CONNECTOR_REGISTRY.keys())
    for c in conns:
        assert c["calibration_status"] == "uncalibrated_pending_wp02"

    # Unavailable connectors return honest stubs with zero simulated predictions
    for name in ("rfdiffusion", "bindcraft", "sota_sirna_aso", "sota_editing", "sota_mrna"):
        res = run_connector(name, target="GLP1R", indication="diabetes", seed=20261225)
        assert res["is_stub"] is True
        assert res["status"] == "stub_unavailable"
        assert res["predictions_executed"] is False
        assert res["output"]["predictions"] == []
        assert len(res["input_sha256"]) == 64
        assert len(res["output_sha256"]) == 64

        with pytest.raises(ConnectorUnavailableError):
            run_connector(name, target="GLP1R", indication="diabetes", strict=True)

    # Boltz-2 dry-run bundle emission works via real dockcraft-cli without fabricating predictions
    boltz_dir = tmp_path / "boltz_dry_run"
    b_res = run_connector(
        "boltz2",
        target="GLP1R",
        indication="diabetes",
        parameters={"sequence": "MAGAPGPLRLALLLLGMVGRAGPRPQGATVSLWETVQKWREYRRQCQRSLTEDPPPATDLFCNRTFDEYACWPDGEPGSFVNVSCPWYLPWASSVPQGHVYRFCTAEGLWLQKDNSSLPWRDLSECEESKRGERSSPEEQLLFLYIIYTVGYALSFSALVIASAILLGFRHLHCTRNYIHLNLFASFILRALSVFIKDAALKWMYSTAAQQHQWDGLLSYQDSLSCRLVFLLMQYCVAANYYWLLVEGVYLYTLLAFSVLSEQWIFRLYVSIGWGVPLLFVVPWGIVKYLYEDEGCWTRNSNMNYWLIIRLPILFAIGVNFLIFVRVICIVVSKLKANLMCKTDIKCRLAKSTLTLIPLLGTHEVIFAFVMDEHARGTLRFIKLFTELSFTSFQGLMVAILYCFVNNEVQLEFRKSWERWRLEHLHIQRDSSMKPLKCPTSSLSSGATAGSSMYTATCQASCS", "partner_sequence": "HAEGTFTSDV"},
        emit_dir=boltz_dir,
    )
    assert b_res["status"] == "job_bundle_emitted"
    assert b_res["predictions_executed"] is False
    assert b_res["output"]["predictions"] == []
    assert len(b_res["output"]["emitted_files"]) >= 1

    # CLI strict mode returns exit 3 on unavailable connector and exit 2 on out-of-scope target
    assert discover_cli_main(["connectors", "run", "--name", "rfdiffusion", "--target", "GLP1R", "--indication", "diabetes", "--strict"]) == 3
    assert discover_cli_main(["connectors", "run", "--name", "rfdiffusion", "--target", "NON_HUMAN", "--indication", "diabetes"]) == 2


def test_activity_ml_gate_refuses_training_without_verified_labeled_data(tmp_path: Path) -> None:
    g_none = evaluate_activity_ml_eligibility(target="GLP1R", indication="diabetes", modality="peptide_lipopeptide")
    assert g_none["training_allowed"] is False
    assert g_none["status"] == "skipped_no_labeled_data"
    assert g_none["calibration_status"] == "uncalibrated_pending_wp02"

    # Too few labeled samples -> refuse
    small = tmp_path / "small.jsonl"
    small.write_text("\n".join(json.dumps({"id": i, "activity_label": 1}) for i in range(5)) + "\n", encoding="utf-8")
    g_small = evaluate_activity_ml_eligibility(
        target="GLP1R", indication="diabetes", modality="peptide_lipopeptide", labeled_dataset_path=small
    )
    assert g_small["training_allowed"] is False
    assert g_small["status"] == "skipped_insufficient_labeled_data"

    # Sufficient labeled samples -> eligible ONLY with WP-02 anti-leakage + conformal calibration
    ok_ds = tmp_path / "ok.jsonl"
    ok_ds.write_text("\n".join(json.dumps({"id": i, "activity_label": i % 2}) for i in range(25)) + "\n", encoding="utf-8")
    g_ok = evaluate_activity_ml_eligibility(
        target="GLP1R", indication="diabetes", modality="peptide_lipopeptide", labeled_dataset_path=ok_ds
    )
    assert g_ok["training_allowed"] is True
    assert g_ok["status"] == "eligible_requires_wp02_anti_leakage_split"
