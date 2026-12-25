"""Positive and negative validation + CLI tests covering all WP-01 invariants and SCOPE-GUARDs."""

from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

import pytest

from craftbio_pnt.cli import main as cli_main
from craftbio_pnt.validator import validate_entity, validate_file


def test_all_seven_entities_pass_validation(
    valid_protocol_pnt: dict[str, Any],
    valid_candidate: dict[str, Any],
    valid_campaign: dict[str, Any],
    valid_assay_result: dict[str, Any],
    valid_evidence_item: dict[str, Any],
    valid_model_card: dict[str, Any],
    valid_gate_decision: dict[str, Any],
) -> None:
    cases = [
        ("ProtocolPNT", valid_protocol_pnt),
        ("TherapeuticCandidate", valid_candidate),
        ("Campaign", valid_campaign),
        ("AssayResult", valid_assay_result),
        ("EvidenceItem", valid_evidence_item),
        ("ModelCard", valid_model_card),
        ("GateDecision", valid_gate_decision),
    ]
    for schema_name, obj in cases:
        rep = validate_entity(obj, schema_name)
        assert rep.valid, f"{schema_name} unexpectedly failed: {rep.errors}"
        assert rep.canonical_sha256 is not None and len(rep.canonical_sha256) == 64


def test_somatic_editing_allowed_when_somatic_only_and_in_scope(
    valid_candidate: dict[str, Any],
) -> None:
    cand = copy.deepcopy(valid_candidate)
    cand["indication"] = "MASLD"
    cand["human_target"] = "PNPLA3"
    cand["TPP"]["target_indication"] = "MASLD"
    cand["modality"] = "somatic_base_editing"
    cand["delivery"]["system"] = "lnp"
    cand["delivery"]["target_tissue"] = "human_liver_hepatocytes"
    cand["evidence"][0]["indication"] = "MASLD"
    cand["evidence"][0]["human_target"] = "PNPLA3"
    cand["scope_flags"]["somatic_only"] = True
    assert validate_entity(cand, "TherapeuticCandidate").valid

    # SCOPE-GUARD: flipping somatic_only to False MUST block somatic editing modality
    cand["scope_flags"]["somatic_only"] = False
    rep = validate_entity(cand, "TherapeuticCandidate")
    assert not rep.valid
    assert any(e.code == "SOMATIC_ONLY_REQUIRED" for e in rep.errors)


def test_rejects_missing_provenance(
    valid_protocol_pnt: dict[str, Any], valid_evidence_item: dict[str, Any]
) -> None:
    no_prov = copy.deepcopy(valid_protocol_pnt)
    del no_prov["provenance"]
    rep = validate_entity(no_prov, "ProtocolPNT")
    assert not rep.valid
    assert any(e.code == "MISSING_PROVENANCE" for e in rep.errors)

    ev_no_src = copy.deepcopy(valid_evidence_item)
    del ev_no_src["source"]
    rep2 = validate_entity(ev_no_src, "EvidenceItem")
    assert not rep2.valid
    assert any(e.code == "MISSING_PROVENANCE" for e in rep2.errors)


def test_rejects_missing_and_out_of_scope_indication(valid_protocol_pnt: dict[str, Any]) -> None:
    missing = copy.deepcopy(valid_protocol_pnt)
    del missing["indication"]
    rep = validate_entity(missing, "ProtocolPNT")
    assert not rep.valid
    assert any(e.code == "MISSING_INDICATION" for e in rep.errors)

    out_of_scope = copy.deepcopy(valid_protocol_pnt)
    out_of_scope["indication"] = "cosmetic_non_therapeutic"
    rep2 = validate_entity(out_of_scope, "ProtocolPNT")
    assert not rep2.valid
    assert any(e.code == "INVALID_INDICATION" for e in rep2.errors)


def test_rejects_target_outside_allowlist_and_wrong_indication_binding(
    valid_protocol_pnt: dict[str, Any], valid_candidate: dict[str, Any]
) -> None:
    unknown_tgt = copy.deepcopy(valid_protocol_pnt)
    unknown_tgt["human_target"] = "NONEXISTENT99"
    rep = validate_entity(unknown_tgt, "ProtocolPNT")
    assert not rep.valid
    assert any(e.code == "TARGET_OUT_OF_SCOPE" for e in rep.errors)

    # KRAS is allowlisted for cancer only, NOT diabetes
    wrong_ind = copy.deepcopy(valid_candidate)
    wrong_ind["human_target"] = "KRAS"
    rep2 = validate_entity(wrong_ind, "TherapeuticCandidate")
    assert not rep2.valid
    assert any(e.code == "TARGET_OUT_OF_SCOPE" for e in rep2.errors)


def test_rejects_missing_gate_invalid_gate_and_unsupported_gate_pass(
    valid_protocol_pnt: dict[str, Any], valid_campaign: dict[str, Any]
) -> None:
    no_gate = copy.deepcopy(valid_protocol_pnt)
    del no_gate["gate_ref"]
    rep = validate_entity(no_gate, "ProtocolPNT")
    assert not rep.valid
    assert any(e.code == "MISSING_GATE" for e in rep.errors)

    bad_gate = copy.deepcopy(valid_protocol_pnt)
    bad_gate["gate_ref"] = "G99"
    rep2 = validate_entity(bad_gate, "ProtocolPNT")
    assert not rep2.valid
    assert any(e.code == "INVALID_GATE" for e in rep2.errors)

    # Campaign claims G8 passed with no passing GateDecision for G8
    fake_pass = copy.deepcopy(valid_campaign)
    fake_pass["gates_passed"].append("G8")
    rep3 = validate_entity(fake_pass, "Campaign")
    assert not rep3.valid
    assert any(e.code == "UNSUPPORTED_GATE_PASS" for e in rep3.errors)


def test_rejects_invalid_hash_unknown_fields_and_wrong_types(
    valid_evidence_item: dict[str, Any], valid_protocol_pnt: dict[str, Any]
) -> None:
    bad_hash = copy.deepcopy(valid_evidence_item)
    bad_hash["sha256"] = "not-a-valid-sha256"
    rep = validate_entity(bad_hash, "EvidenceItem")
    assert not rep.valid
    assert any(e.code == "INVALID_SHA256" for e in rep.errors)

    unknown = copy.deepcopy(valid_protocol_pnt)
    unknown["vendor_auto_purchase"] = True
    rep2 = validate_entity(unknown, "ProtocolPNT")
    assert not rep2.valid
    assert any(e.code == "UNKNOWN_FIELD" for e in rep2.errors)

    wrong_type = copy.deepcopy(valid_protocol_pnt)
    wrong_type["steps"][0]["step_number"] = "one"
    rep3 = validate_entity(wrong_type, "ProtocolPNT")
    assert not rep3.valid
    assert any(e.code == "TYPE_MISMATCH" for e in rep3.errors)


def test_rejects_predicted_evidence_without_model_card(
    valid_evidence_item: dict[str, Any],
) -> None:
    pred = copy.deepcopy(valid_evidence_item)
    pred["type"] = "predicted"
    pred["model_card_ref"] = None
    rep = validate_entity(pred, "EvidenceItem")
    assert not rep.valid
    assert any(e.code == "PREDICTION_MISSING_MODEL_CARD" for e in rep.errors)


def test_rejects_scope_guard_violations_and_compliance_blocked(
    valid_protocol_pnt: dict[str, Any],
) -> None:
    non_desc = copy.deepcopy(valid_protocol_pnt)
    non_desc["scope_flags"]["descriptor_only"] = False
    rep = validate_entity(non_desc, "ProtocolPNT")
    assert not rep.valid
    assert any(e.code == "OUT_OF_SCOPE_NON_DESCRIPTOR" for e in rep.errors)

    blocked = copy.deepcopy(valid_protocol_pnt)
    blocked["scope_flags"]["compliance_gate_status"] = "blocked"
    rep2 = validate_entity(blocked, "ProtocolPNT")
    assert not rep2.valid
    assert any(e.code == "COMPLIANCE_GATE_BLOCKED" for e in rep2.errors)

    exec_flag = copy.deepcopy(valid_protocol_pnt)
    exec_flag["scope_flags"]["in_silico_only"] = False
    rep3 = validate_entity(exec_flag, "ProtocolPNT")
    assert not rep3.valid
    assert any(e.code == "OUT_OF_SCOPE_EXECUTION" for e in rep3.errors)


def test_rejects_pii_and_clinical_identifiable_privacy_violations(
    valid_assay_result: dict[str, Any],
) -> None:
    ident = copy.deepcopy(valid_assay_result)
    ident["sample"]["data_tier"] = "clinical_identifiable"
    rep = validate_entity(ident, "AssayResult")
    assert not rep.valid
    assert any(e.code == "PRIVACY_IDENTIFIABLE_BLOCKED" for e in rep.errors)

    pii_text = copy.deepcopy(valid_assay_result)
    pii_text["notes"] = "Contact synthetic.test@hospital.example for details"
    rep2 = validate_entity(pii_text, "AssayResult")
    assert not rep2.valid
    assert any(e.code == "PII_DETECTED" for e in rep2.errors)

    not_anon = copy.deepcopy(valid_assay_result)
    not_anon["sample"]["data_tier"] = "clinical_anon_local"
    not_anon["sample"]["anonymized_local"] = False
    rep3 = validate_entity(not_anon, "AssayResult")
    assert not rep3.valid
    assert any(e.code == "PRIVACY_LOCAL_ANON_REQUIRED" for e in rep3.errors)


def test_sandbox_blocks_symlinks_and_parent_traversal(
    tmp_path: Path, valid_protocol_pnt: dict[str, Any]
) -> None:
    root = tmp_path / "sandbox"
    outside = tmp_path / "outside"
    root.mkdir()
    outside.mkdir()

    ok_file = root / "ok.json"
    ok_file.write_text(json.dumps(valid_protocol_pnt), encoding="utf-8")
    outside_file = outside / "secret.json"
    outside_file.write_text(json.dumps(valid_protocol_pnt), encoding="utf-8")
    link_file = root / "escape.json"
    link_file.symlink_to(outside_file)

    assert validate_file(ok_file, "ProtocolPNT", sandbox_root=root).valid

    rep_link = validate_file(link_file, "ProtocolPNT", sandbox_root=root)
    assert not rep_link.valid
    assert any(e.code == "SANDBOX_ERROR" for e in rep_link.errors)

    rep_trav = validate_file(Path("../outside/secret.json"), "ProtocolPNT", sandbox_root=root)
    assert not rep_trav.valid
    assert any(e.code == "SANDBOX_ERROR" for e in rep_trav.errors)


def test_cli_validate_exit_codes_and_json_output(
    tmp_path: Path,
    valid_protocol_pnt: dict[str, Any],
    capsys: pytest.CaptureFixture[str],
) -> None:
    good = tmp_path / "good.json"
    good.write_text(json.dumps(valid_protocol_pnt), encoding="utf-8")
    rc = cli_main(["validate", str(good), "--schema", "ProtocolPNT", "--json"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert out["valid"] is True
    assert len(out["canonical_sha256"]) == 64

    bad_obj = copy.deepcopy(valid_protocol_pnt)
    bad_obj["human_target"] = "OUTSIDE_TARGET"
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps(bad_obj), encoding="utf-8")
    rc2 = cli_main(["validate", str(bad), "--schema", "ProtocolPNT", "--json"])
    assert rc2 == 1
    out2 = json.loads(capsys.readouterr().out)
    assert out2["valid"] is False
    assert any(e["code"] == "TARGET_OUT_OF_SCOPE" for e in out2["errors"])
