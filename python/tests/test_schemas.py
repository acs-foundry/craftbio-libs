"""Tests for versioned WP-01 JSON Schemas (Draft 2020-12) and human target allowlist."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

from craftbio_pnt.schemas import (
    ALLOWED_INDICATIONS,
    SCHEMA_FILENAMES,
    HumanTargetAllowlist,
    _fallback_validate,
    load_allowlist,
    load_schema,
)


@pytest.mark.parametrize("schema_name", list(SCHEMA_FILENAMES.keys()))
def test_each_json_schema_is_valid_draft_2020_12_and_versioned(
    schema_name: str, schemas_dir: Path
) -> None:
    schema = load_schema(schema_name, schemas_dir=schemas_dir)
    Draft202012Validator.check_schema(schema)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    assert schema["$id"].startswith("https://craftbio.acs-foundry.org/schemas/pnt/v1/")
    assert schema["$id"].endswith(SCHEMA_FILENAMES[schema_name])
    assert schema["version"] == "1.0.0"
    assert schema["title"] == schema_name
    assert schema["additionalProperties"] is False


def test_required_minimum_fields_match_wp01_contract(schemas_dir: Path) -> None:
    expected = {
        "TherapeuticCandidate": {
            "id",
            "indication",
            "human_target",
            "modality",
            "sequence_or_structure",
            "modifications_chemistry",
            "mechanism",
            "delivery",
            "TPP",
            "stage",
            "evidence",
            "uncertainty",
            "next_action",
            "scope_flags",
        },
        "EvidenceItem": {
            "type",
            "value",
            "unit",
            "source",
            "tool",
            "tool_version",
            "sha256",
            "date",
            "interpretation",
            "model_card_ref",
            "gate_ref",
        },
        "ModelCard": {
            "engine",
            "version",
            "dataset",
            "applicability_domain",
            "calibration_coverage",
            "limits",
        },
        "GateDecision": {
            "gate",
            "decision",
            "criterion",
            "evidence_refs",
            "responsible",
            "date",
            "sha256",
        },
        "ProtocolPNT": {
            "version",
            "steps",
            "parameters",
            "responsible",
            "equipment",
            "success_criteria",
            "indication",
        },
        "AssayResult": {
            "sample",
            "protocol_ref",
            "batch",
            "metric",
            "unit",
            "replicate",
            "qc",
            "significance",
        },
        "Campaign": {
            "indication",
            "human_target",
            "TPP",
            "modality",
            "candidates",
            "gates_passed",
            "decisions",
            "raw_data_refs",
        },
    }
    for name, min_fields in expected.items():
        schema = load_schema(name, schemas_dir=schemas_dir)
        required = set(schema["required"])
        missing = min_fields - required
        assert not missing, f"{name} schema missing required WP-01 fields: {missing}"


def test_human_target_allowlist_covers_all_three_indications_and_blocks_non_human(
    schemas_dir: Path,
) -> None:
    al = load_allowlist(schemas_dir / "human_target_allowlist.json")
    assert al.species == "Homo sapiens"
    assert set(al.allowed_indications) == set(ALLOWED_INDICATIONS)

    # Representative in-scope human genes
    assert al.is_allowed("GLP1R", "diabetes")
    assert al.is_allowed("PNPLA3", "MASLD")
    assert al.is_allowed("KRAS", "cancer")
    assert al.is_allowed("STAT3", "diabetes")
    assert al.is_allowed("STAT3", "MASLD")
    assert al.is_allowed("STAT3", "cancer")

    # Indication-bound check: KRAS is oncology-only, not diabetes
    assert not al.is_allowed("KRAS", "diabetes")
    assert not al.is_allowed("UNKNOWN_GENE_XYZ", "diabetes")

    # Non-human or out-of-scope allowlist definitions are rejected
    with pytest.raises(ValueError, match="Homo sapiens"):
        HumanTargetAllowlist.from_dict(
            {
                "schema_version": "craftbio-target-allowlist/1.0",
                "version": "1.0.0",
                "species": "Non-human",
                "allowed_indications": ["diabetes"],
                "policy": "test",
                "targets": [],
            }
        )
    with pytest.raises(ValueError, match="out-of-scope indication"):
        HumanTargetAllowlist.from_dict(
            {
                "schema_version": "craftbio-target-allowlist/1.0",
                "version": "1.0.0",
                "species": "Homo sapiens",
                "allowed_indications": ["diabetes", "cosmetic"],
                "policy": "test",
                "targets": [],
            }
        )


def test_stdlib_fallback_validator_matches_jsonschema_on_valid_and_invalid(
    valid_protocol_pnt: dict, schemas_dir: Path
) -> None:
    schema = load_schema("ProtocolPNT", schemas_dir=schemas_dir)
    assert _fallback_validate(valid_protocol_pnt, schema, schema) == []

    bad = dict(valid_protocol_pnt)
    bad["unexpected_field"] = 123
    errs = _fallback_validate(bad, schema, schema)
    assert any("Additional properties" in msg for _, msg in errs)

    bad_type = dict(valid_protocol_pnt)
    bad_type["synthetic_pilot"] = "yes"
    errs2 = _fallback_validate(bad_type, schema, schema)
    assert any("expected type 'boolean'" in msg for _, msg in errs2)
