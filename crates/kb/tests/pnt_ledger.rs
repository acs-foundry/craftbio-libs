#![forbid(unsafe_code)]

//! Rust integration and CLI regression tests for WP-01 (`craftbio-kb::pnt` and `craftbio-pnt`).

use std::os::unix::fs::symlink;
use std::path::{Path, PathBuf};
use std::process::Command;

use craftbio_kb::pnt::{
    HumanTargetAllowlist, LedgerAppendRequest, LedgerProvenance, MAX_PNT_FILE_BYTES, PntEntityKind,
    append_ledger_entry, canonical_sha256_hex, validate_entity_file, validate_entity_value,
    verify_ledger_file,
};
use craftbio_sandbox::PathSandbox;
use serde_json::{Value, json};

fn repo_root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..")
}

fn schemas_v1_dir() -> PathBuf {
    repo_root().join("schemas").join("pnt").join("v1")
}

fn temp_test_dir(tag: &str) -> Result<PathBuf, Box<dyn std::error::Error>> {
    let dir = std::env::temp_dir().join(format!("craftbio_wp01_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir)?;
    Ok(dir)
}

#[test]
fn validates_both_pilot_pnts_and_all_seven_examples() -> Result<(), Box<dyn std::error::Error>> {
    let allowlist = HumanTargetAllowlist::load_default()?;
    let base = schemas_v1_dir();

    let cases: &[(&str, PntEntityKind)] = &[
        (
            "pilots/pnt_peptide_incretin_glp1r_diabetes.json",
            PntEntityKind::ProtocolPNT,
        ),
        (
            "pilots/pnt_nucleic_acid_galnac_sirna_pnpla3_masld.json",
            PntEntityKind::ProtocolPNT,
        ),
        (
            "examples/protocol_pnt.example.json",
            PntEntityKind::ProtocolPNT,
        ),
        (
            "examples/therapeutic_candidate.example.json",
            PntEntityKind::TherapeuticCandidate,
        ),
        ("examples/campaign.example.json", PntEntityKind::Campaign),
        (
            "examples/assay_result.example.json",
            PntEntityKind::AssayResult,
        ),
        (
            "examples/evidence_item.example.json",
            PntEntityKind::EvidenceItem,
        ),
        ("examples/model_card.example.json", PntEntityKind::ModelCard),
        (
            "examples/gate_decision.example.json",
            PntEntityKind::GateDecision,
        ),
    ];

    for (rel, kind) in cases {
        let rep = validate_entity_file(&base.join(rel), *kind, &allowlist, None);
        assert!(rep.valid, "{rel} failed validation: {:?}", rep.errors);
        assert!(
            rep.canonical_sha256
                .as_deref()
                .is_some_and(|h| h.len() == 64)
        );
    }

    let ledger_rep = verify_ledger_file(
        &base.join("examples/evidence_ledger.example.jsonl"),
        &allowlist,
        None,
    );
    assert!(
        ledger_rep.valid,
        "example ledger invalid: {:?}",
        ledger_rep.errors
    );
    assert_eq!(ledger_rep.entries_checked, 7);
    assert!(ledger_rep.negative_results_preserved >= 1);
    assert!(ledger_rep.gate_decisions_preserved >= 1);
    Ok(())
}

#[test]
fn rejects_scope_provenance_gate_hash_unknown_field_and_privacy_violations()
-> Result<(), Box<dyn std::error::Error>> {
    let allowlist = HumanTargetAllowlist::load_default()?;
    let raw = std::fs::read_to_string(
        schemas_v1_dir().join("pilots/pnt_peptide_incretin_glp1r_diabetes.json"),
    )?;
    let base: Value = serde_json::from_str(&raw)?;

    // 1. Missing provenance
    let mut no_prov = base.clone();
    if let Some(obj) = no_prov.as_object_mut() {
        obj.remove("provenance");
    }
    let r1 = validate_entity_value(&no_prov, PntEntityKind::ProtocolPNT, &allowlist);
    assert!(!r1.valid);
    assert!(r1.errors.iter().any(|e| e.code == "MISSING_PROVENANCE"));

    // 2. Missing indication
    let mut no_ind = base.clone();
    if let Some(obj) = no_ind.as_object_mut() {
        obj.remove("indication");
    }
    let r2 = validate_entity_value(&no_ind, PntEntityKind::ProtocolPNT, &allowlist);
    assert!(!r2.valid);
    assert!(r2.errors.iter().any(|e| e.code == "MISSING_INDICATION"));

    // 3. Target outside allowlist
    let mut bad_tgt = base.clone();
    bad_tgt["human_target"] = json!("OUT_OF_SCOPE_GENE");
    let r3 = validate_entity_value(&bad_tgt, PntEntityKind::ProtocolPNT, &allowlist);
    assert!(!r3.valid);
    assert!(r3.errors.iter().any(|e| e.code == "TARGET_OUT_OF_SCOPE"));

    // 4. Missing gate
    let mut no_gate = base.clone();
    if let Some(obj) = no_gate.as_object_mut() {
        obj.remove("gate_ref");
    }
    let r4 = validate_entity_value(&no_gate, PntEntityKind::ProtocolPNT, &allowlist);
    assert!(!r4.valid);
    assert!(r4.errors.iter().any(|e| e.code == "MISSING_GATE"));

    // 5. Invalid SHA-256
    let mut bad_sha = base.clone();
    bad_sha["provenance"]["sha256"] = json!("xyz123");
    let r5 = validate_entity_value(&bad_sha, PntEntityKind::ProtocolPNT, &allowlist);
    assert!(!r5.valid);
    assert!(r5.errors.iter().any(|e| e.code == "INVALID_SHA256"));

    // 6. Unknown field
    let mut extra = base.clone();
    extra["auto_order_vendor"] = json!(true);
    let r6 = validate_entity_value(&extra, PntEntityKind::ProtocolPNT, &allowlist);
    assert!(!r6.valid);
    assert!(r6.errors.iter().any(|e| e.code == "UNKNOWN_FIELD"));

    // 7. ComplianceGate blocked
    let mut blocked = base.clone();
    blocked["scope_flags"]["compliance_gate_status"] = json!("blocked");
    let r7 = validate_entity_value(&blocked, PntEntityKind::ProtocolPNT, &allowlist);
    assert!(!r7.valid);
    assert!(
        r7.errors
            .iter()
            .any(|e| e.code == "COMPLIANCE_GATE_BLOCKED")
    );

    // 8. Somatic editing without somatic_only=true
    let mut somatic = base.clone();
    somatic["indication"] = json!("MASLD");
    somatic["human_target"] = json!("PNPLA3");
    somatic["modality"] = json!("somatic_crispr_cas9");
    somatic["scope_flags"]["somatic_only"] = json!(false);
    let r8 = validate_entity_value(&somatic, PntEntityKind::ProtocolPNT, &allowlist);
    assert!(!r8.valid);
    assert!(r8.errors.iter().any(|e| e.code == "SOMATIC_ONLY_REQUIRED"));

    // 9. PII & clinical_identifiable
    let mut pii = base;
    pii["scope_flags"]["privacy_tier"] = json!("clinical_identifiable");
    pii["notes"] = json!("patient@hospital.example");
    let r9 = validate_entity_value(&pii, PntEntityKind::ProtocolPNT, &allowlist);
    assert!(!r9.valid);
    assert!(
        r9.errors
            .iter()
            .any(|e| e.code == "PRIVACY_IDENTIFIABLE_BLOCKED")
    );
    assert!(r9.errors.iter().any(|e| e.code == "PII_DETECTED"));
    Ok(())
}

#[test]
fn sandbox_blocks_symlinks_and_ledger_detects_tampering() -> Result<(), Box<dyn std::error::Error>>
{
    let allowlist = HumanTargetAllowlist::load_default()?;
    let tmp = temp_test_dir("sandbox_ledger")?;
    let root = tmp.join("root");
    let outside = tmp.join("outside");
    std::fs::create_dir_all(&root)?;
    std::fs::create_dir_all(&outside)?;

    let pnt_bytes =
        std::fs::read(schemas_v1_dir().join("pilots/pnt_peptide_incretin_glp1r_diabetes.json"))?;
    std::fs::write(root.join("ok.json"), &pnt_bytes)?;
    std::fs::write(outside.join("secret.json"), &pnt_bytes)?;
    symlink(outside.join("secret.json"), root.join("link.json"))?;

    let sbx = PathSandbox::new(Some(root.clone()), Some(root.clone()), MAX_PNT_FILE_BYTES)?;
    assert!(
        validate_entity_file(
            Path::new("ok.json"),
            PntEntityKind::ProtocolPNT,
            &allowlist,
            Some(&sbx)
        )
        .valid
    );
    assert!(
        !validate_entity_file(
            Path::new("link.json"),
            PntEntityKind::ProtocolPNT,
            &allowlist,
            Some(&sbx),
        )
        .valid
    );
    assert!(
        !validate_entity_file(
            Path::new("../outside/secret.json"),
            PntEntityKind::ProtocolPNT,
            &allowlist,
            Some(&sbx),
        )
        .valid
    );

    // Append two entries (including negative result) and verify tamper detection
    let pnt_val: Value = serde_json::from_slice(&pnt_bytes)?;
    let neg_val: Value = serde_json::from_str(&std::fs::read_to_string(
        schemas_v1_dir().join("examples/assay_result.example.json"),
    )?)?;
    let ledger = root.join("ledger.jsonl");

    let req1 = LedgerAppendRequest {
        entry_id: "LED-RS-1".to_string(),
        entity_type: PntEntityKind::ProtocolPNT,
        event_type: "record".to_string(),
        author: "RustTest".to_string(),
        date: Some("2026-12-25T10:00:00Z".to_string()),
        version: "1.0.0".to_string(),
        provenance: LedgerProvenance {
            source: "test:1".to_string(),
            tool: "craftbio-pnt".to_string(),
            tool_version: "1.0.0".to_string(),
            source_sha256: None,
        },
        indication: None,
        human_target: None,
        gate_ref: None,
        is_negative_result: None,
        supersedes_entry_id: None,
        notes: None,
    };
    let req2 = LedgerAppendRequest {
        entry_id: "LED-RS-2".to_string(),
        entity_type: PntEntityKind::AssayResult,
        event_type: "negative_result".to_string(),
        date: Some("2026-12-25T10:05:00Z".to_string()),
        ..req1.clone()
    };

    append_ledger_entry(
        Path::new("ledger.jsonl"),
        &pnt_val,
        &req1,
        &allowlist,
        Some(&sbx),
    )
    .map_err(|e| format!("append 1 failed: {e:?}"))?;
    append_ledger_entry(
        Path::new("ledger.jsonl"),
        &neg_val,
        &req2,
        &allowlist,
        Some(&sbx),
    )
    .map_err(|e| format!("append 2 failed: {e:?}"))?;

    // Duplicate entry_id must be rejected
    assert!(
        append_ledger_entry(
            Path::new("ledger.jsonl"),
            &pnt_val,
            &req1,
            &allowlist,
            Some(&sbx)
        )
        .is_err()
    );

    let rep_ok = verify_ledger_file(Path::new("ledger.jsonl"), &allowlist, Some(&sbx));
    assert!(rep_ok.valid);
    assert_eq!(rep_ok.entries_checked, 2);
    assert_eq!(rep_ok.negative_results_preserved, 1);

    // Tamper 1 byte in ledger -> verification fails
    let orig = std::fs::read_to_string(&ledger)?;
    let tampered = orig.replacen("RustTest", "EvilEdit", 1);
    std::fs::write(&ledger, tampered)?;
    let rep_bad = verify_ledger_file(Path::new("ledger.jsonl"), &allowlist, Some(&sbx));
    assert!(!rep_bad.valid);
    assert!(rep_bad.errors.iter().any(|e| e.code == "HASH_MISMATCH"));

    let _ = std::fs::remove_dir_all(&tmp);
    Ok(())
}

#[test]
fn cli_binary_validate_and_ledger_verify_exit_codes() -> Result<(), Box<dyn std::error::Error>> {
    let bin = env!("CARGO_BIN_EXE_craftbio-pnt");
    let pilot = schemas_v1_dir().join("pilots/pnt_nucleic_acid_galnac_sirna_pnpla3_masld.json");
    let ledger = schemas_v1_dir().join("examples/evidence_ledger.example.jsonl");

    let ok_val = Command::new(bin)
        .args([
            "validate",
            &pilot.display().to_string(),
            "--schema",
            "ProtocolPNT",
        ])
        .output()?;
    assert!(
        ok_val.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&ok_val.stderr)
    );

    let ok_led = Command::new(bin)
        .args(["ledger", "verify", &ledger.display().to_string()])
        .output()?;
    assert!(
        ok_led.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&ok_led.stderr)
    );

    // Wrong schema for a ProtocolPNT file must exit non-zero
    let bad_val = Command::new(bin)
        .args([
            "validate",
            &pilot.display().to_string(),
            "--schema",
            "ModelCard",
        ])
        .output()?;
    assert!(!bad_val.status.success());

    // Canonical hash is deterministic across key ordering
    let a = json!({"b": 1.0, "a": 0.062});
    let b = json!({"a": 0.062, "b": 1});
    assert_eq!(canonical_sha256_hex(&a)?, canonical_sha256_hex(&b)?);
    Ok(())
}

#[test]
fn validates_wp08_production_pnt_and_blocks_purchasing_shipping_wet_flags()
-> Result<(), Box<dyn std::error::Error>> {
    let allowlist = HumanTargetAllowlist::load_default()?;
    let bundle_path =
        repo_root().join("cmc/wp08/pilots/peptide_glp1r_diabetes/production_pnts.json");
    let raw = std::fs::read_to_string(&bundle_path)?;
    let bundle: Value = serde_json::from_str(&raw)?;
    let pnt = bundle["production_pnts"][0].clone();

    let ok_rep = validate_entity_value(&pnt, PntEntityKind::ProductionPNT, &allowlist);
    assert!(
        ok_rep.valid,
        "valid ProductionPNT rejected: {:?}",
        ok_rep.errors
    );
    assert_eq!(ok_rep.schema_version, "craftbio-pnt/1.1");

    // Mutating purchasing_enabled, shipping_enabled, wet_execution_enabled, or compliance_gate must fail
    for flag in [
        "purchasing_enabled",
        "shipping_enabled",
        "wet_execution_enabled",
    ] {
        let mut bad = pnt.clone();
        bad["order_specification"][flag] = json!(true);
        let rep = validate_entity_value(&bad, PntEntityKind::ProductionPNT, &allowlist);
        assert!(!rep.valid, "expected failure when {flag}=true");
        assert!(
            rep.errors
                .iter()
                .any(|e| e.code == "PURCHASE_GUARD_VIOLATION"),
            "missing PURCHASE_GUARD_VIOLATION for {flag}: {:?}",
            rep.errors
        );
    }

    let mut bad_cg = pnt.clone();
    bad_cg["compliance_gate"]["allowed"] = json!(false);
    let rep_cg = validate_entity_value(&bad_cg, PntEntityKind::ProductionPNT, &allowlist);
    assert!(!rep_cg.valid);
    assert!(
        rep_cg
            .errors
            .iter()
            .any(|e| e.code == "COMPLIANCE_GATE_BLOCKED")
    );

    let mut bad_coa = pnt;
    bad_coa["qc_and_coa"]["coa_status"] = json!("simulated_pass");
    let rep_coa = validate_entity_value(&bad_coa, PntEntityKind::ProductionPNT, &allowlist);
    assert!(!rep_coa.valid);
    Ok(())
}

#[test]
fn validates_wp10_campaign_state_v12_and_blocks_guardrail_violations()
-> Result<(), Box<dyn std::error::Error>> {
    let allowlist = HumanTargetAllowlist::load_default()?;
    let state_path = repo_root().join("orchestration/wp10/campaign_state.json");
    let raw = std::fs::read_to_string(&state_path)?;
    let state: Value = serde_json::from_str(&raw)?;

    let ok_rep = validate_entity_value(&state, PntEntityKind::CampaignState, &allowlist);
    assert!(
        ok_rep.valid,
        "valid CampaignState v1.2 rejected: {:?}",
        ok_rep.errors
    );
    assert_eq!(ok_rep.schema_version, "craftbio-pnt/1.2");

    for flag in [
        "purchasing_enabled",
        "shipping_enabled",
        "wet_execution_enabled",
        "regulatory_submission_enabled",
    ] {
        let mut bad = state.clone();
        bad["guardrails"][flag] = json!(true);
        let rep = validate_entity_value(&bad, PntEntityKind::CampaignState, &allowlist);
        assert!(!rep.valid, "expected failure when guardrails.{flag}=true");
        assert!(
            rep.errors
                .iter()
                .any(|e| e.code == "PURCHASE_GUARD_VIOLATION")
        );
    }

    let mut bad_scope = state;
    bad_scope["pilots"][0]["human_target"] = json!("NONEXISTENT_GENE");
    let rep_scope = validate_entity_value(&bad_scope, PntEntityKind::CampaignState, &allowlist);
    assert!(!rep_scope.valid);
    assert!(
        rep_scope
            .errors
            .iter()
            .any(|e| e.code == "TARGET_OUT_OF_SCOPE")
    );
    Ok(())
}

#[test]
fn validates_wp11_contract_envelope_parity_and_tamper_detection()
-> Result<(), Box<dyn std::error::Error>> {
    let allowlist = HumanTargetAllowlist::load_default()?;
    let env_path = repo_root().join("interoperability/wp11/handoff_wp12.json");
    let raw = std::fs::read_to_string(&env_path)?;
    let env_val: Value = serde_json::from_str(&raw)?;

    let ok_rep = validate_entity_value(&env_val, PntEntityKind::ContractEnvelope, &allowlist);
    assert!(
        ok_rep.valid,
        "valid ContractEnvelope rejected: {:?}",
        ok_rep.errors
    );
    assert_eq!(ok_rep.schema_version, "craftbio-contract/1.0");

    // 1-byte tamper in payload must trigger HASH_MISMATCH
    let mut tampered = env_val.clone();
    tampered["uncertainty"]["summary"] = json!("tampered uncertainty summary");
    let rep_tamper = validate_entity_value(&tampered, PntEntityKind::ContractEnvelope, &allowlist);
    assert!(!rep_tamper.valid);
    assert!(rep_tamper.errors.iter().any(|e| e.code == "HASH_MISMATCH"));

    // Enabling purchasing_enabled must trigger PURCHASE_GUARD_VIOLATION
    let mut bad_guard = env_val.clone();
    bad_guard["guardrails"]["purchasing_enabled"] = json!(true);
    let rep_guard = validate_entity_value(&bad_guard, PntEntityKind::ContractEnvelope, &allowlist);
    assert!(!rep_guard.valid);
    assert!(
        rep_guard
            .errors
            .iter()
            .any(|e| e.code == "PURCHASE_GUARD_VIOLATION")
    );

    // Out-of-scope target must trigger TARGET_OUT_OF_SCOPE
    let mut bad_target = env_val;
    bad_target["scope"]["human_targets"] = json!(["NONEXISTENT_GENE"]);
    let rep_target =
        validate_entity_value(&bad_target, PntEntityKind::ContractEnvelope, &allowlist);
    assert!(!rep_target.valid);
    assert!(
        rep_target
            .errors
            .iter()
            .any(|e| e.code == "TARGET_OUT_OF_SCOPE")
    );
    Ok(())
}
