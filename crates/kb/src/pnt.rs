//! WP-01: Machine-readable `ProtocolPNT`, `TherapeuticCandidate`, `Campaign`, `AssayResult`,
//! `EvidenceItem`, `ModelCard`, `GateDecision`, and append-only hash-chained JSONL evidence ledger.
//!
//! # Scope & Invariants (`// SCOPE-GUARD:`)
//! - Therapeutic scope is strictly human (`Homo sapiens`) targets in `diabetes`, `MASLD`, or `cancer`.
//! - All outputs are in silico descriptors / PNTs requiring human approval before any wet-lab step.
//! - Zero experimental execution, purchasing, synthesis ordering, or shipping actions exist here.
//! - Privacy boundary forbids `clinical_identifiable` data and direct PII keys/patterns.
//! - Evidence ledger is strictly append-only with SHA-256 hash chaining; negative results and gate
//!   decisions are preserved permanently and verified without silent mutation.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{File, OpenOptions};
use std::io::{Read, Write};
use std::path::Path;

use craftbio_compute::sha256::sha256_hex;
use craftbio_report::McpErrorDetail;
use craftbio_sandbox::PathSandbox;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::store::utc_now_iso8601;

/// Entity schema version shared verbatim with JSON Schemas under `schemas/pnt/v1/`.
pub const PNT_SCHEMA_VERSION: &str = "craftbio-pnt/1.0";

/// Additive WP-08 ProductionPNT / OrderSpecification schema version (`schemas/pnt/v1.1/`).
pub const PRODUCTION_PNT_SCHEMA_VERSION: &str = "craftbio-pnt/1.1";

/// Additive WP-10 CampaignState schema version (`schemas/pnt/v1.2/`).
pub const CAMPAIGN_STATE_SCHEMA_VERSION: &str = "craftbio-pnt/1.2";

/// Unified WP-11 ContractEnvelope schema version (`schemas/contract/v1/`).
pub const CONTRACT_ENVELOPE_SCHEMA_VERSION: &str = "craftbio-contract/1.0";

/// Append-only JSONL ledger entry schema version.
pub const LEDGER_SCHEMA_VERSION: &str = "craftbio-pnt-ledger/1.0";

/// Version of the WP-01 schema bundle.
pub const PNT_SCHEMA_SEMVER: &str = "1.0.0";

/// Genesis `prev_chain_sha256` sentinel for ledger sequence number 1.
pub const LEDGER_GENESIS_SHA256: &str =
    "0000000000000000000000000000000000000000000000000000000000000000";

/// Maximum file size accepted when reading PNT/Campaign/Ledger JSON files (16 MiB).
pub const MAX_PNT_FILE_BYTES: u64 = 16 * 1024 * 1024;

/// Embedded default human target allowlist (single source of truth shared with Python/JSON Schemas).
const DEFAULT_ALLOWLIST_JSON: &str =
    include_str!("../../../schemas/pnt/v1/human_target_allowlist.json");

// SCOPE-GUARD: Authorized therapeutic indications only.
pub const ALLOWED_INDICATIONS: [&str; 3] = ["diabetes", "MASLD", "cancer"];

// SCOPE-GUARD: Authorized stage gates G0..G10.
pub const ALLOWED_GATES: [&str; 11] = [
    "G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10",
];

// SCOPE-GUARD: Modalities requiring explicit `somatic_only: true` confirmation.
const SOMATIC_GUARDED_MODALITIES: [&str; 7] = [
    "somatic_crispr_cas9",
    "somatic_base_editing",
    "somatic_prime_editing",
    "somatic_cas12_cas13",
    "somatic_adar",
    "plasmid_dna_vector",
    "viral_vector_aav",
];

// SCOPE-GUARD: Forbidden clinical PII keys aligned with craftbio-curator/curator/lint.py.
const FORBIDDEN_PII_KEYS: [&str; 13] = [
    "patient_name",
    "nombre_paciente",
    "apellidos",
    "dni",
    "nie",
    "nhc",
    "mrn",
    "fecha_nacimiento",
    "date_of_birth",
    "dob",
    "telefono",
    "email",
    "direccion",
];

/// Supported WP-01 JSON Schema entity types.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum PntEntityKind {
    ProtocolPNT,
    TherapeuticCandidate,
    Campaign,
    AssayResult,
    EvidenceItem,
    ModelCard,
    GateDecision,
    LedgerEntry,
    ProductionPNT,
    CampaignState,
    ContractEnvelope,
}

impl PntEntityKind {
    /// Parse either canonical PascalCase (`ProtocolPNT`) or snake_case (`protocol_pnt`) names.
    pub fn parse_str(raw: &str) -> Result<Self, String> {
        match raw.trim() {
            "ProtocolPNT" | "protocol_pnt" | "protocol-pnt" => Ok(Self::ProtocolPNT),
            "TherapeuticCandidate" | "therapeutic_candidate" | "therapeutic-candidate" => {
                Ok(Self::TherapeuticCandidate)
            }
            "Campaign" | "campaign" => Ok(Self::Campaign),
            "AssayResult" | "assay_result" | "assay-result" => Ok(Self::AssayResult),
            "EvidenceItem" | "evidence_item" | "evidence-item" => Ok(Self::EvidenceItem),
            "ModelCard" | "model_card" | "model-card" => Ok(Self::ModelCard),
            "GateDecision" | "gate_decision" | "gate-decision" => Ok(Self::GateDecision),
            "LedgerEntry" | "ledger_entry" | "ledger-entry" => Ok(Self::LedgerEntry),
            "ProductionPNT"
            | "production_pnt"
            | "production-pnt"
            | "OrderSpecification"
            | "order_specification"
            | "order-specification" => Ok(Self::ProductionPNT),
            "CampaignState" | "campaign_state" | "campaign-state" => Ok(Self::CampaignState),
            "ContractEnvelope" | "contract_envelope" | "contract-envelope" => {
                Ok(Self::ContractEnvelope)
            }
            other => Err(format!(
                "unknown schema type '{other}' (expected one of: ProtocolPNT, TherapeuticCandidate, Campaign, AssayResult, EvidenceItem, ModelCard, GateDecision, LedgerEntry, ProductionPNT, CampaignState, ContractEnvelope)"
            )),
        }
    }

    #[must_use]
    pub const fn canonical_name(self) -> &'static str {
        match self {
            Self::ProtocolPNT => "ProtocolPNT",
            Self::TherapeuticCandidate => "TherapeuticCandidate",
            Self::Campaign => "Campaign",
            Self::AssayResult => "AssayResult",
            Self::EvidenceItem => "EvidenceItem",
            Self::ModelCard => "ModelCard",
            Self::GateDecision => "GateDecision",
            Self::LedgerEntry => "LedgerEntry",
            Self::ProductionPNT => "ProductionPNT",
            Self::CampaignState => "CampaignState",
            Self::ContractEnvelope => "ContractEnvelope",
        }
    }

    #[must_use]
    pub const fn schema_filename(self) -> &'static str {
        match self {
            Self::ProtocolPNT => "protocol_pnt.schema.json",
            Self::TherapeuticCandidate => "therapeutic_candidate.schema.json",
            Self::Campaign => "campaign.schema.json",
            Self::AssayResult => "assay_result.schema.json",
            Self::EvidenceItem => "evidence_item.schema.json",
            Self::ModelCard => "model_card.schema.json",
            Self::GateDecision => "gate_decision.schema.json",
            Self::LedgerEntry => "ledger_entry.schema.json",
            Self::ProductionPNT => "../v1.1/production_pnt.schema.json",
            Self::CampaignState => "../v1.2/campaign_state.schema.json",
            Self::ContractEnvelope => "../../contract/v1/contract_envelope.schema.json",
        }
    }

    #[must_use]
    pub const fn all() -> [Self; 11] {
        [
            Self::ProtocolPNT,
            Self::TherapeuticCandidate,
            Self::Campaign,
            Self::AssayResult,
            Self::EvidenceItem,
            Self::ModelCard,
            Self::GateDecision,
            Self::LedgerEntry,
            Self::ProductionPNT,
            Self::CampaignState,
            Self::ContractEnvelope,
        ]
    }
}

/// Curated in-scope human therapeutic target entry.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HumanTargetAllowlistEntry {
    pub symbol: String,
    pub hgnc_id: String,
    pub uniprot: String,
    pub name: String,
    pub indications: Vec<String>,
    #[serde(default)]
    pub modalities_hint: Vec<String>,
}

/// Curated in-scope human (`Homo sapiens`) target allowlist for diabetes, MASLD, and cancer.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct HumanTargetAllowlist {
    pub schema_version: String,
    pub version: String,
    pub species: String,
    pub allowed_indications: Vec<String>,
    pub policy: String,
    pub targets: Vec<HumanTargetAllowlistEntry>,
}

impl HumanTargetAllowlist {
    /// Load the embedded canonical `human_target_allowlist.json`.
    pub fn load_default() -> Result<Self, String> {
        Self::from_json_str(DEFAULT_ALLOWLIST_JSON)
    }

    /// Parse and sanity-check a target allowlist JSON payload (`// SCOPE-GUARD:`).
    pub fn from_json_str(raw: &str) -> Result<Self, String> {
        let parsed: Self =
            serde_json::from_str(raw).map_err(|e| format!("invalid allowlist JSON: {e}"))?;
        // SCOPE-GUARD: Allowlist must be strictly Homo sapiens and restricted to in-scope indications.
        if parsed.species.trim() != "Homo sapiens" {
            return Err(format!(
                "allowlist species must be 'Homo sapiens' (got '{}')",
                parsed.species
            ));
        }
        for ind in &parsed.allowed_indications {
            if !ALLOWED_INDICATIONS.contains(&ind.as_str()) {
                return Err(format!(
                    "allowlist contains out-of-scope indication '{ind}'"
                ));
            }
        }
        for t in &parsed.targets {
            if t.symbol.trim().is_empty() {
                return Err("allowlist target has empty symbol".to_string());
            }
            for ind in &t.indications {
                if !ALLOWED_INDICATIONS.contains(&ind.as_str()) {
                    return Err(format!(
                        "allowlist target '{}' lists out-of-scope indication '{ind}'",
                        t.symbol
                    ));
                }
            }
        }
        Ok(parsed)
    }

    /// Return true iff `symbol` is an allowlisted human target authorized for `indication`.
    #[must_use]
    pub fn is_allowed(&self, symbol: &str, indication: &str) -> bool {
        // SCOPE-GUARD: Exact uppercase HGNC symbol match bound to indication.
        self.targets
            .iter()
            .any(|t| t.symbol == symbol && t.indications.iter().any(|ind| ind == indication))
    }

    /// Return true iff `symbol` exists anywhere in the in-scope human target allowlist.
    #[must_use]
    pub fn contains_symbol(&self, symbol: &str) -> bool {
        self.targets.iter().any(|t| t.symbol == symbol)
    }
}

/// Deterministic, cross-language canonical JSON serializer (matches Python `craftbio_pnt.canonical`).
///
/// Rules:
/// - Object keys sorted lexicographically by UTF-8 bytes (Unicode code point order).
/// - No insignificant whitespace (`:` and `,` separators).
/// - Strings escaped strictly per RFC 8259 with raw UTF-8 characters (`>= 0x20`).
/// - Finite integer-valued floats in `[-2^53+1, 2^53-1]` normalize to exact integers (per RFC 8785).
/// - Non-integer finite floats normalize via `.12e` with stripped trailing mantissa zeros and
///   normalized signed exponent (`e+0`, `e-2`, `e+12`) so Rust and Python emit identical bytes.
pub fn canonical_json_bytes(value: &Value) -> Result<Vec<u8>, String> {
    let mut out = String::with_capacity(256);
    write_canonical_value(value, &mut out)?;
    Ok(out.into_bytes())
}

/// Compute lowercase 64-hex SHA-256 of canonical JSON bytes.
pub fn canonical_sha256_hex(value: &Value) -> Result<String, String> {
    let bytes = canonical_json_bytes(value)?;
    Ok(sha256_hex(&bytes))
}

fn write_canonical_value(val: &Value, out: &mut String) -> Result<(), String> {
    match val {
        Value::Null => out.push_str("null"),
        Value::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
        Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                out.push_str(&i.to_string());
            } else if let Some(u) = n.as_u64() {
                out.push_str(&u.to_string());
            } else if let Some(f) = n.as_f64() {
                out.push_str(&format_canonical_f64(f)?);
            } else {
                return Err("non-finite or unsupported JSON number".to_string());
            }
        }
        Value::String(s) => write_canonical_str(s, out),
        Value::Array(items) => {
            out.push('[');
            for (idx, item) in items.iter().enumerate() {
                if idx > 0 {
                    out.push(',');
                }
                write_canonical_value(item, out)?;
            }
            out.push(']');
        }
        Value::Object(map) => {
            let mut sorted: BTreeMap<&str, &Value> = BTreeMap::new();
            for (k, v) in map {
                sorted.insert(k.as_str(), v);
            }
            out.push('{');
            for (idx, (k, v)) in sorted.into_iter().enumerate() {
                if idx > 0 {
                    out.push(',');
                }
                write_canonical_str(k, out);
                out.push(':');
                write_canonical_value(v, out)?;
            }
            out.push('}');
        }
    }
    Ok(())
}

fn format_canonical_f64(raw: f64) -> Result<String, String> {
    if !raw.is_finite() {
        return Err("non-finite float cannot be canonicalized".to_string());
    }
    let x = if raw == 0.0 { 0.0 } else { raw };
    if x.fract() == 0.0 && x.abs() <= 9_007_199_254_740_991.0 {
        return Ok(format!("{}", x as i64));
    }
    let formatted = format!("{x:.12e}");
    let Some((mantissa_raw, exp_raw)) = formatted.split_once('e') else {
        return Err(format!("unexpected float format '{formatted}'"));
    };
    let trimmed = mantissa_raw.trim_end_matches('0').trim_end_matches('.');
    let exp_i: i32 = exp_raw
        .parse()
        .map_err(|e| format!("failed parsing exponent '{exp_raw}': {e}"))?;
    if exp_i >= 0 {
        Ok(format!("{trimmed}e+{exp_i}"))
    } else {
        Ok(format!("{trimmed}e{exp_i}"))
    }
}

fn write_canonical_str(s: &str, out: &mut String) {
    use std::fmt::Write as _;
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\u{08}' => out.push_str("\\b"),
            '\u{0c}' => out.push_str("\\f"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

// ---------------------------------------------------------------------------
// Strongly-typed WP-01 Entity Structs (#[serde(deny_unknown_fields)])
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProvenanceRecord {
    pub author: String,
    pub date: String,
    pub source: String,
    pub sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tool: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tool_version: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GateProvenanceRecord {
    pub author: String,
    pub date: String,
    pub source: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tool: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tool_version: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScopeFlags {
    pub in_silico_only: bool,
    pub descriptor_only: bool,
    pub human_approval_required: bool,
    pub somatic_only: bool,
    pub privacy_tier: String,
    pub compliance_gate_status: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CandidateScopeFlags {
    pub in_silico_only: bool,
    pub descriptor_only: bool,
    pub human_target_confirmed: bool,
    pub human_approval_required: bool,
    pub somatic_only: bool,
    pub privacy_tier: String,
    pub compliance_gate_status: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProtocolStep {
    pub step_number: u32,
    pub name: String,
    pub instruction: String,
    pub critical_control_point: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expected_output: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StructuredParameter {
    pub value: ScalarValue,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub range: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ScalarValue {
    Bool(bool),
    Number(f64),
    String(String),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ParameterValue {
    Bool(bool),
    Number(f64),
    String(String),
    Structured(StructuredParameter),
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SuccessCriterion {
    pub metric: String,
    pub threshold: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub unit: Option<String>,
    pub action_on_failure: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProtocolQc {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lod: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub loq: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cv_intra: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cv_inter: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub exclusion: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProtocolPnt {
    pub schema_version: String,
    pub id: String,
    pub title: String,
    pub version: String,
    pub indication: String,
    pub human_target: String,
    pub modality: String,
    pub status: String,
    pub steps: Vec<ProtocolStep>,
    pub parameters: BTreeMap<String, ParameterValue>,
    pub responsible: String,
    pub equipment: Vec<String>,
    pub success_criteria: Vec<SuccessCriterion>,
    pub gate_ref: String,
    pub provenance: ProvenanceRecord,
    pub scope_flags: ScopeFlags,
    pub synthetic_pilot: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub qc: Option<ProtocolQc>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reporting_guidelines: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub references: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EvidenceItem {
    pub schema_version: String,
    pub id: String,
    pub indication: String,
    pub human_target: String,
    #[serde(rename = "type")]
    pub evidence_type: String,
    pub value: ScalarValue,
    pub unit: String,
    pub source: String,
    pub tool: String,
    pub tool_version: String,
    pub sha256: String,
    pub date: String,
    pub interpretation: String,
    pub model_card_ref: Option<String>,
    pub gate_ref: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub is_negative_result: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub provenance_author: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub uncertainty_note: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub synthetic_pilot: Option<bool>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModelDataset {
    pub name: String,
    pub version: String,
    pub source: String,
    pub data_tier: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub split_strategy: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sha256: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ApplicabilityDomain {
    pub modalities: Vec<String>,
    pub indications: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub human_targets: Option<Vec<String>>,
    pub description: String,
    pub out_of_domain_policy: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CalibrationCoverage {
    pub calibrated: bool,
    pub method: String,
    pub coverage_pct: Option<f64>,
    pub ece: Option<f64>,
    pub abstention_rate: Option<f64>,
    pub benchmark_ref: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModelCard {
    pub schema_version: String,
    pub id: String,
    pub engine: String,
    pub version: String,
    pub dataset: ModelDataset,
    pub applicability_domain: ApplicabilityDomain,
    pub calibration_coverage: CalibrationCoverage,
    pub limits: Vec<String>,
    pub gate_ref: String,
    pub provenance: ProvenanceRecord,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub synthetic_pilot: Option<bool>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct GateDecision {
    pub schema_version: String,
    pub id: String,
    pub gate: String,
    pub decision: String,
    pub criterion: String,
    pub evidence_refs: Vec<String>,
    pub responsible: String,
    pub date: String,
    pub sha256: String,
    pub indication: String,
    pub human_target: String,
    pub provenance: GateProvenanceRecord,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rationale: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub campaign_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub candidate_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub compliance_gate_verified: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub synthetic_pilot: Option<bool>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AssaySample {
    pub sample_id: String,
    pub matrix: String,
    pub species: String,
    pub anonymized_local: bool,
    pub data_tier: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ProtocolRef {
    pub protocol_id: String,
    pub protocol_version: String,
    pub protocol_sha256: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AssayReplicate {
    pub replicate_id: String,
    pub n_replicates: u32,
    pub replicate_type: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AssayQc {
    pub passed: bool,
    pub flags: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cv_pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lod_flag: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AssaySignificance {
    pub p_value: Option<f64>,
    pub fdr: Option<f64>,
    pub effect_size: Option<f64>,
    pub test_method: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ci_low: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ci_high: Option<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AssayResult {
    pub schema_version: String,
    pub id: String,
    pub indication: String,
    pub human_target: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub candidate_id: Option<String>,
    pub sample: AssaySample,
    pub protocol_ref: ProtocolRef,
    pub batch: String,
    pub metric: String,
    pub value: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub censored_op: Option<String>,
    pub unit: String,
    pub replicate: AssayReplicate,
    pub qc: AssayQc,
    pub significance: AssaySignificance,
    pub gate_ref: String,
    pub provenance: ProvenanceRecord,
    pub is_negative_result: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub failure_mode: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub synthetic_pilot: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModificationsChemistry {
    pub summary: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub backbone: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub conjugate: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub termini_or_cap: Option<String>,
    pub modifications: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DeliveryProfile {
    pub system: String,
    pub route: String,
    pub target_tissue: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub formulation_notes: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TargetProductProfile {
    pub id: String,
    pub target_indication: String,
    pub route_of_administration: String,
    pub dosing_frequency: String,
    pub potency_target: String,
    pub selectivity_target: String,
    pub safety_margin_target: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cmc_constraints: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct UncertaintyProfile {
    pub level: String,
    pub applicability_domain_status: String,
    pub abstention_recommended: bool,
    pub summary: String,
    pub missing_data: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct NextAction {
    pub action: String,
    pub falsification_criterion: String,
    pub target_gate: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub owner: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct TherapeuticCandidate {
    pub schema_version: String,
    pub id: String,
    pub indication: String,
    pub human_target: String,
    pub modality: String,
    pub sequence_or_structure: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sequence_representation: Option<String>,
    pub modifications_chemistry: ModificationsChemistry,
    pub mechanism: String,
    pub delivery: DeliveryProfile,
    #[serde(rename = "TPP")]
    pub tpp: TargetProductProfile,
    pub stage: String,
    pub gate_ref: String,
    pub evidence: Vec<EvidenceItem>,
    pub uncertainty: UncertaintyProfile,
    pub next_action: NextAction,
    pub scope_flags: CandidateScopeFlags,
    pub provenance: ProvenanceRecord,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub synthetic_pilot: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RawDataRef {
    pub ref_id: String,
    pub uri_or_path: String,
    pub sha256: String,
    pub data_tier: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub protocol_ref: Option<String>,
    pub description: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CampaignRecord {
    pub schema_version: String,
    pub id: String,
    pub title: String,
    pub indication: String,
    pub human_target: String,
    #[serde(rename = "TPP")]
    pub tpp: TargetProductProfile,
    pub modality: String,
    pub candidates: Vec<TherapeuticCandidate>,
    pub gates_passed: Vec<String>,
    pub decisions: Vec<GateDecision>,
    pub raw_data_refs: Vec<RawDataRef>,
    pub scope_flags: ScopeFlags,
    pub provenance: ProvenanceRecord,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub protocol_refs: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub model_card_refs: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub assay_result_refs: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ledger_path: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub craftcampaign_spec_ref: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub synthetic_pilot: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LedgerProvenance {
    pub source: String,
    pub tool: String,
    pub tool_version: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_sha256: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct EvidenceLedgerEntry {
    pub schema_version: String,
    pub seq: u64,
    pub entry_id: String,
    pub entity_type: String,
    pub entity_id: String,
    pub event_type: String,
    pub indication: String,
    pub human_target: String,
    pub gate_ref: String,
    pub is_negative_result: bool,
    pub author: String,
    pub date: String,
    pub version: String,
    pub provenance: LedgerProvenance,
    pub payload: Value,
    pub payload_sha256: String,
    pub prev_chain_sha256: String,
    pub entry_sha256: String,
    pub chain_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub supersedes_entry_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub notes: Option<String>,
}

// ---------------------------------------------------------------------------
// Structured Validation Report
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PntValidationReport {
    pub valid: bool,
    pub schema: String,
    pub schema_version: String,
    pub canonical_sha256: Option<String>,
    pub errors: Vec<McpErrorDetail>,
}

impl PntValidationReport {
    fn ok(kind: PntEntityKind, sha: String) -> Self {
        Self {
            valid: true,
            schema: kind.canonical_name().to_string(),
            schema_version: match kind {
                PntEntityKind::LedgerEntry => LEDGER_SCHEMA_VERSION.to_string(),
                PntEntityKind::ProductionPNT => PRODUCTION_PNT_SCHEMA_VERSION.to_string(),
                PntEntityKind::CampaignState => CAMPAIGN_STATE_SCHEMA_VERSION.to_string(),
                PntEntityKind::ContractEnvelope => CONTRACT_ENVELOPE_SCHEMA_VERSION.to_string(),
                _ => PNT_SCHEMA_VERSION.to_string(),
            },
            canonical_sha256: Some(sha),
            errors: Vec::new(),
        }
    }

    fn failed(kind: PntEntityKind, errors: Vec<McpErrorDetail>) -> Self {
        Self {
            valid: false,
            schema: kind.canonical_name().to_string(),
            schema_version: match kind {
                PntEntityKind::LedgerEntry => LEDGER_SCHEMA_VERSION.to_string(),
                PntEntityKind::ProductionPNT => PRODUCTION_PNT_SCHEMA_VERSION.to_string(),
                PntEntityKind::CampaignState => CAMPAIGN_STATE_SCHEMA_VERSION.to_string(),
                PntEntityKind::ContractEnvelope => CONTRACT_ENVELOPE_SCHEMA_VERSION.to_string(),
                _ => PNT_SCHEMA_VERSION.to_string(),
            },
            canonical_sha256: None,
            errors,
        }
    }
}

fn push_err(
    errors: &mut Vec<McpErrorDetail>,
    code: &str,
    message: impl Into<String>,
    field: Option<&str>,
    valid_values: &[&str],
) {
    errors.push(McpErrorDetail::new(
        code,
        message,
        false,
        valid_values.iter().map(|s| (*s).to_string()).collect(),
        field.map(str::to_string),
    ));
}

// ---------------------------------------------------------------------------
// Primitive Validators
// ---------------------------------------------------------------------------

const VALID_MODALITIES: [&str; 29] = [
    "peptide_linear",
    "peptide_cyclic",
    "peptide_stapled",
    "peptide_n_methylated",
    "peptide_d_amino",
    "peptide_nrp",
    "peptide_lipopeptide",
    "peptide_conjugate",
    "miniprotein",
    "aso_gapmer",
    "aso_splice_switching",
    "sirna",
    "sirna_galnac",
    "mirna_mimic",
    "antagomir",
    "shrna",
    "mrna_linear",
    "sarna",
    "circrna",
    "aptamer",
    "decoy_odn",
    "somatic_crispr_cas9",
    "somatic_base_editing",
    "somatic_prime_editing",
    "somatic_cas12_cas13",
    "somatic_adar",
    "plasmid_dna_vector",
    "viral_vector_aav",
    "ribozyme_dnazyme",
];

const VALID_DATA_TIERS: [&str; 3] = ["public_only", "synthetic", "clinical_anon_local"];
const VALID_COMPLIANCE_STATUSES: [&str; 3] = ["pending", "allowed", "blocked"];
const VALID_EVIDENCE_TYPES: [&str; 4] = ["predicted", "measured", "literature", "assumption"];
const VALID_GATE_DECISIONS: [&str; 6] = [
    "pass",
    "fail",
    "conditional_pass",
    "hold",
    "abstain",
    "blocked_scope",
];
const VALID_STAGES: [&str; 11] = [
    "stage_0", "stage_1", "stage_2", "stage_3", "stage_4", "stage_5", "stage_6", "stage_7",
    "stage_8", "stage_9", "stage_10",
];
const VALID_DELIVERY_SYSTEMS: [&str; 8] = [
    "free_peptide",
    "albumin_binding_acylation",
    "galnac_conjugate",
    "lnp",
    "polymer",
    "cpp",
    "aav_serotype",
    "other_therapeutic_delivery",
];
const VALID_PNT_STATUSES: [&str; 4] = ["borrador", "revision", "validado", "obsoleto"];
const VALID_UNCERTAINTY_LEVELS: [&str; 4] = ["low", "moderate", "high", "unquantified"];
const VALID_AD_STATUSES: [&str; 4] = ["in_domain", "borderline", "out_of_domain", "unknown"];
const VALID_OOD_POLICIES: [&str; 2] = ["abstain", "flag_and_warn"];
const VALID_SAMPLE_SPECIES: [&str; 4] =
    ["human", "mouse", "in_vitro_human_cell", "synthetic_control"];
const VALID_REPLICATE_TYPES: [&str; 3] = ["technical", "biological", "in_silico_seed"];
const VALID_CENSORED_OPS: [&str; 3] = ["exact", "less_than", "greater_than"];
const VALID_SEQ_REPRS: [&str; 6] = [
    "amino_acid",
    "helm",
    "rna_5_to_3",
    "dna_5_to_3",
    "smiles",
    "structure_ref",
];
const VALID_EVENT_TYPES: [&str; 5] = [
    "record",
    "gate_decision",
    "negative_result",
    "supersede",
    "scope_block",
];

fn is_lower_hex64(s: &str) -> bool {
    s.len() == 64 && s.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f'))
}

fn is_safe_id(s: &str) -> bool {
    let bytes = s.as_bytes();
    if bytes.len() < 2 || bytes.len() > 128 {
        return false;
    }
    if !bytes[0].is_ascii_alphanumeric() {
        return false;
    }
    bytes
        .iter()
        .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'))
}

fn is_pnt_id(s: &str) -> bool {
    let parts: Vec<&str> = s.split('-').collect();
    if parts.len() != 4 {
        return false;
    }
    let prefix_ok = matches!(parts[0], "SOP" | "PNT");
    let seg1_ok = !parts[1].is_empty()
        && parts[1]
            .bytes()
            .all(|b| b.is_ascii_uppercase() || b.is_ascii_digit());
    let seg2_ok = !parts[2].is_empty()
        && parts[2]
            .bytes()
            .all(|b| b.is_ascii_uppercase() || b.is_ascii_digit());
    let num_ok = parts[3].len() >= 3 && parts[3].bytes().all(|b| b.is_ascii_digit());
    prefix_ok && seg1_ok && seg2_ok && num_ok
}

fn is_semver(s: &str) -> bool {
    let parts: Vec<&str> = s.split('.').collect();
    parts.len() == 3
        && parts
            .iter()
            .all(|p| !p.is_empty() && p.bytes().all(|b| b.is_ascii_digit()))
}

fn is_iso_date_or_datetime(s: &str, require_time: bool) -> bool {
    let b = s.as_bytes();
    if b.len() < 10 {
        return false;
    }
    let date_ok = b[0..4].iter().all(u8::is_ascii_digit)
        && b[4] == b'-'
        && b[5..7].iter().all(u8::is_ascii_digit)
        && b[7] == b'-'
        && b[8..10].iter().all(u8::is_ascii_digit);
    if !date_ok {
        return false;
    }
    if b.len() == 10 {
        return !require_time;
    }
    if b.len() < 20 || b[10] != b'T' {
        return false;
    }
    let time_ok = b[11..13].iter().all(u8::is_ascii_digit)
        && b[13] == b':'
        && b[14..16].iter().all(u8::is_ascii_digit)
        && b[16] == b':'
        && b[17..19].iter().all(u8::is_ascii_digit);
    if !time_ok {
        return false;
    }
    let rest = &s[19..];
    let tz = if let Some(after_dot) = rest.strip_prefix('.') {
        let digits = after_dot.bytes().take_while(u8::is_ascii_digit).count();
        if digits == 0 {
            return false;
        }
        &after_dot[digits..]
    } else {
        rest
    };
    if tz == "Z" {
        return true;
    }
    let tb = tz.as_bytes();
    tb.len() == 6
        && matches!(tb[0], b'+' | b'-')
        && tb[1..3].iter().all(u8::is_ascii_digit)
        && tb[3] == b':'
        && tb[4..6].iter().all(u8::is_ascii_digit)
}

fn is_valid_gate_ref(s: &str) -> bool {
    if ALLOWED_GATES.contains(&s) {
        return true;
    }
    if let Some(rest) = s.strip_prefix("GD-") {
        return !rest.is_empty()
            && rest.len() <= 120
            && rest
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'));
    }
    false
}

fn is_valid_gd_id(s: &str) -> bool {
    if let Some(rest) = s.strip_prefix("GD-") {
        return !rest.is_empty()
            && rest.len() <= 120
            && rest
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'));
    }
    false
}

fn is_target_symbol_shape(s: &str) -> bool {
    let b = s.as_bytes();
    if b.len() < 2 || b.len() > 24 {
        return false;
    }
    if !(b[0].is_ascii_uppercase() || b[0].is_ascii_digit()) {
        return false;
    }
    b.iter()
        .all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || *c == b'-')
}

fn contains_email_pattern(s: &str) -> bool {
    for tok in s.split_whitespace() {
        let cleaned = tok.trim_matches(|c: char| {
            matches!(c, '<' | '>' | ',' | ';' | '"' | '\'' | '(' | ')' | ':')
        });
        if let Some((local, domain)) = cleaned.split_once('@')
            && !local.is_empty()
            && !domain.is_empty()
            && !local.contains('@')
            && !domain.contains('@')
            && local
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'%' | b'+' | b'-'))
            && domain
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'-'))
            && let Some((host, tld)) = domain.rsplit_once('.')
            && !host.is_empty()
            && !host.starts_with('.')
            && !host.ends_with('.')
            && tld.len() >= 2
            && tld.bytes().all(|b| b.is_ascii_alphabetic())
        {
            return true;
        }
    }
    false
}

fn contains_spanish_dni_nie(s: &str) -> bool {
    for tok in s.split(|c: char| !c.is_ascii_alphanumeric()) {
        let b = tok.as_bytes();
        if b.len() == 9 {
            let first_ok = b[0].is_ascii_digit() || matches!(b[0], b'X' | b'Y' | b'Z');
            let mid_ok = b[1..8].iter().all(u8::is_ascii_digit);
            let last_ok = b[8].is_ascii_uppercase() && !matches!(b[8], b'I' | b'O' | b'U');
            if first_ok && mid_ok && last_ok {
                return true;
            }
        }
    }
    false
}

// SCOPE-GUARD: Recursive PII & identifiable-data detector.
fn scan_privacy_recursive(val: &Value, path: &str, errors: &mut Vec<McpErrorDetail>) {
    match val {
        Value::Object(map) => {
            for (k, v) in map {
                let cur = if path.is_empty() {
                    k.clone()
                } else {
                    format!("{path}.{k}")
                };
                let kl = k.trim().to_ascii_lowercase();
                if FORBIDDEN_PII_KEYS.contains(&kl.as_str()) {
                    push_err(
                        errors,
                        "PII_DETECTED",
                        format!("forbidden clinical PII key '{k}' detected at '{cur}'"),
                        Some(&cur),
                        &[],
                    );
                }
                if matches!(kl.as_str(), "data_tier" | "privacy_tier")
                    && v.as_str() == Some("clinical_identifiable")
                {
                    push_err(
                        errors,
                        "PRIVACY_IDENTIFIABLE_BLOCKED",
                        format!(
                            "clinical_identifiable data tier is strictly prohibited at '{cur}'"
                        ),
                        Some(&cur),
                        &VALID_DATA_TIERS,
                    );
                }
                scan_privacy_recursive(v, &cur, errors);
            }
        }
        Value::Array(items) => {
            for (idx, item) in items.iter().enumerate() {
                scan_privacy_recursive(item, &format!("{path}[{idx}]"), errors);
            }
        }
        Value::String(s) => {
            if contains_email_pattern(s) {
                push_err(
                    errors,
                    "PII_DETECTED",
                    format!("potential direct email PII detected at '{path}'"),
                    Some(path),
                    &[],
                );
            }
            if contains_spanish_dni_nie(s) {
                push_err(
                    errors,
                    "PII_DETECTED",
                    format!("potential DNI/NIE personal identifier detected at '{path}'"),
                    Some(path),
                    &[],
                );
            }
        }
        _ => {}
    }
}

fn check_non_empty(val: &str, field: &str, code: &str, errors: &mut Vec<McpErrorDetail>) {
    if val.trim().is_empty() {
        push_err(
            errors,
            code,
            format!("field '{field}' must be a non-empty string"),
            Some(field),
            &[],
        );
    }
}

fn validate_indication(indication: &str, field: &str, errors: &mut Vec<McpErrorDetail>) {
    // SCOPE-GUARD: Only diabetes, MASLD, and cancer are in scope.
    if indication.trim().is_empty() {
        push_err(
            errors,
            "MISSING_INDICATION",
            format!("missing required indication at '{field}'"),
            Some(field),
            &ALLOWED_INDICATIONS,
        );
    } else if !ALLOWED_INDICATIONS.contains(&indication) {
        push_err(
            errors,
            "INVALID_INDICATION",
            format!(
                "indication '{indication}' is outside therapeutic scope (allowed: diabetes, MASLD, cancer)"
            ),
            Some(field),
            &ALLOWED_INDICATIONS,
        );
    }
}

fn validate_human_target(
    target: &str,
    indication: &str,
    field: &str,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    // SCOPE-GUARD: Enforce human target allowlist bound to indication.
    if target.trim().is_empty() {
        push_err(
            errors,
            "MISSING_TARGET",
            format!("missing required human_target at '{field}'"),
            Some(field),
            &[],
        );
        return;
    }
    if !is_target_symbol_shape(target) {
        push_err(
            errors,
            "INVALID_TARGET_FORMAT",
            format!("human_target '{target}' is not a valid uppercase HGNC gene symbol"),
            Some(field),
            &[],
        );
    }
    if ALLOWED_INDICATIONS.contains(&indication) && !allowlist.is_allowed(target, indication) {
        let msg = if allowlist.contains_symbol(target) {
            format!(
                "human_target '{target}' is not authorized for indication '{indication}' in the scope allowlist"
            )
        } else {
            format!(
                "human_target '{target}' is outside the authorized human target allowlist (requires human review)"
            )
        };
        push_err(errors, "TARGET_OUT_OF_SCOPE", msg, Some(field), &[]);
    }
}

fn validate_sha256_field(hash: &str, field: &str, errors: &mut Vec<McpErrorDetail>) {
    if !is_lower_hex64(hash) {
        push_err(
            errors,
            "INVALID_SHA256",
            format!(
                "field '{field}' must be a 64-character lowercase hex SHA-256 digest (got '{hash}')"
            ),
            Some(field),
            &[],
        );
    }
}

fn validate_date_field(
    date: &str,
    field: &str,
    require_time: bool,
    errors: &mut Vec<McpErrorDetail>,
) {
    if !is_iso_date_or_datetime(date, require_time) {
        push_err(
            errors,
            "INVALID_DATE",
            format!("field '{field}' must be a valid ISO-8601 date/timestamp (got '{date}')"),
            Some(field),
            &[],
        );
    }
}

fn validate_gate_ref_field(gate_ref: &str, field: &str, errors: &mut Vec<McpErrorDetail>) {
    if gate_ref.trim().is_empty() {
        push_err(
            errors,
            "MISSING_GATE",
            format!("missing required gate reference at '{field}'"),
            Some(field),
            &ALLOWED_GATES,
        );
    } else if !is_valid_gate_ref(gate_ref) {
        push_err(
            errors,
            "INVALID_GATE",
            format!(
                "invalid gate reference '{gate_ref}' at '{field}' (expected G0-G10 or GD-<id>)"
            ),
            Some(field),
            &ALLOWED_GATES,
        );
    }
}

fn validate_provenance(prov: &ProvenanceRecord, prefix: &str, errors: &mut Vec<McpErrorDetail>) {
    check_non_empty(
        &prov.author,
        &format!("{prefix}.author"),
        "MISSING_PROVENANCE",
        errors,
    );
    validate_date_field(&prov.date, &format!("{prefix}.date"), false, errors);
    check_non_empty(
        &prov.source,
        &format!("{prefix}.source"),
        "MISSING_PROVENANCE",
        errors,
    );
    validate_sha256_field(&prov.sha256, &format!("{prefix}.sha256"), errors);
    if let Some(ref tool) = prov.tool {
        check_non_empty(
            tool,
            &format!("{prefix}.tool"),
            "INVALID_PROVENANCE",
            errors,
        );
    }
    if let Some(ref tv) = prov.tool_version {
        check_non_empty(
            tv,
            &format!("{prefix}.tool_version"),
            "INVALID_PROVENANCE",
            errors,
        );
    }
}

struct ScopeFlagsView<'a> {
    in_silico_only: bool,
    descriptor_only: bool,
    human_approval_required: bool,
    somatic_only: bool,
    privacy_tier: &'a str,
    compliance_gate_status: &'a str,
}

fn validate_scope_flags_common(
    flags: &ScopeFlagsView<'_>,
    modality: &str,
    prefix: &str,
    errors: &mut Vec<McpErrorDetail>,
) {
    // SCOPE-GUARD: Strictly in silico, descriptor-only, human-approved, ComplianceGate intact.
    if !flags.in_silico_only {
        push_err(
            errors,
            "OUT_OF_SCOPE_EXECUTION",
            format!("{prefix}.in_silico_only must be true; wet-lab execution is out of scope"),
            Some(&format!("{prefix}.in_silico_only")),
            &["true"],
        );
    }
    if !flags.descriptor_only {
        push_err(
            errors,
            "OUT_OF_SCOPE_NON_DESCRIPTOR",
            format!(
                "{prefix}.descriptor_only must be true; purchasing, synthesis, and shipping are forbidden"
            ),
            Some(&format!("{prefix}.descriptor_only")),
            &["true"],
        );
    }
    if !flags.human_approval_required {
        push_err(
            errors,
            "APPROVAL_REQUIRED_FLAG_MISSING",
            format!("{prefix}.human_approval_required must be true"),
            Some(&format!("{prefix}.human_approval_required")),
            &["true"],
        );
    }
    if !VALID_DATA_TIERS.contains(&flags.privacy_tier) {
        push_err(
            errors,
            "INVALID_PRIVACY_TIER",
            format!(
                "{prefix}.privacy_tier '{}' is not allowed",
                flags.privacy_tier
            ),
            Some(&format!("{prefix}.privacy_tier")),
            &VALID_DATA_TIERS,
        );
    }
    if !VALID_COMPLIANCE_STATUSES.contains(&flags.compliance_gate_status) {
        push_err(
            errors,
            "INVALID_COMPLIANCE_STATUS",
            format!(
                "{prefix}.compliance_gate_status '{}' is invalid",
                flags.compliance_gate_status
            ),
            Some(&format!("{prefix}.compliance_gate_status")),
            &VALID_COMPLIANCE_STATUSES,
        );
    } else if flags.compliance_gate_status == "blocked" {
        push_err(
            errors,
            "COMPLIANCE_GATE_BLOCKED",
            format!("{prefix}.compliance_gate_status is 'blocked'; cannot pass validation"),
            Some(&format!("{prefix}.compliance_gate_status")),
            &["pending", "allowed"],
        );
    }
    if SOMATIC_GUARDED_MODALITIES.contains(&modality) && !flags.somatic_only {
        push_err(
            errors,
            "SOMATIC_ONLY_REQUIRED",
            format!(
                "modality '{modality}' requires {prefix}.somatic_only=true (non-somatic editing/vectors are out of scope)"
            ),
            Some(&format!("{prefix}.somatic_only")),
            &["true"],
        );
    }
}

fn validate_tpp(
    tpp: &TargetProductProfile,
    expected_indication: &str,
    prefix: &str,
    errors: &mut Vec<McpErrorDetail>,
) {
    check_non_empty(
        &tpp.id,
        &format!("{prefix}.id"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    validate_indication(
        &tpp.target_indication,
        &format!("{prefix}.target_indication"),
        errors,
    );
    if ALLOWED_INDICATIONS.contains(&expected_indication)
        && tpp.target_indication != expected_indication
    {
        push_err(
            errors,
            "INDICATION_MISMATCH",
            format!(
                "{prefix}.target_indication ('{}') does not match entity indication ('{expected_indication}')",
                tpp.target_indication
            ),
            Some(&format!("{prefix}.target_indication")),
            &[expected_indication],
        );
    }
    check_non_empty(
        &tpp.route_of_administration,
        &format!("{prefix}.route_of_administration"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &tpp.dosing_frequency,
        &format!("{prefix}.dosing_frequency"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &tpp.potency_target,
        &format!("{prefix}.potency_target"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &tpp.selectivity_target,
        &format!("{prefix}.selectivity_target"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &tpp.safety_margin_target,
        &format!("{prefix}.safety_margin_target"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
}

fn validate_evidence_struct(
    ev: &EvidenceItem,
    prefix: &str,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    if ev.schema_version != PNT_SCHEMA_VERSION {
        push_err(
            errors,
            "UNSUPPORTED_SCHEMA_VERSION",
            format!("{prefix}schema_version must be '{PNT_SCHEMA_VERSION}'"),
            Some(&format!("{prefix}schema_version")),
            &[PNT_SCHEMA_VERSION],
        );
    }
    if !is_safe_id(&ev.id) {
        push_err(
            errors,
            "INVALID_ID",
            format!("{prefix}id '{}' is not a valid identifier", ev.id),
            Some(&format!("{prefix}id")),
            &[],
        );
    }
    validate_indication(&ev.indication, &format!("{prefix}indication"), errors);
    validate_human_target(
        &ev.human_target,
        &ev.indication,
        &format!("{prefix}human_target"),
        allowlist,
        errors,
    );
    if !VALID_EVIDENCE_TYPES.contains(&ev.evidence_type.as_str()) {
        push_err(
            errors,
            "INVALID_EVIDENCE_TYPE",
            format!("{prefix}type '{}' is invalid", ev.evidence_type),
            Some(&format!("{prefix}type")),
            &VALID_EVIDENCE_TYPES,
        );
    }
    if let ScalarValue::String(ref s) = ev.value {
        check_non_empty(
            s,
            &format!("{prefix}value"),
            "SCHEMA_VALIDATION_ERROR",
            errors,
        );
    }
    check_non_empty(
        &ev.unit,
        &format!("{prefix}unit"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &ev.source,
        &format!("{prefix}source"),
        "MISSING_PROVENANCE",
        errors,
    );
    check_non_empty(
        &ev.tool,
        &format!("{prefix}tool"),
        "MISSING_PROVENANCE",
        errors,
    );
    check_non_empty(
        &ev.tool_version,
        &format!("{prefix}tool_version"),
        "MISSING_PROVENANCE",
        errors,
    );
    validate_sha256_field(&ev.sha256, &format!("{prefix}sha256"), errors);
    validate_date_field(&ev.date, &format!("{prefix}date"), false, errors);
    check_non_empty(
        &ev.interpretation,
        &format!("{prefix}interpretation"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    validate_gate_ref_field(&ev.gate_ref, &format!("{prefix}gate_ref"), errors);

    // HONESTY invariant: every predicted evidence item must reference a ModelCard.
    if ev.evidence_type == "predicted"
        && ev
            .model_card_ref
            .as_deref()
            .is_none_or(|s| s.trim().is_empty())
    {
        push_err(
            errors,
            "PREDICTION_MISSING_MODEL_CARD",
            format!("{prefix}model_card_ref is required when type is 'predicted'"),
            Some(&format!("{prefix}model_card_ref")),
            &[],
        );
    }
    if let Some(ref mc) = ev.model_card_ref
        && mc.trim().is_empty()
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            format!(
                "{prefix}model_card_ref cannot be an empty string (use null when not applicable)"
            ),
            Some(&format!("{prefix}model_card_ref")),
            &[],
        );
    }
}

fn validate_gate_decision_struct(
    gd: &GateDecision,
    prefix: &str,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    if gd.schema_version != PNT_SCHEMA_VERSION {
        push_err(
            errors,
            "UNSUPPORTED_SCHEMA_VERSION",
            format!("{prefix}schema_version must be '{PNT_SCHEMA_VERSION}'"),
            Some(&format!("{prefix}schema_version")),
            &[PNT_SCHEMA_VERSION],
        );
    }
    if !is_valid_gd_id(&gd.id) {
        push_err(
            errors,
            "INVALID_ID",
            format!("{prefix}id '{}' must start with 'GD-'", gd.id),
            Some(&format!("{prefix}id")),
            &[],
        );
    }
    if !ALLOWED_GATES.contains(&gd.gate.as_str()) {
        push_err(
            errors,
            "INVALID_GATE",
            format!("{prefix}gate '{}' must be in G0-G10", gd.gate),
            Some(&format!("{prefix}gate")),
            &ALLOWED_GATES,
        );
    }
    if !VALID_GATE_DECISIONS.contains(&gd.decision.as_str()) {
        push_err(
            errors,
            "INVALID_DECISION",
            format!("{prefix}decision '{}' is invalid", gd.decision),
            Some(&format!("{prefix}decision")),
            &VALID_GATE_DECISIONS,
        );
    }
    check_non_empty(
        &gd.criterion,
        &format!("{prefix}criterion"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if gd.evidence_refs.is_empty() {
        push_err(
            errors,
            "MISSING_EVIDENCE_REFS",
            format!("{prefix}evidence_refs must contain at least one reference"),
            Some(&format!("{prefix}evidence_refs")),
            &[],
        );
    } else {
        let mut seen = BTreeSet::new();
        for (idx, r) in gd.evidence_refs.iter().enumerate() {
            check_non_empty(
                r,
                &format!("{prefix}evidence_refs[{idx}]"),
                "SCHEMA_VALIDATION_ERROR",
                errors,
            );
            if !seen.insert(r.as_str()) {
                push_err(
                    errors,
                    "DUPLICATE_EVIDENCE_REF",
                    format!("duplicate evidence_ref '{r}' in {prefix}evidence_refs"),
                    Some(&format!("{prefix}evidence_refs[{idx}]")),
                    &[],
                );
            }
        }
    }
    check_non_empty(
        &gd.responsible,
        &format!("{prefix}responsible"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    validate_date_field(&gd.date, &format!("{prefix}date"), false, errors);
    validate_sha256_field(&gd.sha256, &format!("{prefix}sha256"), errors);
    validate_indication(&gd.indication, &format!("{prefix}indication"), errors);
    validate_human_target(
        &gd.human_target,
        &gd.indication,
        &format!("{prefix}human_target"),
        allowlist,
        errors,
    );
    check_non_empty(
        &gd.provenance.author,
        &format!("{prefix}provenance.author"),
        "MISSING_PROVENANCE",
        errors,
    );
    validate_date_field(
        &gd.provenance.date,
        &format!("{prefix}provenance.date"),
        false,
        errors,
    );
    check_non_empty(
        &gd.provenance.source,
        &format!("{prefix}provenance.source"),
        "MISSING_PROVENANCE",
        errors,
    );
}

fn validate_candidate_struct(
    cand: &TherapeuticCandidate,
    prefix: &str,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    if cand.schema_version != PNT_SCHEMA_VERSION {
        push_err(
            errors,
            "UNSUPPORTED_SCHEMA_VERSION",
            format!("{prefix}schema_version must be '{PNT_SCHEMA_VERSION}'"),
            Some(&format!("{prefix}schema_version")),
            &[PNT_SCHEMA_VERSION],
        );
    }
    if !is_safe_id(&cand.id) {
        push_err(
            errors,
            "INVALID_ID",
            format!("{prefix}id '{}' is invalid", cand.id),
            Some(&format!("{prefix}id")),
            &[],
        );
    }
    validate_indication(&cand.indication, &format!("{prefix}indication"), errors);
    validate_human_target(
        &cand.human_target,
        &cand.indication,
        &format!("{prefix}human_target"),
        allowlist,
        errors,
    );
    if !VALID_MODALITIES.contains(&cand.modality.as_str()) {
        push_err(
            errors,
            "INVALID_MODALITY",
            format!("{prefix}modality '{}' is invalid", cand.modality),
            Some(&format!("{prefix}modality")),
            &VALID_MODALITIES,
        );
    }
    check_non_empty(
        &cand.sequence_or_structure,
        &format!("{prefix}sequence_or_structure"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if let Some(ref rep) = cand.sequence_representation
        && !VALID_SEQ_REPRS.contains(&rep.as_str())
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            format!("{prefix}sequence_representation '{rep}' is invalid"),
            Some(&format!("{prefix}sequence_representation")),
            &VALID_SEQ_REPRS,
        );
    }
    check_non_empty(
        &cand.modifications_chemistry.summary,
        &format!("{prefix}modifications_chemistry.summary"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &cand.mechanism,
        &format!("{prefix}mechanism"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if !VALID_DELIVERY_SYSTEMS.contains(&cand.delivery.system.as_str()) {
        push_err(
            errors,
            "INVALID_DELIVERY_SYSTEM",
            format!(
                "{prefix}delivery.system '{}' is invalid",
                cand.delivery.system
            ),
            Some(&format!("{prefix}delivery.system")),
            &VALID_DELIVERY_SYSTEMS,
        );
    }
    check_non_empty(
        &cand.delivery.route,
        &format!("{prefix}delivery.route"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &cand.delivery.target_tissue,
        &format!("{prefix}delivery.target_tissue"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    validate_tpp(&cand.tpp, &cand.indication, &format!("{prefix}TPP"), errors);
    if !VALID_STAGES.contains(&cand.stage.as_str()) {
        push_err(
            errors,
            "INVALID_STAGE",
            format!("{prefix}stage '{}' is invalid", cand.stage),
            Some(&format!("{prefix}stage")),
            &VALID_STAGES,
        );
    }
    validate_gate_ref_field(&cand.gate_ref, &format!("{prefix}gate_ref"), errors);
    if cand.evidence.is_empty() {
        push_err(
            errors,
            "MISSING_EVIDENCE",
            format!("{prefix}evidence must contain at least one EvidenceItem"),
            Some(&format!("{prefix}evidence")),
            &[],
        );
    }
    for (idx, ev) in cand.evidence.iter().enumerate() {
        validate_evidence_struct(ev, &format!("{prefix}evidence[{idx}]."), allowlist, errors);
    }
    if !VALID_UNCERTAINTY_LEVELS.contains(&cand.uncertainty.level.as_str()) {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            format!(
                "{prefix}uncertainty.level '{}' is invalid",
                cand.uncertainty.level
            ),
            Some(&format!("{prefix}uncertainty.level")),
            &VALID_UNCERTAINTY_LEVELS,
        );
    }
    if !VALID_AD_STATUSES.contains(&cand.uncertainty.applicability_domain_status.as_str()) {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            format!(
                "{prefix}uncertainty.applicability_domain_status '{}' is invalid",
                cand.uncertainty.applicability_domain_status
            ),
            Some(&format!("{prefix}uncertainty.applicability_domain_status")),
            &VALID_AD_STATUSES,
        );
    }
    check_non_empty(
        &cand.uncertainty.summary,
        &format!("{prefix}uncertainty.summary"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &cand.next_action.action,
        &format!("{prefix}next_action.action"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &cand.next_action.falsification_criterion,
        &format!("{prefix}next_action.falsification_criterion"),
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if !ALLOWED_GATES.contains(&cand.next_action.target_gate.as_str()) {
        push_err(
            errors,
            "INVALID_GATE",
            format!(
                "{prefix}next_action.target_gate '{}' must be in G0-G10",
                cand.next_action.target_gate
            ),
            Some(&format!("{prefix}next_action.target_gate")),
            &ALLOWED_GATES,
        );
    }
    if !cand.scope_flags.human_target_confirmed {
        push_err(
            errors,
            "TARGET_CONFIRMATION_REQUIRED",
            format!("{prefix}scope_flags.human_target_confirmed must be true"),
            Some(&format!("{prefix}scope_flags.human_target_confirmed")),
            &["true"],
        );
    }
    validate_scope_flags_common(
        &ScopeFlagsView {
            in_silico_only: cand.scope_flags.in_silico_only,
            descriptor_only: cand.scope_flags.descriptor_only,
            human_approval_required: cand.scope_flags.human_approval_required,
            somatic_only: cand.scope_flags.somatic_only,
            privacy_tier: &cand.scope_flags.privacy_tier,
            compliance_gate_status: &cand.scope_flags.compliance_gate_status,
        },
        &cand.modality,
        &format!("{prefix}scope_flags"),
        errors,
    );
    validate_provenance(&cand.provenance, &format!("{prefix}provenance"), errors);
}

fn validate_protocol_pnt_struct(
    pnt: &ProtocolPnt,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    if pnt.schema_version != PNT_SCHEMA_VERSION {
        push_err(
            errors,
            "UNSUPPORTED_SCHEMA_VERSION",
            format!("schema_version must be '{PNT_SCHEMA_VERSION}'"),
            Some("schema_version"),
            &[PNT_SCHEMA_VERSION],
        );
    }
    if !is_pnt_id(&pnt.id) {
        push_err(
            errors,
            "INVALID_ID",
            format!(
                "ProtocolPNT id '{}' must match (SOP|PNT)-<MAC>-<FAM>-<NNN>",
                pnt.id
            ),
            Some("id"),
            &[],
        );
    }
    check_non_empty(&pnt.title, "title", "SCHEMA_VALIDATION_ERROR", errors);
    if !is_semver(&pnt.version) {
        push_err(
            errors,
            "INVALID_VERSION",
            format!("ProtocolPNT version '{}' must be SemVer X.Y.Z", pnt.version),
            Some("version"),
            &[],
        );
    }
    validate_indication(&pnt.indication, "indication", errors);
    validate_human_target(
        &pnt.human_target,
        &pnt.indication,
        "human_target",
        allowlist,
        errors,
    );
    if !VALID_MODALITIES.contains(&pnt.modality.as_str()) {
        push_err(
            errors,
            "INVALID_MODALITY",
            format!("ProtocolPNT modality '{}' is invalid", pnt.modality),
            Some("modality"),
            &VALID_MODALITIES,
        );
    }
    if !VALID_PNT_STATUSES.contains(&pnt.status.as_str()) {
        push_err(
            errors,
            "INVALID_STATUS",
            format!("ProtocolPNT status '{}' is invalid", pnt.status),
            Some("status"),
            &VALID_PNT_STATUSES,
        );
    }
    if pnt.steps.is_empty() {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "ProtocolPNT steps must contain at least one step",
            Some("steps"),
            &[],
        );
    }
    for (idx, st) in pnt.steps.iter().enumerate() {
        if st.step_number == 0 {
            push_err(
                errors,
                "SCHEMA_VALIDATION_ERROR",
                format!("steps[{idx}].step_number must be >= 1"),
                Some(&format!("steps[{idx}].step_number")),
                &[],
            );
        }
        check_non_empty(
            &st.name,
            &format!("steps[{idx}].name"),
            "SCHEMA_VALIDATION_ERROR",
            errors,
        );
        check_non_empty(
            &st.instruction,
            &format!("steps[{idx}].instruction"),
            "SCHEMA_VALIDATION_ERROR",
            errors,
        );
    }
    if pnt.parameters.is_empty() {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "ProtocolPNT parameters must contain at least one parameter",
            Some("parameters"),
            &[],
        );
    }
    for (k, v) in &pnt.parameters {
        let field = format!("parameters.{k}");
        match v {
            ParameterValue::String(s) => {
                check_non_empty(s, &field, "SCHEMA_VALIDATION_ERROR", errors)
            }
            ParameterValue::Number(n) if !n.is_finite() => {
                push_err(
                    errors,
                    "SCHEMA_VALIDATION_ERROR",
                    format!("{field} must be finite"),
                    Some(&field),
                    &[],
                );
            }
            ParameterValue::Structured(sp) => {
                if let ScalarValue::String(ref s) = sp.value {
                    check_non_empty(
                        s,
                        &format!("{field}.value"),
                        "SCHEMA_VALIDATION_ERROR",
                        errors,
                    );
                } else if let ScalarValue::Number(n) = sp.value
                    && !n.is_finite()
                {
                    push_err(
                        errors,
                        "SCHEMA_VALIDATION_ERROR",
                        format!("{field}.value must be finite"),
                        Some(&format!("{field}.value")),
                        &[],
                    );
                }
            }
            _ => {}
        }
    }
    check_non_empty(
        &pnt.responsible,
        "responsible",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if pnt.equipment.is_empty() {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "ProtocolPNT equipment must contain at least one item",
            Some("equipment"),
            &[],
        );
    }
    for (idx, eq) in pnt.equipment.iter().enumerate() {
        check_non_empty(
            eq,
            &format!("equipment[{idx}]"),
            "SCHEMA_VALIDATION_ERROR",
            errors,
        );
    }
    if pnt.success_criteria.is_empty() {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "ProtocolPNT success_criteria must contain at least one criterion",
            Some("success_criteria"),
            &[],
        );
    }
    for (idx, sc) in pnt.success_criteria.iter().enumerate() {
        check_non_empty(
            &sc.metric,
            &format!("success_criteria[{idx}].metric"),
            "SCHEMA_VALIDATION_ERROR",
            errors,
        );
        check_non_empty(
            &sc.threshold,
            &format!("success_criteria[{idx}].threshold"),
            "SCHEMA_VALIDATION_ERROR",
            errors,
        );
        check_non_empty(
            &sc.action_on_failure,
            &format!("success_criteria[{idx}].action_on_failure"),
            "SCHEMA_VALIDATION_ERROR",
            errors,
        );
    }
    validate_gate_ref_field(&pnt.gate_ref, "gate_ref", errors);
    validate_provenance(&pnt.provenance, "provenance", errors);
    validate_scope_flags_common(
        &ScopeFlagsView {
            in_silico_only: pnt.scope_flags.in_silico_only,
            descriptor_only: pnt.scope_flags.descriptor_only,
            human_approval_required: pnt.scope_flags.human_approval_required,
            somatic_only: pnt.scope_flags.somatic_only,
            privacy_tier: &pnt.scope_flags.privacy_tier,
            compliance_gate_status: &pnt.scope_flags.compliance_gate_status,
        },
        &pnt.modality,
        "scope_flags",
        errors,
    );
}

fn validate_assay_result_struct(
    ar: &AssayResult,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    if ar.schema_version != PNT_SCHEMA_VERSION {
        push_err(
            errors,
            "UNSUPPORTED_SCHEMA_VERSION",
            format!("schema_version must be '{PNT_SCHEMA_VERSION}'"),
            Some("schema_version"),
            &[PNT_SCHEMA_VERSION],
        );
    }
    if !is_safe_id(&ar.id) {
        push_err(
            errors,
            "INVALID_ID",
            format!("AssayResult id '{}' is invalid", ar.id),
            Some("id"),
            &[],
        );
    }
    validate_indication(&ar.indication, "indication", errors);
    validate_human_target(
        &ar.human_target,
        &ar.indication,
        "human_target",
        allowlist,
        errors,
    );
    check_non_empty(
        &ar.sample.sample_id,
        "sample.sample_id",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &ar.sample.matrix,
        "sample.matrix",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if !VALID_SAMPLE_SPECIES.contains(&ar.sample.species.as_str()) {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            format!("sample.species '{}' is invalid", ar.sample.species),
            Some("sample.species"),
            &VALID_SAMPLE_SPECIES,
        );
    }
    if !VALID_DATA_TIERS.contains(&ar.sample.data_tier.as_str()) {
        push_err(
            errors,
            "INVALID_DATA_TIER",
            format!("sample.data_tier '{}' is invalid", ar.sample.data_tier),
            Some("sample.data_tier"),
            &VALID_DATA_TIERS,
        );
    }
    if ar.sample.data_tier == "clinical_anon_local" && !ar.sample.anonymized_local {
        push_err(
            errors,
            "PRIVACY_LOCAL_ANON_REQUIRED",
            "clinical_anon_local samples must set sample.anonymized_local=true",
            Some("sample.anonymized_local"),
            &["true"],
        );
    }
    check_non_empty(
        &ar.protocol_ref.protocol_id,
        "protocol_ref.protocol_id",
        "MISSING_PROVENANCE",
        errors,
    );
    if !is_semver(&ar.protocol_ref.protocol_version) {
        push_err(
            errors,
            "INVALID_VERSION",
            format!(
                "protocol_ref.protocol_version '{}' must be SemVer",
                ar.protocol_ref.protocol_version
            ),
            Some("protocol_ref.protocol_version"),
            &[],
        );
    }
    validate_sha256_field(
        &ar.protocol_ref.protocol_sha256,
        "protocol_ref.protocol_sha256",
        errors,
    );
    check_non_empty(&ar.batch, "batch", "SCHEMA_VALIDATION_ERROR", errors);
    check_non_empty(&ar.metric, "metric", "SCHEMA_VALIDATION_ERROR", errors);
    if !ar.value.is_finite() {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "value must be finite",
            Some("value"),
            &[],
        );
    }
    if let Some(ref op) = ar.censored_op
        && !VALID_CENSORED_OPS.contains(&op.as_str())
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            format!("censored_op '{op}' is invalid"),
            Some("censored_op"),
            &VALID_CENSORED_OPS,
        );
    }
    check_non_empty(&ar.unit, "unit", "SCHEMA_VALIDATION_ERROR", errors);
    check_non_empty(
        &ar.replicate.replicate_id,
        "replicate.replicate_id",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if ar.replicate.n_replicates == 0 {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "replicate.n_replicates must be >= 1",
            Some("replicate.n_replicates"),
            &[],
        );
    }
    if !VALID_REPLICATE_TYPES.contains(&ar.replicate.replicate_type.as_str()) {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            format!(
                "replicate.replicate_type '{}' is invalid",
                ar.replicate.replicate_type
            ),
            Some("replicate.replicate_type"),
            &VALID_REPLICATE_TYPES,
        );
    }
    if let Some(cv) = ar.qc.cv_pct
        && (!cv.is_finite() || cv < 0.0)
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "qc.cv_pct must be >= 0",
            Some("qc.cv_pct"),
            &[],
        );
    }
    if let Some(p) = ar.significance.p_value
        && (!p.is_finite() || !(0.0..=1.0).contains(&p))
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "significance.p_value must be in [0, 1]",
            Some("significance.p_value"),
            &[],
        );
    }
    if let Some(f) = ar.significance.fdr
        && (!f.is_finite() || !(0.0..=1.0).contains(&f))
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "significance.fdr must be in [0, 1]",
            Some("significance.fdr"),
            &[],
        );
    }
    check_non_empty(
        &ar.significance.test_method,
        "significance.test_method",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    validate_gate_ref_field(&ar.gate_ref, "gate_ref", errors);
    validate_provenance(&ar.provenance, "provenance", errors);
}

fn validate_model_card_struct(
    mc: &ModelCard,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    if mc.schema_version != PNT_SCHEMA_VERSION {
        push_err(
            errors,
            "UNSUPPORTED_SCHEMA_VERSION",
            format!("schema_version must be '{PNT_SCHEMA_VERSION}'"),
            Some("schema_version"),
            &[PNT_SCHEMA_VERSION],
        );
    }
    if !is_safe_id(&mc.id) {
        push_err(
            errors,
            "INVALID_ID",
            format!("ModelCard id '{}' is invalid", mc.id),
            Some("id"),
            &[],
        );
    }
    check_non_empty(&mc.engine, "engine", "SCHEMA_VALIDATION_ERROR", errors);
    check_non_empty(&mc.version, "version", "SCHEMA_VALIDATION_ERROR", errors);
    check_non_empty(
        &mc.dataset.name,
        "dataset.name",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &mc.dataset.version,
        "dataset.version",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    check_non_empty(
        &mc.dataset.source,
        "dataset.source",
        "MISSING_PROVENANCE",
        errors,
    );
    if !VALID_DATA_TIERS.contains(&mc.dataset.data_tier.as_str()) {
        push_err(
            errors,
            "INVALID_DATA_TIER",
            format!("dataset.data_tier '{}' is invalid", mc.dataset.data_tier),
            Some("dataset.data_tier"),
            &VALID_DATA_TIERS,
        );
    }
    if let Some(ref sha) = mc.dataset.sha256 {
        validate_sha256_field(sha, "dataset.sha256", errors);
    }
    if mc.applicability_domain.modalities.is_empty() {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "applicability_domain.modalities must be non-empty",
            Some("applicability_domain.modalities"),
            &[],
        );
    }
    if mc.applicability_domain.indications.is_empty() {
        push_err(
            errors,
            "MISSING_INDICATION",
            "applicability_domain.indications must contain at least one in-scope indication",
            Some("applicability_domain.indications"),
            &ALLOWED_INDICATIONS,
        );
    }
    for (idx, ind) in mc.applicability_domain.indications.iter().enumerate() {
        validate_indication(
            ind,
            &format!("applicability_domain.indications[{idx}]"),
            errors,
        );
    }
    if let Some(ref targets) = mc.applicability_domain.human_targets {
        for (idx, tgt) in targets.iter().enumerate() {
            let allowed_any = mc
                .applicability_domain
                .indications
                .iter()
                .any(|ind| allowlist.is_allowed(tgt, ind));
            if !allowed_any {
                push_err(
                    errors,
                    "TARGET_OUT_OF_SCOPE",
                    format!(
                        "applicability_domain.human_targets[{idx}] ('{tgt}') is not in the allowlist for the declared indications"
                    ),
                    Some(&format!("applicability_domain.human_targets[{idx}]")),
                    &[],
                );
            }
        }
    }
    check_non_empty(
        &mc.applicability_domain.description,
        "applicability_domain.description",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if !VALID_OOD_POLICIES.contains(&mc.applicability_domain.out_of_domain_policy.as_str()) {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            format!(
                "applicability_domain.out_of_domain_policy '{}' is invalid",
                mc.applicability_domain.out_of_domain_policy
            ),
            Some("applicability_domain.out_of_domain_policy"),
            &VALID_OOD_POLICIES,
        );
    }
    check_non_empty(
        &mc.calibration_coverage.method,
        "calibration_coverage.method",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if let Some(cov) = mc.calibration_coverage.coverage_pct
        && (!cov.is_finite() || !(0.0..=100.0).contains(&cov))
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "calibration_coverage.coverage_pct must be in [0, 100]",
            Some("calibration_coverage.coverage_pct"),
            &[],
        );
    }
    if let Some(ece) = mc.calibration_coverage.ece
        && (!ece.is_finite() || !(0.0..=1.0).contains(&ece))
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "calibration_coverage.ece must be in [0, 1]",
            Some("calibration_coverage.ece"),
            &[],
        );
    }
    if let Some(ab) = mc.calibration_coverage.abstention_rate
        && (!ab.is_finite() || !(0.0..=1.0).contains(&ab))
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "calibration_coverage.abstention_rate must be in [0, 1]",
            Some("calibration_coverage.abstention_rate"),
            &[],
        );
    }
    check_non_empty(
        &mc.calibration_coverage.benchmark_ref,
        "calibration_coverage.benchmark_ref",
        "SCHEMA_VALIDATION_ERROR",
        errors,
    );
    if mc.limits.is_empty() {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "ModelCard limits must list at least one explicit limitation",
            Some("limits"),
            &[],
        );
    }
    for (idx, lim) in mc.limits.iter().enumerate() {
        check_non_empty(
            lim,
            &format!("limits[{idx}]"),
            "SCHEMA_VALIDATION_ERROR",
            errors,
        );
    }
    validate_gate_ref_field(&mc.gate_ref, "gate_ref", errors);
    validate_provenance(&mc.provenance, "provenance", errors);
}

fn validate_campaign_struct(
    camp: &CampaignRecord,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    if camp.schema_version != PNT_SCHEMA_VERSION {
        push_err(
            errors,
            "UNSUPPORTED_SCHEMA_VERSION",
            format!("schema_version must be '{PNT_SCHEMA_VERSION}'"),
            Some("schema_version"),
            &[PNT_SCHEMA_VERSION],
        );
    }
    if !is_safe_id(&camp.id) {
        push_err(
            errors,
            "INVALID_ID",
            format!("Campaign id '{}' is invalid", camp.id),
            Some("id"),
            &[],
        );
    }
    check_non_empty(&camp.title, "title", "SCHEMA_VALIDATION_ERROR", errors);
    validate_indication(&camp.indication, "indication", errors);
    validate_human_target(
        &camp.human_target,
        &camp.indication,
        "human_target",
        allowlist,
        errors,
    );
    validate_tpp(&camp.tpp, &camp.indication, "TPP", errors);
    if !VALID_MODALITIES.contains(&camp.modality.as_str()) {
        push_err(
            errors,
            "INVALID_MODALITY",
            format!("Campaign modality '{}' is invalid", camp.modality),
            Some("modality"),
            &VALID_MODALITIES,
        );
    }
    if camp.candidates.is_empty() {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "Campaign candidates must contain at least one candidate",
            Some("candidates"),
            &[],
        );
    }
    for (idx, cand) in camp.candidates.iter().enumerate() {
        validate_candidate_struct(cand, &format!("candidates[{idx}]."), allowlist, errors);
    }
    let mut passed_set = BTreeSet::new();
    for (idx, g) in camp.gates_passed.iter().enumerate() {
        if !ALLOWED_GATES.contains(&g.as_str()) {
            push_err(
                errors,
                "INVALID_GATE",
                format!("gates_passed[{idx}] '{g}' must be in G0-G10"),
                Some(&format!("gates_passed[{idx}]")),
                &ALLOWED_GATES,
            );
        } else if !passed_set.insert(g.as_str()) {
            push_err(
                errors,
                "DUPLICATE_GATE",
                format!("duplicate gate '{g}' in gates_passed"),
                Some(&format!("gates_passed[{idx}]")),
                &[],
            );
        }
    }
    if camp.decisions.is_empty() {
        push_err(
            errors,
            "MISSING_GATE",
            "Campaign decisions must include at least one GateDecision",
            Some("decisions"),
            &[],
        );
    }
    let mut approved_gates = BTreeSet::new();
    for (idx, gd) in camp.decisions.iter().enumerate() {
        validate_gate_decision_struct(gd, &format!("decisions[{idx}]."), allowlist, errors);
        if matches!(gd.decision.as_str(), "pass" | "conditional_pass") {
            approved_gates.insert(gd.gate.as_str());
        }
    }
    for g in &passed_set {
        if !approved_gates.contains(g) {
            push_err(
                errors,
                "UNSUPPORTED_GATE_PASS",
                format!(
                    "gates_passed claims '{g}' passed without a corresponding pass/conditional_pass GateDecision"
                ),
                Some("gates_passed"),
                &[],
            );
        }
    }
    if camp.raw_data_refs.is_empty() {
        push_err(
            errors,
            "MISSING_PROVENANCE",
            "Campaign raw_data_refs must contain at least one provenance reference",
            Some("raw_data_refs"),
            &[],
        );
    }
    for (idx, r) in camp.raw_data_refs.iter().enumerate() {
        check_non_empty(
            &r.ref_id,
            &format!("raw_data_refs[{idx}].ref_id"),
            "MISSING_PROVENANCE",
            errors,
        );
        check_non_empty(
            &r.uri_or_path,
            &format!("raw_data_refs[{idx}].uri_or_path"),
            "MISSING_PROVENANCE",
            errors,
        );
        validate_sha256_field(&r.sha256, &format!("raw_data_refs[{idx}].sha256"), errors);
        if !VALID_DATA_TIERS.contains(&r.data_tier.as_str()) {
            push_err(
                errors,
                "INVALID_DATA_TIER",
                format!(
                    "raw_data_refs[{idx}].data_tier '{}' is invalid",
                    r.data_tier
                ),
                Some(&format!("raw_data_refs[{idx}].data_tier")),
                &VALID_DATA_TIERS,
            );
        }
        check_non_empty(
            &r.description,
            &format!("raw_data_refs[{idx}].description"),
            "SCHEMA_VALIDATION_ERROR",
            errors,
        );
    }
    validate_scope_flags_common(
        &ScopeFlagsView {
            in_silico_only: camp.scope_flags.in_silico_only,
            descriptor_only: camp.scope_flags.descriptor_only,
            human_approval_required: camp.scope_flags.human_approval_required,
            somatic_only: camp.scope_flags.somatic_only,
            privacy_tier: &camp.scope_flags.privacy_tier,
            compliance_gate_status: &camp.scope_flags.compliance_gate_status,
        },
        &camp.modality,
        "scope_flags",
        errors,
    );
    validate_provenance(&camp.provenance, "provenance", errors);
}

// SCOPE-GUARD: WP-08 ProductionPNT / OrderSpecification v1.1.0 validator.
fn validate_production_pnt_value(
    value: &Value,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    const ALLOWED_TOP_KEYS: &[&str] = &[
        "schema_version",
        "id",
        "version",
        "candidate_id",
        "indication",
        "human_target",
        "modality",
        "sequence_or_structure",
        "modifications_chemistry",
        "selected_process",
        "cqas",
        "cpps",
        "qc_and_coa",
        "stability_plan",
        "annual_api_demand",
        "supplier_category",
        "risks",
        "evidence",
        "uncertainty",
        "next_action",
        "order_specification",
        "compliance_gate",
        "scope_flags",
        "provenance",
        "gate_ref",
        "synthetic_pilot",
    ];
    const REQUIRED_TOP_KEYS: &[&str] = &[
        "schema_version",
        "id",
        "version",
        "candidate_id",
        "indication",
        "human_target",
        "modality",
        "sequence_or_structure",
        "modifications_chemistry",
        "selected_process",
        "cqas",
        "cpps",
        "qc_and_coa",
        "stability_plan",
        "annual_api_demand",
        "supplier_category",
        "risks",
        "evidence",
        "uncertainty",
        "next_action",
        "order_specification",
        "compliance_gate",
        "scope_flags",
        "provenance",
        "gate_ref",
    ];

    let Some(obj) = value.as_object() else {
        push_err(
            errors,
            "TYPE_MISMATCH",
            "ProductionPNT must be a JSON object",
            None,
            &[],
        );
        return;
    };

    for k in obj.keys() {
        if !ALLOWED_TOP_KEYS.contains(&k.as_str()) {
            push_err(
                errors,
                "UNKNOWN_FIELD",
                format!("unknown field '{k}' in ProductionPNT"),
                Some(k),
                &[],
            );
        }
    }
    for req in REQUIRED_TOP_KEYS {
        if !obj.contains_key(*req) {
            let code = match *req {
                "indication" => "MISSING_INDICATION",
                "provenance" => "MISSING_PROVENANCE",
                "gate_ref" => "MISSING_GATE",
                _ => "SCHEMA_VALIDATION_ERROR",
            };
            push_err(
                errors,
                code,
                format!("missing required field '{req}' in ProductionPNT"),
                Some(req),
                &[],
            );
        }
    }

    if obj.get("schema_version").and_then(Value::as_str) != Some(PRODUCTION_PNT_SCHEMA_VERSION) {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            format!("schema_version must be '{PRODUCTION_PNT_SCHEMA_VERSION}'"),
            Some("schema_version"),
            &[PRODUCTION_PNT_SCHEMA_VERSION],
        );
    }

    let ind = obj.get("indication").and_then(Value::as_str).unwrap_or("");
    let tgt = obj
        .get("human_target")
        .and_then(Value::as_str)
        .unwrap_or("");
    if !ALLOWED_INDICATIONS.contains(&ind) {
        push_err(
            errors,
            "INVALID_INDICATION",
            format!("indication '{ind}' is not in authorized indications"),
            Some("indication"),
            &ALLOWED_INDICATIONS,
        );
    } else if !allowlist.is_allowed(tgt, ind) {
        push_err(
            errors,
            "TARGET_OUT_OF_SCOPE",
            format!("human_target '{tgt}' is not allowlisted for indication '{ind}'"),
            Some("human_target"),
            &[],
        );
    }

    let gate = obj.get("gate_ref").and_then(Value::as_str).unwrap_or("");
    if !ALLOWED_GATES.contains(&gate) {
        push_err(
            errors,
            "MISSING_GATE",
            format!("gate_ref '{gate}' must be one of G0..G10"),
            Some("gate_ref"),
            &ALLOWED_GATES,
        );
    }

    // SCOPE-GUARD: Purchasing, shipping, and wet execution MUST remain permanently disabled.
    if let Some(ospec) = obj.get("order_specification").and_then(Value::as_object) {
        if ospec.get("status").and_then(Value::as_str) != Some("draft_requires_human_approval") {
            push_err(
                errors,
                "PURCHASE_GUARD_VIOLATION",
                "order_specification.status must be 'draft_requires_human_approval'",
                Some("order_specification.status"),
                &["draft_requires_human_approval"],
            );
        }
        for flag in [
            "purchasing_enabled",
            "shipping_enabled",
            "wet_execution_enabled",
        ] {
            if ospec.get(flag).and_then(Value::as_bool) != Some(false) {
                push_err(
                    errors,
                    "PURCHASE_GUARD_VIOLATION",
                    format!("order_specification.{flag} must be false (descriptor-only invariant)"),
                    Some(&format!("order_specification.{flag}")),
                    &["false"],
                );
            }
        }
        if ospec
            .get("transactional_fields_absent")
            .and_then(Value::as_bool)
            != Some(true)
        {
            push_err(
                errors,
                "PURCHASE_GUARD_VIOLATION",
                "order_specification.transactional_fields_absent must be true",
                Some("order_specification.transactional_fields_absent"),
                &["true"],
            );
        }
    }

    if let Some(cg) = obj.get("compliance_gate").and_then(Value::as_object)
        && cg.get("allowed").and_then(Value::as_bool) != Some(true)
    {
        push_err(
            errors,
            "COMPLIANCE_GATE_BLOCKED",
            "compliance_gate.allowed must be true for an exportable ProductionPNT",
            Some("compliance_gate.allowed"),
            &["true"],
        );
    }

    if let Some(qc) = obj.get("qc_and_coa").and_then(Value::as_object)
        && qc.get("coa_status").and_then(Value::as_str) != Some("pending_measurement")
    {
        push_err(
            errors,
            "SCHEMA_VALIDATION_ERROR",
            "qc_and_coa.coa_status must be 'pending_measurement' (no simulated CoA results)",
            Some("qc_and_coa.coa_status"),
            &["pending_measurement"],
        );
    }

    let modality = obj.get("modality").and_then(Value::as_str).unwrap_or("");
    if let Some(sf) = obj.get("scope_flags").and_then(Value::as_object) {
        let in_silico = sf
            .get("in_silico_only")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let desc_only = sf
            .get("descriptor_only")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let human_app = sf
            .get("human_approval_required")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let somatic = sf
            .get("somatic_only")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let p_tier = sf.get("privacy_tier").and_then(Value::as_str).unwrap_or("");
        let cg_st = sf
            .get("compliance_gate_status")
            .and_then(Value::as_str)
            .unwrap_or("");
        validate_scope_flags_common(
            &ScopeFlagsView {
                in_silico_only: in_silico,
                descriptor_only: desc_only,
                human_approval_required: human_app,
                somatic_only: somatic,
                privacy_tier: p_tier,
                compliance_gate_status: cg_st,
            },
            modality,
            "scope_flags",
            errors,
        );
    }

    if let Some(prov) = obj.get("provenance").and_then(Value::as_object) {
        let sha = prov.get("sha256").and_then(Value::as_str).unwrap_or("");
        if sha.len() != 64 || !sha.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f')) {
            push_err(
                errors,
                "INVALID_SHA256",
                "provenance.sha256 must be a valid lowercase 64-character hex digest",
                Some("provenance.sha256"),
                &[],
            );
        }
    }
}

// SCOPE-GUARD: WP-10 CampaignState v1.2.0 additive validator (compatible with v1.0.0 & v1.1.0).
fn validate_campaign_state_value(
    value: &Value,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    const ALLOWED_KEYS: &[&str] = &[
        "schema_version",
        "campaign_id",
        "title",
        "indications",
        "human_targets",
        "modalities",
        "lifecycle_state",
        "round_number",
        "seed",
        "dry_run",
        "pilots",
        "gate_states",
        "stale_gates",
        "model_registry_sha256",
        "drift_alerts",
        "next_round_proposal_sha256",
        "ledger_path",
        "ledger_final_chain_sha256",
        "transition_history",
        "guardrails",
        "disclaimer",
        "provenance",
        "synthetic_pilot",
    ];
    const REQUIRED_KEYS: &[&str] = &[
        "schema_version",
        "campaign_id",
        "title",
        "indications",
        "human_targets",
        "modalities",
        "lifecycle_state",
        "round_number",
        "pilots",
        "gate_states",
        "stale_gates",
        "model_registry_sha256",
        "drift_alerts",
        "transition_history",
        "guardrails",
        "provenance",
    ];
    let Some(obj) = value.as_object() else {
        push_err(
            errors,
            "TYPE_MISMATCH",
            "CampaignState must be a JSON object",
            None,
            &[],
        );
        return;
    };
    for k in obj.keys() {
        if !ALLOWED_KEYS.contains(&k.as_str()) {
            push_err(
                errors,
                "UNKNOWN_FIELD",
                format!("unknown field '{k}' in CampaignState"),
                Some(k),
                &[],
            );
        }
    }
    for req in REQUIRED_KEYS {
        if !obj.contains_key(*req) {
            push_err(
                errors,
                "MISSING_REQUIRED",
                format!("missing required field '{req}' in CampaignState"),
                Some(req),
                &[],
            );
        }
    }
    if obj.get("schema_version").and_then(Value::as_str) != Some(CAMPAIGN_STATE_SCHEMA_VERSION) {
        push_err(
            errors,
            "SCHEMA_VERSION_MISMATCH",
            format!("schema_version must equal '{CAMPAIGN_STATE_SCHEMA_VERSION}'"),
            Some("schema_version"),
            &[CAMPAIGN_STATE_SCHEMA_VERSION],
        );
    }
    if let Some(g) = obj.get("guardrails").and_then(Value::as_object) {
        for flag in [
            "purchasing_enabled",
            "shipping_enabled",
            "wet_execution_enabled",
            "regulatory_submission_enabled",
        ] {
            if g.get(flag).and_then(Value::as_bool) != Some(false) {
                push_err(
                    errors,
                    "PURCHASE_GUARD_VIOLATION",
                    format!("guardrails.{flag} must be false"),
                    Some(flag),
                    &["false"],
                );
            }
        }
        for flag in [
            "in_silico_only",
            "descriptor_only",
            "somatic_only",
            "compliance_gate_verified",
            "not_legal_regulatory_or_investment_advice",
        ] {
            if g.get(flag).and_then(Value::as_bool) != Some(true) {
                push_err(
                    errors,
                    "GUARDRAIL_VIOLATION",
                    format!("guardrails.{flag} must be true"),
                    Some(flag),
                    &["true"],
                );
            }
        }
    }
    if let Some(pilots) = obj.get("pilots").and_then(Value::as_array) {
        for p in pilots {
            if let Some(po) = p.as_object() {
                let target = po.get("human_target").and_then(Value::as_str).unwrap_or("");
                let ind = po.get("indication").and_then(Value::as_str).unwrap_or("");
                if !allowlist.is_allowed(target, ind) {
                    push_err(
                        errors,
                        "TARGET_OUT_OF_SCOPE",
                        format!(
                            "pilot human_target '{target}' for indication '{ind}' is not authorized in WP-01 allowlist"
                        ),
                        Some("pilots.human_target"),
                        &[],
                    );
                }
            }
        }
    }
    if let Some(prov) = obj.get("provenance").and_then(Value::as_object) {
        let sha = prov.get("sha256").and_then(Value::as_str).unwrap_or("");
        if sha.len() != 64 || !sha.bytes().all(|b| matches!(b, b'0'..=b'9' | b'a'..=b'f')) {
            push_err(
                errors,
                "INVALID_SHA256",
                "provenance.sha256 must be a valid lowercase 64-character hex digest",
                Some("provenance.sha256"),
                &[],
            );
        }
    }
}

// SCOPE-GUARD: WP-11 ContractEnvelope v1.0.0 validator with bit-for-bit Python/Rust content_sha256 parity.
fn validate_contract_envelope_value(
    value: &Value,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    const ALLOWED_KEYS: &[&str] = &[
        "schema_version",
        "kind",
        "envelope_id",
        "created_at",
        "source",
        "scope",
        "provenance",
        "evidence_type",
        "payload",
        "uncertainty",
        "calibration_status",
        "disclaimers",
        "guardrails",
        "content_sha256",
        "synthetic_pilot",
    ];
    const REQUIRED_KEYS: &[&str] = &[
        "schema_version",
        "kind",
        "envelope_id",
        "created_at",
        "source",
        "scope",
        "provenance",
        "evidence_type",
        "payload",
        "uncertainty",
        "calibration_status",
        "disclaimers",
        "guardrails",
        "content_sha256",
    ];
    const ALLOWED_KINDS: &[&str] = &[
        "evidence",
        "handoff",
        "model_card",
        "gate_decision",
        "candidate",
        "production_pnt",
        "campaign_state",
        "protocol_pnt",
        "assay_result",
    ];
    const ALLOWED_EV_TYPES: &[&str] = &[
        "computed",
        "predicted",
        "literature",
        "assumption",
        "measured",
    ];

    let Some(obj) = value.as_object() else {
        push_err(
            errors,
            "TYPE_MISMATCH",
            "ContractEnvelope must be a JSON object",
            None,
            &[],
        );
        return;
    };
    for k in obj.keys() {
        if !ALLOWED_KEYS.contains(&k.as_str()) {
            push_err(
                errors,
                "UNKNOWN_FIELD",
                format!("unknown field '{k}' in ContractEnvelope"),
                Some(k),
                &[],
            );
        }
    }
    for req in REQUIRED_KEYS {
        if !obj.contains_key(*req) {
            push_err(
                errors,
                "MISSING_REQUIRED",
                format!("missing required field '{req}' in ContractEnvelope"),
                Some(req),
                &[],
            );
        }
    }
    if obj.get("schema_version").and_then(Value::as_str) != Some(CONTRACT_ENVELOPE_SCHEMA_VERSION) {
        push_err(
            errors,
            "SCHEMA_VERSION_MISMATCH",
            format!("schema_version must equal '{CONTRACT_ENVELOPE_SCHEMA_VERSION}'"),
            Some("schema_version"),
            &[CONTRACT_ENVELOPE_SCHEMA_VERSION],
        );
    }
    let kind = obj.get("kind").and_then(Value::as_str).unwrap_or("");
    if !ALLOWED_KINDS.contains(&kind) {
        push_err(
            errors,
            "INVALID_KIND",
            format!("invalid ContractEnvelope kind '{kind}'"),
            Some("kind"),
            ALLOWED_KINDS,
        );
    }
    let ev_type = obj
        .get("evidence_type")
        .and_then(Value::as_str)
        .unwrap_or("");
    if !ALLOWED_EV_TYPES.contains(&ev_type) {
        push_err(
            errors,
            "INVALID_EVIDENCE_TYPE",
            format!("invalid evidence_type '{ev_type}'"),
            Some("evidence_type"),
            ALLOWED_EV_TYPES,
        );
    }
    if let Some(scope) = obj.get("scope").and_then(Value::as_object) {
        let inds: Vec<&str> = scope
            .get("indications")
            .and_then(Value::as_array)
            .map(|a| a.iter().filter_map(Value::as_str).collect())
            .unwrap_or_default();
        let targs: Vec<&str> = scope
            .get("human_targets")
            .and_then(Value::as_array)
            .map(|a| a.iter().filter_map(Value::as_str).collect())
            .unwrap_or_default();
        if inds.is_empty() || targs.is_empty() {
            push_err(
                errors,
                "MISSING_SCOPE",
                "scope.indications and scope.human_targets must be non-empty",
                Some("scope"),
                &[],
            );
        }
        for ind in &inds {
            if !ALLOWED_INDICATIONS.contains(ind) {
                push_err(
                    errors,
                    "INVALID_INDICATION",
                    format!("out-of-scope indication '{ind}' in ContractEnvelope"),
                    Some("scope.indications"),
                    &ALLOWED_INDICATIONS,
                );
            }
        }
        for t in &targs {
            if !inds.iter().any(|ind| allowlist.is_allowed(t, ind)) {
                push_err(
                    errors,
                    "TARGET_OUT_OF_SCOPE",
                    format!(
                        "human_target '{t}' is not authorized in WP-01 allowlist for declared indications"
                    ),
                    Some("scope.human_targets"),
                    &[],
                );
            }
        }
    }
    if let Some(g) = obj.get("guardrails").and_then(Value::as_object) {
        for flag in [
            "purchasing_enabled",
            "shipping_enabled",
            "wet_execution_enabled",
            "regulatory_submission_enabled",
        ] {
            if g.get(flag).and_then(Value::as_bool) != Some(false) {
                push_err(
                    errors,
                    "PURCHASE_GUARD_VIOLATION",
                    format!("guardrails.{flag} must be false"),
                    Some(flag),
                    &["false"],
                );
            }
        }
        for flag in [
            "in_silico_only",
            "descriptor_only",
            "somatic_only",
            "compliance_gate_verified",
        ] {
            if g.get(flag).and_then(Value::as_bool) != Some(true) {
                push_err(
                    errors,
                    "GUARDRAIL_VIOLATION",
                    format!("guardrails.{flag} must be true"),
                    Some(flag),
                    &["true"],
                );
            }
        }
    }
    // Verify bit-for-bit content_sha256 integrity (excluding `content_sha256` itself)
    if let Some(declared) = obj.get("content_sha256").and_then(Value::as_str) {
        let mut body = serde_json::Map::new();
        for (k, v) in obj {
            if k != "content_sha256" {
                body.insert(k.clone(), v.clone());
            }
        }
        match canonical_sha256_hex(&Value::Object(body)) {
            Ok(computed) => {
                if declared != computed {
                    push_err(
                        errors,
                        "HASH_MISMATCH",
                        format!(
                            "content_sha256 '{declared}' does not match canonical computed '{computed}'"
                        ),
                        Some("content_sha256"),
                        &[],
                    );
                }
            }
            Err(e) => push_err(
                errors,
                "CANONICALIZATION_ERROR",
                e,
                Some("content_sha256"),
                &[],
            ),
        }
    }
}

fn classify_serde_error(
    err: &serde_json::Error,
    raw: &Value,
    kind: PntEntityKind,
) -> McpErrorDetail {
    let msg = err.to_string();
    let lower = msg.to_ascii_lowercase();
    if lower.contains("unknown field") {
        McpErrorDetail::new("UNKNOWN_FIELD", msg, false, Vec::new(), None)
    } else if lower.contains("missing field `indication`") {
        McpErrorDetail::new(
            "MISSING_INDICATION",
            msg,
            false,
            ALLOWED_INDICATIONS
                .iter()
                .map(|s| (*s).to_string())
                .collect(),
            Some("indication".to_string()),
        )
    } else if lower.contains("missing field `provenance`")
        || (kind == PntEntityKind::EvidenceItem
            && (lower.contains("missing field `source`")
                || lower.contains("missing field `tool`")
                || lower.contains("missing field `tool_version`")))
    {
        McpErrorDetail::new(
            "MISSING_PROVENANCE",
            msg,
            false,
            Vec::new(),
            Some("provenance".to_string()),
        )
    } else if lower.contains("missing field `gate_ref`")
        || lower.contains("missing field `gate`")
        || lower.contains("missing field `decisions`")
    {
        McpErrorDetail::new(
            "MISSING_GATE",
            msg,
            false,
            ALLOWED_GATES.iter().map(|s| (*s).to_string()).collect(),
            Some("gate_ref".to_string()),
        )
    } else if lower.contains("missing field `sha256`") {
        McpErrorDetail::new(
            "INVALID_SHA256",
            msg,
            false,
            Vec::new(),
            Some("sha256".to_string()),
        )
    } else if !raw.is_object() {
        McpErrorDetail::new(
            "TYPE_MISMATCH",
            "JSON root document must be an object",
            false,
            Vec::new(),
            None,
        )
    } else {
        McpErrorDetail::new("SCHEMA_VALIDATION_ERROR", msg, false, Vec::new(), None)
    }
}

/// Validate a JSON value against a WP-01 schema, scope allowlist, provenance/gate rules, and PII guard.
#[must_use]
pub fn validate_entity_value(
    value: &Value,
    kind: PntEntityKind,
    allowlist: &HumanTargetAllowlist,
) -> PntValidationReport {
    let mut errors: Vec<McpErrorDetail> = Vec::new();

    if !value.is_object() {
        push_err(
            &mut errors,
            "TYPE_MISMATCH",
            "JSON root document must be an object",
            None,
            &[],
        );
        return PntValidationReport::failed(kind, errors);
    }

    // SCOPE-GUARD: Always scan for direct PII / identifiable data first.
    scan_privacy_recursive(value, "", &mut errors);

    match kind {
        PntEntityKind::ProtocolPNT => match serde_json::from_value::<ProtocolPnt>(value.clone()) {
            Ok(parsed) => validate_protocol_pnt_struct(&parsed, allowlist, &mut errors),
            Err(e) => errors.push(classify_serde_error(&e, value, kind)),
        },
        PntEntityKind::TherapeuticCandidate => {
            match serde_json::from_value::<TherapeuticCandidate>(value.clone()) {
                Ok(parsed) => validate_candidate_struct(&parsed, "", allowlist, &mut errors),
                Err(e) => errors.push(classify_serde_error(&e, value, kind)),
            }
        }
        PntEntityKind::Campaign => match serde_json::from_value::<CampaignRecord>(value.clone()) {
            Ok(parsed) => validate_campaign_struct(&parsed, allowlist, &mut errors),
            Err(e) => errors.push(classify_serde_error(&e, value, kind)),
        },
        PntEntityKind::AssayResult => match serde_json::from_value::<AssayResult>(value.clone()) {
            Ok(parsed) => validate_assay_result_struct(&parsed, allowlist, &mut errors),
            Err(e) => errors.push(classify_serde_error(&e, value, kind)),
        },
        PntEntityKind::EvidenceItem => {
            match serde_json::from_value::<EvidenceItem>(value.clone()) {
                Ok(parsed) => validate_evidence_struct(&parsed, "", allowlist, &mut errors),
                Err(e) => errors.push(classify_serde_error(&e, value, kind)),
            }
        }
        PntEntityKind::ModelCard => match serde_json::from_value::<ModelCard>(value.clone()) {
            Ok(parsed) => validate_model_card_struct(&parsed, allowlist, &mut errors),
            Err(e) => errors.push(classify_serde_error(&e, value, kind)),
        },
        PntEntityKind::GateDecision => {
            match serde_json::from_value::<GateDecision>(value.clone()) {
                Ok(parsed) => validate_gate_decision_struct(&parsed, "", allowlist, &mut errors),
                Err(e) => errors.push(classify_serde_error(&e, value, kind)),
            }
        }
        PntEntityKind::LedgerEntry => {
            match serde_json::from_value::<EvidenceLedgerEntry>(value.clone()) {
                Ok(parsed) => validate_ledger_entry_standalone(&parsed, allowlist, &mut errors),
                Err(e) => errors.push(classify_serde_error(&e, value, kind)),
            }
        }
        PntEntityKind::ProductionPNT => {
            validate_production_pnt_value(value, allowlist, &mut errors);
        }
        PntEntityKind::CampaignState => {
            validate_campaign_state_value(value, allowlist, &mut errors);
        }
        PntEntityKind::ContractEnvelope => {
            validate_contract_envelope_value(value, allowlist, &mut errors);
        }
    }

    if errors.is_empty() {
        match canonical_sha256_hex(value) {
            Ok(sha) => PntValidationReport::ok(kind, sha),
            Err(e) => {
                push_err(&mut errors, "CANONICALIZATION_ERROR", e, None, &[]);
                PntValidationReport::failed(kind, errors)
            }
        }
    } else {
        PntValidationReport::failed(kind, errors)
    }
}

/// Safely read a UTF-8 file using `PathSandbox` when configured, enforcing `MAX_PNT_FILE_BYTES`.
pub fn read_text_bounded(path: &Path, sandbox: Option<&PathSandbox>) -> Result<String, String> {
    if let Some(sbx) = sandbox {
        let (_resolved, text) = sbx
            .read_string_limited(path, MAX_PNT_FILE_BYTES)
            .map_err(|e| format!("sandbox read error: {e}"))?;
        return Ok(text);
    }
    let meta = std::fs::symlink_metadata(path)
        .map_err(|e| format!("cannot inspect '{}': {e}", path.display()))?;
    if meta.file_type().is_symlink() {
        return Err(format!("refusing symlink input '{}'", path.display()));
    }
    if !meta.file_type().is_file() {
        return Err(format!("refusing non-regular file '{}'", path.display()));
    }
    if meta.len() > MAX_PNT_FILE_BYTES {
        return Err(format!(
            "file '{}' exceeds {} byte limit ({} bytes)",
            path.display(),
            MAX_PNT_FILE_BYTES,
            meta.len()
        ));
    }
    let file = File::open(path).map_err(|e| format!("cannot open '{}': {e}", path.display()))?;
    let mut buf = Vec::with_capacity(meta.len().min(MAX_PNT_FILE_BYTES) as usize);
    file.take(MAX_PNT_FILE_BYTES.saturating_add(1))
        .read_to_end(&mut buf)
        .map_err(|e| format!("read error '{}': {e}", path.display()))?;
    if buf.len() as u64 > MAX_PNT_FILE_BYTES {
        return Err(format!(
            "file '{}' exceeded byte limit while reading",
            path.display()
        ));
    }
    String::from_utf8(buf).map_err(|e| format!("non-UTF-8 file '{}': {e}", path.display()))
}

/// Validate a JSON file on disk against a WP-01 schema.
pub fn validate_entity_file(
    path: &Path,
    kind: PntEntityKind,
    allowlist: &HumanTargetAllowlist,
    sandbox: Option<&PathSandbox>,
) -> PntValidationReport {
    let text = match read_text_bounded(path, sandbox) {
        Ok(t) => t,
        Err(e) => {
            return PntValidationReport::failed(kind, vec![McpErrorDetail::classify_common(&e)]);
        }
    };
    let value: Value = match serde_json::from_str(&text) {
        Ok(v) => v,
        Err(e) => {
            return PntValidationReport::failed(
                kind,
                vec![McpErrorDetail::new(
                    "INVALID_JSON",
                    format!("JSON parse error in '{}': {e}", path.display()),
                    false,
                    Vec::new(),
                    None,
                )],
            );
        }
    };
    validate_entity_value(&value, kind, allowlist)
}

// ---------------------------------------------------------------------------
// Append-Only Hash-Chained JSONL Evidence Ledger
// ---------------------------------------------------------------------------

/// Compute the chain digest linking `prev_chain_sha256`, `seq`, and `entry_sha256`.
#[must_use]
pub fn compute_ledger_chain_sha256(
    prev_chain_sha256: &str,
    seq: u64,
    entry_sha256: &str,
) -> String {
    let material = format!("{LEDGER_SCHEMA_VERSION}|{prev_chain_sha256}|{seq}|{entry_sha256}");
    sha256_hex(material.as_bytes())
}

/// Compute `entry_sha256` from the canonical JSON of the entry excluding `entry_sha256` and `chain_sha256`.
pub fn compute_ledger_entry_sha256(entry: &EvidenceLedgerEntry) -> Result<String, String> {
    let mut val =
        serde_json::to_value(entry).map_err(|e| format!("failed serializing ledger entry: {e}"))?;
    if let Some(obj) = val.as_object_mut() {
        obj.remove("entry_sha256");
        obj.remove("chain_sha256");
    }
    canonical_sha256_hex(&val)
}

fn validate_ledger_entry_standalone(
    entry: &EvidenceLedgerEntry,
    allowlist: &HumanTargetAllowlist,
    errors: &mut Vec<McpErrorDetail>,
) {
    if entry.schema_version != LEDGER_SCHEMA_VERSION {
        push_err(
            errors,
            "UNSUPPORTED_SCHEMA_VERSION",
            format!("schema_version must be '{LEDGER_SCHEMA_VERSION}'"),
            Some("schema_version"),
            &[LEDGER_SCHEMA_VERSION],
        );
    }
    if entry.seq == 0 {
        push_err(
            errors,
            "INVALID_SEQUENCE",
            "seq must be >= 1",
            Some("seq"),
            &[],
        );
    }
    if !is_safe_id(&entry.entry_id) {
        push_err(
            errors,
            "INVALID_ID",
            format!("entry_id '{}' is invalid", entry.entry_id),
            Some("entry_id"),
            &[],
        );
    }
    if !VALID_EVENT_TYPES.contains(&entry.event_type.as_str()) {
        push_err(
            errors,
            "INVALID_EVENT_TYPE",
            format!("event_type '{}' is invalid", entry.event_type),
            Some("event_type"),
            &VALID_EVENT_TYPES,
        );
    }
    validate_indication(&entry.indication, "indication", errors);
    validate_human_target(
        &entry.human_target,
        &entry.indication,
        "human_target",
        allowlist,
        errors,
    );
    validate_gate_ref_field(&entry.gate_ref, "gate_ref", errors);
    check_non_empty(&entry.author, "author", "MISSING_PROVENANCE", errors);
    validate_date_field(&entry.date, "date", true, errors);
    if !is_semver(&entry.version) {
        push_err(
            errors,
            "INVALID_VERSION",
            format!("version '{}' must be SemVer X.Y.Z", entry.version),
            Some("version"),
            &[],
        );
    }
    check_non_empty(
        &entry.provenance.source,
        "provenance.source",
        "MISSING_PROVENANCE",
        errors,
    );
    check_non_empty(
        &entry.provenance.tool,
        "provenance.tool",
        "MISSING_PROVENANCE",
        errors,
    );
    check_non_empty(
        &entry.provenance.tool_version,
        "provenance.tool_version",
        "MISSING_PROVENANCE",
        errors,
    );
    if let Some(ref ssha) = entry.provenance.source_sha256 {
        validate_sha256_field(ssha, "provenance.source_sha256", errors);
    }
    validate_sha256_field(&entry.payload_sha256, "payload_sha256", errors);
    validate_sha256_field(&entry.prev_chain_sha256, "prev_chain_sha256", errors);
    validate_sha256_field(&entry.entry_sha256, "entry_sha256", errors);
    validate_sha256_field(&entry.chain_sha256, "chain_sha256", errors);

    match PntEntityKind::parse_str(&entry.entity_type) {
        Ok(kind) if kind != PntEntityKind::LedgerEntry => {
            let sub = validate_entity_value(&entry.payload, kind, allowlist);
            if !sub.valid {
                for e in sub.errors {
                    errors.push(McpErrorDetail::new(
                        e.code,
                        format!("payload: {}", e.message),
                        e.retryable,
                        e.valid_values,
                        e.field.map(|f| format!("payload.{f}")),
                    ));
                }
            }
        }
        _ => push_err(
            errors,
            "INVALID_ENTITY_TYPE",
            format!(
                "invalid entity_type '{}' in ledger entry",
                entry.entity_type
            ),
            Some("entity_type"),
            &[
                "ProtocolPNT",
                "TherapeuticCandidate",
                "Campaign",
                "AssayResult",
                "EvidenceItem",
                "ModelCard",
                "GateDecision",
            ],
        ),
    }

    if let Ok(actual_payload_sha) = canonical_sha256_hex(&entry.payload)
        && actual_payload_sha != entry.payload_sha256
    {
        push_err(
            errors,
            "HASH_MISMATCH",
            format!(
                "payload_sha256 mismatch: declared {}, actual {}",
                entry.payload_sha256, actual_payload_sha
            ),
            Some("payload_sha256"),
            &[],
        );
    }
    if let Ok(actual_entry_sha) = compute_ledger_entry_sha256(entry)
        && actual_entry_sha != entry.entry_sha256
    {
        push_err(
            errors,
            "HASH_MISMATCH",
            format!(
                "entry_sha256 mismatch: declared {}, actual {}",
                entry.entry_sha256, actual_entry_sha
            ),
            Some("entry_sha256"),
            &[],
        );
    }
    let expected_chain =
        compute_ledger_chain_sha256(&entry.prev_chain_sha256, entry.seq, &entry.entry_sha256);
    if expected_chain != entry.chain_sha256 {
        push_err(
            errors,
            "CHAIN_HASH_MISMATCH",
            format!(
                "chain_sha256 mismatch: declared {}, expected {}",
                entry.chain_sha256, expected_chain
            ),
            Some("chain_sha256"),
            &[],
        );
    }
}

/// Summary report returned by `verify_ledger_file` / `craftbio-pnt ledger verify`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LedgerVerifyReport {
    pub valid: bool,
    pub ledger_path: String,
    pub entries_checked: u64,
    pub negative_results_preserved: u64,
    pub gate_decisions_preserved: u64,
    pub final_chain_sha256: Option<String>,
    pub errors: Vec<McpErrorDetail>,
}

/// Verify an entire append-only JSONL ledger file: structure, sequence monotonicity, unique IDs,
/// payload/entry/chain SHA-256 digests, supersede references, and embedded entity schemas/scope.
#[must_use]
pub fn verify_ledger_file(
    path: &Path,
    allowlist: &HumanTargetAllowlist,
    sandbox: Option<&PathSandbox>,
) -> LedgerVerifyReport {
    let ledger_path = path.display().to_string();
    let text = match read_text_bounded(path, sandbox) {
        Ok(t) => t,
        Err(e) => {
            return LedgerVerifyReport {
                valid: false,
                ledger_path,
                entries_checked: 0,
                negative_results_preserved: 0,
                gate_decisions_preserved: 0,
                final_chain_sha256: None,
                errors: vec![McpErrorDetail::classify_common(&e)],
            };
        }
    };

    let mut errors: Vec<McpErrorDetail> = Vec::new();
    let mut expected_seq: u64 = 1;
    let mut prev_chain = LEDGER_GENESIS_SHA256.to_string();
    let mut seen_ids: BTreeSet<String> = BTreeSet::new();
    let mut negative_count: u64 = 0;
    let mut gate_decision_count: u64 = 0;
    let mut entries_checked: u64 = 0;

    for (idx, raw_line) in text.lines().enumerate() {
        let lineno = idx + 1;
        if raw_line.trim().is_empty() {
            push_err(
                &mut errors,
                "CORRUPT_LEDGER_LINE",
                format!("line {lineno}: blank lines are forbidden in append-only JSONL ledger"),
                Some(&format!("line:{lineno}")),
                &[],
            );
            continue;
        }
        let val: Value = match serde_json::from_str(raw_line) {
            Ok(v) => v,
            Err(e) => {
                push_err(
                    &mut errors,
                    "INVALID_JSON",
                    format!("line {lineno}: invalid JSON: {e}"),
                    Some(&format!("line:{lineno}")),
                    &[],
                );
                continue;
            }
        };
        let mut line_errs: Vec<McpErrorDetail> = Vec::new();
        scan_privacy_recursive(&val, &format!("line:{lineno}"), &mut line_errs);
        let entry: EvidenceLedgerEntry = match serde_json::from_value(val.clone()) {
            Ok(e) => e,
            Err(e) => {
                let mut detail = classify_serde_error(&e, &val, PntEntityKind::LedgerEntry);
                detail.message = format!("line {lineno}: {}", detail.message);
                errors.push(detail);
                errors.extend(line_errs);
                continue;
            }
        };

        entries_checked += 1;
        if entry.seq != expected_seq {
            push_err(
                &mut line_errs,
                "SEQUENCE_GAP_OR_REORDER",
                format!(
                    "line {lineno}: expected seq {expected_seq}, got {} (possible deletion or reordering)",
                    entry.seq
                ),
                Some(&format!("line:{lineno}.seq")),
                &[],
            );
        }
        if entry.prev_chain_sha256 != prev_chain {
            push_err(
                &mut line_errs,
                "CHAIN_LINK_BROKEN",
                format!(
                    "line {lineno}: prev_chain_sha256 '{}' does not match expected '{}'",
                    entry.prev_chain_sha256, prev_chain
                ),
                Some(&format!("line:{lineno}.prev_chain_sha256")),
                &[],
            );
        }
        if !seen_ids.insert(entry.entry_id.clone()) {
            push_err(
                &mut line_errs,
                "DUPLICATE_ENTRY_ID",
                format!(
                    "line {lineno}: duplicate entry_id '{}' (retroactive overwrite forbidden)",
                    entry.entry_id
                ),
                Some(&format!("line:{lineno}.entry_id")),
                &[],
            );
        }
        if let Some(ref sup) = entry.supersedes_entry_id
            && !seen_ids.contains(sup)
        {
            push_err(
                &mut line_errs,
                "UNKNOWN_SUPERSEDE_TARGET",
                format!(
                    "line {lineno}: supersedes_entry_id '{sup}' does not reference a prior entry"
                ),
                Some(&format!("line:{lineno}.supersedes_entry_id")),
                &[],
            );
        }
        validate_ledger_entry_standalone(&entry, allowlist, &mut line_errs);

        let payload_neg = entry
            .payload
            .get("is_negative_result")
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let gate_fail = entry.entity_type == "GateDecision"
            && entry
                .payload
                .get("decision")
                .and_then(Value::as_str)
                .is_some_and(|d| matches!(d, "fail" | "blocked_scope"));
        if payload_neg && !entry.is_negative_result {
            push_err(
                &mut line_errs,
                "NEGATIVE_RESULT_CONCEALED",
                format!(
                    "line {lineno}: payload marks is_negative_result=true but ledger entry has is_negative_result=false"
                ),
                Some(&format!("line:{lineno}.is_negative_result")),
                &["true"],
            );
        }
        if entry.is_negative_result || payload_neg || gate_fail {
            negative_count += 1;
        }
        if entry.entity_type == "GateDecision" || entry.event_type == "gate_decision" {
            gate_decision_count += 1;
        }

        for mut err in line_errs {
            if !err.message.starts_with(&format!("line {lineno}:")) {
                err.message = format!("line {lineno}: {}", err.message);
            }
            errors.push(err);
        }

        prev_chain = entry.chain_sha256;
        expected_seq += 1;
    }

    if entries_checked == 0 && errors.is_empty() {
        push_err(
            &mut errors,
            "EMPTY_LEDGER",
            "ledger file contains zero entries",
            None,
            &[],
        );
    }

    let valid = errors.is_empty();
    LedgerVerifyReport {
        valid,
        ledger_path,
        entries_checked,
        negative_results_preserved: negative_count,
        gate_decisions_preserved: gate_decision_count,
        final_chain_sha256: if valid { Some(prev_chain) } else { None },
        errors,
    }
}

/// Input options for appending a validated entity to the append-only JSONL ledger.
#[derive(Debug, Clone)]
pub struct LedgerAppendRequest {
    pub entry_id: String,
    pub entity_type: PntEntityKind,
    pub event_type: String,
    pub author: String,
    pub date: Option<String>,
    pub version: String,
    pub provenance: LedgerProvenance,
    pub indication: Option<String>,
    pub human_target: Option<String>,
    pub gate_ref: Option<String>,
    pub is_negative_result: Option<bool>,
    pub supersedes_entry_id: Option<String>,
    pub notes: Option<String>,
}

/// Validate `payload` and append one cryptographically chained entry to `ledger_path`.
/// Refuses to append if the payload is invalid OR if an existing ledger fails verification.
pub fn append_ledger_entry(
    ledger_path: &Path,
    payload: &Value,
    req: &LedgerAppendRequest,
    allowlist: &HumanTargetAllowlist,
    sandbox: Option<&PathSandbox>,
) -> Result<EvidenceLedgerEntry, Vec<McpErrorDetail>> {
    if req.entity_type == PntEntityKind::LedgerEntry {
        return Err(vec![McpErrorDetail::new(
            "INVALID_ENTITY_TYPE",
            "cannot nest a LedgerEntry inside another LedgerEntry",
            false,
            Vec::new(),
            Some("entity_type".to_string()),
        )]);
    }

    let validation = validate_entity_value(payload, req.entity_type, allowlist);
    if !validation.valid {
        return Err(validation.errors);
    }

    let target_path = if let Some(sbx) = sandbox {
        sbx.validate_write_path(ledger_path)
            .map_err(|e| vec![McpErrorDetail::classify_common(&e.to_string())])?
    } else {
        ledger_path.to_path_buf()
    };

    let (seq, prev_chain, prior_ids) = if target_path.exists() {
        let rep = verify_ledger_file(&target_path, allowlist, sandbox);
        if !rep.valid {
            return Err(rep.errors);
        }
        let existing_text = read_text_bounded(&target_path, sandbox)
            .map_err(|e| vec![McpErrorDetail::classify_common(&e)])?;
        let mut ids = BTreeSet::new();
        for line in existing_text.lines() {
            if let Ok(v) = serde_json::from_str::<Value>(line)
                && let Some(eid) = v.get("entry_id").and_then(Value::as_str)
            {
                ids.insert(eid.to_string());
            }
        }
        let chain = rep
            .final_chain_sha256
            .unwrap_or_else(|| LEDGER_GENESIS_SHA256.to_string());
        (rep.entries_checked + 1, chain, ids)
    } else {
        (1u64, LEDGER_GENESIS_SHA256.to_string(), BTreeSet::new())
    };

    if prior_ids.contains(&req.entry_id) {
        return Err(vec![McpErrorDetail::new(
            "DUPLICATE_ENTRY_ID",
            format!(
                "entry_id '{}' already exists in ledger (retroactive overwrite forbidden)",
                req.entry_id
            ),
            false,
            Vec::new(),
            Some("entry_id".to_string()),
        )]);
    }
    if let Some(ref sup) = req.supersedes_entry_id
        && !prior_ids.contains(sup)
    {
        return Err(vec![McpErrorDetail::new(
            "UNKNOWN_SUPERSEDE_TARGET",
            format!("supersedes_entry_id '{sup}' does not exist in ledger"),
            false,
            Vec::new(),
            Some("supersedes_entry_id".to_string()),
        )]);
    }

    let entity_id = payload
        .get("id")
        .and_then(Value::as_str)
        .unwrap_or("")
        .to_string();
    let indication = req
        .indication
        .clone()
        .or_else(|| {
            payload
                .get("indication")
                .and_then(Value::as_str)
                .map(str::to_string)
        })
        .or_else(|| {
            payload
                .get("applicability_domain")
                .and_then(|ad| ad.get("indications"))
                .and_then(Value::as_array)
                .and_then(|arr| arr.first())
                .and_then(Value::as_str)
                .map(str::to_string)
        })
        .unwrap_or_default();
    let human_target = req
        .human_target
        .clone()
        .or_else(|| {
            payload
                .get("human_target")
                .and_then(Value::as_str)
                .map(str::to_string)
        })
        .or_else(|| {
            payload
                .get("applicability_domain")
                .and_then(|ad| ad.get("human_targets"))
                .and_then(Value::as_array)
                .and_then(|arr| arr.first())
                .and_then(Value::as_str)
                .map(str::to_string)
        })
        .unwrap_or_default();
    let gate_ref = req
        .gate_ref
        .clone()
        .or_else(|| {
            payload
                .get("gate_ref")
                .and_then(Value::as_str)
                .map(str::to_string)
        })
        .or_else(|| {
            payload
                .get("gate")
                .and_then(Value::as_str)
                .map(str::to_string)
        })
        .or_else(|| {
            payload
                .get("decisions")
                .and_then(Value::as_array)
                .and_then(|arr| arr.last())
                .and_then(|d| d.get("gate"))
                .and_then(Value::as_str)
                .map(str::to_string)
        })
        .unwrap_or_default();

    let inferred_neg = payload
        .get("is_negative_result")
        .and_then(Value::as_bool)
        .unwrap_or(false)
        || (req.entity_type == PntEntityKind::GateDecision
            && payload
                .get("decision")
                .and_then(Value::as_str)
                .is_some_and(|d| matches!(d, "fail" | "blocked_scope")));
    let is_negative_result = req.is_negative_result.unwrap_or(inferred_neg) || inferred_neg;

    let payload_sha256 = canonical_sha256_hex(payload).map_err(|e| {
        vec![McpErrorDetail::new(
            "CANONICALIZATION_ERROR",
            e,
            false,
            Vec::new(),
            None,
        )]
    })?;

    let mut entry = EvidenceLedgerEntry {
        schema_version: LEDGER_SCHEMA_VERSION.to_string(),
        seq,
        entry_id: req.entry_id.clone(),
        entity_type: req.entity_type.canonical_name().to_string(),
        entity_id,
        event_type: req.event_type.clone(),
        indication,
        human_target,
        gate_ref,
        is_negative_result,
        author: req.author.clone(),
        date: req.date.clone().unwrap_or_else(utc_now_iso8601),
        version: req.version.clone(),
        provenance: req.provenance.clone(),
        payload: payload.clone(),
        payload_sha256,
        prev_chain_sha256: prev_chain,
        entry_sha256: String::new(),
        chain_sha256: String::new(),
        supersedes_entry_id: req.supersedes_entry_id.clone(),
        notes: req.notes.clone(),
    };

    entry.entry_sha256 = compute_ledger_entry_sha256(&entry).map_err(|e| {
        vec![McpErrorDetail::new(
            "CANONICALIZATION_ERROR",
            e,
            false,
            Vec::new(),
            None,
        )]
    })?;
    entry.chain_sha256 =
        compute_ledger_chain_sha256(&entry.prev_chain_sha256, entry.seq, &entry.entry_sha256);

    let mut entry_errs = Vec::new();
    validate_ledger_entry_standalone(&entry, allowlist, &mut entry_errs);
    if !entry_errs.is_empty() {
        return Err(entry_errs);
    }

    if let Some(parent) = target_path.parent()
        && !parent.as_os_str().is_empty()
    {
        std::fs::create_dir_all(parent).map_err(|e| {
            vec![McpErrorDetail::new(
                "IO_ERROR",
                format!("cannot create parent directory: {e}"),
                false,
                Vec::new(),
                None,
            )]
        })?;
    }
    if target_path.exists()
        && let Ok(meta) = std::fs::symlink_metadata(&target_path)
        && meta.file_type().is_symlink()
    {
        return Err(vec![McpErrorDetail::classify_common(
            "refusing symlink ledger target",
        )]);
    }

    let line = serde_json::to_string(&entry).map_err(|e| {
        vec![McpErrorDetail::new(
            "JSON_ERROR",
            format!("serialize ledger entry failed: {e}"),
            false,
            Vec::new(),
            None,
        )]
    })?;

    let mut file = OpenOptions::new()
        .create(true)
        .append(true)
        .open(&target_path)
        .map_err(|e| {
            vec![McpErrorDetail::new(
                "IO_ERROR",
                format!(
                    "cannot open ledger '{}' for append: {e}",
                    target_path.display()
                ),
                false,
                Vec::new(),
                None,
            )]
        })?;
    writeln!(file, "{line}").map_err(|e| {
        vec![McpErrorDetail::new(
            "IO_ERROR",
            format!("cannot write ledger entry: {e}"),
            false,
            Vec::new(),
            None,
        )]
    })?;
    file.sync_all().map_err(|e| {
        vec![McpErrorDetail::new(
            "IO_ERROR",
            format!("fsync failed on ledger: {e}"),
            false,
            Vec::new(),
            None,
        )]
    })?;

    Ok(entry)
}
