//! Shared CraftBio MCP structured error & execution provenance contracts.
//!
//! Aligned with the CraftBio architect handoff (`GeneCraft 0.4.0` + `fw-bio-broker 0.2.0`):
//! - Structured error detail: `{code, message, retryable, valid_values, field}` used in both
//!   JSON-RPC `error.data` and MCP tool `structuredContent.error`.
//! - Execution provenance: `{engine, version, spec_sha256, effective_params}` attached to
//!   artifact/content-producing MCP and CLI tool outputs.

use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

/// Uniform structured error detail shared across all CraftBio MCP servers.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct McpErrorDetail {
    pub code: String,
    pub message: String,
    pub retryable: bool,
    pub valid_values: Vec<String>,
    pub field: Option<String>,
}

impl McpErrorDetail {
    /// Construct a structured error detail with explicit fields.
    #[must_use]
    pub fn new(
        code: impl Into<String>,
        message: impl Into<String>,
        retryable: bool,
        valid_values: Vec<String>,
        field: Option<String>,
    ) -> Self {
        Self {
            code: code.into(),
            message: message.into(),
            retryable,
            valid_values,
            field,
        }
    }

    /// Classify a generic tool error message into the shared CraftBio error contract.
    /// Domain-specific servers (e.g., GeneCraft) can intercept their own vocabulary first and
    /// delegate common patterns (`MISSING_REQUIRED`, `SANDBOX_ERROR`, `UNKNOWN_TOOL`,
    /// `APPROVAL_REQUIRED`, `TOOL_ERROR`) here.
    #[must_use]
    pub fn classify_common(message: &str) -> Self {
        let lower = message.to_ascii_lowercase();
        let quoted_field = extract_quoted_field(message);
        let (code, retryable, field): (&str, bool, Option<String>) =
            if lower.contains("missing required") || lower.contains("missing parameter") {
                ("MISSING_REQUIRED", true, quoted_field)
            } else if lower.contains("high-consequence") || lower.contains("high_consequence") {
                (
                    "HIGH_CONSEQUENCE_BLOCKED",
                    false,
                    Some("risk_class".to_string()),
                )
            } else if lower.contains("approval") {
                ("APPROVAL_REQUIRED", false, Some("approval_id".to_string()))
            } else if lower.contains("sandbox")
                || lower.contains("outside authorized root")
                || lower.contains("outside sandbox root")
                || lower.contains("escapes sandbox")
                || lower.contains("symlink")
                || lower.contains("no --read-root")
                || lower.contains("no --write-root")
            {
                ("SANDBOX_ERROR", false, None)
            } else if lower.contains("unknown tool") {
                ("UNKNOWN_TOOL", true, None)
            } else if lower.contains("unauthorized") || lower.contains("auth token") {
                ("AUTH_REQUIRED", false, None)
            } else {
                ("TOOL_ERROR", false, None)
            };
        Self {
            code: code.to_string(),
            message: message.to_string(),
            retryable,
            valid_values: Vec::new(),
            field,
        }
    }

    /// Serialize directly into the canonical JSON object `{code, message, retryable, valid_values, field}`.
    #[must_use]
    pub fn to_json_value(&self) -> Value {
        json!({
            "code": self.code,
            "message": self.message,
            "retryable": self.retryable,
            "valid_values": self.valid_values,
            "field": self.field,
        })
    }
}

/// Extract the first single-quoted token from an error message (e.g. `"missing required 'smiles'"`).
#[must_use]
pub fn extract_quoted_field(message: &str) -> Option<String> {
    message.find('\'').and_then(|start| {
        message[start + 1..]
            .find('\'')
            .map(|rel_end| message[start + 1..start + 1 + rel_end].trim().to_string())
            .filter(|s| !s.is_empty())
    })
}

/// Uniform provenance block embedded in CraftBio MCP/CLI tool outputs.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ToolProvenance {
    pub engine: String,
    pub version: String,
    pub spec_sha256: String,
    pub effective_params: Value,
}

impl ToolProvenance {
    /// Construct a provenance block with explicit engine metadata, input digest, and effective parameters.
    #[must_use]
    pub fn new(
        engine: impl Into<String>,
        version: impl Into<String>,
        spec_sha256: impl Into<String>,
        effective_params: Value,
    ) -> Self {
        Self {
            engine: engine.into(),
            version: version.into(),
            spec_sha256: spec_sha256.into(),
            effective_params,
        }
    }

    /// Serialize directly into `{engine, version, spec_sha256, effective_params}`.
    #[must_use]
    pub fn to_json_value(&self) -> Value {
        json!({
            "engine": self.engine,
            "version": self.version,
            "spec_sha256": self.spec_sha256,
            "effective_params": self.effective_params,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classifies_common_mcp_errors_consistently() {
        let missing = McpErrorDetail::classify_common("missing required 'smiles' parameter");
        assert_eq!(missing.code, "MISSING_REQUIRED");
        assert!(missing.retryable);
        assert_eq!(missing.field.as_deref(), Some("smiles"));

        let sbx = McpErrorDetail::classify_common("path '/etc/passwd' escapes sandbox root");
        assert_eq!(sbx.code, "SANDBOX_ERROR");
        assert!(!sbx.retryable);

        let unk = McpErrorDetail::classify_common("unknown tool 'foo'");
        assert_eq!(unk.code, "UNKNOWN_TOOL");
        assert!(unk.retryable);

        let v = missing.to_json_value();
        assert_eq!(v["code"], "MISSING_REQUIRED");
        assert_eq!(v["field"], "smiles");
        assert_eq!(v["valid_values"], json!([]));
    }

    #[test]
    fn tool_provenance_serializes_canonical_shape() {
        let prov = ToolProvenance::new(
            "chemcraft-cli",
            "2.3.0",
            "0123456789abcdef",
            json!({"smiles": "CCO"}),
        );
        let v = prov.to_json_value();
        assert_eq!(v["engine"], "chemcraft-cli");
        assert_eq!(v["version"], "2.3.0");
        assert_eq!(v["spec_sha256"], "0123456789abcdef");
        assert_eq!(v["effective_params"]["smiles"], "CCO");
    }
}
