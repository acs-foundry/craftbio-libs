//! CRC-32 verified `.kbpack.zip` archive codec and privacy boundary guards for `CraftBio KB v3`.
//!
//! Layout inside `.kbpack.zip`:
//! - `manifest.json` (`KbPackManifest`)
//! - `studies.json` (`Vec<StudyRecord>`)
//! - `signatures.jsonl` (newline-delimited `SignatureEntry` JSON records)
//! - `measurements.json` (`Vec<AssayMeasurement>`)
//! - `pk_benchmarks.json` (`Vec<PkClinicalBenchmark>`)

use std::path::{Path, PathBuf};

use craftbio_compute::{DataTier, IpTier, sha256::sha256_hex};
use craftbio_report::craft_data_dir;
use craftbio_sandbox::PathSandbox;
use craftbio_scene::{read_verified_zip_bytes_with_limit, write_verified_zip_bytes};
use thiserror::Error;

use crate::schema::{
    AssayMeasurement, KB_SCHEMA_VERSION, KbLayer, KbPack, KbPackManifest, PkClinicalBenchmark,
    SignatureEntry, StudyRecord,
};

/// Hard ceiling for uncompressed `.kbpack.zip` archive bytes (256 MiB).
pub const MAX_KBPACK_UNCOMPRESSED_BYTES: usize = 256 * 1024 * 1024;

#[derive(Debug, Error)]
pub enum KbError {
    #[error("KB archive integrity error: {0}")]
    Archive(#[from] craftbio_scene::SceneError),
    #[error("KB sandbox error: {0}")]
    Sandbox(#[from] craftbio_sandbox::SandboxError),
    #[error("KB JSON serialization error: {0}")]
    Json(#[from] serde_json::Error),
    #[error("KB UTF-8 decode error: {0}")]
    Utf8(#[from] std::string::FromUtf8Error),
    #[error("KB schema error: {0}")]
    Schema(String),
    #[error("KB privacy/IP boundary violation: {0}")]
    PrivacyViolation(String),
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
}

/// Default directory where versioned `.kbpack.zip` overlays live under `$CRAFT_DATA_DIR/knowledge/overlays`.
#[must_use]
pub fn default_kb_overlays_dir() -> PathBuf {
    craft_data_dir().join("knowledge").join("overlays")
}

/// Enforce that no Layer 2 / confidential / clinical-derived pack can ever leave localhost.
pub fn assert_pack_allowed_for_network(manifest: &KbPackManifest) -> Result<(), KbError> {
    if manifest.layer == KbLayer::Layer2PrivateOverlay {
        return Err(KbError::PrivacyViolation(format!(
            "pack '{}' is Layer 2 private overlay and cannot be transmitted to external networks",
            manifest.pack_id
        )));
    }
    if manifest.ip_tier == IpTier::Confidential {
        return Err(KbError::PrivacyViolation(format!(
            "pack '{}' is marked IpTier::Confidential and cannot be transmitted externally",
            manifest.pack_id
        )));
    }
    if manifest.data_tier != DataTier::PublicOnly {
        return Err(KbError::PrivacyViolation(format!(
            "pack '{}' has DataTier::{:?} and is blocked from external transmission",
            manifest.pack_id, manifest.data_tier
        )));
    }
    Ok(())
}

/// Serialize a [`KbPack`] into a CRC-32 verified `.kbpack.zip` byte buffer, updating counts and SHA-256.
pub fn write_kbpack_bytes(pack: &KbPack) -> Result<Vec<u8>, KbError> {
    let studies_bytes = serde_json::to_vec_pretty(&pack.studies)?;
    let mut sig_buf = String::new();
    for entry in &pack.signatures {
        sig_buf.push_str(&serde_json::to_string(entry)?);
        sig_buf.push('\n');
    }
    let sig_bytes = sig_buf.into_bytes();
    let meas_bytes = serde_json::to_vec_pretty(&pack.measurements)?;
    let pk_bytes = serde_json::to_vec_pretty(&pack.pk_benchmarks)?;

    let mut digest_input = Vec::with_capacity(
        studies_bytes.len() + sig_bytes.len() + meas_bytes.len() + pk_bytes.len(),
    );
    digest_input.extend_from_slice(&studies_bytes);
    digest_input.extend_from_slice(&sig_bytes);
    digest_input.extend_from_slice(&meas_bytes);
    digest_input.extend_from_slice(&pk_bytes);

    let mut manifest = pack.manifest.clone();
    manifest.schema_version = KB_SCHEMA_VERSION.to_string();
    manifest.study_count = pack.studies.len();
    manifest.signature_count = pack.signatures.len();
    manifest.measurement_count = pack.measurements.len();
    manifest.pk_benchmark_count = pack.pk_benchmarks.len();
    manifest.source_sha256 = sha256_hex(&digest_input);

    let manifest_bytes = serde_json::to_vec_pretty(&manifest)?;
    let zip_bytes = write_verified_zip_bytes(&[
        ("manifest.json", manifest_bytes.as_slice()),
        ("studies.json", studies_bytes.as_slice()),
        ("signatures.jsonl", sig_bytes.as_slice()),
        ("measurements.json", meas_bytes.as_slice()),
        ("pk_benchmarks.json", pk_bytes.as_slice()),
    ])?;
    Ok(zip_bytes)
}

/// Parse and verify a `.kbpack.zip` byte slice (CRC-32, decompression bomb limit, schema version).
pub fn read_kbpack_bytes(zip_bytes: &[u8]) -> Result<KbPack, KbError> {
    let entries = read_verified_zip_bytes_with_limit(zip_bytes, MAX_KBPACK_UNCOMPRESSED_BYTES)?;

    let manifest_raw = entries
        .get("manifest.json")
        .ok_or_else(|| KbError::Schema("missing manifest.json in .kbpack.zip".to_string()))?;
    let manifest: KbPackManifest = serde_json::from_slice(manifest_raw)?;
    if manifest.schema_version != KB_SCHEMA_VERSION {
        return Err(KbError::Schema(format!(
            "unsupported KB schema '{}' (expected '{KB_SCHEMA_VERSION}')",
            manifest.schema_version
        )));
    }

    let studies: Vec<StudyRecord> = match entries.get("studies.json") {
        Some(raw) => serde_json::from_slice(raw)?,
        None => Vec::new(),
    };

    let mut signatures = Vec::new();
    if let Some(raw) = entries.get("signatures.jsonl") {
        let text = String::from_utf8(raw.clone())?;
        for (idx, line) in text.lines().enumerate() {
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }
            let entry: SignatureEntry = serde_json::from_str(trimmed)
                .map_err(|e| KbError::Schema(format!("signatures.jsonl line {}: {e}", idx + 1)))?;
            signatures.push(entry);
        }
    }

    let measurements: Vec<AssayMeasurement> = match entries.get("measurements.json") {
        Some(raw) => serde_json::from_slice(raw)?,
        None => Vec::new(),
    };
    let pk_benchmarks: Vec<PkClinicalBenchmark> = match entries.get("pk_benchmarks.json") {
        Some(raw) => serde_json::from_slice(raw)?,
        None => Vec::new(),
    };

    Ok(KbPack {
        manifest,
        studies,
        signatures,
        measurements,
        pk_benchmarks,
    })
}

/// Read a `.kbpack.zip` through a kernel-confined [`PathSandbox`].
pub fn read_kbpack_sandboxed(sandbox: &PathSandbox, path: &Path) -> Result<KbPack, KbError> {
    let (_resolved, bytes) =
        sandbox.read_bytes_limited(path, MAX_KBPACK_UNCOMPRESSED_BYTES as u64)?;
    read_kbpack_bytes(&bytes)
}
