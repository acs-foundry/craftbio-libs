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
use serde::{Deserialize, Serialize};
use thiserror::Error;

use crate::schema::{
    AssayMeasurement, KB_SCHEMA_VERSION, KbLayer, KbPack, KbPackManifest, PkClinicalBenchmark,
    ReanalysisProvenance, ReanalysisStepArtifact, SignatureEntry, StudyRecord,
    StudyRetentionPolicy,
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

/// Default directory where immutable Layer 2 full-pipeline experiment audit bundles live under
/// `$CRAFT_DATA_DIR/knowledge/experiments`.
#[must_use]
pub fn default_kb_experiments_dir() -> PathBuf {
    craft_data_dir().join("knowledge").join("experiments")
}

/// Verification summary for a `StudyRecord`'s `ReanalysisProvenance` and optional Layer 2 audit bundle.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReanalysisBundleVerification {
    pub study_id: String,
    pub layer: KbLayer,
    pub retention_policy: StudyRetentionPolicy,
    pub policy_invariant_ok: bool,
    pub chain_verified: bool,
    pub files_checked: usize,
    pub issues: Vec<String>,
}

/// Deterministically compute the cumulative SHA-256 chain over a `FullReproduciblePipeline` bundle:
/// `SHA256("craftbio-reanalysis/1.0" || input_sha256 || params_sha256)` chained sequentially across
/// every ordered step artifact `(step_index, step_name, relative_path, sha256, bytes)`.
#[must_use]
pub fn compute_reanalysis_bundle_chain(
    input_sha256: &str,
    params_sha256: &str,
    steps: &[ReanalysisStepArtifact],
) -> String {
    let mut chain = sha256_hex(
        format!("craftbio-reanalysis/1.0|{input_sha256}|{params_sha256}").as_bytes(),
    );
    for step in steps {
        chain = sha256_hex(
            format!(
                "{chain}|{}|{}|{}|{}|{}",
                step.step_index, step.step_name, step.relative_path, step.sha256, step.bytes
            )
            .as_bytes(),
        );
    }
    chain
}

/// Enforce the dual-retention privacy and storage invariant on a [`StudyRecord`]:
/// - `BiologicalInterpretationOnly` (public repositories / literature): MUST NOT carry raw
///   `artifact_bundle_relpath` or step artifact lists.
/// - `FullReproduciblePipeline` (own laboratory experiments): MUST live in
///   [`KbLayer::Layer2PrivateOverlay`], NEVER in Layer 0 or Layer 1, and MUST declare a
///   non-empty bundle path, step list, and valid SHA-256 chain.
pub fn enforce_retention_privacy_invariant(study: &StudyRecord) -> Result<(), KbError> {
    let Some(re) = &study.reanalysis else {
        return Ok(());
    };
    match re.retention_policy {
        StudyRetentionPolicy::BiologicalInterpretationOnly => {
            if re.artifact_bundle_relpath.is_some() || !re.steps.is_empty() {
                return Err(KbError::PrivacyViolation(format!(
                    "study '{}' declares BiologicalInterpretationOnly (repository mode) but attaches raw pipeline bundle artifacts",
                    study.study_id
                )));
            }
        }
        StudyRetentionPolicy::FullReproduciblePipeline => {
            if study.layer != KbLayer::Layer2PrivateOverlay {
                return Err(KbError::PrivacyViolation(format!(
                    "study '{}' declares FullReproduciblePipeline (own experiment) but targets {:?}; full pipeline bundles are restricted strictly to Layer 2 private overlays",
                    study.study_id, study.layer
                )));
            }
            if re.artifact_bundle_relpath.as_deref().unwrap_or("").trim().is_empty() {
                return Err(KbError::Schema(format!(
                    "study '{}' declares FullReproduciblePipeline without artifact_bundle_relpath",
                    study.study_id
                )));
            }
            if re.steps.is_empty() {
                return Err(KbError::Schema(format!(
                    "study '{}' declares FullReproduciblePipeline without recorded pipeline steps",
                    study.study_id
                )));
            }
            let input_sha = re.input_sha256.as_deref().unwrap_or("");
            let expected = compute_reanalysis_bundle_chain(input_sha, &re.params_sha256, &re.steps);
            if re.bundle_chain_sha256.as_deref() != Some(expected.as_str()) {
                return Err(KbError::Schema(format!(
                    "study '{}' FullReproduciblePipeline bundle_chain_sha256 mismatch",
                    study.study_id
                )));
            }
        }
    }
    Ok(())
}

/// Verify a `StudyRecord`'s retention policy and, when `FullReproduciblePipeline` is active and
/// `experiments_root` is provided, cryptographically verify every step file on disk through a
/// kernel-confined [`PathSandbox`].
pub fn verify_reanalysis_bundle_on_disk(
    study: &StudyRecord,
    experiments_root: Option<&Path>,
) -> ReanalysisBundleVerification {
    let Some(re) = &study.reanalysis else {
        return ReanalysisBundleVerification {
            study_id: study.study_id.clone(),
            layer: study.layer,
            retention_policy: StudyRetentionPolicy::BiologicalInterpretationOnly,
            policy_invariant_ok: true,
            chain_verified: true,
            files_checked: 0,
            issues: Vec::new(),
        };
    };

    let mut issues = Vec::new();
    let invariant_ok = match enforce_retention_privacy_invariant(study) {
        Ok(()) => true,
        Err(e) => {
            issues.push(e.to_string());
            false
        }
    };

    if re.retention_policy == StudyRetentionPolicy::BiologicalInterpretationOnly {
        return ReanalysisBundleVerification {
            study_id: study.study_id.clone(),
            layer: study.layer,
            retention_policy: re.retention_policy,
            policy_invariant_ok: invariant_ok,
            chain_verified: invariant_ok,
            files_checked: 0,
            issues,
        };
    }

    let mut files_checked = 0usize;
    let mut disk_ok = invariant_ok;
    if let (Some(root), Some(rel)) = (experiments_root, re.artifact_bundle_relpath.as_deref()) {
        if rel.contains("..") || Path::new(rel).is_absolute() {
            issues.push(format!("unsafe artifact_bundle_relpath '{rel}'"));
            disk_ok = false;
        } else {
            let bundle_dir = root.join(rel);
            match PathSandbox::new(
                Some(bundle_dir.clone()),
                Some(bundle_dir.clone()),
                MAX_KBPACK_UNCOMPRESSED_BYTES as u64,
            ) {
                Ok(sb) => {
                    let mut recomputed_steps = Vec::with_capacity(re.steps.len());
                    for step in &re.steps {
                        if step.relative_path.contains("..")
                            || Path::new(&step.relative_path).is_absolute()
                        {
                            issues.push(format!(
                                "step '{}' has unsafe relative_path '{}'",
                                step.step_name, step.relative_path
                            ));
                            disk_ok = false;
                            continue;
                        }
                        let full_step = bundle_dir.join(&step.relative_path);
                        match sb.read_bytes_limited(&full_step, MAX_KBPACK_UNCOMPRESSED_BYTES as u64)
                        {
                            Ok((_p, bytes)) => {
                                files_checked += 1;
                                let actual_sha = sha256_hex(&bytes);
                                let actual_len = bytes.len() as u64;
                                if actual_sha != step.sha256 {
                                    issues.push(format!(
                                        "step '{}' SHA-256 mismatch (expected {}, got {})",
                                        step.step_name, step.sha256, actual_sha
                                    ));
                                    disk_ok = false;
                                }
                                if actual_len != step.bytes {
                                    issues.push(format!(
                                        "step '{}' byte length mismatch (expected {}, got {})",
                                        step.step_name, step.bytes, actual_len
                                    ));
                                    disk_ok = false;
                                }
                                recomputed_steps.push(ReanalysisStepArtifact {
                                    step_index: step.step_index,
                                    step_name: step.step_name.clone(),
                                    relative_path: step.relative_path.clone(),
                                    sha256: actual_sha,
                                    bytes: actual_len,
                                });
                            }
                            Err(e) => {
                                issues.push(format!(
                                    "step '{}' unreadable at '{}': {e}",
                                    step.step_name, step.relative_path
                                ));
                                disk_ok = false;
                            }
                        }
                    }
                    if disk_ok {
                        let input_sha = re.input_sha256.as_deref().unwrap_or("");
                        let chain = compute_reanalysis_bundle_chain(
                            input_sha,
                            &re.params_sha256,
                            &recomputed_steps,
                        );
                        if re.bundle_chain_sha256.as_deref() != Some(chain.as_str()) {
                            issues.push(format!(
                                "recomputed disk chain '{chain}' does not match manifest chain"
                            ));
                            disk_ok = false;
                        }
                    }
                }
                Err(e) => {
                    issues.push(format!(
                        "experiment bundle directory '{}' unavailable: {e}",
                        bundle_dir.display()
                    ));
                    disk_ok = false;
                }
            }
        }
    }

    ReanalysisBundleVerification {
        study_id: study.study_id.clone(),
        layer: study.layer,
        retention_policy: re.retention_policy,
        policy_invariant_ok: invariant_ok,
        chain_verified: disk_ok,
        files_checked,
        issues,
    }
}

/// Upsert a deeply phenotyped `StudyRecord` and its associated `SignatureEntry` rows into a
/// [`KbPack`] (replacing any previous record with the same `study_id`), enforcing layer alignment
/// and the dual-retention privacy invariant.
pub fn upsert_study_into_kbpack(
    pack: &mut KbPack,
    study: StudyRecord,
    signatures: Vec<SignatureEntry>,
) -> Result<(), KbError> {
    if study.layer != pack.manifest.layer {
        return Err(KbError::PrivacyViolation(format!(
            "cannot upsert study '{}' ({:?}) into pack '{}' ({:?})",
            study.study_id, study.layer, pack.manifest.pack_id, pack.manifest.layer
        )));
    }
    enforce_retention_privacy_invariant(&study)?;
    if pack.manifest.layer != KbLayer::Layer2PrivateOverlay
        && (study.evidence.data_tier != DataTier::PublicOnly
            || study.evidence.ip_tier == IpTier::Confidential)
    {
        return Err(KbError::PrivacyViolation(format!(
            "cannot upsert private/confidential study '{}' into public pack '{}'",
            study.study_id, pack.manifest.pack_id
        )));
    }
    let sid = study.study_id.clone();
    pack.studies.retain(|s| s.study_id != sid);
    pack.signatures.retain(|s| s.study_id != sid);
    pack.studies.push(study);
    pack.signatures.extend(signatures);
    pack.manifest.study_count = pack.studies.len();
    pack.manifest.signature_count = pack.signatures.len();
    Ok(())
}

/// Helper constructor for [`ReanalysisProvenance`] that automatically computes the SHA-256 chain
/// when `retention_policy == FullReproduciblePipeline`.
#[must_use]
#[allow(clippy::too_many_arguments)]
pub fn build_reanalysis_provenance(
    retention_policy: StudyRetentionPolicy,
    source_accession: Option<String>,
    engine_name: String,
    engine_version: String,
    executed_utc: String,
    input_sha256: Option<String>,
    params_sha256: String,
    suppressed_modules: Vec<String>,
    triggered_guardrails: Vec<String>,
    pathway_summaries: Vec<crate::schema::PathwayInterpretationSummary>,
    artifact_bundle_relpath: Option<String>,
    steps: Vec<ReanalysisStepArtifact>,
) -> ReanalysisProvenance {
    match retention_policy {
        StudyRetentionPolicy::BiologicalInterpretationOnly => ReanalysisProvenance {
            retention_policy,
            source_accession,
            engine_name,
            engine_version,
            executed_utc,
            input_sha256,
            params_sha256,
            suppressed_modules,
            triggered_guardrails,
            pathway_summaries,
            artifact_bundle_relpath: None,
            bundle_chain_sha256: None,
            steps: Vec::new(),
        },
        StudyRetentionPolicy::FullReproduciblePipeline => {
            let chain = compute_reanalysis_bundle_chain(
                input_sha256.as_deref().unwrap_or(""),
                &params_sha256,
                &steps,
            );
            ReanalysisProvenance {
                retention_policy,
                source_accession,
                engine_name,
                engine_version,
                executed_utc,
                input_sha256,
                params_sha256,
                suppressed_modules,
                triggered_guardrails,
                pathway_summaries,
                artifact_bundle_relpath,
                bundle_chain_sha256: Some(chain),
                steps,
            }
        }
    }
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

/// Validate that a `pack_id` matches `^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$` and contains no `..`,
/// preventing path traversal when `pack_id` is used as a filename stem in staging or store slots.
pub fn validate_pack_id(pack_id: &str) -> Result<(), KbError> {
    let bytes = pack_id.as_bytes();
    if bytes.is_empty() || bytes.len() > 128 {
        return Err(KbError::Schema(format!(
            "invalid pack_id '{pack_id}': must be 1..=128 ASCII characters matching ^[A-Za-z0-9][A-Za-z0-9._-]{{0,127}}$"
        )));
    }
    if !bytes[0].is_ascii_alphanumeric()
        || pack_id.contains("..")
        || !bytes
            .iter()
            .all(|b| b.is_ascii_alphanumeric() || matches!(b, b'.' | b'_' | b'-'))
    {
        return Err(KbError::Schema(format!(
            "invalid pack_id '{pack_id}': must match ^[A-Za-z0-9][A-Za-z0-9._-]{{0,127}}$ without '..'"
        )));
    }
    Ok(())
}

/// Serialize a [`KbPack`] into a CRC-32 verified `.kbpack.zip` byte buffer, updating counts and SHA-256.
pub fn write_kbpack_bytes(pack: &KbPack) -> Result<Vec<u8>, KbError> {
    validate_pack_id(&pack.manifest.pack_id)?;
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
    validate_pack_id(&manifest.pack_id)?;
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
