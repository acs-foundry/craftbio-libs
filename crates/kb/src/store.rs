//! Canonical read-only content-addressed KB overlay store (`kb-overlay-store/1.0`, DEC-2201f47c).
//!
//! This module is the **single authoritative implementation** for promoting staged capsule overlays
//! into the common read-only CraftBio KB store (`$CRAFT_DATA_DIR/knowledge/store/overlays/<16-hex>/`),
//! invoked exclusively by `fw` after interactive confirmation by SM.
//!
//! Layout per immutable slot (`0o555` directory, `0o444` files):
//! - `<pack_id>.kbpack.zip`
//! - `<pack_id>.sqlite` (optional SQLite mirror)
//! - `MANIFEST.json` (`OverlayStoreManifest`, schema `kb-overlay-store/1.0`, mandatory complete B3 provenance)
//! - Append-only audit log at `<store_root>/overlays_history.jsonl`

use std::collections::BTreeMap;
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use craftbio_compute::sha256::sha256_hex;
use craftbio_report::craft_data_dir;
use serde::{Deserialize, Serialize};

use crate::pack::{KbError, read_kbpack_bytes, validate_pack_id};

pub const OVERLAY_STORE_SCHEMA_VERSION: &str = "kb-overlay-store/1.0";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PublicationStatus {
    ValidadoNoPublicado,
    Publicado,
}

impl PublicationStatus {
    pub fn parse_str(raw: &str) -> Result<Self, KbError> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "validado_no_publicado" => Ok(Self::ValidadoNoPublicado),
            "publicado" => Ok(Self::Publicado),
            other => Err(KbError::Schema(format!(
                "invalid publication_status '{other}' (expected: validado_no_publicado or publicado)"
            ))),
        }
    }

    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::ValidadoNoPublicado => "validado_no_publicado",
            Self::Publicado => "publicado",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PromotionProvenance {
    pub source_capsule: String,
    pub run_id: String,
    pub result_sha256: String,
    pub promoted_utc: String,
    pub publication_status: PublicationStatus,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub approved_by: Option<String>,
}

impl PromotionProvenance {
    /// Enforce mandatory complete provenance (DEC-2201f47c): capsule, run, 64-hex SHA-256, timestamp, status.
    pub fn validate_complete(&self) -> Result<(), KbError> {
        if self.source_capsule.trim().is_empty() {
            return Err(KbError::Schema("provenance.source_capsule is required".to_string()));
        }
        if self.run_id.trim().is_empty() {
            return Err(KbError::Schema("provenance.run_id is required".to_string()));
        }
        let sha = self.result_sha256.trim();
        if sha.len() != 64 || !sha.bytes().all(|b| b.is_ascii_hexdigit()) {
            return Err(KbError::Schema(format!(
                "provenance.result_sha256 must be a 64-hex SHA-256 digest (got '{sha}')"
            )));
        }
        if self.promoted_utc.trim().is_empty() {
            return Err(KbError::Schema("provenance.promoted_utc is required".to_string()));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StoreFileEntry {
    pub role: String,
    pub filename: String,
    pub bytes: u64,
    pub sha256: String,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct OverlayStoreManifest {
    pub schema_version: String,
    pub pack_id: String,
    pub pack_name: String,
    pub layer: String,
    pub data_tier: String,
    pub ip_tier: String,
    pub hash_prefix: String,
    pub bundle_sha256: String,
    pub kb_pack_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kb_sqlite_sha256: Option<String>,
    pub stored_utc: String,
    pub files: Vec<StoreFileEntry>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub provenance: Option<PromotionProvenance>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct OverlayHistoryEntry {
    pub stored_utc: String,
    pub pack_id: String,
    pub hash_prefix: String,
    pub bundle_sha256: String,
    pub kb_pack_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kb_sqlite_sha256: Option<String>,
    pub layer: String,
    pub data_tier: String,
    pub ip_tier: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source_capsule: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub run_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub result_sha256: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub publication_status: Option<PublicationStatus>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub approved_by: Option<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PromoteOverlayResult {
    pub already_exists: bool,
    pub slot_dir: String,
    pub manifest_path: String,
    pub history_path: String,
    pub manifest: OverlayStoreManifest,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StoreSlotVerification {
    pub hash_prefix: String,
    pub pack_id: String,
    pub slot_dir: String,
    pub ok: bool,
    pub read_only_ok: bool,
    pub files_checked: usize,
    pub errors: Vec<String>,
    pub warnings: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OverlayStoreVerifyReport {
    pub store_dir: String,
    pub all_ok: bool,
    pub slots_checked: usize,
    pub history_entries: usize,
    pub corrupt_history_lines: usize,
    pub warnings: Vec<String>,
    pub slots: Vec<StoreSlotVerification>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OverlayStoreListReport {
    pub store_dir: String,
    pub count: usize,
    pub history_entries: usize,
    pub corrupt_history_lines: usize,
    pub warnings: Vec<String>,
    pub entries: Vec<OverlayStoreManifest>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BackfillManifestResult {
    pub dry_run: bool,
    pub written: bool,
    pub manifest_path: String,
    pub manifest: OverlayStoreManifest,
}

#[must_use]
pub fn default_kb_overlay_store_dir() -> PathBuf {
    craft_data_dir()
        .join("knowledge")
        .join("store")
        .join("overlays")
}

#[must_use]
pub fn utc_now_iso8601() -> String {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let days = (secs / 86_400) as i64;
    let rem = secs % 86_400;
    let hour = rem / 3600;
    let min = (rem % 3600) / 60;
    let sec = rem % 60;
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = (z - era * 146_097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = y + i64::from(month <= 2);
    format!("{year:04}-{month:02}-{day:02}T{hour:02}:{min:02}:{sec:02}Z")
}

#[must_use]
pub fn compute_overlay_bundle_hash(
    zip_sha256: &str,
    sqlite_sha256: Option<&str>,
) -> (String, String) {
    let bundle_sha = match sqlite_sha256 {
        Some(sq) if !sq.trim().is_empty() => sha256_hex(format!("{zip_sha256}|{sq}").as_bytes()),
        _ => zip_sha256.to_string(),
    };
    let prefix: String = bundle_sha.chars().take(16).collect();
    (bundle_sha, prefix)
}

/// Validate a pack selector: either a 16-hex hash prefix or a valid `pack_id`.
pub fn validate_store_selector(selector: &str) -> Result<(), KbError> {
    let s = selector.trim();
    if s.len() == 16 && s.bytes().all(|b| b.is_ascii_hexdigit()) {
        return Ok(());
    }
    validate_pack_id(s)
}

#[cfg(unix)]
fn set_readonly_file(path: &Path) -> Result<(), KbError> {
    use std::os::unix::fs::PermissionsExt;
    fs::set_permissions(path, fs::Permissions::from_mode(0o444))?;
    Ok(())
}

#[cfg(not(unix))]
fn set_readonly_file(path: &Path) -> Result<(), KbError> {
    let mut perms = fs::metadata(path)?.permissions();
    perms.set_readonly(true);
    fs::set_permissions(path, perms)?;
    Ok(())
}

#[cfg(unix)]
fn set_readonly_dir(path: &Path) -> Result<(), KbError> {
    use std::os::unix::fs::PermissionsExt;
    fs::set_permissions(path, fs::Permissions::from_mode(0o555))?;
    Ok(())
}

#[cfg(not(unix))]
fn set_readonly_dir(path: &Path) -> Result<(), KbError> {
    let mut perms = fs::metadata(path)?.permissions();
    perms.set_readonly(true);
    fs::set_permissions(path, perms)?;
    Ok(())
}

#[cfg(unix)]
fn set_writable_dir(path: &Path) {
    use std::os::unix::fs::PermissionsExt;
    let _ = fs::set_permissions(path, fs::Permissions::from_mode(0o755));
}

#[cfg(not(unix))]
fn set_writable_dir(_path: &Path) {}

#[cfg(unix)]
fn is_path_readonly(path: &Path) -> bool {
    use std::os::unix::fs::PermissionsExt;
    fs::metadata(path)
        .map(|m| (m.permissions().mode() & 0o222) == 0)
        .unwrap_or(false)
}

#[cfg(not(unix))]
fn is_path_readonly(path: &Path) -> bool {
    fs::metadata(path)
        .map(|m| m.permissions().readonly())
        .unwrap_or(false)
}

/// Read `overlays_history.jsonl`, returning valid entries plus the exact count of corrupt lines.
pub fn read_overlay_history(store_root: &Path) -> Result<(Vec<OverlayHistoryEntry>, usize), KbError> {
    let history_path = store_root.join("overlays_history.jsonl");
    if !history_path.is_file() {
        return Ok((Vec::new(), 0));
    }
    let raw = fs::read_to_string(&history_path)?;
    let mut out = Vec::new();
    let mut corrupt = 0usize;
    for line in raw.lines() {
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        match serde_json::from_str::<OverlayHistoryEntry>(trimmed) {
            Ok(entry) => out.push(entry),
            Err(_) => corrupt += 1,
        }
    }
    Ok((out, corrupt))
}

fn verify_slot_dir(dir: &Path, dir_name: &str) -> StoreSlotVerification {
    let mut errors = Vec::new();
    let mut warnings = Vec::new();
    let mut files_checked = 0usize;
    let mut read_only_ok = is_path_readonly(dir);
    if !read_only_ok {
        warnings.push(format!("slot directory '{dir_name}' is writable"));
    }

    let manifest_path = dir.join("MANIFEST.json");
    if !manifest_path.is_file() {
        errors.push("missing mandatory MANIFEST.json".to_string());
        return StoreSlotVerification {
            hash_prefix: dir_name.to_string(),
            pack_id: String::new(),
            slot_dir: dir.display().to_string(),
            ok: false,
            read_only_ok,
            files_checked: 0,
            errors,
            warnings,
        };
    }
    if !is_path_readonly(&manifest_path) {
        read_only_ok = false;
        warnings.push("MANIFEST.json is writable".to_string());
    }

    let manifest = match fs::read_to_string(&manifest_path)
        .map_err(|e| e.to_string())
        .and_then(|raw| serde_json::from_str::<OverlayStoreManifest>(&raw).map_err(|e| e.to_string()))
    {
        Ok(m) => m,
        Err(e) => {
            errors.push(format!("invalid MANIFEST.json: {e}"));
            return StoreSlotVerification {
                hash_prefix: dir_name.to_string(),
                pack_id: String::new(),
                slot_dir: dir.display().to_string(),
                ok: false,
                read_only_ok,
                files_checked: 0,
                errors,
                warnings,
            };
        }
    };

    if let Err(e) = validate_pack_id(&manifest.pack_id) {
        errors.push(format!("invalid manifest.pack_id: {e}"));
    }
    if manifest.hash_prefix != dir_name {
        errors.push(format!(
            "directory name '{dir_name}' != manifest.hash_prefix '{}'",
            manifest.hash_prefix
        ));
    }
    if let Some(ref prov) = manifest.provenance
        && let Err(e) = prov.validate_complete()
    {
        errors.push(format!("invalid manifest.provenance: {e}"));
    }

    if manifest.files.is_empty() {
        errors.push("manifest.files must not be empty".to_string());
    }

    let mut actual_zip_sha: Option<String> = None;
    let mut actual_sqlite_sha: Option<String> = None;
    let canon_dir = fs::canonicalize(dir).unwrap_or_else(|_| dir.to_path_buf());

    for f in &manifest.files {
        if f.filename.is_empty()
            || f.filename.contains('/')
            || f.filename.contains('\\')
            || f.filename.contains("..")
        {
            errors.push(format!("unsafe manifest filename '{}'", f.filename));
            continue;
        }
        let fpath = dir.join(&f.filename);
        if !fpath.is_file() {
            errors.push(format!("missing file '{}'", f.filename));
            continue;
        }
        if let Ok(cf) = fs::canonicalize(&fpath)
            && !cf.starts_with(&canon_dir)
        {
            errors.push(format!("file '{}' escapes slot directory", f.filename));
            continue;
        }
        if !is_path_readonly(&fpath) {
            read_only_ok = false;
            warnings.push(format!("file '{}' is writable", f.filename));
        }
        match fs::read(&fpath) {
            Ok(bytes) => {
                files_checked += 1;
                let actual_sha = sha256_hex(&bytes);
                if actual_sha != f.sha256 {
                    errors.push(format!(
                        "SHA-256 mismatch for '{}': expected {}, got {actual_sha}",
                        f.filename, f.sha256
                    ));
                }
                if bytes.len() as u64 != f.bytes {
                    errors.push(format!(
                        "size mismatch for '{}': expected {}B, got {}B",
                        f.filename,
                        f.bytes,
                        bytes.len()
                    ));
                }
                if f.role == "kbpack_zip" {
                    actual_zip_sha = Some(actual_sha);
                } else if f.role == "kb_sqlite" {
                    actual_sqlite_sha = Some(actual_sha);
                }
            }
            Err(e) => errors.push(format!("unreadable '{}': {e}", f.filename)),
        }
    }

    match actual_zip_sha.as_deref() {
        None => errors.push("manifest.files missing mandatory 'kbpack_zip' entry".to_string()),
        Some(real_zip) => {
            if real_zip != manifest.kb_pack_sha256 {
                errors.push(format!(
                    "kbpack_zip SHA-256 ({real_zip}) != manifest.kb_pack_sha256 ({})",
                    manifest.kb_pack_sha256
                ));
            }
            if let Some(ref exp_sq) = manifest.kb_sqlite_sha256 {
                match actual_sqlite_sha.as_deref() {
                    None => errors.push(
                        "manifest declares kb_sqlite_sha256 but manifest.files has no 'kb_sqlite' entry"
                            .to_string(),
                    ),
                    Some(real_sq) if real_sq != exp_sq => errors.push(format!(
                        "kb_sqlite SHA-256 ({real_sq}) != manifest.kb_sqlite_sha256 ({exp_sq})"
                    )),
                    Some(_) => {}
                }
            }
            let (recomputed_bundle, recomputed_prefix) =
                compute_overlay_bundle_hash(real_zip, actual_sqlite_sha.as_deref());
            if recomputed_bundle != manifest.bundle_sha256 || recomputed_prefix != manifest.hash_prefix
            {
                errors.push(format!(
                    "real bundle hash ({recomputed_bundle} / {recomputed_prefix}) != manifest ({} / {})",
                    manifest.bundle_sha256, manifest.hash_prefix
                ));
            }
        }
    }

    StoreSlotVerification {
        hash_prefix: dir_name.to_string(),
        pack_id: manifest.pack_id,
        slot_dir: dir.display().to_string(),
        ok: errors.is_empty(),
        read_only_ok,
        files_checked,
        errors,
        warnings,
    }
}

/// Atomically promote a staged `.kbpack.zip` (+ optional `.sqlite`) into the read-only content-addressed
/// store (`<store_root>/<16-hex>/`). Requires complete B3 provenance.
pub fn promote_staged_overlay_to_store(
    kbpack_path: &Path,
    sqlite_path: Option<&Path>,
    store_root: &Path,
    mut provenance: PromotionProvenance,
) -> Result<PromoteOverlayResult, KbError> {
    if !kbpack_path.is_file() {
        return Err(KbError::Schema(format!(
            "staged kbpack not found: '{}'",
            kbpack_path.display()
        )));
    }
    if let Some(sq) = sqlite_path
        && !sq.is_file()
    {
        return Err(KbError::Schema(format!(
            "staged sqlite not found: '{}'",
            sq.display()
        )));
    }
    if provenance.promoted_utc.trim().is_empty() {
        provenance.promoted_utc = utc_now_iso8601();
    }
    provenance.result_sha256 = provenance.result_sha256.trim().to_ascii_lowercase();
    provenance.validate_complete()?;

    let zip_bytes = fs::read(kbpack_path)?;
    let pack = read_kbpack_bytes(&zip_bytes)?;
    let pack_id = pack.manifest.pack_id.clone();
    validate_pack_id(&pack_id)?;
    let zip_sha = sha256_hex(&zip_bytes);

    let sqlite_data = match sqlite_path {
        Some(sq) => {
            let bytes = fs::read(sq)?;
            let sha = sha256_hex(&bytes);
            Some((bytes, sha))
        }
        None => None,
    };
    let sqlite_sha = sqlite_data.as_ref().map(|(_, s)| s.clone());

    let (bundle_sha, hash_prefix) = compute_overlay_bundle_hash(&zip_sha, sqlite_sha.as_deref());
    fs::create_dir_all(store_root)?;
    let slot_dir = store_root.join(&hash_prefix);
    let manifest_path = slot_dir.join("MANIFEST.json");
    let history_path = store_root.join("overlays_history.jsonl");

    // Idempotent path: verify the existing slot before returning already_exists
    if slot_dir.exists() {
        let check = verify_slot_dir(&slot_dir, &hash_prefix);
        if !check.ok {
            return Err(KbError::Schema(format!(
                "existing slot '{}' failed integrity verification: {}",
                slot_dir.display(),
                check.errors.join("; ")
            )));
        }
        let existing: OverlayStoreManifest =
            serde_json::from_str(&fs::read_to_string(&manifest_path)?)?;
        if existing.bundle_sha256 != bundle_sha {
            return Err(KbError::Schema(format!(
                "hash prefix collision at '{}': existing {} vs new {bundle_sha}",
                slot_dir.display(),
                existing.bundle_sha256
            )));
        }
        return Ok(PromoteOverlayResult {
            already_exists: true,
            slot_dir: slot_dir.display().to_string(),
            manifest_path: manifest_path.display().to_string(),
            history_path: history_path.display().to_string(),
            manifest: existing,
        });
    }

    // Atomic slot build in `.tmp-<hash_prefix>-<pid>/` then rename into `<hash_prefix>/`
    let tmp_dir = store_root.join(format!(".tmp-{hash_prefix}-{}", std::process::id()));
    if tmp_dir.exists() {
        set_writable_dir(&tmp_dir);
        let _ = fs::remove_dir_all(&tmp_dir);
    }
    fs::create_dir_all(&tmp_dir)?;

    let stored_utc = utc_now_iso8601();
    let zip_filename = format!("{pack_id}.kbpack.zip");
    let tmp_zip = tmp_dir.join(&zip_filename);
    fs::write(&tmp_zip, &zip_bytes)?;
    set_readonly_file(&tmp_zip)?;

    let mut files = vec![StoreFileEntry {
        role: "kbpack_zip".to_string(),
        filename: zip_filename,
        bytes: zip_bytes.len() as u64,
        sha256: zip_sha.clone(),
    }];
    if let Some((sq_bytes, sq_sha)) = sqlite_data {
        let sq_filename = format!("{pack_id}.sqlite");
        let tmp_sq = tmp_dir.join(&sq_filename);
        fs::write(&tmp_sq, &sq_bytes)?;
        set_readonly_file(&tmp_sq)?;
        files.push(StoreFileEntry {
            role: "kb_sqlite".to_string(),
            filename: sq_filename,
            bytes: sq_bytes.len() as u64,
            sha256: sq_sha,
        });
    }

    let layer_str = serde_json::to_value(pack.manifest.layer)?
        .as_str()
        .unwrap_or("unknown")
        .to_string();
    let data_tier_str = serde_json::to_value(pack.manifest.data_tier)?
        .as_str()
        .unwrap_or("unknown")
        .to_string();
    let ip_tier_str = serde_json::to_value(pack.manifest.ip_tier)?
        .as_str()
        .unwrap_or("unknown")
        .to_string();

    let manifest = OverlayStoreManifest {
        schema_version: OVERLAY_STORE_SCHEMA_VERSION.to_string(),
        pack_id: pack_id.clone(),
        pack_name: pack.manifest.pack_name.clone(),
        layer: layer_str.clone(),
        data_tier: data_tier_str.clone(),
        ip_tier: ip_tier_str.clone(),
        hash_prefix: hash_prefix.clone(),
        bundle_sha256: bundle_sha.clone(),
        kb_pack_sha256: zip_sha.clone(),
        kb_sqlite_sha256: sqlite_sha.clone(),
        stored_utc: stored_utc.clone(),
        files,
        provenance: Some(provenance.clone()),
    };

    let tmp_man = tmp_dir.join("MANIFEST.json");
    let manifest_bytes = format!("{}\n", serde_json::to_string_pretty(&manifest)?);
    fs::write(&tmp_man, manifest_bytes.as_bytes())?;
    set_readonly_file(&tmp_man)?;
    set_readonly_dir(&tmp_dir)?;

    if let Err(err) = fs::rename(&tmp_dir, &slot_dir) {
        set_writable_dir(&tmp_dir);
        let _ = fs::remove_dir_all(&tmp_dir);
        if slot_dir.exists() {
            let check = verify_slot_dir(&slot_dir, &hash_prefix);
            if check.ok {
                let existing: OverlayStoreManifest =
                    serde_json::from_str(&fs::read_to_string(&manifest_path)?)?;
                if existing.bundle_sha256 == bundle_sha {
                    return Ok(PromoteOverlayResult {
                        already_exists: true,
                        slot_dir: slot_dir.display().to_string(),
                        manifest_path: manifest_path.display().to_string(),
                        history_path: history_path.display().to_string(),
                        manifest: existing,
                    });
                }
            }
        }
        return Err(KbError::Io(err));
    }

    let hist_entry = OverlayHistoryEntry {
        stored_utc,
        pack_id,
        hash_prefix,
        bundle_sha256: bundle_sha,
        kb_pack_sha256: zip_sha,
        kb_sqlite_sha256: sqlite_sha,
        layer: layer_str,
        data_tier: data_tier_str,
        ip_tier: ip_tier_str,
        source_capsule: Some(provenance.source_capsule),
        run_id: Some(provenance.run_id),
        result_sha256: Some(provenance.result_sha256),
        publication_status: Some(provenance.publication_status),
        approved_by: provenance.approved_by,
    };
    let mut fh = OpenOptions::new()
        .create(true)
        .append(true)
        .open(&history_path)?;
    writeln!(fh, "{}", serde_json::to_string(&hist_entry)?)?;

    Ok(PromoteOverlayResult {
        already_exists: false,
        slot_dir: slot_dir.display().to_string(),
        manifest_path: manifest_path.display().to_string(),
        history_path: history_path.display().to_string(),
        manifest,
    })
}

pub fn verify_overlay_store(
    store_root: &Path,
    hash_filter: Option<&str>,
) -> Result<OverlayStoreVerifyReport, KbError> {
    let (history, corrupt_history_lines) = read_overlay_history(store_root)?;
    let mut top_warnings = Vec::new();
    let mut all_ok = true;
    if corrupt_history_lines > 0 {
        all_ok = false;
        top_warnings.push(format!(
            "overlays_history.jsonl contains {corrupt_history_lines} corrupt JSON line(s)"
        ));
    }
    if !store_root.is_dir() {
        return Ok(OverlayStoreVerifyReport {
            store_dir: store_root.display().to_string(),
            all_ok,
            slots_checked: 0,
            history_entries: history.len(),
            corrupt_history_lines,
            warnings: top_warnings,
            slots: Vec::new(),
        });
    }

    let mut dirs: Vec<PathBuf> = Vec::new();
    for entry in fs::read_dir(store_root)? {
        let path = entry?.path();
        if path.is_dir() {
            let name = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
            if name.starts_with(".tmp-") {
                top_warnings.push(format!("stray incomplete temp slot '{name}' found"));
                continue;
            }
            dirs.push(path);
        }
    }
    dirs.sort();

    let filt = hash_filter.map(|s| s.trim().to_ascii_lowercase());
    let mut slots = Vec::new();
    for dir in dirs {
        let dir_name = dir
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or("")
            .to_string();
        if let Some(ref f) = filt
            && !f.is_empty()
            && !dir_name.to_ascii_lowercase().starts_with(f)
        {
            continue;
        }
        let check = verify_slot_dir(&dir, &dir_name);
        if !check.ok {
            all_ok = false;
        }
        slots.push(check);
    }

    Ok(OverlayStoreVerifyReport {
        store_dir: store_root.display().to_string(),
        all_ok,
        slots_checked: slots.len(),
        history_entries: history.len(),
        corrupt_history_lines,
        warnings: top_warnings,
        slots,
    })
}

pub fn list_overlay_store(store_root: &Path) -> Result<OverlayStoreListReport, KbError> {
    let (history, corrupt_history_lines) = read_overlay_history(store_root)?;
    let mut warnings = Vec::new();
    if corrupt_history_lines > 0 {
        warnings.push(format!(
            "overlays_history.jsonl contains {corrupt_history_lines} corrupt JSON line(s)"
        ));
    }
    if !store_root.is_dir() {
        return Ok(OverlayStoreListReport {
            store_dir: store_root.display().to_string(),
            count: 0,
            history_entries: history.len(),
            corrupt_history_lines,
            warnings,
            entries: Vec::new(),
        });
    }
    let mut by_key: BTreeMap<String, OverlayStoreManifest> = BTreeMap::new();
    for entry in fs::read_dir(store_root)? {
        let path = entry?.path();
        if !path.is_dir() {
            continue;
        }
        let mpath = path.join("MANIFEST.json");
        if !mpath.is_file() {
            continue;
        }
        match fs::read_to_string(&mpath)
            .ok()
            .and_then(|raw| serde_json::from_str::<OverlayStoreManifest>(&raw).ok())
        {
            Some(m) => {
                by_key.insert(format!("{}::{}", m.stored_utc, m.hash_prefix), m);
            }
            None => warnings.push(format!("malformed MANIFEST.json in '{}'", path.display())),
        }
    }
    let entries: Vec<OverlayStoreManifest> = by_key.into_values().rev().collect();
    Ok(OverlayStoreListReport {
        store_dir: store_root.display().to_string(),
        count: entries.len(),
        history_entries: history.len(),
        corrupt_history_lines,
        warnings,
        entries,
    })
}

/// Write (or preview with `dry_run`) a companion `<stem>.MANIFEST.json` beside a legacy `.kbpack.zip`.
/// Refuses to overwrite an existing manifest unless `force == true`.
pub fn backfill_overlay_manifest(
    kbpack_path: &Path,
    sqlite_path: Option<&Path>,
    mut provenance: PromotionProvenance,
    dry_run: bool,
    force: bool,
) -> Result<BackfillManifestResult, KbError> {
    if !kbpack_path.is_file() {
        return Err(KbError::Schema(format!(
            "kbpack not found: '{}'",
            kbpack_path.display()
        )));
    }
    if provenance.promoted_utc.trim().is_empty() {
        provenance.promoted_utc = utc_now_iso8601();
    }
    provenance.result_sha256 = provenance.result_sha256.trim().to_ascii_lowercase();
    provenance.validate_complete()?;

    let zip_bytes = fs::read(kbpack_path)?;
    let pack = read_kbpack_bytes(&zip_bytes)?;
    validate_pack_id(&pack.manifest.pack_id)?;
    let zip_sha = sha256_hex(&zip_bytes);

    let zip_name = kbpack_path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("overlay.kbpack.zip")
        .to_string();
    let stem = zip_name
        .strip_suffix(".kbpack.zip")
        .or_else(|| zip_name.strip_suffix(".zip"))
        .unwrap_or(&pack.manifest.pack_id)
        .to_string();
    let parent = kbpack_path.parent().unwrap_or_else(|| Path::new("."));
    let out_path = parent.join(format!("{stem}.MANIFEST.json"));
    if out_path.exists() && !force && !dry_run {
        return Err(KbError::Schema(format!(
            "manifest '{}' already exists; pass --force to overwrite or --dry-run to preview",
            out_path.display()
        )));
    }

    let mut files = vec![StoreFileEntry {
        role: "kbpack_zip".to_string(),
        filename: zip_name,
        bytes: zip_bytes.len() as u64,
        sha256: zip_sha.clone(),
    }];
    let sqlite_sha = match sqlite_path {
        Some(sq) => {
            if !sq.is_file() {
                return Err(KbError::Schema(format!(
                    "sqlite overlay not found: '{}'",
                    sq.display()
                )));
            }
            let bytes = fs::read(sq)?;
            let sha = sha256_hex(&bytes);
            let sq_name = sq
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or("overlay.sqlite")
                .to_string();
            files.push(StoreFileEntry {
                role: "kb_sqlite".to_string(),
                filename: sq_name,
                bytes: bytes.len() as u64,
                sha256: sha.clone(),
            });
            Some(sha)
        }
        None => None,
    };

    let (bundle_sha, hash_prefix) = compute_overlay_bundle_hash(&zip_sha, sqlite_sha.as_deref());
    let manifest = OverlayStoreManifest {
        schema_version: OVERLAY_STORE_SCHEMA_VERSION.to_string(),
        pack_id: pack.manifest.pack_id.clone(),
        pack_name: pack.manifest.pack_name.clone(),
        layer: serde_json::to_value(pack.manifest.layer)?
            .as_str()
            .unwrap_or("unknown")
            .to_string(),
        data_tier: serde_json::to_value(pack.manifest.data_tier)?
            .as_str()
            .unwrap_or("unknown")
            .to_string(),
        ip_tier: serde_json::to_value(pack.manifest.ip_tier)?
            .as_str()
            .unwrap_or("unknown")
            .to_string(),
        hash_prefix,
        bundle_sha256: bundle_sha,
        kb_pack_sha256: zip_sha,
        kb_sqlite_sha256: sqlite_sha,
        stored_utc: utc_now_iso8601(),
        files,
        provenance: Some(provenance),
    };

    if !dry_run {
        let tmp = parent.join(format!(".tmp-{stem}-{}.MANIFEST.json", std::process::id()));
        let raw = format!("{}\n", serde_json::to_string_pretty(&manifest)?);
        fs::write(&tmp, raw.as_bytes())?;
        fs::rename(&tmp, &out_path)?;
    }

    Ok(BackfillManifestResult {
        dry_run,
        written: !dry_run,
        manifest_path: out_path.display().to_string(),
        manifest,
    })
}

#[cfg(test)]
mod tests {
    use craftbio_compute::{DataTier, IpTier};
    use craftbio_scene::write_verified_zip_bytes;

    use super::*;
    use crate::pack::write_kbpack_bytes;
    use crate::schema::{KB_SCHEMA_VERSION, KbLayer, KbPack, KbPackManifest};

    fn make_pack_bytes(pack_id: &str) -> Result<Vec<u8>, KbError> {
        let pack = KbPack {
            manifest: KbPackManifest {
                schema_version: KB_SCHEMA_VERSION.to_string(),
                pack_id: pack_id.to_string(),
                pack_name: format!("Pack {pack_id}"),
                layer: KbLayer::Layer1LiteraturePhenotyped,
                built_utc: "2026-12-10T00:00:00Z".to_string(),
                data_tier: DataTier::PublicOnly,
                ip_tier: IpTier::Public,
                license: "CC-BY-4.0".to_string(),
                study_count: 0,
                signature_count: 0,
                measurement_count: 0,
                pk_benchmark_count: 0,
                source_sha256: String::new(),
            },
            studies: Vec::new(),
            signatures: Vec::new(),
            measurements: Vec::new(),
            pk_benchmarks: Vec::new(),
        };
        write_kbpack_bytes(&pack)
    }

    fn make_evil_zip_with_traversal_pack_id() -> Vec<u8> {
        let manifest = serde_json::json!({
            "schema_version": KB_SCHEMA_VERSION,
            "pack_id": "../../escaped",
            "pack_name": "Evil",
            "layer": "layer1_literature_phenotyped",
            "built_utc": "2026-12-10T00:00:00Z",
            "data_tier": "public_only",
            "ip_tier": "public",
            "license": "CC-BY-4.0",
            "study_count": 0,
            "signature_count": 0,
            "measurement_count": 0,
            "pk_benchmark_count": 0,
            "source_sha256": ""
        });
        let mbytes = serde_json::to_vec(&manifest).unwrap_or_default();
        write_verified_zip_bytes(&[
            ("manifest.json", mbytes.as_slice()),
            ("studies.json", b"[]"),
            ("signatures.jsonl", b""),
            ("measurements.json", b"[]"),
            ("pk_benchmarks.json", b"[]"),
        ])
        .unwrap_or_default()
    }

    fn valid_prov() -> PromotionProvenance {
        PromotionProvenance {
            source_capsule: "research/ckd-meta".to_string(),
            run_id: "20261210-120000-abcdef".to_string(),
            result_sha256: "a".repeat(64),
            promoted_utc: "2026-12-10T12:00:00Z".to_string(),
            publication_status: PublicationStatus::ValidadoNoPublicado,
            approved_by: Some("SM".to_string()),
        }
    }

    #[test]
    fn rejects_pack_id_path_traversal_on_write_and_read() {
        assert!(make_pack_bytes("../../escaped").is_err());
        let evil = make_evil_zip_with_traversal_pack_id();
        let err = read_kbpack_bytes(&evil);
        assert!(err.is_err());
    }

    #[test]
    fn atomic_promote_verify_idempotency_and_corrupt_detection() {
        let base = std::env::temp_dir().join(format!("craftbio_kb_store_t_{}", std::process::id()));
        let _ = fs::remove_dir_all(&base);
        let staging = base.join("staging");
        let store = base.join("store");
        assert!(fs::create_dir_all(&staging).is_ok());

        let zip_bytes = make_pack_bytes("ckd_pub_v1").unwrap_or_default();
        let zip_path = staging.join("ckd_pub_v1.kbpack.zip");
        assert!(fs::write(&zip_path, &zip_bytes).is_ok());

        // Incomplete provenance must fail
        let mut bad_prov = valid_prov();
        bad_prov.source_capsule.clear();
        assert!(promote_staged_overlay_to_store(&zip_path, None, &store, bad_prov).is_err());

        // Valid promote succeeds atomically
        let res1 = promote_staged_overlay_to_store(&zip_path, None, &store, valid_prov());
        assert!(res1.is_ok());
        if let Ok(r1) = res1 {
            assert!(!r1.already_exists);
            // Idempotent re-promote verifies slot
            let res2 = promote_staged_overlay_to_store(&zip_path, None, &store, valid_prov());
            assert!(res2.is_ok());
            if let Ok(r2) = res2 {
                assert!(r2.already_exists);
            }

            let ver = verify_overlay_store(&store, None);
            assert!(ver.is_ok());
            if let Ok(v) = ver {
                assert!(v.all_ok && v.slots_checked == 1 && v.corrupt_history_lines == 0);
            }

            // Corrupt overlays_history.jsonl -> verify must report all_ok=false
            let hist = store.join("overlays_history.jsonl");
            if let Ok(mut fh) = OpenOptions::new().append(true).open(&hist) {
                let _ = writeln!(fh, "{{corrupt json line");
            }
            let ver_bad = verify_overlay_store(&store, None);
            assert!(ver_bad.is_ok());
            if let Ok(vb) = ver_bad {
                assert!(!vb.all_ok && vb.corrupt_history_lines == 1 && !vb.warnings.is_empty());
            }

            // Backfill requires --force to overwrite and supports --dry-run
            let bf_dry = backfill_overlay_manifest(&zip_path, None, valid_prov(), true, false);
            assert!(bf_dry.is_ok());
            let bf1 = backfill_overlay_manifest(&zip_path, None, valid_prov(), false, false);
            assert!(bf1.is_ok());
            let bf_dup = backfill_overlay_manifest(&zip_path, None, valid_prov(), false, false);
            assert!(bf_dup.is_err());
            let bf_force = backfill_overlay_manifest(&zip_path, None, valid_prov(), false, true);
            assert!(bf_force.is_ok());

            // Cleanup readonly slot
            let slot_path = PathBuf::from(&r1.slot_dir);
            set_writable_dir(&slot_path);
        }
        let _ = fs::remove_dir_all(&base);
    }
}
