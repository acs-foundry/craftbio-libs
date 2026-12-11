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
//!
//! # Trust model (read this before wiring it to anything)
//!
//! - `--approved-by` / `PromotionProvenance::approved_by` is **declarative**: any process able to run
//!   this binary can claim `SM`. The real approval control lives in `fw` (hook that blocks the binary
//!   outside `fw` + registry of SM's interactive confirmation). This crate only records the claim.
//! - Provenance should come from the staged `<pack_id>.MANIFEST.json` written by the curator
//!   ([`provenance_from_staged_manifest`], CLI `--staged-manifest`): its hashes are verified against
//!   the staged files and `fw` only adds the approval.
//! - `craftbio-kb-promote verify` is the **canonical verifier**. It cross-checks every slot against its
//!   `overlays_history.jsonl` line (bundle hash, provenance and SHA-256 of the stored `MANIFEST.json`),
//!   requires provenance, and reports files in the slot that the manifest does not list.
//! - Durability: files, the temp slot directory and the store root are `fsync`ed before/after the
//!   atomic `rename`; the history line is appended (and `fsync`ed) after it. A crash in between leaves
//!   a slot without history line: `verify` reports it (`all_ok=false`) and re-running `promote` of the
//!   same content repairs it by appending the line (`event: "history_repair"`, `history_repaired=true`).
//!   Repair trusts the slot's own `MANIFEST.json` after its intrinsic verification.
//! - Re-promoting identical content with different provenance appends an `event: "re_promotion"` line
//!   (new provenance) and still reports `already_exists`; the exit code is 0 only if it was recorded.
//! - Quarantine of a corrupt slot (never delete): with the store idle, move the slot directory to
//!   `<store_root>/.quarantine-<hash>-<utc>/` (`mv`; needs write permission on the store root only).
//!   `verify` ignores `.quarantine-*` and `.tmp-*` directories (warning only). Then re-promote from the
//!   original staged files.
//! - Mounting contract (N12): readers (`craftbiod`, `PathCraft`) mount `knowledge/store/overlays/<hex>/`
//!   through [`crate::suite::mount_store_overlays`]: only slots whose intrinsic verification and history
//!   cross-check pass are mounted; failing slots are skipped with a warning.
//! - The store location must be explicit: `--store-dir` or `CRAFT_DATA_DIR` (the CLI refuses to fall back
//!   to `$XDG_DATA_HOME`/`$HOME`).

use std::collections::BTreeMap;
use std::fs::{self, File, OpenOptions};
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
            return Err(KbError::Schema(
                "provenance.source_capsule is required".to_string(),
            ));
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
            return Err(KbError::Schema(
                "provenance.promoted_utc is required".to_string(),
            ));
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
    /// `None`/`"promotion"` = original promotion; `"history_repair"`, `"re_promotion"`, `"backfill_force"`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub event: Option<String>,
    /// SHA-256 of the exact bytes of the slot's `MANIFEST.json` at the time of the event.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub manifest_sha256: Option<String>,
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
    /// Re-promotion with provenance different from everything already recorded: event appended.
    #[serde(default)]
    pub re_promotion_recorded: bool,
    /// Slot existed without its original history line: line appended (crash repair).
    #[serde(default)]
    pub history_repaired: bool,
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
pub fn read_overlay_history(
    store_root: &Path,
) -> Result<(Vec<OverlayHistoryEntry>, usize), KbError> {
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

// ---- durability helpers (N5) -------------------------------------------------------------

fn write_synced(path: &Path, bytes: &[u8]) -> Result<(), KbError> {
    let mut fh = OpenOptions::new().write(true).create_new(true).open(path)?;
    fh.write_all(bytes)?;
    fh.sync_all()?;
    Ok(())
}

#[cfg(unix)]
fn sync_file(path: &Path) -> Result<(), KbError> {
    File::open(path)?.sync_all()?;
    Ok(())
}

#[cfg(unix)]
fn sync_dir(path: &Path) -> Result<(), KbError> {
    File::open(path)?.sync_all()?;
    Ok(())
}

#[cfg(not(unix))]
fn sync_file(path: &Path) -> Result<(), KbError> {
    OpenOptions::new().write(true).open(path)?.sync_all()?;
    Ok(())
}

#[cfg(not(unix))]
fn sync_dir(_path: &Path) -> Result<(), KbError> {
    Ok(())
}

/// Append one line to `<dir>/overlays_history.jsonl`, `fsync` the file and then the directory.
fn append_history_line(dir: &Path, entry: &OverlayHistoryEntry) -> Result<(), KbError> {
    let path = dir.join("overlays_history.jsonl");
    let mut fh = OpenOptions::new().create(true).append(true).open(&path)?;
    let mut line = serde_json::to_string(entry)?;
    line.push('\n');
    fh.write_all(line.as_bytes())?;
    fh.sync_all()?;
    sync_dir(dir)?;
    Ok(())
}

// ---- SQLite mirror validation (N6) -------------------------------------------------------

const SQLITE_MAGIC: &[u8; 16] = b"SQLite format 3\0";

/// The mirror must start with the SQLite 3 header and carry the zip's `pack_id` literally in its
/// content (the curator stores it in the pack metadata table). No SQLite engine is linked, so this is a
/// structural check, not a semantic one.
fn validate_sqlite_bytes(bytes: &[u8], pack_id: &str, label: &str) -> Result<(), KbError> {
    if bytes.len() < SQLITE_MAGIC.len() || &bytes[..SQLITE_MAGIC.len()] != SQLITE_MAGIC {
        return Err(KbError::Schema(format!(
            "'{label}' is not a SQLite 3 database (missing 'SQLite format 3' header)"
        )));
    }
    let needle = pack_id.as_bytes();
    if needle.is_empty() || !bytes.windows(needle.len()).any(|w| w == needle) {
        return Err(KbError::Schema(format!(
            "sqlite '{label}' does not reference the zip's pack_id '{pack_id}'"
        )));
    }
    Ok(())
}

// ---- slot verification -------------------------------------------------------------------

/// Intrinsic (history-independent) result of verifying a slot.
struct SlotCheck {
    verification: StoreSlotVerification,
    manifest: Option<OverlayStoreManifest>,
    manifest_sha256: String,
}

fn is_origin_event(event: Option<&str>) -> bool {
    matches!(event, None | Some("promotion" | "history_repair"))
}

fn find_origin_entry<'a>(
    history: &'a [OverlayHistoryEntry],
    bundle_sha256: &str,
) -> Option<&'a OverlayHistoryEntry> {
    history
        .iter()
        .find(|h| h.bundle_sha256 == bundle_sha256 && is_origin_event(h.event.as_deref()))
}

/// Cross-check a verified slot manifest against its origin history line (N4).
fn crosscheck_history(
    manifest: &OverlayStoreManifest,
    manifest_sha256: &str,
    history: &[OverlayHistoryEntry],
) -> Vec<String> {
    let Some(h) = find_origin_entry(history, &manifest.bundle_sha256) else {
        return vec![format!(
            "no history line for slot (bundle {}); run 'promote' again with the same content to repair",
            manifest.bundle_sha256
        )];
    };
    let mut errs = Vec::new();
    let mut cmp = |name: &str, a: &str, b: &str| {
        if a != b {
            errs.push(format!("history '{name}' ('{a}') != manifest ('{b}')"));
        }
    };
    cmp("pack_id", &h.pack_id, &manifest.pack_id);
    cmp("hash_prefix", &h.hash_prefix, &manifest.hash_prefix);
    cmp(
        "kb_pack_sha256",
        &h.kb_pack_sha256,
        &manifest.kb_pack_sha256,
    );
    cmp(
        "kb_sqlite_sha256",
        h.kb_sqlite_sha256.as_deref().unwrap_or(""),
        manifest.kb_sqlite_sha256.as_deref().unwrap_or(""),
    );
    if let Some(p) = manifest.provenance.as_ref() {
        cmp(
            "source_capsule",
            h.source_capsule.as_deref().unwrap_or(""),
            &p.source_capsule,
        );
        cmp("run_id", h.run_id.as_deref().unwrap_or(""), &p.run_id);
        cmp(
            "result_sha256",
            h.result_sha256.as_deref().unwrap_or(""),
            &p.result_sha256,
        );
        cmp(
            "publication_status",
            h.publication_status.map_or("", PublicationStatus::as_str),
            p.publication_status.as_str(),
        );
        cmp(
            "approved_by",
            h.approved_by.as_deref().unwrap_or(""),
            p.approved_by.as_deref().unwrap_or(""),
        );
    }
    match h.manifest_sha256.as_deref() {
        None => errs.push("history line carries no MANIFEST.json sha256".to_string()),
        Some(recorded) if recorded != manifest_sha256 => errs.push(format!(
            "MANIFEST.json sha256 ({manifest_sha256}) != the one recorded in history ({recorded})"
        )),
        Some(_) => {}
    }
    errs
}

fn fail_check(
    dir: &Path,
    dir_name: &str,
    read_only_ok: bool,
    errors: Vec<String>,
    warnings: Vec<String>,
) -> SlotCheck {
    SlotCheck {
        verification: StoreSlotVerification {
            hash_prefix: dir_name.to_string(),
            pack_id: String::new(),
            slot_dir: dir.display().to_string(),
            ok: false,
            read_only_ok,
            files_checked: 0,
            errors,
            warnings,
        },
        manifest: None,
        manifest_sha256: String::new(),
    }
}

fn verify_slot_intrinsic(dir: &Path, dir_name: &str) -> SlotCheck {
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
        return fail_check(dir, dir_name, read_only_ok, errors, warnings);
    }
    if !is_path_readonly(&manifest_path) {
        read_only_ok = false;
        warnings.push("MANIFEST.json is writable".to_string());
    }

    let manifest_raw = match fs::read(&manifest_path) {
        Ok(b) => b,
        Err(e) => {
            errors.push(format!("unreadable MANIFEST.json: {e}"));
            return fail_check(dir, dir_name, read_only_ok, errors, warnings);
        }
    };
    let manifest_sha256 = sha256_hex(&manifest_raw);
    let manifest = match serde_json::from_slice::<OverlayStoreManifest>(&manifest_raw) {
        Ok(m) => m,
        Err(e) => {
            errors.push(format!("invalid MANIFEST.json: {e}"));
            return fail_check(dir, dir_name, read_only_ok, errors, warnings);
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
    match manifest.provenance.as_ref() {
        None => errors.push(
            "manifest.provenance is mandatory in the store (DEC-2201f47c) but missing".to_string(),
        ),
        Some(prov) => {
            if let Err(e) = prov.validate_complete() {
                errors.push(format!("invalid manifest.provenance: {e}"));
            }
        }
    }

    if manifest.files.is_empty() {
        errors.push("manifest.files must not be empty".to_string());
    }

    // Files present in the slot but not listed in the manifest (N4).
    match fs::read_dir(dir) {
        Ok(rd) => {
            for e in rd.flatten() {
                let name = e.file_name().to_string_lossy().to_string();
                if name != "MANIFEST.json" && !manifest.files.iter().any(|f| f.filename == name) {
                    errors.push(format!("unlisted file '{name}' in slot"));
                }
            }
        }
        Err(e) => errors.push(format!("cannot list slot directory: {e}")),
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
            if recomputed_bundle != manifest.bundle_sha256
                || recomputed_prefix != manifest.hash_prefix
            {
                errors.push(format!(
                    "real bundle hash ({recomputed_bundle} / {recomputed_prefix}) != manifest ({} / {})",
                    manifest.bundle_sha256, manifest.hash_prefix
                ));
            }
        }
    }

    SlotCheck {
        verification: StoreSlotVerification {
            hash_prefix: dir_name.to_string(),
            pack_id: manifest.pack_id.clone(),
            slot_dir: dir.display().to_string(),
            ok: errors.is_empty(),
            read_only_ok,
            files_checked,
            errors,
            warnings,
        },
        manifest: Some(manifest),
        manifest_sha256,
    }
}

/// Full slot verification: intrinsic checks plus the cross-check against the history (N3/N4).
pub(crate) fn verify_slot_dir(
    dir: &Path,
    dir_name: &str,
    history: &[OverlayHistoryEntry],
) -> StoreSlotVerification {
    let mut check = verify_slot_intrinsic(dir, dir_name);
    if let Some(m) = check.manifest.as_ref() {
        let extra = crosscheck_history(m, &check.manifest_sha256, history);
        if !extra.is_empty() {
            check.verification.errors.extend(extra);
            check.verification.ok = false;
        }
    }
    check.verification
}

fn same_provenance(a: &PromotionProvenance, b: &PromotionProvenance) -> bool {
    a.source_capsule == b.source_capsule
        && a.run_id == b.run_id
        && a.result_sha256 == b.result_sha256
        && a.publication_status == b.publication_status
        && a.approved_by == b.approved_by
}

fn history_provenance_matches(h: &OverlayHistoryEntry, p: &PromotionProvenance) -> bool {
    h.source_capsule.as_deref() == Some(p.source_capsule.as_str())
        && h.run_id.as_deref() == Some(p.run_id.as_str())
        && h.result_sha256.as_deref() == Some(p.result_sha256.as_str())
        && h.publication_status == Some(p.publication_status)
        && h.approved_by == p.approved_by
}

fn history_entry_for(
    event: &str,
    manifest: &OverlayStoreManifest,
    manifest_sha256: &str,
    provenance: &PromotionProvenance,
    stored_utc: String,
) -> OverlayHistoryEntry {
    OverlayHistoryEntry {
        event: Some(event.to_string()),
        manifest_sha256: Some(manifest_sha256.to_string()),
        stored_utc,
        pack_id: manifest.pack_id.clone(),
        hash_prefix: manifest.hash_prefix.clone(),
        bundle_sha256: manifest.bundle_sha256.clone(),
        kb_pack_sha256: manifest.kb_pack_sha256.clone(),
        kb_sqlite_sha256: manifest.kb_sqlite_sha256.clone(),
        layer: manifest.layer.clone(),
        data_tier: manifest.data_tier.clone(),
        ip_tier: manifest.ip_tier.clone(),
        source_capsule: Some(provenance.source_capsule.clone()),
        run_id: Some(provenance.run_id.clone()),
        result_sha256: Some(provenance.result_sha256.clone()),
        publication_status: Some(provenance.publication_status),
        approved_by: provenance.approved_by.clone(),
    }
}

/// Atomically promote a staged `.kbpack.zip` (+ optional `.sqlite`) into the read-only content-addressed
/// store (`<store_root>/<16-hex>/`). Requires complete B3 provenance.
///
/// If the slot already exists (verified first): a missing origin history line is repaired, and a
/// provenance not yet recorded is appended as a `re_promotion` event (see module docs).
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
            validate_sqlite_bytes(&bytes, &pack_id, &sq.display().to_string())?;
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

    // Idempotent path: verify the existing slot (intrinsically) before returning already_exists.
    if slot_dir.exists() {
        let check = verify_slot_intrinsic(&slot_dir, &hash_prefix);
        let Some(existing) = check.manifest.clone().filter(|_| check.verification.ok) else {
            return Err(KbError::Schema(format!(
                "existing slot '{}' failed integrity verification: {}; quarantine it \
                 (mv to '.quarantine-<hash>-<utc>/') and promote again",
                slot_dir.display(),
                check.verification.errors.join("; ")
            )));
        };
        if existing.bundle_sha256 != bundle_sha {
            return Err(KbError::Schema(format!(
                "hash prefix collision at '{}': existing {} vs new {bundle_sha}",
                slot_dir.display(),
                existing.bundle_sha256
            )));
        }
        let (history, _corrupt) = read_overlay_history(store_root)?;
        let mut history_repaired = false;
        let mut re_promotion_recorded = false;
        let existing_prov = existing.provenance.clone().ok_or_else(|| {
            KbError::Schema("existing slot manifest has no provenance".to_string())
        })?;
        if find_origin_entry(&history, &existing.bundle_sha256).is_none() {
            let entry = history_entry_for(
                "history_repair",
                &existing,
                &check.manifest_sha256,
                &existing_prov,
                utc_now_iso8601(),
            );
            append_history_line(store_root, &entry)?;
            history_repaired = true;
        } else {
            let mismatches = crosscheck_history(&existing, &check.manifest_sha256, &history);
            if !mismatches.is_empty() {
                return Err(KbError::Schema(format!(
                    "existing slot '{}' disagrees with its history: {}",
                    slot_dir.display(),
                    mismatches.join("; ")
                )));
            }
        }
        let already_recorded = same_provenance(&existing_prov, &provenance)
            || history.iter().any(|h| {
                h.bundle_sha256 == bundle_sha && history_provenance_matches(h, &provenance)
            });
        if !already_recorded {
            let entry = history_entry_for(
                "re_promotion",
                &existing,
                &check.manifest_sha256,
                &provenance,
                utc_now_iso8601(),
            );
            append_history_line(store_root, &entry)?;
            re_promotion_recorded = true;
        }
        return Ok(PromoteOverlayResult {
            already_exists: true,
            slot_dir: slot_dir.display().to_string(),
            manifest_path: manifest_path.display().to_string(),
            history_path: history_path.display().to_string(),
            manifest: existing,
            re_promotion_recorded,
            history_repaired,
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
    write_synced(&tmp_zip, &zip_bytes)?;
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
        write_synced(&tmp_sq, &sq_bytes)?;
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
        layer: layer_str,
        data_tier: data_tier_str,
        ip_tier: ip_tier_str,
        hash_prefix: hash_prefix.clone(),
        bundle_sha256: bundle_sha.clone(),
        kb_pack_sha256: zip_sha,
        kb_sqlite_sha256: sqlite_sha,
        stored_utc: stored_utc.clone(),
        files,
        provenance: Some(provenance.clone()),
    };

    let tmp_man = tmp_dir.join("MANIFEST.json");
    let manifest_bytes = format!("{}\n", serde_json::to_string_pretty(&manifest)?);
    write_synced(&tmp_man, manifest_bytes.as_bytes())?;
    set_readonly_file(&tmp_man)?;
    sync_dir(&tmp_dir)?;
    set_readonly_dir(&tmp_dir)?;

    if let Err(err) = fs::rename(&tmp_dir, &slot_dir) {
        set_writable_dir(&tmp_dir);
        let _ = fs::remove_dir_all(&tmp_dir);
        if slot_dir.exists() {
            let check = verify_slot_intrinsic(&slot_dir, &hash_prefix);
            if let Some(existing) = check.manifest.filter(|_| check.verification.ok)
                && existing.bundle_sha256 == bundle_sha
            {
                return Ok(PromoteOverlayResult {
                    already_exists: true,
                    slot_dir: slot_dir.display().to_string(),
                    manifest_path: manifest_path.display().to_string(),
                    history_path: history_path.display().to_string(),
                    manifest: existing,
                    re_promotion_recorded: false,
                    history_repaired: false,
                });
            }
        }
        return Err(KbError::Io(err));
    }
    sync_dir(store_root)?;

    let manifest_sha = sha256_hex(manifest_bytes.as_bytes());
    let hist_entry = history_entry_for(
        "promotion",
        &manifest,
        &manifest_sha,
        &provenance,
        stored_utc,
    );
    append_history_line(store_root, &hist_entry)?;

    Ok(PromoteOverlayResult {
        already_exists: false,
        slot_dir: slot_dir.display().to_string(),
        manifest_path: manifest_path.display().to_string(),
        history_path: history_path.display().to_string(),
        manifest,
        re_promotion_recorded: false,
        history_repaired: false,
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
            if name.starts_with(".quarantine-") {
                top_warnings.push(format!("quarantined slot '{name}' ignored"));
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
        let check = verify_slot_dir(&dir, &dir_name, &history);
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

/// Build the promotion provenance from the curator's staged `<pack_id>.MANIFEST.json` (N7).
///
/// The staged manifest is **verified** against the staged files first: `kb_pack_sha256`,
/// `kb_sqlite_sha256` (present iff a sqlite is staged), `bundle_sha256` (if present), `pack_id` (if
/// present) and every `files[]` entry of role `kbpack_zip`/`kb_sqlite`. Its `provenance` object must be
/// complete. `approved_by` inside the staged manifest is ignored on purpose: approval is added only by
/// the caller (`fw`) through `approved_by`.
pub fn provenance_from_staged_manifest(
    manifest_path: &Path,
    kbpack_path: &Path,
    sqlite_path: Option<&Path>,
    approved_by: Option<String>,
) -> Result<PromotionProvenance, KbError> {
    let raw = fs::read_to_string(manifest_path)?;
    let v: serde_json::Value = serde_json::from_str(&raw)?;
    let get_str = |obj: &serde_json::Value, key: &str| -> Option<String> {
        obj.get(key)
            .and_then(serde_json::Value::as_str)
            .map(str::to_string)
    };
    let bad = |msg: String| {
        KbError::Schema(format!(
            "staged manifest '{}': {msg}",
            manifest_path.display()
        ))
    };

    let zip_bytes = fs::read(kbpack_path)?;
    let zip_sha = sha256_hex(&zip_bytes);
    let pack = read_kbpack_bytes(&zip_bytes)?;
    let sqlite_sha = match sqlite_path {
        Some(sq) => {
            let b = fs::read(sq)?;
            validate_sqlite_bytes(&b, &pack.manifest.pack_id, &sq.display().to_string())?;
            Some(sha256_hex(&b))
        }
        None => None,
    };

    match get_str(&v, "kb_pack_sha256") {
        Some(s) if s.eq_ignore_ascii_case(&zip_sha) => {}
        Some(s) => {
            return Err(bad(format!(
                "kb_pack_sha256 ({s}) != staged zip ({zip_sha})"
            )));
        }
        None => return Err(bad("kb_pack_sha256 is required".to_string())),
    }
    let declared_sqlite = get_str(&v, "kb_sqlite_sha256");
    match (declared_sqlite.as_deref(), sqlite_sha.as_deref()) {
        (None, None) => {}
        (Some(d), Some(a)) if d.eq_ignore_ascii_case(a) => {}
        (Some(d), Some(a)) => {
            return Err(bad(format!(
                "kb_sqlite_sha256 ({d}) != staged sqlite ({a})"
            )));
        }
        (Some(_), None) => {
            return Err(bad(
                "declares kb_sqlite_sha256 but no --sqlite was staged".to_string()
            ));
        }
        (None, Some(_)) => {
            return Err(bad(
                "a sqlite is staged but the manifest declares none".to_string()
            ));
        }
    }
    if let Some(declared_pack_id) = get_str(&v, "pack_id")
        && declared_pack_id != pack.manifest.pack_id
    {
        return Err(bad(format!(
            "pack_id ('{declared_pack_id}') != the zip's pack_id ('{}')",
            pack.manifest.pack_id
        )));
    }
    if let Some(declared_bundle) = get_str(&v, "bundle_sha256") {
        let (bundle, _) = compute_overlay_bundle_hash(&zip_sha, sqlite_sha.as_deref());
        if !declared_bundle.eq_ignore_ascii_case(&bundle) {
            return Err(bad(format!(
                "bundle_sha256 ({declared_bundle}) != recomputed ({bundle})"
            )));
        }
    }
    if let Some(files) = v.get("files").and_then(serde_json::Value::as_array) {
        for f in files {
            let role = get_str(f, "role").unwrap_or_default();
            let sha = get_str(f, "sha256").unwrap_or_default();
            let actual = match role.as_str() {
                "kbpack_zip" => Some(zip_sha.as_str()),
                "kb_sqlite" => sqlite_sha.as_deref(),
                _ => continue,
            };
            if actual.is_none_or(|a| !a.eq_ignore_ascii_case(&sha)) {
                return Err(bad(format!(
                    "files[] entry of role '{role}' has a sha256 that does not match the staged file"
                )));
            }
        }
    }

    let p = v
        .get("provenance")
        .filter(|p| p.is_object())
        .ok_or_else(|| bad("provenance is required (DEC-2201f47c)".to_string()))?;
    let status_raw = get_str(p, "publication_status")
        .ok_or_else(|| bad("provenance.publication_status is required".to_string()))?;
    let prov = PromotionProvenance {
        source_capsule: get_str(p, "source_capsule").unwrap_or_default(),
        run_id: get_str(p, "run_id").unwrap_or_default(),
        result_sha256: get_str(p, "result_sha256")
            .unwrap_or_default()
            .trim()
            .to_ascii_lowercase(),
        promoted_utc: utc_now_iso8601(),
        publication_status: PublicationStatus::parse_str(&status_raw)?,
        approved_by: approved_by.filter(|s| !s.trim().is_empty()),
    };
    prov.validate_complete()?;
    Ok(prov)
}

fn compact_utc(iso: &str) -> String {
    iso.chars().filter(|c| c.is_ascii_alphanumeric()).collect()
}

/// Write (or preview with `dry_run`) a companion `<stem>.MANIFEST.json` beside a legacy `.kbpack.zip`.
///
/// The SQLite mirror is mandatory and must live in the same directory as the zip (default
/// `<stem>.sqlite` beside it); it is validated like in `promote` (N6). Refuses to overwrite an existing
/// manifest unless `force == true`; with `force` the previous manifest is kept as
/// `.<stem>.MANIFEST.<utc>.json` and a `backfill_force` event is appended to
/// `overlays_history.jsonl` beside the zip (N9). Prefer `promote` into the store over backfilling.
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
    let parent = if parent.as_os_str().is_empty() {
        Path::new(".")
    } else {
        parent
    };
    let out_path = parent.join(format!("{stem}.MANIFEST.json"));
    if out_path.exists() && !force && !dry_run {
        return Err(KbError::Schema(format!(
            "manifest '{}' already exists; pass --force to overwrite or --dry-run to preview",
            out_path.display()
        )));
    }

    let sq = match sqlite_path {
        Some(p) => p.to_path_buf(),
        None => parent.join(format!("{stem}.sqlite")),
    };
    if !sq.is_file() {
        return Err(KbError::Schema(format!(
            "sqlite overlay is required beside the zip and was not found: '{}'",
            sq.display()
        )));
    }
    let sq_parent = sq
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if fs::canonicalize(sq_parent)? != fs::canonicalize(parent)? {
        return Err(KbError::Schema(format!(
            "sqlite '{}' must be in the same directory as the kbpack '{}'",
            sq.display(),
            kbpack_path.display()
        )));
    }
    let sq_bytes = fs::read(&sq)?;
    validate_sqlite_bytes(&sq_bytes, &pack.manifest.pack_id, &sq.display().to_string())?;
    let sq_sha = sha256_hex(&sq_bytes);
    let sq_name = sq
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("overlay.sqlite")
        .to_string();
    let files = vec![
        StoreFileEntry {
            role: "kbpack_zip".to_string(),
            filename: zip_name,
            bytes: zip_bytes.len() as u64,
            sha256: zip_sha.clone(),
        },
        StoreFileEntry {
            role: "kb_sqlite".to_string(),
            filename: sq_name,
            bytes: sq_bytes.len() as u64,
            sha256: sq_sha.clone(),
        },
    ];

    let (bundle_sha, hash_prefix) = compute_overlay_bundle_hash(&zip_sha, Some(&sq_sha));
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
        kb_sqlite_sha256: Some(sq_sha),
        stored_utc: utc_now_iso8601(),
        files,
        provenance: Some(provenance.clone()),
    };

    if !dry_run {
        let overwriting = out_path.exists();
        if overwriting {
            let stamp = compact_utc(&utc_now_iso8601());
            let mut kept = parent.join(format!(".{stem}.MANIFEST.{stamp}.json"));
            let mut n = 1u32;
            while kept.exists() {
                kept = parent.join(format!(".{stem}.MANIFEST.{stamp}-{n}.json"));
                n += 1;
            }
            fs::copy(&out_path, &kept)?;
            sync_file(&kept)?;
        }
        let tmp = parent.join(format!(".tmp-{stem}-{}.MANIFEST.json", std::process::id()));
        let raw = format!("{}\n", serde_json::to_string_pretty(&manifest)?);
        let _ = fs::remove_file(&tmp);
        write_synced(&tmp, raw.as_bytes())?;
        fs::rename(&tmp, &out_path)?;
        sync_dir(parent)?;
        if overwriting {
            let entry = history_entry_for(
                "backfill_force",
                &manifest,
                &sha256_hex(raw.as_bytes()),
                &provenance,
                manifest.stored_utc.clone(),
            );
            append_history_line(parent, &entry)?;
        }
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

            // Backfill requires the sqlite beside the zip, --force to overwrite and supports --dry-run
            let mut sq_bytes = SQLITE_MAGIC.to_vec();
            sq_bytes.extend_from_slice(b"\0\0ckd_pub_v1");
            assert!(fs::write(staging.join("ckd_pub_v1.sqlite"), sq_bytes).is_ok());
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
