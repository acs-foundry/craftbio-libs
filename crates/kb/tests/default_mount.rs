//! Integration tests for deduplicated default KB overlay and store mounting.
//! Synthetic data only; every test runs in an isolated temporary `CRAFT_DATA_DIR`
//! via child-process `Command::env` so zero `unsafe` environment mutation is needed.

use std::error::Error;
use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::Command;

use craftbio_kb::suite::{mount_default_kb_overlays, mount_store_overlays};
use craftbio_kb::{
    DataTier, IpTier, KB_SCHEMA_VERSION, KbLayer, KbPack, KbPackManifest, LayeredKb,
    PromotionProvenance, PublicationStatus, promote_staged_overlay_to_store, write_kbpack_bytes,
};

type R = Result<(), Box<dyn Error>>;

const CHILD_ENV_MARKER: &str = "CRAFTBIO_KB_DEFAULT_MOUNT_CHILD";

struct Tmp(PathBuf);

impl Tmp {
    fn new(name: &str) -> Result<Self, Box<dyn Error>> {
        let p = std::env::temp_dir().join(format!("cbkb_defmnt_{name}_{}", std::process::id()));
        unlock(&p);
        let _ = fs::remove_dir_all(&p);
        fs::create_dir_all(&p)?;
        Ok(Self(p))
    }

    fn path(&self, rel: &str) -> PathBuf {
        self.0.join(rel)
    }
}

impl Drop for Tmp {
    fn drop(&mut self) {
        unlock(&self.0);
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn unlock(p: &Path) {
    if let Ok(md) = fs::symlink_metadata(p) {
        if md.is_dir() {
            let _ = fs::set_permissions(p, fs::Permissions::from_mode(0o755));
            if let Ok(rd) = fs::read_dir(p) {
                for e in rd.flatten() {
                    unlock(&e.path());
                }
            }
        } else {
            let _ = fs::set_permissions(p, fs::Permissions::from_mode(0o644));
        }
    }
}

fn pack_bytes(pack_id: &str, pack_name: &str) -> Result<Vec<u8>, Box<dyn Error>> {
    let pack = KbPack {
        manifest: KbPackManifest {
            schema_version: KB_SCHEMA_VERSION.to_string(),
            pack_id: pack_id.to_string(),
            pack_name: pack_name.to_string(),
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
    Ok(write_kbpack_bytes(&pack)?)
}

fn prov(run_id: &str, sha_char: char) -> PromotionProvenance {
    PromotionProvenance {
        source_capsule: "research/synth-demo".to_string(),
        run_id: run_id.to_string(),
        result_sha256: std::iter::repeat_n(sha_char, 64).collect(),
        promoted_utc: "2026-12-10T12:00:00Z".to_string(),
        publication_status: PublicationStatus::Publicado,
        approved_by: Some("SM".to_string()),
    }
}

fn stage_zip(dir: &Path, pack_id: &str, pack_name: &str) -> Result<PathBuf, Box<dyn Error>> {
    fs::create_dir_all(dir)?;
    let zip = dir.join(format!("{pack_id}.kbpack.zip"));
    fs::write(&zip, pack_bytes(pack_id, pack_name)?)?;
    Ok(zip)
}

fn run_in_child(test_name: &str, craft_data_dir: &Path) -> R {
    let exe = std::env::current_exe()?;
    let output = Command::new(exe)
        .arg("--exact")
        .arg(test_name)
        .arg("--nocapture")
        .env("CRAFT_DATA_DIR", craft_data_dir)
        .env(CHILD_ENV_MARKER, "1")
        .output()?;
    if !output.status.success() {
        let stdout = String::from_utf8_lossy(&output.stdout);
        let stderr = String::from_utf8_lossy(&output.stderr);
        return Err(format!(
            "child test '{test_name}' failed ({}):\nSTDOUT:\n{stdout}\nSTDERR:\n{stderr}",
            output.status
        )
        .into());
    }
    Ok(())
}

#[test]
fn store_takes_precedence_over_overlay_without_duplicate_mount() -> R {
    if std::env::var_os(CHILD_ENV_MARKER).is_some() {
        let (kb, warnings) = mount_default_kb_overlays()?;
        assert_eq!(kb.manifests().len(), 1, "pack must be mounted exactly once");
        assert_eq!(kb.manifests()[0].pack_id, "shared_pack_v1");
        assert_eq!(kb.manifests()[0].pack_name, "From Store");
        assert!(
            warnings
                .iter()
                .any(|w| w.contains("shared_pack_v1.kbpack.zip")),
            "expected warning naming skipped overlay file, got: {warnings:?}"
        );
        return Ok(());
    }

    let t = Tmp::new("precedence")?;
    let data_dir = t.path("data");
    let overlays_dir = data_dir.join("knowledge/overlays");
    let store_dir = data_dir.join("knowledge/store/overlays");

    stage_zip(&overlays_dir, "shared_pack_v1", "From Overlays")?;
    let staged = stage_zip(&t.path("stage"), "shared_pack_v1", "From Store")?;
    promote_staged_overlay_to_store(&staged, None, &store_dir, prov("run-store-1", 'a'))?;

    run_in_child(
        "store_takes_precedence_over_overlay_without_duplicate_mount",
        &data_dir,
    )
}

#[test]
fn corrupt_store_slot_falls_back_to_overlay_with_warning() -> R {
    if std::env::var_os(CHILD_ENV_MARKER).is_some() {
        let (kb, warnings) = mount_default_kb_overlays()?;
        assert_eq!(
            kb.manifests().len(),
            1,
            "overlay fallback should mount once"
        );
        assert_eq!(kb.manifests()[0].pack_id, "fallback_pack_v1");
        assert_eq!(kb.manifests()[0].pack_name, "From Overlays");
        assert!(
            warnings.iter().any(|w| w.contains("failed verification")),
            "expected store verification warning, got: {warnings:?}"
        );
        return Ok(());
    }

    let t = Tmp::new("fallback")?;
    let data_dir = t.path("data");
    let overlays_dir = data_dir.join("knowledge/overlays");
    let store_dir = data_dir.join("knowledge/store/overlays");

    stage_zip(&overlays_dir, "fallback_pack_v1", "From Overlays")?;
    let staged = stage_zip(&t.path("stage"), "fallback_pack_v1", "From Store")?;
    let res = promote_staged_overlay_to_store(&staged, None, &store_dir, prov("run-fb-1", 'b'))?;

    let stored_zip = PathBuf::from(&res.slot_dir).join("fallback_pack_v1.kbpack.zip");
    fs::set_permissions(&stored_zip, fs::Permissions::from_mode(0o644))?;
    let mut bytes = fs::read(&stored_zip)?;
    if let Some(byte) = bytes.get_mut(10) {
        *byte ^= 0x01;
    }
    fs::write(&stored_zip, bytes)?;

    run_in_child(
        "corrupt_store_slot_falls_back_to_overlay_with_warning",
        &data_dir,
    )
}

#[test]
fn multiple_store_slots_mount_latest_only_and_never_downgrade_on_corruption() -> R {
    if std::env::var_os(CHILD_ENV_MARKER).is_some() {
        let (kb, warnings) = mount_default_kb_overlays()?;
        assert_eq!(
            kb.manifests().len(),
            0,
            "damaged latest slot must not silently downgrade to older slot when no overlay exists"
        );
        assert!(
            warnings.iter().any(|w| w.contains("failed verification")),
            "expected warning for damaged latest slot, got: {warnings:?}"
        );
        return Ok(());
    }

    let t = Tmp::new("multi_slot")?;
    let data_dir = t.path("data");
    let store_dir = data_dir.join("knowledge/store/overlays");

    let z1 = stage_zip(&t.path("s1"), "versioned_pack_v1", "Version 1 Old")?;
    let z2 = stage_zip(&t.path("s2"), "versioned_pack_v1", "Version 2 New")?;
    let _r1 = promote_staged_overlay_to_store(&z1, None, &store_dir, prov("run-v1", 'c'))?;
    let r2 = promote_staged_overlay_to_store(&z2, None, &store_dir, prov("run-v2", 'd'))?;

    // Both valid -> mount_store_overlays mounts ONLY the most recent slot from overlays_history.jsonl
    let mut kb_valid = LayeredKb::new();
    let warnings_valid = mount_store_overlays(&store_dir, &mut kb_valid);
    assert!(warnings_valid.is_empty(), "{warnings_valid:?}");
    assert_eq!(kb_valid.manifests().len(), 1);
    assert_eq!(kb_valid.manifests()[0].pack_id, "versioned_pack_v1");
    assert_eq!(kb_valid.manifests()[0].pack_name, "Version 2 New");

    // Corrupt the newest slot -> must NOT fall back to older slot (and with no overlays/ copy, mounts 0 with warning)
    let newest_zip = PathBuf::from(&r2.slot_dir).join("versioned_pack_v1.kbpack.zip");
    fs::set_permissions(&newest_zip, fs::Permissions::from_mode(0o644))?;
    let mut bytes = fs::read(&newest_zip)?;
    if let Some(byte) = bytes.get_mut(10) {
        *byte ^= 0x01;
    }
    fs::write(&newest_zip, bytes)?;

    let mut kb_corrupt = LayeredKb::new();
    let warnings_corrupt = mount_store_overlays(&store_dir, &mut kb_corrupt);
    assert_eq!(kb_corrupt.manifests().len(), 0);
    assert!(
        warnings_corrupt
            .iter()
            .any(|w| w.contains("failed verification")),
        "expected warning for damaged newest slot, got: {warnings_corrupt:?}"
    );

    run_in_child(
        "multiple_store_slots_mount_latest_only_and_never_downgrade_on_corruption",
        &data_dir,
    )
}
