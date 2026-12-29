//! Integration tests for `CRAFTBIO_KB_PACKS` filtering in `mount_default_kb_overlays`.
//! Synthetic data only; every test runs in an isolated temporary `CRAFT_DATA_DIR`
//! via child-process `Command::env` / `Command::env_remove` with zero `unsafe`.

use std::error::Error;
use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::Command;

use craftbio_kb::suite::{
    mount_default_kb_overlays, mount_kb_overlays_or_default, mount_store_overlays,
};
use craftbio_kb::{
    DataTier, IpTier, KB_SCHEMA_VERSION, KbLayer, KbPack, KbPackManifest, LayeredKb,
    PromotionProvenance, PublicationStatus, promote_staged_overlay_to_store, write_kbpack_bytes,
};
use craftbio_sandbox::{DEFAULT_MAX_FILE_BYTES, PathSandbox};

type R = Result<(), Box<dyn Error>>;

const CHILD_ENV_MARKER: &str = "CRAFTBIO_KB_PACK_SELECTION_CHILD";

struct Tmp(PathBuf);

impl Tmp {
    fn new(name: &str) -> Result<Self, Box<dyn Error>> {
        let p = std::env::temp_dir().join(format!("cbkb_packs_{name}_{}", std::process::id()));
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
        source_capsule: "research/synth-selection".to_string(),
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

fn run_in_child(test_name: &str, craft_data_dir: &Path, kb_packs: Option<&str>) -> R {
    let exe = std::env::current_exe()?;
    let mut cmd = Command::new(exe);
    cmd.arg("--exact")
        .arg(test_name)
        .arg("--nocapture")
        .env("CRAFT_DATA_DIR", craft_data_dir)
        .env(CHILD_ENV_MARKER, "1");
    match kb_packs {
        Some(val) => {
            cmd.env("CRAFTBIO_KB_PACKS", val);
        }
        None => {
            cmd.env_remove("CRAFTBIO_KB_PACKS");
        }
    }
    let output = cmd.output()?;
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

fn setup_two_packs(t: &Tmp) -> Result<PathBuf, Box<dyn Error>> {
    let data_dir = t.path("data");
    let overlays_dir = data_dir.join("knowledge/overlays");
    let store_dir = data_dir.join("knowledge/store/overlays");

    let staged_store = stage_zip(&t.path("stage"), "synth_store_alpha_v1", "Store Alpha")?;
    promote_staged_overlay_to_store(&staged_store, None, &store_dir, prov("run-alpha", 'a'))?;
    stage_zip(&overlays_dir, "synth_overlay_beta_v1", "Overlay Beta")?;
    stage_zip(&overlays_dir, "synth_unlisted_gamma_v1", "Unlisted Gamma")?;
    Ok(data_dir)
}

// 1. Without CRAFTBIO_KB_PACKS, all packs are mounted (desktop default).
#[test]
fn unset_env_mounts_all_packs_and_store_function_ignores_env() -> R {
    if std::env::var_os(CHILD_ENV_MARKER).is_some() {
        let (kb, warnings) = mount_default_kb_overlays()?;
        assert!(warnings.is_empty(), "{warnings:?}");
        let mut ids: Vec<String> = kb.manifests().iter().map(|m| m.pack_id.clone()).collect();
        ids.sort();
        assert_eq!(
            ids,
            vec![
                "synth_overlay_beta_v1",
                "synth_store_alpha_v1",
                "synth_unlisted_gamma_v1",
            ]
        );
        return Ok(());
    }

    let t = Tmp::new("unset")?;
    let data_dir = setup_two_packs(&t)?;
    run_in_child(
        "unset_env_mounts_all_packs_and_store_function_ignores_env",
        &data_dir,
        None,
    )
}

// 2. Comma-separated list mounts only selected packs (Store + overlays), ignoring spaces/empties.
#[test]
fn comma_list_mounts_only_selected_store_and_overlay_packs() -> R {
    if std::env::var_os(CHILD_ENV_MARKER).is_some() {
        let (kb, warnings) = mount_default_kb_overlays()?;
        assert!(warnings.is_empty(), "{warnings:?}");
        let mut ids: Vec<String> = kb.manifests().iter().map(|m| m.pack_id.clone()).collect();
        ids.sort();
        assert_eq!(ids, vec!["synth_overlay_beta_v1", "synth_store_alpha_v1"]);
        return Ok(());
    }

    let t = Tmp::new("selected")?;
    let data_dir = setup_two_packs(&t)?;
    run_in_child(
        "comma_list_mounts_only_selected_store_and_overlay_packs",
        &data_dir,
        Some(" , synth_store_alpha_v1 , , synth_overlay_beta_v1 , "),
    )
}

// 3. Empty string or "none" (any case) mounts zero packs, while mount_store_overlays ignores env.
#[test]
fn empty_or_none_mounts_zero_packs() -> R {
    if std::env::var_os(CHILD_ENV_MARKER).is_some() {
        let (kb, warnings) = mount_default_kb_overlays()?;
        assert!(kb.manifests().is_empty(), "expected 0 mounted packs");
        assert!(warnings.is_empty(), "{warnings:?}");

        // mount_store_overlays does not read CRAFTBIO_KB_PACKS (contract point 7).
        let store_dir =
            PathBuf::from(std::env::var("CRAFT_DATA_DIR")?).join("knowledge/store/overlays");
        let mut direct_kb = LayeredKb::new();
        let direct_warnings = mount_store_overlays(&store_dir, &mut direct_kb);
        assert!(direct_warnings.is_empty(), "{direct_warnings:?}");
        assert_eq!(direct_kb.manifests().len(), 1);
        return Ok(());
    }

    let t = Tmp::new("empty_none")?;
    let data_dir = setup_two_packs(&t)?;
    for value in ["", "   ", "none", "NONE", " , NoNe , "] {
        run_in_child("empty_or_none_mounts_zero_packs", &data_dir, Some(value))?;
    }
    Ok(())
}

// 4. Readable packs outside the list are skipped silently (their names never appear in warnings).
#[test]
fn unlisted_readable_packs_are_skipped_without_warning() -> R {
    if std::env::var_os(CHILD_ENV_MARKER).is_some() {
        let (kb, warnings) = mount_default_kb_overlays()?;
        assert_eq!(kb.manifests().len(), 1);
        assert_eq!(kb.manifests()[0].pack_id, "synth_overlay_beta_v1");
        assert!(
            warnings.is_empty(),
            "unlisted packs must produce no warnings, got: {warnings:?}"
        );
        for w in &warnings {
            assert!(!w.contains("synth_unlisted_gamma_v1"));
            assert!(!w.contains("synth_store_alpha_v1"));
        }
        return Ok(());
    }

    let t = Tmp::new("silent_skip")?;
    let data_dir = setup_two_packs(&t)?;
    // Also place a duplicate of an unlisted pack in both store & overlays to confirm total silence.
    let overlays_dir = data_dir.join("knowledge/overlays");
    stage_zip(&overlays_dir, "synth_store_alpha_v1", "Overlay Alpha Dup")?;

    run_in_child(
        "unlisted_readable_packs_are_skipped_without_warning",
        &data_dir,
        Some("synth_overlay_beta_v1"),
    )
}

// 5. Missing requested pack emits the exact craftbiod warning format.
#[test]
fn missing_requested_pack_emits_expected_warning() -> R {
    if std::env::var_os(CHILD_ENV_MARKER).is_some() {
        let (kb, warnings) = mount_default_kb_overlays()?;
        assert_eq!(kb.manifests().len(), 1);
        assert_eq!(kb.manifests()[0].pack_id, "synth_store_alpha_v1");
        assert!(
            warnings.iter().any(|w| {
                w == "requested KB pack 'synth_absent_delta_v1' not found in store or overlays_dir"
            }),
            "expected exact missing-pack warning, got: {warnings:?}"
        );
        return Ok(());
    }

    let t = Tmp::new("missing_req")?;
    let data_dir = setup_two_packs(&t)?;
    run_in_child(
        "missing_requested_pack_emits_expected_warning",
        &data_dir,
        Some("synth_store_alpha_v1,synth_absent_delta_v1"),
    )
}

// 6. Explicit --kb-overlay paths are never filtered by CRAFTBIO_KB_PACKS.
#[test]
fn explicit_overlay_path_is_not_filtered_by_env() -> R {
    if std::env::var_os(CHILD_ENV_MARKER).is_some() {
        let data_dir = PathBuf::from(std::env::var("CRAFT_DATA_DIR")?);
        let overlays_dir = data_dir.join("knowledge/overlays");
        let sb = PathSandbox::new(Some(overlays_dir), None, DEFAULT_MAX_FILE_BYTES)?;
        let (kb, warnings) = mount_kb_overlays_or_default(
            &sb,
            &[PathBuf::from("synth_unlisted_gamma_v1.kbpack.zip")],
        )?;
        assert!(warnings.is_empty(), "{warnings:?}");
        assert_eq!(kb.manifests().len(), 1);
        assert_eq!(kb.manifests()[0].pack_id, "synth_unlisted_gamma_v1");
        return Ok(());
    }

    let t = Tmp::new("explicit")?;
    let data_dir = setup_two_packs(&t)?;
    run_in_child(
        "explicit_overlay_path_is_not_filtered_by_env",
        &data_dir,
        Some("none"),
    )
}
