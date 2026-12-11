//! End-to-end checks of `craftbio-kb-promote` (exit codes, flag parsing, store-dir rule).
//! Synthetic data; each test uses its own temp dir and an explicit `--store-dir`.

use std::error::Error;
use std::fs;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use craftbio_kb::{
    DataTier, IpTier, KB_SCHEMA_VERSION, KbLayer, KbPack, KbPackManifest, write_kbpack_bytes,
};

type R = Result<(), Box<dyn Error>>;

struct Tmp(PathBuf);

impl Tmp {
    fn new(name: &str) -> Result<Self, Box<dyn Error>> {
        let p = std::env::temp_dir().join(format!("cbkb_cli_{name}_{}", std::process::id()));
        unlock(&p);
        let _ = fs::remove_dir_all(&p);
        fs::create_dir_all(&p)?;
        Ok(Self(p))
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

fn staged_zip(t: &Tmp) -> Result<PathBuf, Box<dyn Error>> {
    let pack = KbPack {
        manifest: KbPackManifest {
            schema_version: KB_SCHEMA_VERSION.to_string(),
            pack_id: "cli_pack_v1".to_string(),
            pack_name: "CLI pack".to_string(),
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
    let p = t.0.join("cli_pack_v1.kbpack.zip");
    fs::write(&p, write_kbpack_bytes(&pack)?)?;
    Ok(p)
}

fn run(args: &[&str], craft_data_dir: Option<&Path>) -> Result<Output, Box<dyn Error>> {
    let mut c = Command::new(env!("CARGO_BIN_EXE_craftbio-kb-promote"));
    c.args(args).env_remove("CRAFT_DATA_DIR");
    if let Some(d) = craft_data_dir {
        c.env("CRAFT_DATA_DIR", d);
    }
    Ok(c.output()?)
}

fn promote_args<'a>(zip: &'a str, store: &'a str, capsule: &'a str) -> Vec<&'a str> {
    vec![
        "promote",
        "--kbpack",
        zip,
        "--store-dir",
        store,
        "--capsule",
        capsule,
        "--run-id",
        "run-1",
        "--result-sha256",
        "cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc",
        "--approved-by",
        "SM",
    ]
}

#[test]
fn n10_cli_rejects_flag_as_value_without_touching_store() -> R {
    let t = Tmp::new("n10")?;
    let zip = staged_zip(&t)?;
    let store = t.0.join("store");
    let out = run(
        &[
            "promote",
            "--kbpack",
            zip.to_str().ok_or("p")?,
            "--store-dir",
            store.to_str().ok_or("p")?,
            "--capsule",
            "--run-id",
            "r",
            "--result-sha256",
            &"d".repeat(64),
        ],
        None,
    )?;
    assert_eq!(out.status.code(), Some(2));
    assert!(!store.exists());
    Ok(())
}

#[test]
fn n17_cli_requires_store_dir_or_craft_data_dir() -> R {
    let t = Tmp::new("n17")?;
    let out = run(&["verify"], None)?;
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("CRAFT_DATA_DIR"));
    // with CRAFT_DATA_DIR pointing at a temp dir it works (empty store -> all_ok)
    let out = run(&["verify"], Some(&t.0))?;
    assert_eq!(out.status.code(), Some(0));
    Ok(())
}

#[test]
fn n2_cli_repromotion_exit_zero_only_when_recorded_and_help_documents_approved_by() -> R {
    let t = Tmp::new("n2cli")?;
    let zip = staged_zip(&t)?;
    let (zip_s, store_p) = (zip.to_str().ok_or("p")?, t.0.join("store"));
    let store_s = store_p.to_str().ok_or("p")?;

    let first = run(&promote_args(zip_s, store_s, "research/a"), None)?;
    assert_eq!(first.status.code(), Some(0));
    let second = run(&promote_args(zip_s, store_s, "research/b"), None)?;
    assert_eq!(second.status.code(), Some(0));
    let v: serde_json::Value = serde_json::from_slice(&second.stdout)?;
    assert_eq!(v["already_exists"], true);
    assert_eq!(v["re_promotion_recorded"], true);
    let hist = fs::read_to_string(store_p.join("overlays_history.jsonl"))?;
    assert_eq!(hist.lines().count(), 2);

    let ver = run(&["verify", "--store-dir", store_s], None)?;
    assert_eq!(ver.status.code(), Some(0));

    let help = run(&["--help"], None)?;
    let text = String::from_utf8_lossy(&help.stdout);
    assert!(text.contains("DECLARATIVE") && text.contains("fw"));
    Ok(())
}

#[test]
fn n7_cli_staged_manifest_cannot_be_mixed_with_manual_provenance() -> R {
    let t = Tmp::new("n7cli")?;
    let zip = staged_zip(&t)?;
    let store = t.0.join("store");
    let m = t.0.join("m.json");
    fs::write(&m, "{}")?;
    let out = run(
        &[
            "promote",
            "--kbpack",
            zip.to_str().ok_or("p")?,
            "--store-dir",
            store.to_str().ok_or("p")?,
            "--staged-manifest",
            m.to_str().ok_or("p")?,
            "--capsule",
            "x",
        ],
        None,
    )?;
    assert_eq!(out.status.code(), Some(2));
    // an invalid staged manifest (no hashes, no provenance) is rejected with exit 1 and no store
    let out = run(
        &[
            "promote",
            "--kbpack",
            zip.to_str().ok_or("p")?,
            "--store-dir",
            store.to_str().ok_or("p")?,
            "--staged-manifest",
            m.to_str().ok_or("p")?,
        ],
        None,
    )?;
    assert_eq!(out.status.code(), Some(1));
    assert!(!store.exists());
    Ok(())
}
