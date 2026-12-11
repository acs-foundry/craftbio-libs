//! I0b second-round review fixes (N2-N9, N11, N12) for the canonical overlay store.
//! Synthetic data only; every test uses its own temp dir (never `$CRAFT_DATA_DIR`).

use std::error::Error;
use std::fs::{self, OpenOptions};
use std::io::Write;
use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};

use craftbio_kb::suite::mount_store_overlays;
use craftbio_kb::{
    DataTier, IpTier, KB_SCHEMA_VERSION, KbLayer, KbPack, KbPackManifest, LayeredKb,
    PromotionProvenance, PublicationStatus, backfill_overlay_manifest,
    promote_staged_overlay_to_store, provenance_from_staged_manifest, read_overlay_history,
    verify_overlay_store, write_kbpack_bytes,
};

type R = Result<(), Box<dyn Error>>;

struct Tmp(PathBuf);

impl Tmp {
    fn new(name: &str) -> Result<Self, Box<dyn Error>> {
        let p = std::env::temp_dir().join(format!("cbkb_hard_{name}_{}", std::process::id()));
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

fn pack_bytes(pack_id: &str) -> Result<Vec<u8>, Box<dyn Error>> {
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
    Ok(write_kbpack_bytes(&pack)?)
}

fn fake_sqlite(pack_id: &str) -> Vec<u8> {
    let mut v = b"SQLite format 3\0".to_vec();
    v.extend_from_slice(&[0u8; 64]);
    v.extend_from_slice(format!("meta|{pack_id}|x").as_bytes());
    v
}

fn prov(capsule: &str) -> PromotionProvenance {
    PromotionProvenance {
        source_capsule: capsule.to_string(),
        run_id: "20261210-120000-abcdef".to_string(),
        result_sha256: "a".repeat(64),
        promoted_utc: "2026-12-10T12:00:00Z".to_string(),
        publication_status: PublicationStatus::ValidadoNoPublicado,
        approved_by: Some("SM".to_string()),
    }
}

fn stage(
    t: &Tmp,
    pack_id: &str,
    with_sqlite: bool,
) -> Result<(PathBuf, Option<PathBuf>), Box<dyn Error>> {
    let dir = t.path("staging");
    fs::create_dir_all(&dir)?;
    let zip = dir.join(format!("{pack_id}.kbpack.zip"));
    fs::write(&zip, pack_bytes(pack_id)?)?;
    let sq = if with_sqlite {
        let p = dir.join(format!("{pack_id}.sqlite"));
        fs::write(&p, fake_sqlite(pack_id))?;
        Some(p)
    } else {
        None
    };
    Ok((zip, sq))
}

fn only_slot(store: &Path) -> Result<PathBuf, Box<dyn Error>> {
    for e in fs::read_dir(store)? {
        let p = e?.path();
        if p.is_dir() {
            return Ok(p);
        }
    }
    Err("no slot".into())
}

fn history_lines(store: &Path) -> Result<Vec<String>, Box<dyn Error>> {
    let raw = fs::read_to_string(store.join("overlays_history.jsonl"))?;
    Ok(raw.lines().map(str::to_string).collect())
}

fn rewrite_manifest(slot: &Path, f: impl Fn(&mut serde_json::Value)) -> R {
    let mp = slot.join("MANIFEST.json");
    fs::set_permissions(&mp, fs::Permissions::from_mode(0o644))?;
    let mut v: serde_json::Value = serde_json::from_str(&fs::read_to_string(&mp)?)?;
    f(&mut v);
    fs::write(&mp, serde_json::to_string_pretty(&v)?)?;
    Ok(())
}

fn promoted(t: &Tmp, sqlite: bool) -> Result<(PathBuf, PathBuf, PathBuf), Box<dyn Error>> {
    let (zip, sq) = stage(t, "ckd_pub_v1", sqlite)?;
    let store = t.path("store");
    promote_staged_overlay_to_store(&zip, sq.as_deref(), &store, prov("research/a"))?;
    let slot = only_slot(&store)?;
    Ok((zip, store, slot))
}

// ---- N11: tests claimed by COORDINACION ------------------------------------------------

#[test]
fn one_byte_tamper_of_stored_zip_is_detected() -> R {
    let t = Tmp::new("tamper")?;
    let (_zip, store, slot) = promoted(&t, false)?;
    assert!(verify_overlay_store(&store, None)?.all_ok);
    let zp = slot.join("ckd_pub_v1.kbpack.zip");
    fs::set_permissions(&zp, fs::Permissions::from_mode(0o644))?;
    let mut b = fs::read(&zp)?;
    b[10] ^= 0x01;
    fs::write(&zp, b)?;
    let rep = verify_overlay_store(&store, None)?;
    assert!(!rep.all_ok);
    assert!(
        rep.slots[0]
            .errors
            .iter()
            .any(|e| e.contains("SHA-256 mismatch"))
    );
    Ok(())
}

#[test]
fn empty_files_list_is_rejected() -> R {
    let t = Tmp::new("emptyfiles")?;
    let (_zip, store, slot) = promoted(&t, false)?;
    rewrite_manifest(&slot, |v| v["files"] = serde_json::json!([]))?;
    let rep = verify_overlay_store(&store, None)?;
    assert!(!rep.all_ok);
    assert!(
        rep.slots[0]
            .errors
            .iter()
            .any(|e| e.contains("files must not be empty"))
    );
    Ok(())
}

// ---- N2 ---------------------------------------------------------------------------------

#[test]
fn n2_repromotion_with_other_provenance_appends_event_same_provenance_does_not() -> R {
    let t = Tmp::new("n2")?;
    let (zip, store, _slot) = promoted(&t, false)?;
    assert_eq!(history_lines(&store)?.len(), 1);

    let same = promote_staged_overlay_to_store(&zip, None, &store, prov("research/a"))?;
    assert!(same.already_exists && !same.re_promotion_recorded);
    assert_eq!(history_lines(&store)?.len(), 1);

    let other = promote_staged_overlay_to_store(&zip, None, &store, prov("research/b"))?;
    assert!(other.already_exists && other.re_promotion_recorded);
    let lines = history_lines(&store)?;
    assert_eq!(lines.len(), 2);
    let v: serde_json::Value = serde_json::from_str(&lines[1])?;
    assert_eq!(v["event"], "re_promotion");
    assert_eq!(v["source_capsule"], "research/b");

    // the same new provenance a second time is already recorded -> no third line
    let again = promote_staged_overlay_to_store(&zip, None, &store, prov("research/b"))?;
    assert!(!again.re_promotion_recorded);
    assert_eq!(history_lines(&store)?.len(), 2);
    assert!(verify_overlay_store(&store, None)?.all_ok);
    Ok(())
}

// ---- N3 / N4 ----------------------------------------------------------------------------

#[test]
fn n3_manifest_without_provenance_fails_verify() -> R {
    let t = Tmp::new("n3")?;
    let (_zip, store, slot) = promoted(&t, false)?;
    rewrite_manifest(&slot, |v| {
        if let Some(o) = v.as_object_mut() {
            o.remove("provenance");
        }
    })?;
    let rep = verify_overlay_store(&store, None)?;
    assert!(!rep.all_ok);
    assert!(rep.slots[0].errors.iter().any(|e| e.contains("provenance")));
    Ok(())
}

#[test]
fn n4_manifest_edit_is_detected_through_history_crosscheck() -> R {
    let t = Tmp::new("n4a")?;
    let (_zip, store, slot) = promoted(&t, false)?;
    rewrite_manifest(&slot, |v| {
        v["provenance"]["approved_by"] = serde_json::json!("nadie")
    })?;
    let rep = verify_overlay_store(&store, None)?;
    assert!(!rep.all_ok);
    assert!(
        rep.slots[0]
            .errors
            .iter()
            .any(|e| e.contains("MANIFEST.json sha256"))
    );
    assert!(
        rep.slots[0]
            .errors
            .iter()
            .any(|e| e.contains("approved_by"))
    );
    Ok(())
}

#[test]
fn n4_empty_or_missing_history_makes_all_ok_false() -> R {
    let t = Tmp::new("n4b")?;
    let (_zip, store, _slot) = promoted(&t, false)?;
    fs::write(store.join("overlays_history.jsonl"), "")?;
    let rep = verify_overlay_store(&store, None)?;
    assert!(!rep.all_ok);
    assert!(
        rep.slots[0]
            .errors
            .iter()
            .any(|e| e.contains("no history line"))
    );
    fs::remove_file(store.join("overlays_history.jsonl"))?;
    assert!(!verify_overlay_store(&store, None)?.all_ok);
    Ok(())
}

#[test]
fn n4_unlisted_file_in_slot_is_reported() -> R {
    let t = Tmp::new("n4c")?;
    let (_zip, store, slot) = promoted(&t, false)?;
    fs::set_permissions(&slot, fs::Permissions::from_mode(0o755))?;
    fs::write(slot.join("extra.txt"), "x")?;
    let rep = verify_overlay_store(&store, None)?;
    assert!(!rep.all_ok);
    assert!(
        rep.slots[0]
            .errors
            .iter()
            .any(|e| e.contains("unlisted file 'extra.txt'"))
    );
    Ok(())
}

// ---- N5 ---------------------------------------------------------------------------------

#[test]
fn n5_slot_without_history_line_is_repaired_by_repromotion() -> R {
    let t = Tmp::new("n5")?;
    let (zip, store, _slot) = promoted(&t, false)?;
    fs::write(store.join("overlays_history.jsonl"), "")?;
    assert!(!verify_overlay_store(&store, None)?.all_ok);
    let res = promote_staged_overlay_to_store(&zip, None, &store, prov("research/a"))?;
    assert!(res.already_exists && res.history_repaired && !res.re_promotion_recorded);
    let (hist, corrupt) = read_overlay_history(&store)?;
    assert_eq!((hist.len(), corrupt), (1, 0));
    assert!(verify_overlay_store(&store, None)?.all_ok);
    Ok(())
}

// ---- N6 ---------------------------------------------------------------------------------

#[test]
fn n6_sqlite_must_have_header_and_match_pack_id() -> R {
    let t = Tmp::new("n6")?;
    let (zip, _) = stage(&t, "ckd_pub_v1", false)?;
    let store = t.path("store");
    let dir = t.path("staging");

    let text = dir.join("text.sqlite");
    fs::write(&text, "esto no es sqlite ckd_pub_v1")?;
    let e = promote_staged_overlay_to_store(&zip, Some(&text), &store, prov("c"));
    assert!(e.is_err());

    let other = dir.join("other.sqlite");
    fs::write(&other, fake_sqlite("otro_pack"))?;
    let e = promote_staged_overlay_to_store(&zip, Some(&other), &store, prov("c"));
    assert!(e.is_err());
    assert!(!store.join("overlays_history.jsonl").exists());

    let good = dir.join("good.sqlite");
    fs::write(&good, fake_sqlite("ckd_pub_v1"))?;
    assert!(promote_staged_overlay_to_store(&zip, Some(&good), &store, prov("c")).is_ok());
    Ok(())
}

// ---- N7 ---------------------------------------------------------------------------------

fn staged_manifest(
    t: &Tmp,
    zip: &Path,
    sq: &Path,
    mutate: impl Fn(&mut serde_json::Value),
) -> Result<PathBuf, Box<dyn Error>> {
    let zsha = craftbio_compute::sha256::sha256_hex(&fs::read(zip)?);
    let ssha = craftbio_compute::sha256::sha256_hex(&fs::read(sq)?);
    let mut v = serde_json::json!({
        "pack_id": "ckd_pub_v1",
        "kb_pack_sha256": zsha,
        "kb_sqlite_sha256": ssha,
        "files": [
            {"role": "kbpack_zip", "filename": "ckd_pub_v1.kbpack.zip", "sha256": zsha},
            {"role": "kb_sqlite", "filename": "ckd_pub_v1.sqlite", "sha256": ssha}
        ],
        "provenance": {
            "source_capsule": "research/staged",
            "run_id": "run-1",
            "result_sha256": "b".repeat(64),
            "publication_status": "publicado",
            "approved_by": "intruso"
        }
    });
    mutate(&mut v);
    let p = t.path("staging/ckd_pub_v1.MANIFEST.json");
    fs::write(&p, serde_json::to_string_pretty(&v)?)?;
    Ok(p)
}

#[test]
fn n7_staged_manifest_gives_provenance_and_only_fw_adds_approval() -> R {
    let t = Tmp::new("n7a")?;
    let (zip, sq) = stage(&t, "ckd_pub_v1", true)?;
    let sq = sq.ok_or("sqlite")?;
    let m = staged_manifest(&t, &zip, &sq, |_| {})?;
    let p = provenance_from_staged_manifest(&m, &zip, Some(&sq), Some("SM".to_string()))?;
    assert_eq!(p.source_capsule, "research/staged");
    assert_eq!(p.result_sha256, "b".repeat(64));
    assert_eq!(p.publication_status, PublicationStatus::Publicado);
    assert_eq!(p.approved_by.as_deref(), Some("SM"));
    let p2 = provenance_from_staged_manifest(&m, &zip, Some(&sq), None)?;
    assert_eq!(
        p2.approved_by, None,
        "approved_by inside the staged manifest must be ignored"
    );
    Ok(())
}

#[test]
fn n7_staged_manifest_with_wrong_hash_or_no_provenance_is_rejected() -> R {
    let t = Tmp::new("n7b")?;
    let (zip, sq) = stage(&t, "ckd_pub_v1", true)?;
    let sq = sq.ok_or("sqlite")?;

    let m = staged_manifest(&t, &zip, &sq, |v| {
        v["kb_pack_sha256"] = serde_json::json!("0".repeat(64))
    })?;
    assert!(provenance_from_staged_manifest(&m, &zip, Some(&sq), None).is_err());

    let m = staged_manifest(&t, &zip, &sq, |v| {
        v["files"][1]["sha256"] = serde_json::json!("1".repeat(64))
    })?;
    assert!(provenance_from_staged_manifest(&m, &zip, Some(&sq), None).is_err());

    let m = staged_manifest(&t, &zip, &sq, |v| {
        if let Some(o) = v.as_object_mut() {
            o.remove("provenance");
        }
    })?;
    assert!(provenance_from_staged_manifest(&m, &zip, Some(&sq), None).is_err());

    // manifest declares sqlite but none is staged
    let m = staged_manifest(&t, &zip, &sq, |_| {})?;
    assert!(provenance_from_staged_manifest(&m, &zip, None, None).is_err());
    Ok(())
}

// ---- N9 ---------------------------------------------------------------------------------

#[test]
fn n9_backfill_requires_sqlite_in_same_dir() -> R {
    let t = Tmp::new("n9a")?;
    let (zip, _) = stage(&t, "ckd_pub_v1", false)?;
    // no sqlite beside the zip and none given
    assert!(backfill_overlay_manifest(&zip, None, prov("c"), false, false).is_err());
    // sqlite in a different directory
    let other = t.path("elsewhere");
    fs::create_dir_all(&other)?;
    let sq = other.join("ckd_pub_v1.sqlite");
    fs::write(&sq, fake_sqlite("ckd_pub_v1"))?;
    assert!(backfill_overlay_manifest(&zip, Some(&sq), prov("c"), false, false).is_err());
    // sqlite beside the zip is found automatically
    fs::write(
        t.path("staging/ckd_pub_v1.sqlite"),
        fake_sqlite("ckd_pub_v1"),
    )?;
    assert!(backfill_overlay_manifest(&zip, None, prov("c"), false, false).is_ok());
    Ok(())
}

#[test]
fn n9_backfill_force_keeps_previous_manifest_and_appends_history_event() -> R {
    let t = Tmp::new("n9b")?;
    let (zip, sq) = stage(&t, "ckd_pub_v1", true)?;
    backfill_overlay_manifest(&zip, sq.as_deref(), prov("research/old"), false, false)?;
    let dir = t.path("staging");
    let first = fs::read_to_string(dir.join("ckd_pub_v1.MANIFEST.json"))?;
    assert!(
        backfill_overlay_manifest(&zip, sq.as_deref(), prov("research/new"), false, false).is_err()
    );
    backfill_overlay_manifest(&zip, sq.as_deref(), prov("research/new"), false, true)?;

    let kept: Vec<PathBuf> = fs::read_dir(&dir)?
        .flatten()
        .map(|e| e.path())
        .filter(|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with(".ckd_pub_v1.MANIFEST.") && n.ends_with(".json"))
        })
        .collect();
    assert_eq!(kept.len(), 1);
    assert_eq!(fs::read_to_string(&kept[0])?, first);
    assert!(fs::read_to_string(dir.join("ckd_pub_v1.MANIFEST.json"))?.contains("research/new"));

    let lines = history_lines(&dir)?;
    assert_eq!(lines.len(), 1);
    let v: serde_json::Value = serde_json::from_str(&lines[0])?;
    assert_eq!(v["event"], "backfill_force");
    assert_eq!(v["source_capsule"], "research/new");
    Ok(())
}

// ---- N12 --------------------------------------------------------------------------------

#[test]
fn n12_store_slots_are_mounted_and_corrupt_ones_skipped_with_warning() -> R {
    let t = Tmp::new("n12")?;
    let (zip, store, slot) = promoted(&t, true)?;
    let (zip2, _) = stage(&t, "other_pack_v1", false)?;
    promote_staged_overlay_to_store(&zip2, None, &store, prov("research/a"))?;

    let mut kb = LayeredKb::new();
    let warnings = mount_store_overlays(&store, &mut kb);
    assert!(warnings.is_empty(), "{warnings:?}");
    assert_eq!(kb.manifests().len(), 2);

    // corrupt one slot -> skipped, warned
    let zp = slot.join("ckd_pub_v1.kbpack.zip");
    fs::set_permissions(&zp, fs::Permissions::from_mode(0o644))?;
    let mut b = fs::read(&zp)?;
    b[10] ^= 0x01;
    fs::write(&zp, b)?;
    let mut kb2 = LayeredKb::new();
    let warnings = mount_store_overlays(&store, &mut kb2);
    assert_eq!(kb2.manifests().len(), 1);
    assert_eq!(warnings.len(), 1);
    let _ = zip;
    Ok(())
}

#[test]
fn n12_mount_of_missing_store_is_empty_and_quiet() {
    let mut kb = LayeredKb::new();
    let w = mount_store_overlays(Path::new("/nonexistent/cbkb_store_x"), &mut kb);
    assert!(w.is_empty() && kb.manifests().is_empty());
}

// ---- N5: corrupt history append helper used by verify ----------------------------------

#[test]
fn corrupt_history_line_still_fails_verify() -> R {
    let t = Tmp::new("corrupt")?;
    let (_zip, store, _slot) = promoted(&t, false)?;
    let mut fh = OpenOptions::new()
        .append(true)
        .open(store.join("overlays_history.jsonl"))?;
    writeln!(fh, "{{corrupt")?;
    assert!(!verify_overlay_store(&store, None)?.all_ok);
    Ok(())
}
