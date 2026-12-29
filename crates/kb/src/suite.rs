//! Cross-suite Knowledge Base helpers for all 7 CraftBio tools (`PathCraft`, `ChemCraft`,
//! `AdmetCraft`, `DockCraft`, `SeqCraft`, `BiomolCraft`, `GeneCraft`) without coupling public
//! repositories to private orchestration services.
//!
//! All file access goes strictly through `craftbio-sandbox` (`PathSandbox`).

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use craftbio_report::craft_data_dir;
use craftbio_sandbox::{DEFAULT_MAX_FILE_BYTES, PathSandbox};
use serde::{Deserialize, Serialize};

use crate::context::{BiologicalContext, ComorbidityRole, SubjectProfile};
use crate::overlay::{EntityEvidenceStack, LayeredKb};
use crate::pack::{KbError, default_kb_overlays_dir, read_kbpack_sandboxed};
use crate::rules::evaluate_context_rules;
use crate::schema::{AssayMeasurement, PkClinicalBenchmark};
use crate::store::{default_kb_overlay_store_dir, read_overlay_history, verify_slot_dir};

/// Shared campaign context readable from `$CRAFT_DATA_DIR/daemon/session.json` when present.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct SharedSuiteContext {
    #[serde(default)]
    pub campaign_id: String,
    #[serde(default)]
    pub active_target: Option<String>,
    #[serde(default)]
    pub active_smiles: Option<String>,
    #[serde(default)]
    pub active_context: Option<BiologicalContext>,
    #[serde(default)]
    pub mounted_pack_ids: Vec<String>,
    #[serde(default)]
    pub notes: String,
    #[serde(default)]
    pub updated_utc: String,
}

/// Default path of the optional shared suite session JSON (`$CRAFT_DATA_DIR/daemon/session.json`).
#[must_use]
pub fn default_suite_session_path() -> PathBuf {
    craft_data_dir().join("daemon").join("session.json")
}

/// Default `$CRAFT_DATA_DIR/registry.d` directory containing drop-in tool capability manifests.
#[must_use]
pub fn default_suite_registry_dir() -> PathBuf {
    craft_data_dir().join("registry.d")
}

/// Load the shared campaign context if `$CRAFT_DATA_DIR/daemon/session.json` exists and passes
/// sandboxed validation; returns `None` quietly in standalone/public-only installations.
#[must_use]
pub fn load_active_suite_context() -> Option<SharedSuiteContext> {
    let path = default_suite_session_path();
    if !path.is_file() {
        return None;
    }
    let parent = path.parent()?;
    let file_name = path.file_name()?;
    let sb = PathSandbox::new(Some(parent.to_path_buf()), None, DEFAULT_MAX_FILE_BYTES).ok()?;
    let raw = sb.read_string(Path::new(file_name)).ok()?;
    serde_json::from_str::<SharedSuiteContext>(&raw).ok()
}

fn resolve_pack_selection_from_env() -> Option<Vec<String>> {
    let env_val = std::env::var("CRAFTBIO_KB_PACKS").ok()?;
    let trimmed = env_val.trim();
    if trimmed.is_empty() {
        return Some(Vec::new());
    }
    let mut out = Vec::new();
    let mut seen = BTreeSet::new();
    for item in trimmed.split(',') {
        let t = item.trim();
        if t.is_empty() || t.eq_ignore_ascii_case("none") {
            continue;
        }
        if seen.insert(t.to_string()) {
            out.push(t.to_string());
        }
    }
    Some(out)
}

/// Mount every verified slot of the read-only content-addressed store
/// `$CRAFT_DATA_DIR/knowledge/store/overlays/<hex>/` (see [`mount_store_overlays`]), plus any
/// `*.kbpack.zip` overlays present in `$CRAFT_DATA_DIR/knowledge/overlays/` whose `pack_id` was
/// not already mounted from a verified store slot, returning the populated [`LayeredKb`] and any
/// non-fatal mount warnings.
///
/// When `CRAFTBIO_KB_PACKS` is set, only the comma-separated `pack_id`s listed in it are mounted
/// (an empty value or `none` mounts zero packs); readable packs outside the list are skipped
/// silently, and each requested pack that could not be mounted emits a warning.
pub fn mount_default_kb_overlays() -> Result<(LayeredKb, Vec<String>), KbError> {
    let selection = resolve_pack_selection_from_env();
    let allowed: Option<BTreeSet<String>> = selection
        .as_ref()
        .map(|items| items.iter().cloned().collect());
    if allowed.as_ref().is_some_and(BTreeSet::is_empty) {
        return Ok((LayeredKb::new(), Vec::new()));
    }

    let mut kb = LayeredKb::new();
    let mut warnings =
        mount_store_overlays_filtered(&default_kb_overlay_store_dir(), &mut kb, allowed.as_ref());
    let mut mounted_pack_ids: BTreeSet<String> =
        kb.manifests().iter().map(|m| m.pack_id.clone()).collect();

    let dir = default_kb_overlays_dir();
    if dir.is_dir() {
        let sb = PathSandbox::new(Some(dir.clone()), None, DEFAULT_MAX_FILE_BYTES)?;
        let mut files: Vec<PathBuf> = Vec::new();
        for entry in std::fs::read_dir(&dir)? {
            let entry = entry?;
            let p = entry.path();
            if p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.ends_with(".kbpack.zip"))
            {
                files.push(p);
            }
        }
        files.sort();
        for f in files {
            match read_kbpack_sandboxed(&sb, &f) {
                Ok(pack) => {
                    if allowed
                        .as_ref()
                        .is_some_and(|set| !set.contains(&pack.manifest.pack_id))
                    {
                        continue;
                    }
                    if mounted_pack_ids.contains(&pack.manifest.pack_id) {
                        warnings.push(format!(
                            "{}: skipped (pack '{}' already mounted)",
                            f.display(),
                            pack.manifest.pack_id
                        ));
                    } else {
                        mounted_pack_ids.insert(pack.manifest.pack_id.clone());
                        kb.mount_pack(pack);
                    }
                }
                Err(e) => warnings.push(format!("{}: {e}", f.display())),
            }
        }
    }

    if let Some(requested) = selection {
        for req in requested {
            if !mounted_pack_ids.contains(&req) {
                warnings.push(format!(
                    "requested KB pack '{req}' not found in store or overlays_dir"
                ));
            }
        }
    }
    Ok((kb, warnings))
}

/// Mount the `kbpack_zip` of the most recent slot per `pack_id` (according to
/// `overlays_history.jsonl`) in a `kb-overlay-store/1.0` store (`<store_root>/<hex>/`).
///
/// Mounting contract (N12): for each `pack_id`, only the latest slot in `overlays_history.jsonl`
/// is eligible, and it is mounted only if its intrinsic verification and history cross-check both
/// pass (same rules as `craftbio-kb-promote verify`). If the latest slot fails verification, it is
/// skipped with a warning and older slots for the same `pack_id` are not mounted in its place.
/// `.tmp-*`/`.quarantine-*` directories are ignored. A missing store is not an error.
pub fn mount_store_overlays(store_root: &Path, kb: &mut LayeredKb) -> Vec<String> {
    mount_store_overlays_filtered(store_root, kb, None)
}

fn mount_store_overlays_filtered(
    store_root: &Path,
    kb: &mut LayeredKb,
    allowed: Option<&BTreeSet<String>>,
) -> Vec<String> {
    let mut warnings = Vec::new();
    if !store_root.is_dir() || allowed.is_some_and(BTreeSet::is_empty) {
        return warnings;
    }
    // The sandbox compares canonical paths: resolve symlinked roots once, up front.
    let canon_root = std::fs::canonicalize(store_root).unwrap_or_else(|_| store_root.to_path_buf());
    let store_root = canon_root.as_path();
    let (history, _corrupt) = match read_overlay_history(store_root) {
        Ok(h) => h,
        Err(e) => {
            warnings.push(format!(
                "{}: cannot read history: {e}",
                store_root.display()
            ));
            return warnings;
        }
    };
    let Ok(sb) = PathSandbox::new(Some(store_root.to_path_buf()), None, DEFAULT_MAX_FILE_BYTES)
    else {
        warnings.push(format!("{}: cannot sandbox store", store_root.display()));
        return warnings;
    };
    let slot_dirs: BTreeMap<String, PathBuf> = match std::fs::read_dir(store_root) {
        Ok(rd) => rd
            .flatten()
            .filter_map(|e| {
                let p = e.path();
                if !p.is_dir() {
                    return None;
                }
                let name = p.file_name()?.to_str()?;
                if name.starts_with('.') {
                    return None;
                }
                Some((name.to_string(), p))
            })
            .collect(),
        Err(e) => {
            warnings.push(format!("{}: {e}", store_root.display()));
            return warnings;
        }
    };

    // Resolve the latest present slot per pack_id following overlays_history.jsonl order.
    let mut latest_slot_by_pack: BTreeMap<String, String> = BTreeMap::new();
    let mut slots_in_history: BTreeSet<String> = BTreeSet::new();
    for entry in &history {
        if slot_dirs.contains_key(&entry.hash_prefix) {
            slots_in_history.insert(entry.hash_prefix.clone());
            latest_slot_by_pack.insert(entry.pack_id.clone(), entry.hash_prefix.clone());
        }
    }

    // Report unrecorded/orphan slot directories that do not appear in overlays_history.jsonl.
    if allowed.is_none() {
        for (name, slot) in &slot_dirs {
            if !slots_in_history.contains(name) {
                let check = verify_slot_dir(slot, name, &history);
                if !check.ok {
                    warnings.push(format!(
                        "store slot '{name}' skipped (failed verification): {}",
                        check.errors.join("; ")
                    ));
                }
            }
        }
    }

    // Mount strictly the latest slot per pack_id; never downgrade to older slots on failure.
    for (pack_id, chosen_prefix) in &latest_slot_by_pack {
        if allowed.is_some_and(|set| !set.contains(pack_id)) {
            continue;
        }
        let Some(slot) = slot_dirs.get(chosen_prefix) else {
            continue;
        };
        let check = verify_slot_dir(slot, chosen_prefix, &history);
        if !check.ok {
            warnings.push(format!(
                "store slot '{chosen_prefix}' skipped (failed verification): {}",
                check.errors.join("; ")
            ));
            continue;
        }
        let zip = std::fs::read_dir(slot).ok().and_then(|rd| {
            rd.flatten().map(|e| e.path()).find(|p| {
                p.file_name()
                    .and_then(|n| n.to_str())
                    .is_some_and(|n| n.ends_with(".kbpack.zip"))
            })
        });
        match zip {
            Some(z) => match read_kbpack_sandboxed(&sb, &z) {
                Ok(pack) => kb.mount_pack(pack),
                Err(e) => warnings.push(format!("{}: {e}", z.display())),
            },
            None => warnings.push(format!("store slot '{chosen_prefix}' has no .kbpack.zip")),
        }
    }
    warnings
}

/// Mount explicit `--kb-overlay` paths (sandboxed against `workspace_sandbox` or the default
/// overlays directory); if `overlay_paths` is empty, automatically mounts default overlays.
pub fn mount_kb_overlays_or_default(
    workspace_sandbox: &PathSandbox,
    overlay_paths: &[PathBuf],
) -> Result<(LayeredKb, Vec<String>), KbError> {
    if overlay_paths.is_empty() {
        return mount_default_kb_overlays();
    }
    let ov_dir = default_kb_overlays_dir();
    let ov_sb = if ov_dir.is_dir() {
        PathSandbox::new(Some(ov_dir), None, DEFAULT_MAX_FILE_BYTES).ok()
    } else {
        None
    };
    let mut kb = LayeredKb::new();
    for p in overlay_paths {
        let pack = match read_kbpack_sandboxed(workspace_sandbox, p) {
            Ok(pk) => pk,
            Err(err_primary) => {
                if let Some(ref fallback) = ov_sb {
                    read_kbpack_sandboxed(fallback, p)?
                } else {
                    return Err(err_primary);
                }
            }
        };
        kb.mount_pack(pack);
    }
    Ok((kb, Vec::new()))
}

/// Load a `BiologicalContext v2` from an explicit JSON file via `workspace_sandbox`, or fall back
/// to the active suite session context when `context_json` is `None`.
pub fn load_context_or_session(
    workspace_sandbox: &PathSandbox,
    context_json: Option<&Path>,
) -> Result<Option<BiologicalContext>, KbError> {
    if let Some(p) = context_json {
        let raw = workspace_sandbox.read_string(p)?;
        let ctx: BiologicalContext = serde_json::from_str(&raw)?;
        return Ok(Some(ctx));
    }
    Ok(load_active_suite_context().and_then(|s| s.active_context))
}

// ─── 1. ChemCraft: KB Analog & Activity-Cliff Radar ──────────────────────────────────────────────

/// Single matched chemical analog or SAR record from mounted Layer 1/2 overlays.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KbAnalogMatch {
    pub measurement_id: String,
    pub candidate_id: String,
    pub smiles_or_sequence: Option<String>,
    pub target_symbol: Option<String>,
    pub assay_type: String,
    pub raw_value: f64,
    pub raw_unit: String,
    pub p_activity: Option<f64>,
    pub similarity_score: f64,
    pub is_negative_result: bool,
    pub failure_mode: Option<String>,
    pub notes: String,
}

/// Result of `ChemCraft` KB Analog & Activity-Cliff Radar (`chemcraft-cli kb-radar`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KbAnalogRadarReport {
    pub query_smiles: String,
    pub target_symbol: Option<String>,
    pub mounted_packs: usize,
    pub has_private_overlay: bool,
    pub matched_analogs: Vec<KbAnalogMatch>,
    pub negative_result_count: usize,
    pub failure_mode_alerts: Vec<String>,
    pub activity_cliff_alerts: Vec<String>,
    pub pk_benchmarks: Vec<PkClinicalBenchmark>,
    pub target_evidence: Option<EntityEvidenceStack>,
}

fn smiles_bigram_jaccard(a: &str, b: &str) -> f64 {
    let ca: Vec<char> = a.trim().chars().collect();
    let cb: Vec<char> = b.trim().chars().collect();
    if ca.is_empty() || cb.is_empty() {
        return 0.0;
    }
    if ca == cb {
        return 1.0;
    }
    let bigrams = |chars: &[char]| -> BTreeSet<(char, char)> {
        if chars.len() < 2 {
            let mut s = BTreeSet::new();
            s.insert((chars[0], '\0'));
            return s;
        }
        chars.windows(2).map(|w| (w[0], w[1])).collect()
    };
    let sa = bigrams(&ca);
    let sb = bigrams(&cb);
    let inter = sa.intersection(&sb).count() as f64;
    let uni = sa.union(&sb).count() as f64;
    if uni == 0.0 { 0.0 } else { inter / uni }
}

/// Scan mounted Layer 1/2 overlays for chemical analogs, prior negative results, failure modes,
/// activity cliffs, and clinical PK anchors (`ChemCraft`).
#[must_use]
pub fn kb_analog_cliff_radar(
    kb: &LayeredKb,
    query_smiles: &str,
    target_symbol: Option<&str>,
) -> KbAnalogRadarReport {
    let q_trim = query_smiles.trim();
    let target_upper = target_symbol.map(|t| t.trim().to_ascii_uppercase());
    let mut matched = Vec::new();
    let mut failure_mode_alerts = Vec::new();
    let mut negative_result_count = 0usize;

    for m in kb.all_measurements() {
        let target_matches = target_upper.as_deref().is_some_and(|tu| {
            m.target_symbol
                .as_deref()
                .is_some_and(|mt| mt.trim().eq_ignore_ascii_case(tu))
        });
        let sim = m
            .smiles_or_sequence
            .as_deref()
            .map_or(0.0, |s| smiles_bigram_jaccard(q_trim, s));

        if sim >= 0.35 || target_matches {
            if m.is_negative_result {
                negative_result_count += 1;
            }
            if let Some(ref fm) = m.failure_mode {
                failure_mode_alerts.push(format!(
                    "{} ({}, sim={sim:.2}): {fm}",
                    m.candidate_id, m.assay_type
                ));
            }
            matched.push(KbAnalogMatch {
                measurement_id: m.measurement_id.clone(),
                candidate_id: m.candidate_id.clone(),
                smiles_or_sequence: m.smiles_or_sequence.clone(),
                target_symbol: m.target_symbol.clone(),
                assay_type: m.assay_type.clone(),
                raw_value: m.raw_value,
                raw_unit: m.raw_unit.clone(),
                p_activity: m.p_activity,
                similarity_score: (sim * 1000.0).round() / 1000.0,
                is_negative_result: m.is_negative_result,
                failure_mode: m.failure_mode.clone(),
                notes: m.notes.clone(),
            });
        }
    }
    matched.sort_by(|a, b| b.similarity_score.total_cmp(&a.similarity_score));

    // Detect matched-pair activity cliffs (high structural similarity >= 0.65 with >= 1.0 log pActivity delta)
    let mut activity_cliff_alerts = Vec::new();
    for i in 0..matched.len() {
        for j in (i + 1)..matched.len() {
            let a = &matched[i];
            let b = &matched[j];
            if a.assay_type.eq_ignore_ascii_case(&b.assay_type)
                && let (Some(pa), Some(pb), Some(sa), Some(sb)) = (
                    a.p_activity,
                    b.p_activity,
                    a.smiles_or_sequence.as_deref(),
                    b.smiles_or_sequence.as_deref(),
                )
            {
                let pair_sim = smiles_bigram_jaccard(sa, sb);
                let delta = (pa - pb).abs();
                if pair_sim >= 0.65 && delta >= 1.0 {
                    activity_cliff_alerts.push(format!(
                        "Activity cliff ({}, sim={pair_sim:.2}): {} (pAct={pa:.2}) vs {} (pAct={pb:.2}, delta={delta:.2})",
                        a.assay_type, a.candidate_id, b.candidate_id
                    ));
                }
            }
        }
    }

    let pk_benchmarks: Vec<PkClinicalBenchmark> = kb
        .all_pk_benchmarks()
        .iter()
        .filter(|pk| {
            target_upper.as_deref().is_none_or(|tu| {
                pk.target_symbol
                    .as_deref()
                    .is_some_and(|pt| pt.trim().eq_ignore_ascii_case(tu))
            })
        })
        .cloned()
        .collect();

    let target_evidence = target_upper.as_deref().map(|t| kb.query_entity_evidence(t));

    KbAnalogRadarReport {
        query_smiles: q_trim.to_string(),
        target_symbol: target_upper,
        mounted_packs: kb.manifests().len(),
        has_private_overlay: kb.has_private_overlay(),
        matched_analogs: matched,
        negative_result_count,
        failure_mode_alerts,
        activity_cliff_alerts,
        pk_benchmarks,
        target_evidence,
    }
}

// ─── 2. AdmetCraft: Clinical PK Anchors & Comorbidity PK Modifiers ───────────────────────────────

/// Clinical/preclinical PK/ADMET adjustment warning derived from `BiologicalContext v2`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ComorbidityPkAlert {
    pub code: String,
    pub severity: String,
    pub condition: String,
    pub pk_impact: String,
    pub guidance: String,
}

/// Phenotype-anchored PK calibration & comorbidity risk brief for `AdmetCraft`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KbAdmetCalibrationReport {
    pub query_smiles: Option<String>,
    pub target_symbol: Option<String>,
    pub context_banner: Option<String>,
    pub recommended_herg_margin_x: f64,
    pub comorbidity_pk_alerts: Vec<ComorbidityPkAlert>,
    pub pk_anchors: Vec<PkClinicalBenchmark>,
    pub related_assays: Vec<AssayMeasurement>,
    pub has_private_overlay: bool,
}

/// Evaluate clinical PK anchors and comorbidity-driven ADMET/PK modifiers (`AdmetCraft`).
#[must_use]
pub fn kb_admet_pk_calibration(
    kb: &LayeredKb,
    query_smiles: Option<&str>,
    target_symbol: Option<&str>,
    ctx: Option<&BiologicalContext>,
) -> KbAdmetCalibrationReport {
    let mut alerts = Vec::new();
    let mut recommended_herg_margin_x = 30.0_f64;
    let context_banner = ctx.map(BiologicalContext::figure_metadata_banner);

    if let Some(c) = ctx {
        match &c.subject {
            SubjectProfile::Human(h) => {
                let mut conditions = vec![h.primary_disease.name.clone()];
                for cm in &h.comorbidities {
                    if cm.role != ComorbidityRole::Excluded {
                        conditions.push(cm.name.clone());
                    }
                }
                let joined = conditions.join(" | ").to_ascii_lowercase();
                if joined.contains("kidney")
                    || joined.contains("renal")
                    || joined.contains("ckd")
                    || joined.contains("dialysis")
                {
                    alerts.push(ComorbidityPkAlert {
                        code: "PK_RENAL_IMPAIRMENT_OAT".to_string(),
                        severity: "high".to_string(),
                        condition: "Chronic Kidney Disease / Renal Impairment".to_string(),
                        pk_impact: "Reduced CL_renal, uremic toxin (pCS/IS) competition at OAT1/OAT3 (SLC22A6/SLC22A8), and albumin binding displacement elevating unbound fraction (fu_plasma).".to_string(),
                        guidance: "Avoid predominantly renally cleared substrates (fe > 0.3) or high-affinity OAT1/3 victims; recalibrate PBPK unbound clearance.".to_string(),
                    });
                }
                if joined.contains("liver")
                    || joined.contains("masld")
                    || joined.contains("mash")
                    || joined.contains("cirrhos")
                    || joined.contains("hepat")
                {
                    alerts.push(ComorbidityPkAlert {
                        code: "PK_HEPATIC_IMPAIRMENT_CYP".to_string(),
                        severity: "high".to_string(),
                        condition: "Hepatic Impairment / MASLD".to_string(),
                        pk_impact: "Downregulated CYP3A4/CYP2C9 expression, altered bile acid transporter (BSEP/OATP1B1) activity, and reduced first-pass extraction raising oral Cmax.".to_string(),
                        guidance: "Penalize high hepatic extraction compounds, BSEP inhibitors, and narrow-TI CYP3A4 substrates; evaluate Child-Pugh scaling.".to_string(),
                    });
                }
                if joined.contains("heart")
                    || joined.contains("cardiac")
                    || joined.contains("arrhythm")
                    || joined.contains("tricuspid")
                    || joined.contains("hypertension")
                {
                    recommended_herg_margin_x = 50.0;
                    alerts.push(ComorbidityPkAlert {
                        code: "PK_CARDIOVASCULAR_HERG_TIGHTENING".to_string(),
                        severity: "warning".to_string(),
                        condition: "Cardiovascular / Structural Heart Disease".to_string(),
                        pk_impact: "Heightened pro-arrhythmic sensitivity and hemodynamic congestion affecting volume of distribution.".to_string(),
                        guidance: "Tighten free hERG IC50 / Cmax,u safety margin from 30x to >= 50x and screen Nav1.5/Cav1.2 liability.".to_string(),
                    });
                }
                if joined.contains("diabetes") || joined.contains("t2dm") {
                    alerts.push(ComorbidityPkAlert {
                        code: "PK_DIABETIC_GLYCATION_DDI".to_string(),
                        severity: "info".to_string(),
                        condition: "Type 2 Diabetes Mellitus".to_string(),
                        pk_impact: "Albumin glycation can shift fu_plasma for acidic drugs; polypharmacy (statins/metformin/SGLT2i) raises OATP1B1/OCT2 DDI risk.".to_string(),
                        guidance: "Check OATP1B1, OCT2, and MATE1 inhibition flags alongside concomitant medications.".to_string(),
                    });
                }
            }
            SubjectProfile::Mouse(m) => {
                let s_low = m.strain.to_ascii_lowercase();
                if s_low.contains("ob/ob") || s_low.contains("db/db") || s_low.contains("btbr") {
                    alerts.push(ComorbidityPkAlert {
                        code: "PK_MOUSE_OBESE_STEATOSIS_VSS".to_string(),
                        severity: "warning".to_string(),
                        condition: format!("Obese/Steatotic Mouse Model ({})", m.strain),
                        pk_impact: "Expanded adipose depot increases Vss for lipophilic leads (logP > 3) while hepatic steatosis alters CYP/transporter scaling to human.".to_string(),
                        guidance: "Normalize mouse-to-human allometric dosing by lean body mass and unbound plasma exposure (AUCu).".to_string(),
                    });
                }
            }
            _ => {}
        }
    }

    let target_upper = target_symbol.map(|t| t.trim().to_ascii_uppercase());
    let pk_anchors: Vec<PkClinicalBenchmark> = kb
        .all_pk_benchmarks()
        .iter()
        .filter(|pk| {
            target_upper.as_deref().is_none_or(|tu| {
                pk.target_symbol
                    .as_deref()
                    .is_some_and(|pt| pt.trim().eq_ignore_ascii_case(tu))
            })
        })
        .cloned()
        .collect();

    let related_assays: Vec<AssayMeasurement> = kb
        .all_measurements()
        .iter()
        .filter(|m| {
            let tgt_ok = target_upper.as_deref().is_some_and(|tu| {
                m.target_symbol
                    .as_deref()
                    .is_some_and(|mt| mt.trim().eq_ignore_ascii_case(tu))
            });
            let smi_ok = query_smiles.is_some_and(|qs| {
                m.smiles_or_sequence
                    .as_deref()
                    .is_some_and(|ms| smiles_bigram_jaccard(qs, ms) >= 0.45)
            });
            tgt_ok || smi_ok
        })
        .cloned()
        .collect();

    KbAdmetCalibrationReport {
        query_smiles: query_smiles.map(|s| s.trim().to_string()),
        target_symbol: target_upper,
        context_banner,
        recommended_herg_margin_x,
        comorbidity_pk_alerts: alerts,
        pk_anchors,
        related_assays,
        has_private_overlay: kb.has_private_overlay(),
    }
}

// ─── 3. DockCraft: Phenotype-Anchored Selectivity & Anti-Target Brief ────────────────────────────

/// Organ-vulnerability anti-target entry recommended for `DockCraft` inverse-docking / delta-MIF.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AntiTargetRecommendation {
    pub symbol: String,
    pub organ_risk: String,
    pub rationale: String,
}

/// KB docking calibration & selectivity brief for `DockCraft`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KbDockingBrief {
    pub target_symbol: String,
    pub context_banner: Option<String>,
    pub active_benchmarks: Vec<AssayMeasurement>,
    pub negative_decoy_records: Vec<AssayMeasurement>,
    pub organ_anti_targets: Vec<AntiTargetRecommendation>,
    pub entity_evidence: EntityEvidenceStack,
    pub has_private_overlay: bool,
}

/// Build a phenotype-anchored selectivity anti-target panel and active/negative benchmark set
/// from mounted KB layers (`DockCraft`).
#[must_use]
pub fn kb_docking_selectivity_brief(
    kb: &LayeredKb,
    target_symbol: &str,
    ctx: Option<&BiologicalContext>,
) -> KbDockingBrief {
    let tgt = target_symbol.trim().to_ascii_uppercase();
    let evidence = kb.query_entity_evidence(&tgt);
    let mut active_benchmarks = Vec::new();
    let mut negative_decoy_records = Vec::new();
    for m in &evidence.assays {
        if m.is_negative_result {
            negative_decoy_records.push(m.clone());
        } else {
            active_benchmarks.push(m.clone());
        }
    }

    // Core safety anti-targets always recommended + phenotype-specific organ anti-targets
    let mut anti_targets = vec![AntiTargetRecommendation {
        symbol: "KCNH2".to_string(),
        organ_risk: "Cardiac (hERG)".to_string(),
        rationale: "Standard ICH S7B cardiac repolarization off-target safety screen.".to_string(),
    }];

    if let Some(c) = ctx {
        let mut bag = c.specimen.organ_name.to_ascii_lowercase();
        if let SubjectProfile::Human(ref h) = c.subject {
            bag.push(' ');
            bag.push_str(&h.primary_disease.name.to_ascii_lowercase());
            for cm in &h.comorbidities {
                if cm.role != ComorbidityRole::Excluded {
                    bag.push(' ');
                    bag.push_str(&cm.name.to_ascii_lowercase());
                }
            }
        }
        if bag.contains("kidney") || bag.contains("renal") || bag.contains("ckd") {
            anti_targets.push(AntiTargetRecommendation {
                symbol: "SLC22A6".to_string(),
                organ_risk: "Renal Proximal Tubule (OAT1)".to_string(),
                rationale: "Avoid competitive OAT1 blockade causing uremic toxin accumulation in CKD cohorts.".to_string(),
            });
            anti_targets.push(AntiTargetRecommendation {
                symbol: "SLC22A8".to_string(),
                organ_risk: "Renal Proximal Tubule (OAT3)".to_string(),
                rationale: "Protect organic anion clearance in renal-impaired patients."
                    .to_string(),
            });
        }
        if bag.contains("liver") || bag.contains("masld") || bag.contains("hepat") {
            anti_targets.push(AntiTargetRecommendation {
                symbol: "ABCB11".to_string(),
                organ_risk: "Hepatobiliary (BSEP)".to_string(),
                rationale: "Prevent cholestatic DILI in steatotic/MASLD liver backgrounds."
                    .to_string(),
            });
            anti_targets.push(AntiTargetRecommendation {
                symbol: "CYP3A4".to_string(),
                organ_risk: "Hepatic Metabolism".to_string(),
                rationale:
                    "Screen reversible/time-dependent CYP3A4 binding to reduce polypharmacy DDI."
                        .to_string(),
            });
        }
        if bag.contains("heart") || bag.contains("cardiac") || bag.contains("tricuspid") {
            anti_targets.push(AntiTargetRecommendation {
                symbol: "SCN5A".to_string(),
                organ_risk: "Cardiac Conduction (Nav1.5)".to_string(),
                rationale:
                    "Guard against QRS widening / conduction delay in structural heart disease."
                        .to_string(),
            });
            anti_targets.push(AntiTargetRecommendation {
                symbol: "CACNA1C".to_string(),
                organ_risk: "Cardiac Excitation-Contraction (Cav1.2)".to_string(),
                rationale: "Avoid negative inotropy in remodeled myocardium.".to_string(),
            });
        }
    }

    KbDockingBrief {
        target_symbol: tgt,
        context_banner: ctx.map(BiologicalContext::figure_metadata_banner),
        active_benchmarks,
        negative_decoy_records,
        organ_anti_targets: anti_targets,
        entity_evidence: evidence,
        has_private_overlay: kb.has_private_overlay(),
    }
}

// ─── 4. SeqCraft: Species/Ortholog & Isoform Target Brief ────────────────────────────────────────

/// KB sequence-design brief for `SeqCraft` (siRNA / ASO / CRISPR cross-species & isoform context).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KbSequenceTargetBrief {
    pub target_symbol: String,
    pub context_species: Option<String>,
    pub context_banner: Option<String>,
    pub cross_species_ortholog_notes: Vec<String>,
    pub evidence_stack: EntityEvidenceStack,
    pub sequence_assays: Vec<AssayMeasurement>,
    pub has_private_overlay: bool,
}

/// Build a phenotype- and species-aware target sequence brief from mounted KB layers (`SeqCraft`).
#[must_use]
pub fn kb_sequence_target_brief(
    kb: &LayeredKb,
    target_symbol: &str,
    ctx: Option<&BiologicalContext>,
) -> KbSequenceTargetBrief {
    let tgt = target_symbol.trim().to_ascii_uppercase();
    let stack = kb.query_entity_evidence(&tgt);
    let mut notes = Vec::new();
    let context_species = ctx.map(|c| c.subject.species_label().to_string());

    if let Some(c) = ctx {
        match &c.subject {
            SubjectProfile::Mouse(m) => {
                notes.push(format!(
                    "Preclinical mouse design ({}): verify 100% seed-region conservation between human HGNC '{tgt}' and Mus musculus ortholog for translational siRNA/ASO/gRNA cross-reactivity.",
                    m.strain
                ));
            }
            SubjectProfile::PreclinicalAnimal(a) => {
                notes.push(format!(
                    "Large-animal model ({}): check exact {} transcript isoform annotation and exclude immunogenic/MHC loci from off-target alignment.",
                    a.species_name, a.species_name
                ));
            }
            SubjectProfile::Human(h) => {
                notes.push(format!(
                    "Clinical human target ({}): check organ-dominant splice isoforms in '{}' and screen common ancestry SNPs disrupting oligo/gRNA binding.",
                    h.primary_disease.name, c.specimen.organ_name
                ));
            }
            SubjectProfile::InVitro(v) => {
                notes.push(format!(
                    "In vitro model ({}): confirm target transcript expression and karyotype/copy-number integrity prior to CRISPR/ASO screening.",
                    v.system_name
                ));
            }
        }
        let policy = evaluate_context_rules(c);
        if policy.separate_circulating_biomarker_from_tissue_target {
            notes.push(format!(
                "Biofluid context ({}): circulating marker '{tgt}' must be mapped to its secreting organ transcript before oligo/CRISPR delivery design.",
                c.specimen.specimen_class.english_label()
            ));
        }
    }

    let sequence_assays: Vec<AssayMeasurement> = kb
        .all_measurements()
        .iter()
        .filter(|m| {
            m.target_symbol
                .as_deref()
                .is_some_and(|mt| mt.trim().eq_ignore_ascii_case(&tgt))
        })
        .cloned()
        .collect();

    KbSequenceTargetBrief {
        target_symbol: tgt,
        context_species,
        context_banner: ctx.map(BiologicalContext::figure_metadata_banner),
        cross_species_ortholog_notes: notes,
        evidence_stack: stack,
        sequence_assays,
        has_private_overlay: kb.has_private_overlay(),
    }
}

// ─── 5. BiomolCraft: 3D Structural Target Dossier ────────────────────────────────────────────────

/// KB 3D structure annotation dossier for `BiomolCraft` (binding/stability/mutational data,
/// developability flags, and biofluid-vs-tissue target validation).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KbStructureDossier {
    pub target_symbol: String,
    pub context_banner: Option<String>,
    pub evidence_stack: EntityEvidenceStack,
    pub developability_alerts: Vec<String>,
    pub tissue_target_caveats: Vec<String>,
    pub has_private_overlay: bool,
}

/// Build a 3D structural target dossier from mounted Layer 2 > Layer 1 > Layer 0 overlays (`BiomolCraft`).
#[must_use]
pub fn kb_structure_target_dossier(
    kb: &LayeredKb,
    target_symbol: &str,
    ctx: Option<&BiologicalContext>,
) -> KbStructureDossier {
    let tgt = target_symbol.trim().to_ascii_uppercase();
    let stack = kb.query_entity_evidence(&tgt);
    let mut developability_alerts = Vec::new();
    let mut tissue_target_caveats = Vec::new();

    for m in &stack.assays {
        if m.is_negative_result || m.failure_mode.is_some() {
            let reason = m
                .failure_mode
                .as_deref()
                .unwrap_or("negative experimental outcome");
            developability_alerts.push(format!(
                "{} [{}]: {} ({} {})",
                m.candidate_id, m.assay_type, reason, m.raw_value, m.raw_unit
            ));
        }
    }
    for conf in &stack.conflicts {
        tissue_target_caveats.push(format!("Cross-study conflict: {}", conf.reason));
    }

    let only_biofluid_hits = !stack.hits.is_empty()
        && stack
            .hits
            .iter()
            .all(|h| h.specimen_class.is_acellular_biofluid());
    if only_biofluid_hits {
        tissue_target_caveats.push(
            "All KB hits for this target originate from acellular biofluids (plasma/serum/urine); verify 3D targetable organ expression before structure-based campaign launch."
                .to_string(),
        );
    }
    if let Some(c) = ctx
        && evaluate_context_rules(c).separate_circulating_biomarker_from_tissue_target
    {
        tissue_target_caveats.push(format!(
            "Active session matrix '{}' is acellular: separate circulating biomarker readout from solid-tissue pocket engagement.",
            c.specimen.specimen_class.english_label()
        ));
    }

    KbStructureDossier {
        target_symbol: tgt,
        context_banner: ctx.map(BiologicalContext::figure_metadata_banner),
        evidence_stack: stack,
        developability_alerts,
        tissue_target_caveats,
        has_private_overlay: kb.has_private_overlay(),
    }
}

// ─── 6. GeneCraft: Layer 2 Wet-Lab Construct & Expression Precedents ─────────────────────────────

/// KB construct/domain precedent dossier for `GeneCraft` (expression yields, NRPS/peptide assay
/// data, and prior negative/failure modes from Layer 2 wet-lab overlays).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KbConstructPrecedentBrief {
    pub query_tag: String,
    pub context_banner: Option<String>,
    pub expression_and_assay_records: Vec<AssayMeasurement>,
    pub prior_failure_modes: Vec<String>,
    pub evidence_stack: EntityEvidenceStack,
    pub has_private_overlay: bool,
}

/// Query mounted Layer 2/1 overlays for prior construct, peptide, expression, or NRPS domain
/// measurements and documented wet-lab failures (`GeneCraft`).
#[must_use]
pub fn kb_construct_precedent_brief(
    kb: &LayeredKb,
    query_tag: &str,
    ctx: Option<&BiologicalContext>,
) -> KbConstructPrecedentBrief {
    let q_upper = query_tag.trim().to_ascii_uppercase();
    let q_lower = query_tag.trim().to_ascii_lowercase();
    let stack = kb.query_entity_evidence(&q_upper);

    let mut records = Vec::new();
    let mut prior_failure_modes = Vec::new();
    for m in kb.all_measurements() {
        let hit = m
            .target_symbol
            .as_deref()
            .is_some_and(|t| t.trim().eq_ignore_ascii_case(&q_upper))
            || m.candidate_id.to_ascii_lowercase().contains(&q_lower)
            || m.assay_type.to_ascii_lowercase().contains(&q_lower)
            || m.notes.to_ascii_lowercase().contains(&q_lower);
        if hit {
            if m.is_negative_result || m.failure_mode.is_some() {
                prior_failure_modes.push(format!(
                    "{} ({}): {}",
                    m.candidate_id,
                    m.assay_type,
                    m.failure_mode
                        .as_deref()
                        .unwrap_or("recorded negative wet-lab outcome")
                ));
            }
            records.push(m.clone());
        }
    }

    KbConstructPrecedentBrief {
        query_tag: q_upper,
        context_banner: ctx.map(BiologicalContext::figure_metadata_banner),
        expression_and_assay_records: records,
        prior_failure_modes,
        evidence_stack: stack,
        has_private_overlay: kb.has_private_overlay(),
    }
}
