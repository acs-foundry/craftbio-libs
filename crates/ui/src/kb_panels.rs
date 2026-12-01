//! Reusable ArtCraft-aligned scientific **Knowledge Base**, **`BiologicalContext v2` Editor**,
//! and **Translational Concordance** panels for all 7 CraftBio desktop studios (`egui 0.37`).

use craftbio_kb::{
    AnalyticalPlatform, AnalyticalTechniqueProfile, AnimalControlArm, AnimalSex, Anticoagulant,
    BIOLOGICAL_CONTEXT_VERSION, BiologicalContext, CohortDemographics, ComorbidityRecord,
    ComorbidityRole, ConcordanceKind, CoverageScope, DietProtocol, DiseaseCourse, DiseaseSpec,
    EffectDirection, EntityEvidenceStack, GuardrailSeverity, HumanClinicalProfile,
    HumanControlKind, InVitroProfile, InductionKind, InductionProtocol, KbAdmetCalibrationReport,
    KbAnalogRadarReport, KbConstructPrecedentBrief, KbDockingBrief, KbLayer, KbSequenceTargetBrief,
    KbStructureDossier, LayeredKb, MouseModelProfile, PerfusionState, PreclinicalAnimalProfile,
    PreservationKind, SamplePrepProfile, SharedSuiteContext, SpecimenClass, SpecimenProfile,
    SubjectProfile, UniverseScope, evaluate_context_rules, load_active_suite_context,
    mount_default_kb_overlays,
};
use egui::{Color32, RichText, Ui};

use crate::chrome::{badge, kv_grid, section_card};
use crate::ribbon::SuiteRibbonState;
use crate::theme::{SemanticColors, ThemeMode};

/// Cached runtime CraftBio KB + Suite Ribbon snapshot for smooth 60 FPS desktop GUIs.
#[derive(Debug, Clone, Default)]
pub struct KbRuntimeCache {
    pub kb: LayeredKb,
    pub mount_warnings: Vec<String>,
    pub shared_context: Option<SharedSuiteContext>,
    pub ribbon: SuiteRibbonState,
}

impl KbRuntimeCache {
    /// Mount default local overlays (`$CRAFT_DATA_DIR/knowledge/overlays/*.kbpack.zip`),
    /// load `$CRAFT_DATA_DIR/daemon/session.json`, and scan `$CRAFT_DATA_DIR/registry.d/`.
    #[must_use]
    pub fn load_local() -> Self {
        let mut cache = Self::default();
        cache.reload();
        cache
    }

    /// Re-read overlays, active campaign context, and installed tool manifests from disk.
    pub fn reload(&mut self) {
        self.ribbon.refresh();
        self.shared_context = load_active_suite_context();
        match mount_default_kb_overlays() {
            Ok((kb, warnings)) => {
                self.kb = kb;
                self.mount_warnings = warnings;
            }
            Err(err) => {
                self.kb = LayeredKb::new();
                self.mount_warnings = vec![format!("KB overlay mount error: {err}")];
            }
        }
    }

    /// Active `BiologicalContext v2` from `$CRAFT_DATA_DIR/daemon/session.json`, if present.
    #[must_use]
    pub fn active_context(&self) -> Option<&BiologicalContext> {
        self.shared_context
            .as_ref()
            .and_then(|s| s.active_context.as_ref())
    }
}

fn sem(ui: &Ui) -> SemanticColors {
    SemanticColors::for_mode(ThemeMode::from_dark(ui.visuals().dark_mode))
}

fn layer_badge_style(layer: KbLayer, colors: SemanticColors) -> (&'static str, Color32) {
    match layer {
        KbLayer::Layer2PrivateOverlay => ("L2 LOCAL", colors.warn),
        KbLayer::Layer1LiteraturePhenotyped => ("L1 LIT", colors.info),
        KbLayer::Layer0PublicAtlas => ("L0 ATLAS", colors.muted),
    }
}

fn direction_color(dir: EffectDirection, colors: SemanticColors) -> Color32 {
    match dir {
        EffectDirection::Up => colors.danger,
        EffectDirection::Down => colors.info,
        EffectDirection::Unchanged => colors.muted,
    }
}

/// Render a cross-layer [`EntityEvidenceStack`] (Layer 2 > Layer 1 > Layer 0 hits, explicit
/// conflict alerts, assay benchmarks, and clinical PK anchors).
pub fn render_entity_evidence_stack(ui: &mut Ui, stack: &EntityEvidenceStack, accent: Color32) {
    let colors = sem(ui);
    section_card(ui, Some(accent), |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("KB Evidence Stack: {}", stack.entity_symbol));
            badge(ui, &format!("{} hits", stack.hits.len()), colors.info);
            if !stack.assays.is_empty() {
                badge(ui, &format!("{} assays", stack.assays.len()), colors.ok);
            }
            if !stack.pk_benchmarks.is_empty() {
                badge(
                    ui,
                    &format!("{} PK anchors", stack.pk_benchmarks.len()),
                    accent,
                );
            }
            if !stack.conflicts.is_empty() {
                badge(
                    ui,
                    &format!("{} conflicts", stack.conflicts.len()),
                    colors.danger,
                );
            }
        });

        for conf in &stack.conflicts {
            ui.label(
                RichText::new(format!("⚠ Conflict: {}", conf.reason))
                    .small()
                    .color(colors.warn),
            );
        }

        if stack.hits.is_empty() && stack.assays.is_empty() && stack.pk_benchmarks.is_empty() {
            ui.label(
                RichText::new("No mounted Layer 1/2 KB records matched this symbol.")
                    .small()
                    .weak(),
            );
            return;
        }

        if !stack.hits.is_empty() {
            ui.add_space(4.0);
            egui::Grid::new(format!("kb_ev_hits_{}", stack.entity_symbol))
                .striped(true)
                .spacing([10.0, 4.0])
                .show(ui, |ui| {
                    ui.strong("Layer");
                    ui.strong("Study / Species");
                    ui.strong("Matrix / Organ");
                    ui.strong("Effect");
                    ui.strong("FDR");
                    ui.end_row();
                    for hit in stack.hits.iter().take(12) {
                        let (lbl, col) = layer_badge_style(hit.layer, colors);
                        badge(ui, lbl, col);
                        ui.label(format!("{} ({})", hit.study_id, hit.species_label))
                            .on_hover_text(format!(
                                "{}\nContrast: {}\nPlatform: {}\nSource: {}",
                                hit.study_title,
                                hit.contrast_name,
                                hit.platform_label,
                                hit.source_ref
                            ));
                        ui.label(format!(
                            "{} · {}",
                            hit.specimen_class.english_label(),
                            hit.organ_name
                        ));
                        ui.label(
                            RichText::new(format!(
                                "{:?} {:+.2} {}",
                                hit.direction, hit.effect_size, hit.effect_metric
                            ))
                            .color(direction_color(hit.direction, colors)),
                        );
                        ui.label(hit.fdr.map_or_else(|| "—".to_string(), |f| format!("{f:.2e}")));
                        ui.end_row();
                    }
                });
        }
    });
}

/// Render `ChemCraft`'s **KB Analog & Activity-Cliff Radar** panel.
pub fn render_kb_analog_radar(ui: &mut Ui, report: &KbAnalogRadarReport, accent: Color32) {
    let colors = sem(ui);
    section_card(ui, Some(accent), |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong("KB Analog & Activity-Cliff Radar");
            badge(
                ui,
                &format!("{} analogs", report.matched_analogs.len()),
                colors.info,
            );
            if report.negative_result_count > 0 {
                badge(
                    ui,
                    &format!("{} negative results", report.negative_result_count),
                    colors.warn,
                );
            }
            if !report.activity_cliff_alerts.is_empty() {
                badge(
                    ui,
                    &format!("{} activity cliffs", report.activity_cliff_alerts.len()),
                    colors.danger,
                );
            }
            if report.has_private_overlay {
                badge(ui, "L2 LOCAL ONLY", colors.warn);
            }
        });

        for cliff in &report.activity_cliff_alerts {
            ui.label(RichText::new(format!("⚡ {cliff}")).small().color(colors.danger));
        }
        for fm in &report.failure_mode_alerts {
            ui.label(RichText::new(format!("⚠ Failure mode: {fm}")).small().color(colors.warn));
        }

        if report.matched_analogs.is_empty() {
            ui.label(
                RichText::new("No KB chemical analogs matched (threshold >= 0.35 or target match).")
                    .small()
                    .weak(),
            );
        } else {
            ui.add_space(4.0);
            egui::Grid::new("chem_kb_analog_radar_grid")
                .striped(true)
                .spacing([10.0, 4.0])
                .show(ui, |ui| {
                    ui.strong("Candidate");
                    ui.strong("Target");
                    ui.strong("Assay");
                    ui.strong("Value");
                    ui.strong("Sim");
                    ui.strong("Status");
                    ui.end_row();
                    for m in report.matched_analogs.iter().take(12) {
                        ui.strong(&m.candidate_id).on_hover_text(&m.notes);
                        ui.label(m.target_symbol.as_deref().unwrap_or("—"));
                        ui.label(&m.assay_type);
                        ui.label(format!("{:.2} {}", m.raw_value, m.raw_unit));
                        ui.label(format!("{:.2}", m.similarity_score));
                        if m.is_negative_result {
                            badge(ui, "NEGATIVE", colors.danger);
                        } else {
                            badge(ui, "ACTIVE", colors.ok);
                        }
                        ui.end_row();
                    }
                });
        }

        if !report.pk_benchmarks.is_empty() {
            ui.add_space(6.0);
            ui.strong("Clinical PK Benchmarks");
            for pk in report.pk_benchmarks.iter().take(6) {
                ui.label(
                    RichText::new(format!(
                        "• {} ({}): Cmax,u={:.1} nM, t1/2={:.1} h, fu={:.2}, F={:.0}%",
                        pk.drug_name,
                        pk.target_symbol.as_deref().unwrap_or("—"),
                        pk.cmax_u_nm.unwrap_or(0.0),
                        pk.half_life_h.unwrap_or(0.0),
                        pk.fu_plasma.unwrap_or(0.0),
                        pk.bioavailability_pct.unwrap_or(0.0)
                    ))
                    .small(),
                );
            }
        }
    });

    if let Some(ref stack) = report.target_evidence {
        ui.add_space(6.0);
        render_entity_evidence_stack(ui, stack, accent);
    }
}

/// Render `AdmetCraft`'s **KB Clinical PK Anchors & Comorbidity hERG Margin** panel.
pub fn render_kb_admet_calibration(
    ui: &mut Ui,
    report: &KbAdmetCalibrationReport,
    accent: Color32,
) {
    let colors = sem(ui);
    section_card(ui, Some(accent), |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong("KB Clinical PK Calibration & Comorbidity Guardrails");
            let herg_col = if report.recommended_herg_margin_x >= 50.0 {
                colors.warn
            } else {
                colors.ok
            };
            badge(
                ui,
                &format!("hERG margin >= {:.0}x", report.recommended_herg_margin_x),
                herg_col,
            );
            badge(
                ui,
                &format!("{} PK anchors", report.pk_anchors.len()),
                colors.info,
            );
            if report.has_private_overlay {
                badge(ui, "L2 LOCAL ONLY", colors.warn);
            }
        });

        if let Some(ref banner) = report.context_banner {
            ui.label(RichText::new(format!("Context: {banner}")).small().weak());
        }

        if report.comorbidity_pk_alerts.is_empty() {
            ui.label(
                RichText::new("No comorbidity-driven PK tightening alerts active.")
                    .small()
                    .weak(),
            );
        } else {
            ui.add_space(4.0);
            for alert in &report.comorbidity_pk_alerts {
                let col = match alert.severity.as_str() {
                    "high" => colors.danger,
                    "warning" => colors.warn,
                    _ => colors.info,
                };
                ui.horizontal_wrapped(|ui| {
                    badge(ui, &alert.code, col);
                    ui.strong(&alert.condition);
                });
                ui.label(RichText::new(&alert.pk_impact).small());
                ui.label(RichText::new(format!("Guidance: {}", alert.guidance)).small().weak());
            }
        }

        if !report.pk_anchors.is_empty() {
            ui.add_space(6.0);
            egui::Grid::new("admet_kb_pk_anchors_grid")
                .striped(true)
                .spacing([10.0, 4.0])
                .show(ui, |ui| {
                    ui.strong("Drug");
                    ui.strong("Target");
                    ui.strong("Cmax,u (nM)");
                    ui.strong("t1/2 (h)");
                    ui.strong("F (%)");
                    ui.strong("hERG margin");
                    ui.end_row();
                    for pk in report.pk_anchors.iter().take(10) {
                        ui.strong(&pk.drug_name);
                        ui.label(pk.target_symbol.as_deref().unwrap_or("—"));
                        ui.label(
                            pk.cmax_u_nm
                                .map_or_else(|| "—".into(), |v| format!("{v:.1}")),
                        );
                        ui.label(
                            pk.half_life_h
                                .map_or_else(|| "—".into(), |v| format!("{v:.1}")),
                        );
                        ui.label(
                            pk.bioavailability_pct
                                .map_or_else(|| "—".into(), |v| format!("{v:.0}%")),
                        );
                        ui.label(
                            pk.herg_margin
                                .map_or_else(|| "—".into(), |v| format!("{v:.0}x")),
                        );
                        ui.end_row();
                    }
                });
        }
    });
}

/// Render `DockCraft`'s **KB Selectivity, Decoys & Organ Anti-Target Panel**.
pub fn render_kb_docking_brief(ui: &mut Ui, brief: &KbDockingBrief, accent: Color32) {
    let colors = sem(ui);
    section_card(ui, Some(accent), |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("KB Selectivity & Anti-Target Brief: {}", brief.target_symbol));
            badge(
                ui,
                &format!("{} anti-targets", brief.organ_anti_targets.len()),
                colors.warn,
            );
            badge(
                ui,
                &format!("{} active", brief.active_benchmarks.len()),
                colors.ok,
            );
            badge(
                ui,
                &format!("{} decoys", brief.negative_decoy_records.len()),
                colors.danger,
            );
            if brief.has_private_overlay {
                badge(ui, "L2 LOCAL ONLY", colors.warn);
            }
        });
        if let Some(ref banner) = brief.context_banner {
            ui.label(RichText::new(format!("Context: {banner}")).small().weak());
        }
        ui.add_space(4.0);
        ui.strong("Recommended Inverse-Docking Anti-Targets");
        for anti in &brief.organ_anti_targets {
            ui.horizontal_wrapped(|ui| {
                badge(ui, &anti.symbol, colors.warn);
                ui.strong(&anti.organ_risk);
                ui.label(RichText::new(&anti.rationale).small().weak());
            });
        }
        if !brief.negative_decoy_records.is_empty() {
            ui.add_space(4.0);
            ui.strong("Known Negative / Decoy Precedents");
            for d in brief.negative_decoy_records.iter().take(6) {
                ui.label(
                    RichText::new(format!(
                        "• {} [{}]: {:.2} {} — {}",
                        d.candidate_id,
                        d.assay_type,
                        d.raw_value,
                        d.raw_unit,
                        d.failure_mode.as_deref().unwrap_or(&d.notes)
                    ))
                    .small()
                    .color(colors.danger),
                );
            }
        }
    });
    ui.add_space(6.0);
    render_entity_evidence_stack(ui, &brief.entity_evidence, accent);
}

/// Render `SeqCraft`'s **KB Target Ortholog / Isoform / Biofluid Alerts** panel.
pub fn render_kb_sequence_brief(ui: &mut Ui, brief: &KbSequenceTargetBrief, accent: Color32) {
    let colors = sem(ui);
    section_card(ui, Some(accent), |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("KB Sequence Target Brief: {}", brief.target_symbol));
            if let Some(ref sp) = brief.context_species {
                badge(ui, sp, colors.info);
            }
            badge(
                ui,
                &format!("{} assays", brief.sequence_assays.len()),
                colors.ok,
            );
            if brief.has_private_overlay {
                badge(ui, "L2 LOCAL ONLY", colors.warn);
            }
        });
        if let Some(ref banner) = brief.context_banner {
            ui.label(RichText::new(format!("Context: {banner}")).small().weak());
        }
        for note in &brief.cross_species_ortholog_notes {
            ui.label(RichText::new(format!("• {note}")).small().color(colors.warn));
        }
    });
    ui.add_space(6.0);
    render_entity_evidence_stack(ui, &brief.evidence_stack, accent);
}

/// Render `BiomolCraft`'s **KB 3D Structure & Developability Dossier** panel.
pub fn render_kb_structure_dossier(ui: &mut Ui, dossier: &KbStructureDossier, accent: Color32) {
    let colors = sem(ui);
    section_card(ui, Some(accent), |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("KB 3D Structure Dossier: {}", dossier.target_symbol));
            if !dossier.developability_alerts.is_empty() {
                badge(
                    ui,
                    &format!("{} dev alerts", dossier.developability_alerts.len()),
                    colors.danger,
                );
            }
            if !dossier.tissue_target_caveats.is_empty() {
                badge(
                    ui,
                    &format!("{} tissue caveats", dossier.tissue_target_caveats.len()),
                    colors.warn,
                );
            }
            if dossier.has_private_overlay {
                badge(ui, "L2 LOCAL ONLY", colors.warn);
            }
        });
        if let Some(ref banner) = dossier.context_banner {
            ui.label(RichText::new(format!("Context: {banner}")).small().weak());
        }
        for alert in &dossier.developability_alerts {
            ui.label(RichText::new(format!("⚠ Developability: {alert}")).small().color(colors.danger));
        }
        for caveat in &dossier.tissue_target_caveats {
            ui.label(RichText::new(format!("ℹ Caveat: {caveat}")).small().color(colors.warn));
        }
    });
    ui.add_space(6.0);
    render_entity_evidence_stack(ui, &dossier.evidence_stack, accent);
}

/// Render `GeneCraft`'s **KB Layer 2 Wet-Lab Precedents & Failure Modes** panel.
pub fn render_kb_construct_precedents(
    ui: &mut Ui,
    brief: &KbConstructPrecedentBrief,
    accent: Color32,
) {
    let colors = sem(ui);
    section_card(ui, Some(accent), |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong(format!("KB Wet-Lab Construct Precedents: {}", brief.query_tag));
            badge(
                ui,
                &format!("{} records", brief.expression_and_assay_records.len()),
                colors.info,
            );
            if !brief.prior_failure_modes.is_empty() {
                badge(
                    ui,
                    &format!("{} failure modes", brief.prior_failure_modes.len()),
                    colors.danger,
                );
            }
            if brief.has_private_overlay {
                badge(ui, "L2 LOCAL ONLY", colors.warn);
            }
        });
        if let Some(ref banner) = brief.context_banner {
            ui.label(RichText::new(format!("Context: {banner}")).small().weak());
        }
        for fm in &brief.prior_failure_modes {
            ui.label(RichText::new(format!("⚠ Prior failure: {fm}")).small().color(colors.danger));
        }
        if !brief.expression_and_assay_records.is_empty() {
            ui.add_space(4.0);
            egui::Grid::new("gene_kb_precedents_grid")
                .striped(true)
                .spacing([10.0, 4.0])
                .show(ui, |ui| {
                    ui.strong("Candidate");
                    ui.strong("Assay");
                    ui.strong("Value");
                    ui.strong("Notes");
                    ui.end_row();
                    for rec in brief.expression_and_assay_records.iter().take(12) {
                        ui.strong(&rec.candidate_id);
                        ui.label(&rec.assay_type);
                        ui.label(format!("{:.2} {}", rec.raw_value, rec.raw_unit));
                        ui.label(RichText::new(&rec.notes).small().weak());
                        ui.end_row();
                    }
                });
        }
    });
    ui.add_space(6.0);
    render_entity_evidence_stack(ui, &brief.evidence_stack, accent);
}

/// Build a sensible default Human clinical [`BiologicalContext`] preset for interactive editing.
#[must_use]
pub fn default_human_context() -> BiologicalContext {
    BiologicalContext {
        schema_version: BIOLOGICAL_CONTEXT_VERSION.to_string(),
        subject: SubjectProfile::Human(HumanClinicalProfile {
            primary_disease: DiseaseSpec {
                mondo_id: Some("MONDO:0005148".to_string()),
                icd11_code: Some("5A11".to_string()),
                name: "Type 2 diabetes mellitus".to_string(),
                stage_or_severity: Some("Chronic".to_string()),
                endotype: None,
                course: DiseaseCourse::Chronic,
                hpo_terms: Vec::new(),
            },
            comorbidities: vec![ComorbidityRecord {
                mondo_id: Some("MONDO:0005044".to_string()),
                icd11_code: None,
                name: "Hypertension".to_string(),
                prevalence_pct: Some(50.0),
                severity: None,
                adjusted_in_model: true,
                role: ComorbidityRole::AdjustedConfounder,
            }],
            concomitant_therapies: Vec::new(),
            control_definition: HumanControlKind::HealthyVolunteer,
            demographics: CohortDemographics::default(),
            study_design: Some("Case-control cohort".to_string()),
        }),
        specimen: SpecimenProfile {
            specimen_class: SpecimenClass::Plasma,
            organ_uberon_id: Some("UBERON:0001969".to_string()),
            organ_name: "plasma".to_string(),
            subregion: None,
            cell_type_cl_id: None,
            cell_type_name: None,
            anticoagulant: Some(Anticoagulant::Edta),
            bleed_route: None,
            perfusion: None,
        },
        prep: SamplePrepProfile {
            preservation: PreservationKind::SnapFrozenLn2,
            euthanasia_anesthesia: None,
            extraction_method: "standard_lcms_prep".to_string(),
            deconjugation_protocol: None,
            depletion_or_enrichment: None,
            cold_ischemia_min: None,
            freeze_thaw_cycles: Some(0),
            qc_notes: None,
        },
        technique: AnalyticalTechniqueProfile {
            platform: AnalyticalPlatform::LcMsProteomicsDia,
            chromatography: Some("RP_C18_nanoLC".to_string()),
            ionization: Some("ESI_pos".to_string()),
            coverage: CoverageScope::Untargeted,
            measured_universe_scope: UniverseScope::ProteomeWideUnbiased,
            quantification_pipeline: None,
            normalization: None,
        },
    }
}

/// Build a sensible default Mouse preclinical [`BiologicalContext`] preset for interactive editing.
#[must_use]
pub fn default_mouse_context() -> BiologicalContext {
    BiologicalContext {
        schema_version: BIOLOGICAL_CONTEXT_VERSION.to_string(),
        subject: SubjectProfile::Mouse(MouseModelProfile {
            strain: "C57BL/6J".to_string(),
            genotype: "WT".to_string(),
            mgi_or_jax_id: Some("JAX:000664".to_string()),
            sex: AnimalSex::Male,
            age_weeks_start: Some(8.0),
            age_weeks_endpoint: Some(20.0),
            microbiome_status: Some("SPF".to_string()),
            diet: Some(DietProtocol {
                diet_kind: "standard_chow".to_string(),
                kcal_fat_pct: None,
                protein_pct: None,
                adenine_pct: None,
                cholesterol_pct: None,
                sugar_water: None,
                duration_weeks: Some(12.0),
                fasting_hours: Some(6.0),
                supplier_code: None,
            }),
            induction: None,
            treatment_arm: None,
            n_cases: Some(6),
            n_controls: Some(6),
        }),
        specimen: SpecimenProfile {
            specimen_class: SpecimenClass::SolidTissueWholeOrgan,
            organ_uberon_id: Some("UBERON:0002107".to_string()),
            organ_name: "liver".to_string(),
            subregion: None,
            cell_type_cl_id: None,
            cell_type_name: None,
            anticoagulant: None,
            bleed_route: None,
            perfusion: Some(PerfusionState::PbsPerfused),
        },
        prep: SamplePrepProfile {
            preservation: PreservationKind::SnapFrozenLn2,
            euthanasia_anesthesia: None,
            extraction_method: "urea_sp3_trypsin".to_string(),
            deconjugation_protocol: None,
            depletion_or_enrichment: None,
            cold_ischemia_min: Some(2.0),
            freeze_thaw_cycles: Some(0),
            qc_notes: None,
        },
        technique: AnalyticalTechniqueProfile {
            platform: AnalyticalPlatform::LcMsProteomicsLfq,
            chromatography: Some("RP_C18_nanoLC".to_string()),
            ionization: Some("ESI_pos".to_string()),
            coverage: CoverageScope::Untargeted,
            measured_universe_scope: UniverseScope::ProteomeWideUnbiased,
            quantification_pipeline: None,
            normalization: None,
        },
    }
}

/// Interactive visual **`BiologicalContext v2` editor** with live rules-engine policy & guardrail
/// evaluation (`evaluate_context_rules`). Returns `true` when any field was modified.
pub fn render_biological_context_editor(
    ui: &mut Ui,
    ctx: &mut BiologicalContext,
    new_comorbidity_buf: &mut String,
    accent: Color32,
) -> bool {
    let colors = sem(ui);
    let mut changed = false;

    section_card(ui, Some(accent), |ui| {
        ui.horizontal_wrapped(|ui| {
            ui.strong("BiologicalContext v2");
            let current_kind = match &ctx.subject {
                SubjectProfile::Human(_) => 0usize,
                SubjectProfile::Mouse(_) => 1usize,
                SubjectProfile::PreclinicalAnimal(_) => 2usize,
                SubjectProfile::InVitro(_) => 3usize,
            };
            let mut next_kind = current_kind;
            for (idx, lbl) in [
                (0, "Human"),
                (1, "Mouse"),
                (2, "Large Animal"),
                (3, "In Vitro"),
            ] {
                if ui.selectable_label(next_kind == idx, lbl).clicked() {
                    next_kind = idx;
                }
            }
            if next_kind != current_kind {
                ctx.subject = match next_kind {
                    0 => default_human_context().subject,
                    1 => default_mouse_context().subject,
                    2 => SubjectProfile::PreclinicalAnimal(PreclinicalAnimalProfile {
                        species_taxon_id: 9823,
                        species_name: "Sus scrofa".to_string(),
                        breed_or_strain: "Large White".to_string(),
                        model_procedure: "Surgical overload model".to_string(),
                        severity_stage: None,
                        diet: None,
                        induction: None,
                        control_arm: AnimalControlArm::Sham,
                        n_cases: Some(6),
                        n_controls: Some(6),
                    }),
                    _ => SubjectProfile::InVitro(InVitroProfile {
                        species_taxon_id: 9606,
                        system_name: "Primary human hepatocytes".to_string(),
                        is_primary_human: true,
                        cell_type_cl_id: None,
                        perturbation: None,
                    }),
                };
                changed = true;
            }
        });

        ui.separator();

        // 1. Species-specific subject editor
        match &mut ctx.subject {
            SubjectProfile::Human(h) => {
                egui::Grid::new("ctx_v2_human_grid")
                    .num_columns(2)
                    .spacing([12.0, 4.0])
                    .show(ui, |ui| {
                        ui.label("Primary disease:");
                        if ui.text_edit_singleline(&mut h.primary_disease.name).changed() {
                            changed = true;
                        }
                        ui.end_row();

                        ui.label("MONDO ID:");
                        let mut mondo = h.primary_disease.mondo_id.clone().unwrap_or_default();
                        if ui.text_edit_singleline(&mut mondo).changed() {
                            h.primary_disease.mondo_id =
                                (!mondo.trim().is_empty()).then_some(mondo);
                            changed = true;
                        }
                        ui.end_row();

                        ui.label("Control arm:");
                        egui::ComboBox::from_id_salt("ctx_v2_human_ctrl")
                            .selected_text(format!("{:?}", h.control_definition))
                            .show_ui(ui, |ui| {
                                for kind in [
                                    HumanControlKind::HealthyVolunteer,
                                    HumanControlKind::DiseaseControlMatched,
                                    HumanControlKind::NestedCaseControlMatched,
                                    HumanControlKind::PairedAdjacentNormal,
                                    HumanControlKind::LongitudinalBaseline,
                                    HumanControlKind::Other,
                                ] {
                                    if ui
                                        .selectable_value(
                                            &mut h.control_definition,
                                            kind,
                                            format!("{kind:?}"),
                                        )
                                        .changed()
                                    {
                                        changed = true;
                                    }
                                }
                            });
                        ui.end_row();
                    });

                ui.add_space(4.0);
                ui.strong("Comorbidities");
                let mut remove_idx: Option<usize> = None;
                for (i, cm) in h.comorbidities.iter_mut().enumerate() {
                    ui.horizontal(|ui| {
                        ui.label(&cm.name);
                        if ui.checkbox(&mut cm.adjusted_in_model, "Adjusted").changed() {
                            cm.role = if cm.adjusted_in_model {
                                ComorbidityRole::AdjustedConfounder
                            } else {
                                ComorbidityRole::PresentUnadjusted
                            };
                            changed = true;
                        }
                        if ui.small_button("×").clicked() {
                            remove_idx = Some(i);
                        }
                    });
                }
                if let Some(idx) = remove_idx {
                    h.comorbidities.remove(idx);
                    changed = true;
                }
                ui.horizontal(|ui| {
                    ui.add(
                        egui::TextEdit::singleline(new_comorbidity_buf)
                            .desired_width(170.0)
                            .hint_text("Add comorbidity (e.g. CKD, MASLD)..."),
                    );
                    if ui.small_button("+ Add").clicked() && !new_comorbidity_buf.trim().is_empty()
                    {
                        h.comorbidities.push(ComorbidityRecord {
                            mondo_id: None,
                            icd11_code: None,
                            name: new_comorbidity_buf.trim().to_string(),
                            prevalence_pct: None,
                            severity: None,
                            adjusted_in_model: false,
                            role: ComorbidityRole::PresentUnadjusted,
                        });
                        new_comorbidity_buf.clear();
                        changed = true;
                    }
                });
            }
            SubjectProfile::Mouse(m) => {
                egui::Grid::new("ctx_v2_mouse_grid")
                    .num_columns(2)
                    .spacing([12.0, 4.0])
                    .show(ui, |ui| {
                        ui.label("Strain / Substrain:");
                        if ui.text_edit_singleline(&mut m.strain).changed() {
                            changed = true;
                        }
                        ui.end_row();

                        ui.label("Genotype:");
                        if ui.text_edit_singleline(&mut m.genotype).changed() {
                            changed = true;
                        }
                        ui.end_row();

                        ui.label("Sex:");
                        egui::ComboBox::from_id_salt("ctx_v2_mouse_sex")
                            .selected_text(format!("{:?}", m.sex))
                            .show_ui(ui, |ui| {
                                for s in [AnimalSex::Male, AnimalSex::Female, AnimalSex::Mixed] {
                                    if ui.selectable_value(&mut m.sex, s, format!("{s:?}")).changed()
                                    {
                                        changed = true;
                                    }
                                }
                            });
                        ui.end_row();

                        ui.label("Diet protocol:");
                        let mut diet_kind = m
                            .diet
                            .as_ref()
                            .map(|d| d.diet_kind.clone())
                            .unwrap_or_default();
                        if ui.text_edit_singleline(&mut diet_kind).changed() {
                            if diet_kind.trim().is_empty() {
                                m.diet = None;
                            } else {
                                let d = m.diet.get_or_insert(DietProtocol {
                                    diet_kind: String::new(),
                                    kcal_fat_pct: None,
                                    protein_pct: None,
                                    adenine_pct: None,
                                    cholesterol_pct: None,
                                    sugar_water: None,
                                    duration_weeks: None,
                                    fasting_hours: None,
                                    supplier_code: None,
                                });
                                d.diet_kind = diet_kind;
                            }
                            changed = true;
                        }
                        ui.end_row();

                        ui.label("Induction agent:");
                        let mut agent = m
                            .induction
                            .as_ref()
                            .map(|i| i.agent_or_procedure.clone())
                            .unwrap_or_default();
                        if ui.text_edit_singleline(&mut agent).changed() {
                            if agent.trim().is_empty() {
                                m.induction = None;
                            } else {
                                let ind = m.induction.get_or_insert(InductionProtocol {
                                    kind: InductionKind::Chemical,
                                    agent_or_procedure: String::new(),
                                    dose: None,
                                    route: None,
                                    schedule: None,
                                    weeks_post_induction: None,
                                    control_arm: AnimalControlArm::Vehicle,
                                });
                                ind.agent_or_procedure = agent;
                            }
                            changed = true;
                        }
                        ui.end_row();
                    });
            }
            SubjectProfile::PreclinicalAnimal(a) => {
                egui::Grid::new("ctx_v2_animal_grid")
                    .num_columns(2)
                    .spacing([12.0, 4.0])
                    .show(ui, |ui| {
                        ui.label("Species:");
                        if ui.text_edit_singleline(&mut a.species_name).changed() {
                            changed = true;
                        }
                        ui.end_row();
                        ui.label("Breed / Strain:");
                        if ui.text_edit_singleline(&mut a.breed_or_strain).changed() {
                            changed = true;
                        }
                        ui.end_row();
                        ui.label("Model procedure:");
                        if ui.text_edit_singleline(&mut a.model_procedure).changed() {
                            changed = true;
                        }
                        ui.end_row();
                    });
            }
            SubjectProfile::InVitro(v) => {
                egui::Grid::new("ctx_v2_invitro_grid")
                    .num_columns(2)
                    .spacing([12.0, 4.0])
                    .show(ui, |ui| {
                        ui.label("System / Cell line:");
                        if ui.text_edit_singleline(&mut v.system_name).changed() {
                            changed = true;
                        }
                        ui.end_row();
                        ui.label("Primary human:");
                        if ui.checkbox(&mut v.is_primary_human, "").changed() {
                            changed = true;
                        }
                        ui.end_row();
                    });
            }
        }

        ui.separator();

        // 2. Specimen, prep & analytical technique
        egui::Grid::new("ctx_v2_specimen_tech_grid")
            .num_columns(2)
            .spacing([12.0, 4.0])
            .show(ui, |ui| {
                ui.label("Specimen class:");
                egui::ComboBox::from_id_salt("ctx_v2_spec_class")
                    .selected_text(ctx.specimen.specimen_class.english_label())
                    .show_ui(ui, |ui| {
                        for sc in [
                            SpecimenClass::Plasma,
                            SpecimenClass::Serum,
                            SpecimenClass::SolidTissueWholeOrgan,
                            SpecimenClass::SolidTissueBiopsy,
                            SpecimenClass::SolidTissueSubregion,
                            SpecimenClass::UrineSpot,
                            SpecimenClass::Urine24h,
                            SpecimenClass::UrinaryEv,
                            SpecimenClass::Pbmc,
                            SpecimenClass::WholeBlood,
                            SpecimenClass::Csf,
                            SpecimenClass::ExtracellularVesicles,
                            SpecimenClass::SortedCells,
                            SpecimenClass::Secretome,
                        ] {
                            if ui
                                .selectable_value(
                                    &mut ctx.specimen.specimen_class,
                                    sc,
                                    sc.english_label(),
                                )
                                .changed()
                            {
                                changed = true;
                            }
                        }
                    });
                ui.end_row();

                ui.label("Organ / Matrix:");
                if ui.text_edit_singleline(&mut ctx.specimen.organ_name).changed() {
                    changed = true;
                }
                ui.end_row();

                if ctx.specimen.specimen_class.is_solid_tissue() {
                    ui.label("Perfusion:");
                    let mut perf = ctx.specimen.perfusion.unwrap_or(PerfusionState::PbsPerfused);
                    egui::ComboBox::from_id_salt("ctx_v2_perfusion")
                        .selected_text(format!("{perf:?}"))
                        .show_ui(ui, |ui| {
                            for p in [
                                PerfusionState::PbsPerfused,
                                PerfusionState::HeparinPerfused,
                                PerfusionState::Unperfused,
                                PerfusionState::NotApplicable,
                            ] {
                                if ui.selectable_value(&mut perf, p, format!("{p:?}")).changed() {
                                    ctx.specimen.perfusion = Some(perf);
                                    changed = true;
                                }
                            }
                        });
                    ui.end_row();
                }

                ui.label("Preservation:");
                egui::ComboBox::from_id_salt("ctx_v2_preservation")
                    .selected_text(format!("{:?}", ctx.prep.preservation))
                    .show_ui(ui, |ui| {
                        for p in [
                            PreservationKind::SnapFrozenLn2,
                            PreservationKind::Fresh,
                            PreservationKind::RnaLater,
                            PreservationKind::OctEmbedded,
                            PreservationKind::Ffpe,
                            PreservationKind::PfaFixed,
                            PreservationKind::MethanolQuenched,
                        ] {
                            if ui
                                .selectable_value(&mut ctx.prep.preservation, p, format!("{p:?}"))
                                .changed()
                            {
                                changed = true;
                            }
                        }
                    });
                ui.end_row();

                ui.label("Platform:");
                egui::ComboBox::from_id_salt("ctx_v2_platform")
                    .selected_text(ctx.technique.platform.english_label())
                    .show_ui(ui, |ui| {
                        for pl in [
                            AnalyticalPlatform::LcMsProteomicsDia,
                            AnalyticalPlatform::LcMsProteomicsLfq,
                            AnalyticalPlatform::LcMsProteomicsTmt,
                            AnalyticalPlatform::BulkRnaSeq,
                            AnalyticalPlatform::ScRnaSeq,
                            AnalyticalPlatform::SpatialTranscriptomics,
                            AnalyticalPlatform::OlinkPea,
                            AnalyticalPlatform::SomaScan,
                            AnalyticalPlatform::LcMsMetabolomics,
                            AnalyticalPlatform::LcMsLipidomics,
                            AnalyticalPlatform::Nmr1H,
                            AnalyticalPlatform::ElisaLuminex,
                        ] {
                            if ui
                                .selectable_value(
                                    &mut ctx.technique.platform,
                                    pl,
                                    pl.english_label(),
                                )
                                .changed()
                            {
                                changed = true;
                            }
                        }
                    });
                ui.end_row();

                ui.label("Measured universe:");
                egui::ComboBox::from_id_salt("ctx_v2_universe")
                    .selected_text(format!("{:?}", ctx.technique.measured_universe_scope))
                    .show_ui(ui, |ui| {
                        for u in [
                            UniverseScope::GenomeWide,
                            UniverseScope::ProteomeWideUnbiased,
                            UniverseScope::TargetedPanelBiased,
                            UniverseScope::LipidClassRestricted,
                            UniverseScope::PolarMetabolomeRestricted,
                            UniverseScope::SolubleSecretomeOnly,
                            UniverseScope::CustomMeasuredList,
                        ] {
                            if ui
                                .selectable_value(
                                    &mut ctx.technique.measured_universe_scope,
                                    u,
                                    format!("{u:?}"),
                                )
                                .changed()
                            {
                                changed = true;
                            }
                        }
                    });
                ui.end_row();
            });

        // 3. Live Rules Engine preview
        let policy = evaluate_context_rules(ctx);
        ui.separator();
        ui.horizontal_wrapped(|ui| {
            ui.strong("Active Policy:");
            badge(
                ui,
                &format!("Canvas: {:?}", policy.canvas_template),
                colors.info,
            );
            badge(
                ui,
                &format!("Bg: {:?}", policy.background_policy),
                accent,
            );
            if policy.disable_intracellular_tf_regulons {
                badge(ui, "TF regulons LOCKED", colors.warn);
            }
            if policy.separate_circulating_biomarker_from_tissue_target {
                badge(ui, "Biofluid != Tissue target", colors.warn);
            }
        });
        for alert in &policy.preanalytical_guardrails {
            let col = match alert.severity {
                GuardrailSeverity::Blocking => colors.danger,
                GuardrailSeverity::Warning => colors.warn,
                GuardrailSeverity::Info => colors.info,
            };
            ui.label(
                RichText::new(format!("• [{}] {}: {}", alert.code, alert.title, alert.detail))
                    .small()
                    .color(col),
            );
        }
    });

    changed
}

/// Interactive **Animal <-> Human Translational Concordance** viewer over mounted KB overlays.
pub fn render_translational_concordance_panel(
    ui: &mut Ui,
    kb: &LayeredKb,
    selected_animal_id: &mut String,
    selected_human_id: &mut String,
    accent: Color32,
) {
    let colors = sem(ui);
    let mut animal_studies: Vec<(String, String)> = Vec::new();
    let mut human_studies: Vec<(String, String)> = Vec::new();
    for st in kb.studies() {
        let label = format!("{} — {} ({})", st.study_id, st.title, st.context.specimen.organ_name);
        match &st.context.subject {
            SubjectProfile::Human(_) => human_studies.push((st.study_id.clone(), label)),
            SubjectProfile::Mouse(_) | SubjectProfile::PreclinicalAnimal(_) => {
                animal_studies.push((st.study_id.clone(), label));
            }
            SubjectProfile::InVitro(_) => {}
        }
    }
    animal_studies.sort_by(|a, b| a.0.cmp(&b.0));
    human_studies.sort_by(|a, b| a.0.cmp(&b.0));

    if selected_animal_id.is_empty()
        && let Some((id, _)) = animal_studies.first()
    {
        *selected_animal_id = id.clone();
    }
    if selected_human_id.is_empty()
        && let Some((id, _)) = human_studies.first()
    {
        *selected_human_id = id.clone();
    }

    section_card(ui, Some(accent), |ui| {
        ui.strong("Animal ↔ Human Translational Concordance (Mounted KB Overlays)");
        if animal_studies.is_empty() || human_studies.is_empty() {
            ui.label(
                RichText::new(
                    "Mount at least one preclinical animal study and one human clinical study in $CRAFT_DATA_DIR/knowledge/overlays/ to evaluate translational concordance.",
                )
                .small()
                .weak(),
            );
            return;
        }

        ui.horizontal_wrapped(|ui| {
            ui.label("Preclinical:");
            egui::ComboBox::from_id_salt("kb_trans_animal")
                .selected_text(selected_animal_id.as_str())
                .show_ui(ui, |ui| {
                    for (id, lbl) in &animal_studies {
                        ui.selectable_value(selected_animal_id, id.clone(), lbl);
                    }
                });
            ui.label("Human:");
            egui::ComboBox::from_id_salt("kb_trans_human")
                .selected_text(selected_human_id.as_str())
                .show_ui(ui, |ui| {
                    for (id, lbl) in &human_studies {
                        ui.selectable_value(selected_human_id, id.clone(), lbl);
                    }
                });
        });

        match kb.compute_translational_concordance(selected_animal_id, selected_human_id) {
            Ok(rep) => {
                ui.add_space(6.0);
                ui.horizontal_wrapped(|ui| {
                    let ratio_col = if rep.concordance_ratio >= 0.7 {
                        colors.ok
                    } else if rep.concordance_ratio >= 0.4 {
                        colors.warn
                    } else {
                        colors.danger
                    };
                    badge(
                        ui,
                        &format!("Concordance: {:.0}%", rep.concordance_ratio * 100.0),
                        ratio_col,
                    );
                    badge(ui, &format!("↑↑ {}", rep.concordant_up), colors.ok);
                    badge(ui, &format!("↓↓ {}", rep.concordant_down), colors.info);
                    badge(
                        ui,
                        &format!("⇄ Discordant {}", rep.species_discordant),
                        colors.danger,
                    );
                });
                kv_grid(
                    ui,
                    "kb_trans_meta_grid",
                    &[
                        ("Animal context", rep.animal_banner.clone()),
                        ("Human context", rep.human_banner.clone()),
                        (
                            "Matrix / Organ match",
                            format!(
                                "matrix={} · organ={}",
                                rep.matrix_class_match, rep.organ_match
                            ),
                        ),
                    ],
                );
                for cav in &rep.model_caveats {
                    ui.label(RichText::new(format!("⚠ {cav}")).small().color(colors.warn));
                }
                ui.add_space(4.0);
                egui::Grid::new("kb_trans_rows_grid")
                    .striped(true)
                    .spacing([12.0, 4.0])
                    .show(ui, |ui| {
                        ui.strong("Entity");
                        ui.strong("Class");
                        ui.strong("Animal");
                        ui.strong("Human");
                        ui.end_row();
                        for row in rep.rows.iter().take(24) {
                            ui.strong(&row.entity_symbol);
                            let (lbl, col) = match row.concordance {
                                ConcordanceKind::ConcordantUp => ("Concordant Up", colors.ok),
                                ConcordanceKind::ConcordantDown => ("Concordant Down", colors.info),
                                ConcordanceKind::SpeciesDiscordant => {
                                    ("Species Discordant", colors.danger)
                                }
                                ConcordanceKind::AnimalOnly => ("Animal Only", colors.muted),
                                ConcordanceKind::HumanOnly => ("Human Only", colors.muted),
                            };
                            badge(ui, lbl, col);
                            ui.label(
                                row.animal_effect
                                    .map_or_else(|| "—".into(), |v| format!("{v:+.2}")),
                            );
                            ui.label(
                                row.human_effect
                                    .map_or_else(|| "—".into(), |v| format!("{v:+.2}")),
                            );
                            ui.end_row();
                        }
                    });
            }
            Err(err) => {
                ui.label(RichText::new(format!("Concordance unavailable: {err}")).small().weak());
            }
        }
    });
}
