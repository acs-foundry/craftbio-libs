#![forbid(unsafe_code)]

//! `craftbio-kb` — Pure-Rust, Offline-First, Layered Phenotype-Anchored Knowledge Base Contract
//! for the **CraftBio Suite** (`PathCraft`, `BiomolCraft`, `ChemCraft`, `DockCraft`, `AdmetCraft`,
//! `SeqCraft`, `GeneCraft`, and private `craftbio-daemon` / `craftbio-curator`).
//!
//! Provides:
//! - **`BiologicalContext v2` (`context`):** Species-discriminated deep phenotyping for Humans
//!   (primary disease + structured comorbidities + sample/organ + prep + analytical technique),
//!   Mice (exact strain/substrain + genotype + diet/induction + sample/organ + prep + technique),
//!   and Large Animals (e.g. Porcine heart subregions).
//! - **Context-Dependent Rules Engine (`rules`):** Drives `PathCraft v2` statistical background
//!   locks, pre-analytical guardrails (serum platelets, unperfused mouse tissue, C57BL/6J *Nnt*,
//!   FFPE, enzymatic deconjugation scale hazards), and adaptive SVG anatomical canvases.
//! - **Layered `.kbpack.zip` Overlay Store (`schema`, `pack`, `overlay`):** Mounts Layer 0
//!   (public atlas) + Layer 1 (curated phenotyped literature) + Layer 2 (private local data)
//!   with CRC-32 integrity, conflict surfacing, comorbidity specificity, translational concordance,
//!   and strict `DataTier` / `IpTier` network-leakage prevention.

pub mod campaign;
pub mod context;
pub mod overlay;
pub mod pack;
pub mod pnt;
pub mod rules;
pub mod schema;
pub mod store;
pub mod suite;

pub use campaign::{
    CAMPAIGN_SCHEMA_VERSION, CampaignExecutionReport, CampaignModality, CampaignStepOutcome,
    CampaignStepSpec, CraftCampaignSpec, advance_provenance_chain, initial_provenance_chain,
    render_translational_dossier_html, render_translational_dossier_markdown,
};
pub use context::{
    AnalyticalPlatform, AnalyticalTechniqueProfile, AnimalControlArm, AnimalSex, Anticoagulant,
    BIOLOGICAL_CONTEXT_VERSION, BiologicalContext, CohortDemographics, ComorbidityRecord,
    ComorbidityRole, ContextValidationIssue, CoverageScope, DietProtocol, DiseaseCourse,
    DiseaseSpec, EuthanasiaKind, HumanClinicalProfile, HumanControlKind, InVitroProfile,
    InductionKind, InductionProtocol, MouseModelProfile, PerfusionState, PreclinicalAnimalProfile,
    PreservationKind, SamplePrepProfile, SpecimenClass, SpecimenProfile, SubjectProfile,
    UniverseScope, ValidationSeverity,
};
pub use craftbio_compute::{DataTier, IpTier};
pub use overlay::{
    ComorbiditySpecificity, ComorbiditySpecificityEntry, ConcordanceKind, EntityEvidenceHit,
    EntityEvidenceStack, EvidenceConflictAlert, LayeredKb, TranslationalConcordanceReport,
    TranslationalEntityRow,
};
pub use pack::{
    KbError, MAX_KBPACK_UNCOMPRESSED_BYTES, ReanalysisBundleVerification,
    assert_pack_allowed_for_network, build_reanalysis_provenance, compute_reanalysis_bundle_chain,
    default_kb_experiments_dir, default_kb_overlays_dir, enforce_retention_privacy_invariant,
    read_kbpack_bytes, read_kbpack_sandboxed, upsert_study_into_kbpack, validate_pack_id,
    verify_reanalysis_bundle_on_disk, write_kbpack_bytes,
};
pub use pnt::{
    ALLOWED_GATES, ALLOWED_INDICATIONS, AssayResult, CampaignRecord, EvidenceItem,
    EvidenceLedgerEntry, GateDecision, HumanTargetAllowlist, HumanTargetAllowlistEntry,
    LEDGER_GENESIS_SHA256, LEDGER_SCHEMA_VERSION, LedgerAppendRequest, LedgerProvenance,
    LedgerVerifyReport, MAX_PNT_FILE_BYTES, ModelCard, PNT_SCHEMA_SEMVER, PNT_SCHEMA_VERSION,
    PntEntityKind, PntValidationReport, ProtocolPnt, TherapeuticCandidate, append_ledger_entry,
    canonical_json_bytes, canonical_sha256_hex, compute_ledger_chain_sha256,
    compute_ledger_entry_sha256, validate_entity_file, validate_entity_value, verify_ledger_file,
};
pub use rules::{
    AnatomyCanvasTemplate, BackgroundPolicy, ContextAnalysisPolicy, GuardrailSeverity,
    PreanalyticalAlert, evaluate_context_rules,
};
pub use schema::{
    AssayMeasurement, CensoredOp, EffectDirection, EvidenceGrade, EvidenceRecord,
    KB_SCHEMA_VERSION, KbLayer, KbPack, KbPackManifest, PathwayInterpretationSummary,
    PkClinicalBenchmark, ReanalysisProvenance, ReanalysisStepArtifact, RiskOfBias, SignatureEntry,
    StudyRecord, StudyRetentionPolicy,
};
pub use store::{
    BackfillManifestResult, OVERLAY_STORE_SCHEMA_VERSION, OverlayHistoryEntry,
    OverlayStoreListReport, OverlayStoreManifest, OverlayStoreVerifyReport, PromoteOverlayResult,
    PromotionProvenance, PublicationStatus, StoreFileEntry, StoreSlotVerification,
    backfill_overlay_manifest, compute_overlay_bundle_hash, default_kb_overlay_store_dir,
    list_overlay_store, promote_staged_overlay_to_store, provenance_from_staged_manifest,
    read_overlay_history, utc_now_iso8601, validate_store_selector, verify_overlay_store,
};
pub use suite::{
    AntiTargetRecommendation, ComorbidityPkAlert, KbAdmetCalibrationReport, KbAnalogMatch,
    KbAnalogRadarReport, KbConstructPrecedentBrief, KbDockingBrief, KbSequenceTargetBrief,
    KbStructureDossier, SharedSuiteContext, default_suite_registry_dir, default_suite_session_path,
    kb_admet_pk_calibration, kb_analog_cliff_radar, kb_construct_precedent_brief,
    kb_docking_selectivity_brief, kb_sequence_target_brief, kb_structure_target_dossier,
    load_active_suite_context, load_context_or_session, mount_default_kb_overlays,
    mount_kb_overlays_or_default, mount_store_overlays,
};

#[cfg(test)]
mod tests {
    use craftbio_compute::{DataTier, IpTier};

    use super::*;

    fn sample_mouse_btbr_liver_context() -> BiologicalContext {
        BiologicalContext {
            schema_version: BIOLOGICAL_CONTEXT_VERSION.to_string(),
            subject: SubjectProfile::Mouse(MouseModelProfile {
                strain: "BTBR ob/ob".to_string(),
                genotype: "Lep^ob/Lep^ob vs WT".to_string(),
                mgi_or_jax_id: Some("JAX:004824".to_string()),
                sex: AnimalSex::Male,
                age_weeks_start: Some(6.0),
                age_weeks_endpoint: Some(22.0),
                microbiome_status: Some("SPF".to_string()),
                diet: Some(DietProtocol {
                    diet_kind: "standard_chow".to_string(),
                    kcal_fat_pct: None,
                    protein_pct: None,
                    adenine_pct: None,
                    cholesterol_pct: None,
                    sugar_water: None,
                    duration_weeks: Some(16.0),
                    fasting_hours: Some(6.0),
                    supplier_code: None,
                }),
                induction: None,
                treatment_arm: Some("MiS1 vs baricitinib vs vehicle".to_string()),
                n_cases: Some(4),
                n_controls: Some(4),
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
                euthanasia_anesthesia: Some(EuthanasiaKind::Isoflurane),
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
                quantification_pipeline: Some("ProteomeDiscoverer_LFQ + limma_DEqMS".to_string()),
                normalization: Some("total_peptide_log2".to_string()),
            },
        }
    }

    fn sample_human_viva_plasma_context() -> BiologicalContext {
        BiologicalContext {
            schema_version: BIOLOGICAL_CONTEXT_VERSION.to_string(),
            subject: SubjectProfile::Human(HumanClinicalProfile {
                primary_disease: DiseaseSpec {
                    mondo_id: Some("MONDO:0005148".to_string()),
                    icd11_code: Some("5A11".to_string()),
                    name: "Type 2 diabetes mellitus".to_string(),
                    stage_or_severity: Some("Incident T2DM".to_string()),
                    endotype: Some("High-BCAA metabolic risk".to_string()),
                    course: DiseaseCourse::Chronic,
                    hpo_terms: vec!["HP:0005978".to_string()],
                },
                comorbidities: vec![
                    ComorbidityRecord {
                        mondo_id: Some("MONDO:0005044".to_string()),
                        icd11_code: None,
                        name: "Hypertension".to_string(),
                        prevalence_pct: Some(48.0),
                        severity: None,
                        adjusted_in_model: true,
                        role: ComorbidityRole::AdjustedConfounder,
                    },
                    ComorbidityRecord {
                        mondo_id: Some("MONDO:0005300".to_string()),
                        icd11_code: None,
                        name: "Chronic kidney disease".to_string(),
                        prevalence_pct: Some(18.0),
                        severity: Some("G2-G3a".to_string()),
                        adjusted_in_model: false,
                        role: ComorbidityRole::PresentUnadjusted,
                    },
                ],
                concomitant_therapies: vec!["statins".to_string()],
                control_definition: HumanControlKind::NestedCaseControlMatched,
                demographics: CohortDemographics {
                    n_cases: Some(130),
                    n_controls: Some(260),
                    female_pct: Some(49.5),
                    age_mean_years: Some(58.2),
                    bmi_mean: Some(29.1),
                    ancestry: Some("European".to_string()),
                    fasting_hours: Some(8.0),
                },
                study_design: Some("Nested case-control (130 trios)".to_string()),
            }),
            specimen: SpecimenProfile {
                specimen_class: SpecimenClass::Plasma,
                organ_uberon_id: Some("UBERON:0001969".to_string()),
                organ_name: "blood plasma".to_string(),
                subregion: None,
                cell_type_cl_id: None,
                cell_type_name: None,
                anticoagulant: Some(Anticoagulant::Edta),
                bleed_route: Some("venipuncture".to_string()),
                perfusion: Some(PerfusionState::NotApplicable),
            },
            prep: SamplePrepProfile {
                preservation: PreservationKind::SnapFrozenLn2,
                euthanasia_anesthesia: None,
                extraction_method: "protein_precipitation_hilic_c8".to_string(),
                deconjugation_protocol: None,
                depletion_or_enrichment: None,
                cold_ischemia_min: None,
                freeze_thaw_cycles: Some(1),
                qc_notes: None,
            },
            technique: AnalyticalTechniqueProfile {
                platform: AnalyticalPlatform::LcMsMetabolomics,
                chromatography: Some("HILIC+C8".to_string()),
                ionization: Some("ESI_pos_neg".to_string()),
                coverage: CoverageScope::Untargeted,
                measured_universe_scope: UniverseScope::PolarMetabolomeRestricted,
                quantification_pipeline: Some("MetaboAnalystR + conditional_logit".to_string()),
                normalization: Some("PQN_log2".to_string()),
            },
        }
    }

    #[test]
    fn context_rules_adapt_to_human_plasma_vs_mouse_liver_and_guard_deconjugation() {
        let mouse_ctx = sample_mouse_btbr_liver_context();
        assert!(mouse_ctx.validate().is_empty());
        let mouse_policy = evaluate_context_rules(&mouse_ctx);
        assert!(!mouse_policy.disable_intracellular_tf_regulons);
        assert!(matches!(
            mouse_policy.canvas_template,
            AnatomyCanvasTemplate::OrganTissueCell {
                include_nuclear_tf_band: true,
                ..
            }
        ));
        assert!(mouse_policy.figure_metadata_banner.contains("BTBR ob/ob"));

        let human_ctx = sample_human_viva_plasma_context();
        assert!(human_ctx.validate().is_empty());
        let human_policy = evaluate_context_rules(&human_ctx);
        assert!(human_policy.disable_intracellular_tf_regulons);
        assert!(human_policy.separate_circulating_biomarker_from_tissue_target);
        assert!(matches!(
            human_policy.canvas_template,
            AnatomyCanvasTemplate::MetabolicFluxPlatform { .. }
        ));
        assert_eq!(
            human_policy.unadjusted_comorbidities,
            vec!["Chronic kidney disease".to_string()]
        );
        assert!(
            human_policy
                .preanalytical_guardrails
                .iter()
                .any(|a| a.code == "HUMAN_UNADJUSTED_COMORBIDITIES")
        );

        // Missing enzymatic deconjugation protocol on uremic toxins triggers a Blocking alert
        let mut utox_ctx = human_ctx;
        utox_ctx.prep.extraction_method = "uremic_toxin_sulfate_lcms".to_string();
        let utox_policy = evaluate_context_rules(&utox_ctx);
        assert!(utox_policy.preanalytical_guardrails.iter().any(|a| {
            a.code == "DECONJUGATION_SCALE_HAZARD" && a.severity == GuardrailSeverity::Blocking
        }));

        // C57BL/6J unperfused mouse tissue flags both Nnt and blood contamination
        let mut b6j_ctx = mouse_ctx;
        if let SubjectProfile::Mouse(ref mut m) = b6j_ctx.subject {
            m.strain = "C57BL/6J".to_string();
        }
        b6j_ctx.specimen.perfusion = Some(PerfusionState::Unperfused);
        let b6j_policy = evaluate_context_rules(&b6j_ctx);
        assert!(
            b6j_policy
                .preanalytical_guardrails
                .iter()
                .any(|a| a.code == "MOUSE_C57BL6J_NNT_DEFICIENCY")
        );
        assert!(
            b6j_policy
                .preanalytical_guardrails
                .iter()
                .any(|a| a.code == "MOUSE_UNPERFUSED_BLOOD_CONTAM")
        );
    }

    #[test]
    fn kbpack_roundtrip_layered_overlay_privacy_and_translational_concordance()
    -> Result<(), Box<dyn std::error::Error>> {
        let l1_human_ckd = KbPack {
            manifest: KbPackManifest {
                schema_version: KB_SCHEMA_VERSION.to_string(),
                pack_id: "lit_renal_v1".to_string(),
                pack_name: "Curated Renal & Metabolic Literature Pack".to_string(),
                layer: KbLayer::Layer1LiteraturePhenotyped,
                built_utc: "2026-12-01T10:00:00Z".to_string(),
                data_tier: DataTier::PublicOnly,
                ip_tier: IpTier::Public,
                license: "CC-BY-4.0".to_string(),
                study_count: 1,
                signature_count: 2,
                measurement_count: 0,
                pk_benchmark_count: 0,
                source_sha256: String::new(),
            },
            studies: vec![StudyRecord {
                study_id: "LIT-CKD-HUMAN-01".to_string(),
                title: "Human CKD Liver/Plasma Reference Signature".to_string(),
                contrast_name: "CKD_vs_Control".to_string(),
                layer: KbLayer::Layer1LiteraturePhenotyped,
                context: BiologicalContext {
                    schema_version: BIOLOGICAL_CONTEXT_VERSION.to_string(),
                    subject: SubjectProfile::Human(HumanClinicalProfile {
                        primary_disease: DiseaseSpec {
                            mondo_id: Some("MONDO:0005300".to_string()),
                            icd11_code: None,
                            name: "Chronic kidney disease".to_string(),
                            stage_or_severity: Some("G3-G4".to_string()),
                            endotype: None,
                            course: DiseaseCourse::Chronic,
                            hpo_terms: Vec::new(),
                        },
                        comorbidities: Vec::new(),
                        concomitant_therapies: Vec::new(),
                        control_definition: HumanControlKind::HealthyVolunteer,
                        demographics: CohortDemographics::default(),
                        study_design: None,
                    }),
                    specimen: SpecimenProfile {
                        specimen_class: SpecimenClass::SolidTissueBiopsy,
                        organ_uberon_id: Some("UBERON:0002107".to_string()),
                        organ_name: "liver".to_string(),
                        subregion: None,
                        cell_type_cl_id: None,
                        cell_type_name: None,
                        anticoagulant: None,
                        bleed_route: None,
                        perfusion: None,
                    },
                    prep: SamplePrepProfile {
                        preservation: PreservationKind::SnapFrozenLn2,
                        euthanasia_anesthesia: None,
                        extraction_method: "sp3_trypsin".to_string(),
                        deconjugation_protocol: None,
                        depletion_or_enrichment: None,
                        cold_ischemia_min: None,
                        freeze_thaw_cycles: None,
                        qc_notes: None,
                    },
                    technique: AnalyticalTechniqueProfile {
                        platform: AnalyticalPlatform::LcMsProteomicsDia,
                        chromatography: Some("RP_C18".to_string()),
                        ionization: Some("ESI_pos".to_string()),
                        coverage: CoverageScope::Untargeted,
                        measured_universe_scope: UniverseScope::ProteomeWideUnbiased,
                        quantification_pipeline: Some("DIA_NN".to_string()),
                        normalization: Some("median".to_string()),
                    },
                },
                evidence: EvidenceRecord {
                    evidence_id: "EV-LIT-01".to_string(),
                    layer: KbLayer::Layer1LiteraturePhenotyped,
                    source_ref: "PMID:00000001".to_string(),
                    title: "Reference CKD Cohort".to_string(),
                    evidence_grade: EvidenceGrade::BHumanCohortReplicated,
                    risk_of_bias: RiskOfBias::Low,
                    replication_count: 2,
                    curated_by: "curator".to_string(),
                    curated_utc: "2026-12-01T10:00:00Z".to_string(),
                    data_tier: DataTier::PublicOnly,
                    ip_tier: IpTier::Public,
                    license: "CC-BY-4.0".to_string(),
                    provenance_sha256: String::new(),
                    verbatim_quote: None,
                },
                notes: String::new(),
                reanalysis: None,
            }],
            signatures: vec![
                SignatureEntry {
                    study_id: "LIT-CKD-HUMAN-01".to_string(),
                    entity_symbol: "STAT3".to_string(),
                    raw_id: None,
                    omic_layer: "protein".to_string(),
                    effect_size: 1.45,
                    effect_metric: "log2_fc".to_string(),
                    ci_low: None,
                    ci_high: None,
                    p_value: Some(1e-4),
                    fdr: Some(0.002),
                    vip: None,
                    direction: EffectDirection::Up,
                    in_background: true,
                },
                SignatureEntry {
                    study_id: "LIT-CKD-HUMAN-01".to_string(),
                    entity_symbol: "PPARA".to_string(),
                    raw_id: None,
                    omic_layer: "protein".to_string(),
                    effect_size: -1.10,
                    effect_metric: "log2_fc".to_string(),
                    ci_low: None,
                    ci_high: None,
                    p_value: Some(5e-4),
                    fdr: Some(0.01),
                    vip: None,
                    direction: EffectDirection::Down,
                    in_background: true,
                },
            ],
            measurements: Vec::new(),
            pk_benchmarks: Vec::new(),
        };

        let l2_mouse_priv = KbPack {
            manifest: KbPackManifest {
                schema_version: KB_SCHEMA_VERSION.to_string(),
                pack_id: "priv_mis1_btbr_v1".to_string(),
                pack_name: "Private MiS1 BTBR Liver Proteomics Overlay".to_string(),
                layer: KbLayer::Layer2PrivateOverlay,
                built_utc: "2026-12-01T10:05:00Z".to_string(),
                data_tier: DataTier::ClinicalAnon,
                ip_tier: IpTier::Confidential,
                license: "PROPRIETARY-LOCAL".to_string(),
                study_count: 1,
                signature_count: 2,
                measurement_count: 0,
                pk_benchmark_count: 0,
                source_sha256: String::new(),
            },
            studies: vec![StudyRecord {
                study_id: "PRIV-MIS1-BTBR-01".to_string(),
                title: "BTBR ob/ob Liver LFQ Proteomics".to_string(),
                contrast_name: "Ob_vs_WT".to_string(),
                layer: KbLayer::Layer2PrivateOverlay,
                context: sample_mouse_btbr_liver_context(),
                evidence: EvidenceRecord {
                    evidence_id: "EV-PRIV-01".to_string(),
                    layer: KbLayer::Layer2PrivateOverlay,
                    source_ref: "CAPSULE:research/mis1-btbr".to_string(),
                    title: "BTBR ob/ob internal proteomics".to_string(),
                    evidence_grade: EvidenceGrade::DAnimalModel,
                    risk_of_bias: RiskOfBias::Moderate,
                    replication_count: 1,
                    curated_by: "SM".to_string(),
                    curated_utc: "2026-12-01T10:05:00Z".to_string(),
                    data_tier: DataTier::ClinicalAnon,
                    ip_tier: IpTier::Confidential,
                    license: "PROPRIETARY-LOCAL".to_string(),
                    provenance_sha256: String::new(),
                    verbatim_quote: None,
                },
                notes: String::new(),
                reanalysis: None,
            }],
            signatures: vec![
                SignatureEntry {
                    study_id: "PRIV-MIS1-BTBR-01".to_string(),
                    entity_symbol: "STAT3".to_string(),
                    raw_id: None,
                    omic_layer: "protein".to_string(),
                    effect_size: 1.80,
                    effect_metric: "log2_fc".to_string(),
                    ci_low: None,
                    ci_high: None,
                    p_value: Some(1e-5),
                    fdr: Some(0.001),
                    vip: None,
                    direction: EffectDirection::Up,
                    in_background: true,
                },
                SignatureEntry {
                    study_id: "PRIV-MIS1-BTBR-01".to_string(),
                    entity_symbol: "PPARA".to_string(),
                    raw_id: None,
                    omic_layer: "protein".to_string(),
                    effect_size: 1.35,
                    effect_metric: "log2_fc".to_string(),
                    ci_low: None,
                    ci_high: None,
                    p_value: Some(2e-4),
                    fdr: Some(0.004),
                    vip: None,
                    direction: EffectDirection::Up,
                    in_background: true,
                },
            ],
            measurements: Vec::new(),
            pk_benchmarks: Vec::new(),
        };

        // Roundtrip through CRC-32 verified .kbpack.zip bytes
        let z1 = write_kbpack_bytes(&l1_human_ckd)?;
        let z2 = write_kbpack_bytes(&l2_mouse_priv)?;
        let p1 = read_kbpack_bytes(&z1)?;
        let p2 = read_kbpack_bytes(&z2)?;
        assert_eq!(p1.signatures.len(), 2);
        assert_eq!(p2.signatures.len(), 2);
        assert!(!p2.manifest.source_sha256.is_empty());

        // Privacy boundary: L1 public pack is network-safe; L2 private overlay is blocked
        assert!(assert_pack_allowed_for_network(&p1.manifest).is_ok());
        assert!(matches!(
            assert_pack_allowed_for_network(&p2.manifest),
            Err(KbError::PrivacyViolation(_))
        ));

        // Mount both layers -> L2 precedes L1, opposite PPARA direction surfaces conflict alert
        let mut kb = LayeredKb::new();
        kb.mount_pack(p1);
        kb.mount_pack(p2);
        assert!(kb.has_private_overlay());
        assert!(kb.assert_external_network_safe().is_err());

        let ppara_stack = kb.query_entity_evidence("PPARA");
        assert_eq!(ppara_stack.hits.len(), 2);
        assert_eq!(ppara_stack.hits[0].layer, KbLayer::Layer2PrivateOverlay);
        assert_eq!(ppara_stack.conflicts.len(), 1);

        // Human comorbidity specificity flags STAT3 as unadjusted CKD confounder in VIVA context
        let human_viva = sample_human_viva_plasma_context();
        let spec = kb.evaluate_comorbidity_specificity(&["STAT3", "GCK"], &human_viva);
        assert_eq!(
            spec[0].classification,
            ComorbiditySpecificity::PotentialUnadjustedConfounder
        );
        assert_eq!(
            spec[1].classification,
            ComorbiditySpecificity::SpecificToPrimaryDisease
        );

        // Translational concordance: STAT3 concordant up, PPARA species-discordant -> ratio 0.5
        let conc = kb.compute_translational_concordance("PRIV-MIS1-BTBR-01", "LIT-CKD-HUMAN-01")?;
        assert_eq!(conc.concordant_up, 1);
        assert_eq!(conc.species_discordant, 1);
        assert!((conc.concordance_ratio - 0.5).abs() < 1e-6);
        assert!(conc.organ_match);
        Ok(())
    }

    #[test]
    fn suite_helpers_serve_all_six_tools_with_activity_cliffs_pk_comorbidities_and_antitargets() {
        let mut kb = LayeredKb::new();
        let human_viva = sample_human_viva_plasma_context();
        let pack = KbPack {
            manifest: KbPackManifest {
                schema_version: KB_SCHEMA_VERSION.to_string(),
                pack_id: "suite_helper_pack".to_string(),
                pack_name: "Suite Helper Test Pack".to_string(),
                layer: KbLayer::Layer2PrivateOverlay,
                built_utc: "2026-12-01T00:00:00Z".to_string(),
                data_tier: DataTier::ClinicalAnon,
                ip_tier: IpTier::Confidential,
                license: "Proprietary-Local".to_string(),
                study_count: 1,
                signature_count: 1,
                measurement_count: 3,
                pk_benchmark_count: 1,
                source_sha256: "test".to_string(),
            },
            studies: vec![StudyRecord {
                study_id: "ST-SUITE-1".to_string(),
                title: "Human T2DM+CKD Plasma".to_string(),
                contrast_name: "T2DM_vs_Ctrl".to_string(),
                layer: KbLayer::Layer2PrivateOverlay,
                context: human_viva.clone(),
                evidence: EvidenceRecord {
                    evidence_id: "EV-S1".to_string(),
                    layer: KbLayer::Layer2PrivateOverlay,
                    source_ref: "CAPSULE:test".to_string(),
                    title: "Test".to_string(),
                    evidence_grade: EvidenceGrade::BHumanCohortReplicated,
                    risk_of_bias: RiskOfBias::Low,
                    replication_count: 1,
                    curated_by: "test".to_string(),
                    curated_utc: "2026-12-01T00:00:00Z".to_string(),
                    data_tier: DataTier::ClinicalAnon,
                    ip_tier: IpTier::Confidential,
                    license: "Proprietary-Local".to_string(),
                    provenance_sha256: "abc".to_string(),
                    verbatim_quote: None,
                },
                notes: String::new(),
                reanalysis: None,
            }],
            signatures: vec![SignatureEntry {
                study_id: "ST-SUITE-1".to_string(),
                entity_symbol: "JAK2".to_string(),
                raw_id: None,
                omic_layer: "protein".to_string(),
                effect_size: 1.8,
                effect_metric: "log2_fc".to_string(),
                ci_low: None,
                ci_high: None,
                p_value: Some(0.001),
                fdr: Some(0.01),
                vip: None,
                direction: EffectDirection::Up,
                in_background: true,
            }],
            measurements: vec![
                AssayMeasurement {
                    measurement_id: "M-ACT".to_string(),
                    study_id: "ST-SUITE-1".to_string(),
                    candidate_id: "CMP-A".to_string(),
                    smiles_or_sequence: Some(
                        "CCS(=O)(=O)N1CC(C1)(CC#N)N2C=C(C=N2)C3=C4C=CNC4=NC=N3".to_string(),
                    ),
                    target_symbol: Some("JAK2".to_string()),
                    assay_type: "IC50".to_string(),
                    raw_value: 5.0,
                    raw_unit: "nM".to_string(),
                    censored_op: CensoredOp::Exact,
                    p_activity: Some(8.3),
                    is_negative_result: false,
                    failure_mode: None,
                    notes: "Potent JAK2 lead".to_string(),
                },
                AssayMeasurement {
                    measurement_id: "M-CLIFF".to_string(),
                    study_id: "ST-SUITE-1".to_string(),
                    candidate_id: "CMP-B".to_string(),
                    smiles_or_sequence: Some(
                        "CCS(=O)(=O)N1CC(C1)(CC#N)N2C=C(C=N2)C3=C4C=CNC4=NC=C3".to_string(),
                    ),
                    target_symbol: Some("JAK2".to_string()),
                    assay_type: "IC50".to_string(),
                    raw_value: 10000.0,
                    raw_unit: "nM".to_string(),
                    censored_op: CensoredOp::GreaterThan,
                    p_activity: Some(5.0),
                    is_negative_result: true,
                    failure_mode: Some("hinge_hbond_loss_activity_cliff".to_string()),
                    notes: "Inactive analog".to_string(),
                },
                AssayMeasurement {
                    measurement_id: "M-PEP".to_string(),
                    study_id: "ST-SUITE-1".to_string(),
                    candidate_id: "MIS1-V2".to_string(),
                    smiles_or_sequence: Some("DTHFRTFRSHSDYRR".to_string()),
                    target_symbol: Some("JAK2".to_string()),
                    assay_type: "ecoli_expression_yield".to_string(),
                    raw_value: 0.2,
                    raw_unit: "mg/L".to_string(),
                    censored_op: CensoredOp::Exact,
                    p_activity: None,
                    is_negative_result: true,
                    failure_mode: Some("inclusion_body_aggregation".to_string()),
                    notes: "Low soluble expression".to_string(),
                },
            ],
            pk_benchmarks: vec![PkClinicalBenchmark {
                drug_name: "Baricitinib".to_string(),
                chembl_id: Some("CHEMBL2105759".to_string()),
                target_symbol: Some("JAK2".to_string()),
                indication_mondo: Some("MONDO:0005148".to_string()),
                cl_ml_min_kg: Some(2.4),
                vss_l_kg: Some(1.1),
                fu_plasma: Some(0.50),
                bioavailability_pct: Some(80.0),
                half_life_h: Some(12.5),
                cmax_u_nm: Some(75.0),
                herg_margin: Some(100.0),
                evidence_id: "EV-S1".to_string(),
            }],
        };
        kb.mount_pack(pack);

        // 1. ChemCraft radar detects both analogs, negative result, failure mode & activity cliff
        let radar = kb_analog_cliff_radar(
            &kb,
            "CCS(=O)(=O)N1CC(C1)(CC#N)N2C=C(C=N2)C3=C4C=CNC4=NC=N3",
            Some("JAK2"),
        );
        assert!(radar.matched_analogs.len() >= 2);
        assert!(radar.negative_result_count >= 1);
        assert!(!radar.activity_cliff_alerts.is_empty());
        assert_eq!(radar.pk_benchmarks.len(), 1);

        // 2. AdmetCraft calibration flags CKD OAT1/3 + Cardiovascular hERG 50x tightening + T2DM
        let admet = kb_admet_pk_calibration(&kb, None, Some("JAK2"), Some(&human_viva));
        assert!((admet.recommended_herg_margin_x - 50.0).abs() < 1e-6);
        assert!(
            admet
                .comorbidity_pk_alerts
                .iter()
                .any(|a| a.code == "PK_RENAL_IMPAIRMENT_OAT")
        );
        assert_eq!(admet.pk_anchors.len(), 1);

        // 3. DockCraft selectivity brief surfaces active/negative benchmarks & renal OAT1/3 anti-targets
        let dock = kb_docking_selectivity_brief(&kb, "JAK2", Some(&human_viva));
        assert_eq!(dock.active_benchmarks.len(), 1);
        assert_eq!(dock.negative_decoy_records.len(), 2);
        assert!(
            dock.organ_anti_targets
                .iter()
                .any(|a| a.symbol == "SLC22A6")
        );

        // 4. SeqCraft target brief emits human + biofluid notes
        let seq = kb_sequence_target_brief(&kb, "JAK2", Some(&human_viva));
        assert!(seq.cross_species_ortholog_notes.len() >= 2);

        // 5. BiomolCraft structure dossier flags developability alerts & biofluid-only caveat
        let bio = kb_structure_target_dossier(&kb, "JAK2", Some(&human_viva));
        assert!(!bio.developability_alerts.is_empty());
        assert!(!bio.tissue_target_caveats.is_empty());

        // 6. GeneCraft construct brief finds MIS1-V2 inclusion-body failure mode
        let gene = kb_construct_precedent_brief(&kb, "MIS1", Some(&human_viva));
        assert_eq!(gene.expression_and_assay_records.len(), 1);
        assert!(!gene.prior_failure_modes.is_empty());
    }

    #[test]
    fn campaign_dag_validates_cycles_chains_sha256_and_renders_auditable_dossier()
    -> Result<(), Box<dyn std::error::Error>> {
        let human_viva = sample_human_viva_plasma_context();
        let mut spec = CraftCampaignSpec::build_default_multimodal(
            "CAMP-JAK2-VIVA-01",
            "JAK2 <script>Multi-Modal</script> Evaluation",
            "JAK2",
            Some("CCS(=O)(=O)N1CC(C1)(CC#N)N2C=C(C=N2)C3=C4C=CNC4=NC=N3".to_string()),
            Some("MIS1".to_string()),
            human_viva.clone(),
        );
        let order = spec.topological_order()?;
        assert_eq!(order.len(), spec.steps.len());

        // Cycle detection rejects circular DAG
        spec.steps[0]
            .depends_on
            .push("admet_pk_calibration".to_string());
        assert!(spec.topological_order().is_err());
        spec.steps[0].depends_on.clear();

        let spec_sha = spec.spec_sha256()?;
        let init = initial_provenance_chain(&spec_sha, &[]);
        let out_sha = craftbio_compute::sha256::sha256_hex(b"{\"ok\":true}");
        let chain1 = advance_provenance_chain(&init, &spec.steps[0].step_id, &out_sha);
        let report = CampaignExecutionReport {
            schema_version: CAMPAIGN_SCHEMA_VERSION.to_string(),
            campaign_id: spec.campaign_id.clone(),
            title: spec.title.clone(),
            executed_utc: "2026-12-01T12:00:00Z".to_string(),
            target_symbol: spec.target_symbol.clone(),
            lead_smiles: spec.lead_smiles.clone(),
            tpp_notes: spec.tpp_notes.clone(),
            context_banner: human_viva.figure_metadata_banner(),
            context_policy: evaluate_context_rules(&human_viva),
            mounted_packs: Vec::new(),
            has_private_overlay: true,
            external_network_allowed: false,
            spec_sha256: spec_sha,
            final_chain_sha256: chain1.clone(),
            entity_evidence: LayeredKb::new().query_entity_evidence("JAK2"),
            steps: vec![CampaignStepOutcome {
                step_id: spec.steps[0].step_id.clone(),
                capability_id: spec.steps[0].capability_id.clone(),
                modality: spec.steps[0].modality,
                description: spec.steps[0].description.clone(),
                status: "ok".to_string(),
                exit_code: Some(0),
                output_sha256: out_sha,
                chain_sha256: chain1,
                summary_json: serde_json::json!({"ok": true}),
                error_message: None,
            }],
        };
        assert!(report.verify_provenance_chain());
        let md = render_translational_dossier_markdown(&report);
        let html = render_translational_dossier_html(&report);
        assert!(md.contains("CAMP-JAK2-VIVA-01"));
        assert!(html.contains("SHA-256 Chain VERIFIED"));
        assert!(!html.contains("<script>Multi-Modal</script>"));
        assert!(html.contains("&lt;script&gt;Multi-Modal&lt;/script&gt;"));
        Ok(())
    }

    #[test]
    fn dual_retention_policy_enforces_privacy_and_verifies_full_bundle_chain()
    -> Result<(), Box<dyn std::error::Error>> {
        let tmp_root =
            std::env::temp_dir().join(format!("craftbio_kb_retention_test_{}", std::process::id()));
        let bundle_rel = "OWN-MIS1-REANALYSIS";
        let bundle_dir = tmp_root.join(bundle_rel);
        std::fs::create_dir_all(&bundle_dir)?;
        let step1_bytes = br#"{"input":"btbr_liver_lfq","features":420}"#;
        let step2_bytes = br#"{"pathways":[{"id":"R-HSA-1280215","score":2.4}]}"#;
        std::fs::write(bundle_dir.join("01_input_snapshot.json"), step1_bytes)?;
        std::fs::write(bundle_dir.join("02_stats_full.json"), step2_bytes)?;

        let steps = vec![
            ReanalysisStepArtifact {
                step_index: 1,
                step_name: "input_snapshot".to_string(),
                relative_path: "01_input_snapshot.json".to_string(),
                sha256: craftbio_compute::sha256::sha256_hex(step1_bytes),
                bytes: step1_bytes.len() as u64,
            },
            ReanalysisStepArtifact {
                step_index: 2,
                step_name: "stats_full".to_string(),
                relative_path: "02_stats_full.json".to_string(),
                sha256: craftbio_compute::sha256::sha256_hex(step2_bytes),
                bytes: step2_bytes.len() as u64,
            },
        ];

        // 1. Repository mode (Layer 1, interpretation-only): succeeds and strips raw bundle fields.
        let repo_study = StudyRecord {
            study_id: "REPO-GSE142025-DKD".to_string(),
            title: "GSE142025 Human DKD Reanalysis".to_string(),
            contrast_name: "Advanced_DKD_vs_Ctrl".to_string(),
            layer: KbLayer::Layer1LiteraturePhenotyped,
            context: sample_human_viva_plasma_context(),
            evidence: EvidenceRecord {
                evidence_id: "EV-REPO-GSE142025".to_string(),
                layer: KbLayer::Layer1LiteraturePhenotyped,
                source_ref: "GEO:GSE142025".to_string(),
                title: "GSE142025".to_string(),
                evidence_grade: EvidenceGrade::BHumanCohortReplicated,
                risk_of_bias: RiskOfBias::Low,
                replication_count: 1,
                curated_by: "PathCraft".to_string(),
                curated_utc: "2026-12-01T13:00:00Z".to_string(),
                data_tier: DataTier::PublicOnly,
                ip_tier: IpTier::Public,
                license: "CC-BY-4.0".to_string(),
                provenance_sha256: String::new(),
                verbatim_quote: None,
            },
            notes: "Interpretation only".to_string(),
            reanalysis: Some(build_reanalysis_provenance(
                StudyRetentionPolicy::BiologicalInterpretationOnly,
                Some("GSE142025".to_string()),
                "PathCraft".to_string(),
                "1.3.0".to_string(),
                "2026-12-01T13:00:00Z".to_string(),
                Some("in_sha".to_string()),
                "params_sha".to_string(),
                vec!["tf_regulons".to_string()],
                vec!["BIOFLUID_INTRACELLULAR_GUARD".to_string()],
                vec![PathwayInterpretationSummary {
                    pathway_id: "R-HSA-1280215".to_string(),
                    pathway_name: "Cytokine Signaling".to_string(),
                    source: "Reactome".to_string(),
                    direction: "activated".to_string(),
                    score: 2.1,
                    fdr: 0.002,
                    leading_genes: vec!["STAT3".to_string(), "CCL2".to_string()],
                }],
                Some("should_be_dropped".to_string()),
                steps.clone(),
            )),
        };
        assert!(enforce_retention_privacy_invariant(&repo_study).is_ok());
        let repo_re = repo_study.reanalysis.as_ref().ok_or("missing reanalysis")?;
        assert!(repo_re.artifact_bundle_relpath.is_none());
        assert!(repo_re.steps.is_empty());

        // 2. FullReproduciblePipeline in Layer 1 MUST be rejected!
        let mut forbidden = repo_study.clone();
        forbidden.reanalysis = Some(build_reanalysis_provenance(
            StudyRetentionPolicy::FullReproduciblePipeline,
            Some("GSE142025".to_string()),
            "PathCraft".to_string(),
            "1.3.0".to_string(),
            "2026-12-01T13:00:00Z".to_string(),
            Some("in_sha".to_string()),
            "params_sha".to_string(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Some(bundle_rel.to_string()),
            steps.clone(),
        ));
        assert!(enforce_retention_privacy_invariant(&forbidden).is_err());

        // 3. FullReproduciblePipeline in Layer 2 verifies every file on disk and catches tampering!
        let own_study = StudyRecord {
            study_id: "OWN-MIS1-REANALYSIS".to_string(),
            title: "MiS1 BTBR Liver Own Reanalysis".to_string(),
            contrast_name: "MiS1_vs_Ob".to_string(),
            layer: KbLayer::Layer2PrivateOverlay,
            context: sample_mouse_btbr_liver_context(),
            evidence: EvidenceRecord {
                evidence_id: "EV-OWN-MIS1".to_string(),
                layer: KbLayer::Layer2PrivateOverlay,
                source_ref: "CAPSULE:Preclin-MiS1".to_string(),
                title: "MiS1 Own Experiment".to_string(),
                evidence_grade: EvidenceGrade::DAnimalModel,
                risk_of_bias: RiskOfBias::Low,
                replication_count: 1,
                curated_by: "PathCraft".to_string(),
                curated_utc: "2026-12-01T13:05:00Z".to_string(),
                data_tier: DataTier::ClinicalAnon,
                ip_tier: IpTier::Confidential,
                license: "PROPRIETARY-LOCAL".to_string(),
                provenance_sha256: String::new(),
                verbatim_quote: None,
            },
            notes: "Full reproducible pipeline".to_string(),
            reanalysis: Some(build_reanalysis_provenance(
                StudyRetentionPolicy::FullReproduciblePipeline,
                Some("CAPSULE:Preclin-MiS1".to_string()),
                "PathCraft".to_string(),
                "1.3.0".to_string(),
                "2026-12-01T13:05:00Z".to_string(),
                Some("in_sha".to_string()),
                "params_sha".to_string(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
                Some(bundle_rel.to_string()),
                steps,
            )),
        };
        let verified = verify_reanalysis_bundle_on_disk(&own_study, Some(&tmp_root));
        assert!(
            verified.policy_invariant_ok,
            "issues: {:?}",
            verified.issues
        );
        assert!(verified.chain_verified, "issues: {:?}", verified.issues);
        assert_eq!(verified.files_checked, 2);

        // Tamper with step2 on disk and verify chain fails!
        std::fs::write(
            bundle_dir.join("02_stats_full.json"),
            b"{\"tampered\":true}",
        )?;
        let tampered = verify_reanalysis_bundle_on_disk(&own_study, Some(&tmp_root));
        assert!(!tampered.chain_verified);
        assert!(!tampered.issues.is_empty());

        let _ = std::fs::remove_dir_all(&tmp_root);
        Ok(())
    }
}
