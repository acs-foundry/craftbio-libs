//! Context-dependent analytical and visualization rule engine for `PathCraft v2`.
//!
//! Turns a [`BiologicalContext`] into deterministic statistical constraints, pre-analytical
//! guardrails, comorbidity confounding targets, and adaptive anatomical canvas selection.

use serde::{Deserialize, Serialize};

use crate::context::{
    AnalyticalPlatform, Anticoagulant, BiologicalContext, ComorbidityRole, CoverageScope,
    EuthanasiaKind, PerfusionState, PreservationKind, SpecimenClass, SubjectProfile, UniverseScope,
};

/// Background universe policy enforced in ORA / GSEA enrichment engines.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "policy", rename_all = "snake_case")]
pub enum BackgroundPolicy {
    FullGenomeAllowed,
    MeasuredUniverseMandatory {
        reason: String,
    },
    ChemicalClassFiltered {
        chromatography: String,
        ionization: String,
    },
}

/// Adaptive anatomical canvas template chosen for `PathCraft` vector figures (`path-layout`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "template", rename_all = "snake_case")]
pub enum AnatomyCanvasTemplate {
    OrganTissueCell {
        organ: String,
        subregion: Option<String>,
        include_nuclear_tf_band: bool,
    },
    BiofluidOrganToCirculation {
        fluid: String,
        primary_organ_hint: String,
    },
    MetabolicFluxPlatform {
        matrix: String,
        chromatography: Option<String>,
        ionization: Option<String>,
    },
}

/// Severity of a pre-analytical or model-specific scientific guardrail.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GuardrailSeverity {
    Blocking,
    Warning,
    Info,
}

/// Deterministic pre-analytical or biological model guardrail surfaced in stats & figures.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct PreanalyticalAlert {
    pub code: String,
    pub severity: GuardrailSeverity,
    pub title: String,
    pub detail: String,
    #[serde(default)]
    pub flagged_markers: Vec<String>,
}

/// Complete context-dependent analysis & visualization policy derived from `BiologicalContext`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ContextAnalysisPolicy {
    pub background_policy: BackgroundPolicy,
    pub disable_intracellular_tf_regulons: bool,
    pub disable_cell_infiltration: bool,
    pub separate_circulating_biomarker_from_tissue_target: bool,
    pub canvas_template: AnatomyCanvasTemplate,
    pub preanalytical_guardrails: Vec<PreanalyticalAlert>,
    pub unadjusted_comorbidities: Vec<String>,
    pub all_declared_comorbidities: Vec<String>,
    pub figure_badges: Vec<String>,
    pub figure_metadata_banner: String,
}

/// Evaluate deterministic analytical and visual rules for `PathCraft v2` given `ctx`.
#[must_use]
pub fn evaluate_context_rules(ctx: &BiologicalContext) -> ContextAnalysisPolicy {
    let mut alerts = Vec::new();
    let mut badges = Vec::new();

    let is_biofluid = ctx.specimen.specimen_class.is_acellular_biofluid();
    let is_metabo = ctx.technique.platform.is_metabolomics_or_lipidomics();

    // 1. Statistical background universe policy
    let background_policy = if ctx.technique.measured_universe_scope
        == UniverseScope::TargetedPanelBiased
        || ctx.technique.coverage == CoverageScope::TargetedPanel
        || ctx.technique.platform.is_targeted_panel_by_nature()
    {
        badges.push("Targeted Panel Background".to_string());
        alerts.push(PreanalyticalAlert {
            code: "TARGETED_PANEL_BACKGROUND_LOCK".to_string(),
            severity: GuardrailSeverity::Warning,
            title: "Targeted panel background locked".to_string(),
            detail: "Full-genome ORA background is disabled; enrichment uses only the measured panel universe to avoid selection-bias inflation."
                .to_string(),
            flagged_markers: Vec::new(),
        });
        BackgroundPolicy::MeasuredUniverseMandatory {
            reason: format!(
                "{} measures a targeted subset; full-genome background is invalid.",
                ctx.technique.platform.english_label()
            ),
        }
    } else if is_metabo {
        let chrom = ctx
            .technique
            .chromatography
            .clone()
            .unwrap_or_else(|| "unspecified".to_string());
        let ion = ctx
            .technique
            .ionization
            .clone()
            .unwrap_or_else(|| "unspecified".to_string());
        badges.push(format!("Metabo/Lipid Platform ({chrom})"));
        BackgroundPolicy::ChemicalClassFiltered {
            chromatography: chrom,
            ionization: ion,
        }
    } else if ctx.technique.measured_universe_scope != UniverseScope::GenomeWide {
        BackgroundPolicy::MeasuredUniverseMandatory {
            reason: "Restricting ORA background to post-QC detected features.".to_string(),
        }
    } else {
        BackgroundPolicy::FullGenomeAllowed
    };

    // 2. Intracellular TF regulon and cell-infiltration validity
    let disable_intracellular_tf_regulons = is_biofluid || is_metabo;
    let disable_cell_infiltration = is_biofluid || is_metabo;
    if is_biofluid {
        badges.push(format!(
            "Biofluid: {}",
            ctx.specimen.specimen_class.english_label()
        ));
        alerts.push(PreanalyticalAlert {
            code: "BIOFLUID_INTRACELLULAR_GUARD".to_string(),
            severity: GuardrailSeverity::Info,
            title: "Biofluid matrix: intracellular TF & infiltration disabled".to_string(),
            detail: "Acellular biofluid prioritizes secretome, ligand-receptor, EV, and circulating metabolic pathways; tissue targets require organ-expression cross-check in KB."
                .to_string(),
            flagged_markers: Vec::new(),
        });
    }

    // 3. Adaptive SVG anatomical canvas selection
    let canvas_template = if is_metabo {
        AnatomyCanvasTemplate::MetabolicFluxPlatform {
            matrix: ctx.specimen.specimen_class.english_label().to_string(),
            chromatography: ctx.technique.chromatography.clone(),
            ionization: ctx.technique.ionization.clone(),
        }
    } else if is_biofluid {
        AnatomyCanvasTemplate::BiofluidOrganToCirculation {
            fluid: ctx.specimen.specimen_class.english_label().to_string(),
            primary_organ_hint: ctx.specimen.organ_name.clone(),
        }
    } else {
        AnatomyCanvasTemplate::OrganTissueCell {
            organ: ctx.specimen.organ_name.clone(),
            subregion: ctx.specimen.subregion.clone(),
            include_nuclear_tf_band: !disable_intracellular_tf_regulons,
        }
    };

    // 4. Specimen & Pre-analytical guardrails
    if ctx.specimen.specimen_class == SpecimenClass::Serum {
        badges.push("Serum Platelet-Sensitive".to_string());
        alerts.push(PreanalyticalAlert {
            code: "SERUM_PLATELET_COAGULATION".to_string(),
            severity: GuardrailSeverity::Warning,
            title: "Serum clotting & platelet degranulation sensitivity".to_string(),
            detail: "Serum preparation releases platelet-derived proteins and metabolites; audit coagulation/platelet signals before biological attribution."
                .to_string(),
            flagged_markers: vec![
                "PF4".to_string(),
                "PPBP".to_string(),
                "THBS1".to_string(),
                "SEROTONIN".to_string(),
                "TXB2".to_string(),
            ],
        });
    }
    if ctx.specimen.anticoagulant == Some(Anticoagulant::Edta) {
        alerts.push(PreanalyticalAlert {
            code: "PLASMA_EDTA_CHELATION".to_string(),
            severity: GuardrailSeverity::Info,
            title: "EDTA plasma divalent-cation chelation".to_string(),
            detail: "EDTA chelates Ca2+/Mg2+; metalloprotease activities and ion-adduct MS signals should be compared only against EDTA-matched studies."
                .to_string(),
            flagged_markers: Vec::new(),
        });
    }
    if ctx.prep.preservation == PreservationKind::Ffpe {
        badges.push("FFPE Crosslink-Sensitive".to_string());
        alerts.push(PreanalyticalAlert {
            code: "FFPE_DEGRADATION_CROSSLINK".to_string(),
            severity: GuardrailSeverity::Warning,
            title: "FFPE preservation bias".to_string(),
            detail: "Formalin fixation induces RNA fragmentation/3' bias and lysine crosslinking in LC-MS proteomics."
                .to_string(),
            flagged_markers: Vec::new(),
        });
    }
    if ctx.specimen.specimen_class.is_urine() {
        let norm_lower = ctx
            .technique
            .normalization
            .as_deref()
            .unwrap_or("")
            .to_ascii_lowercase();
        if !norm_lower.contains("creat")
            && !norm_lower.contains("osmol")
            && !norm_lower.contains("pqn")
        {
            alerts.push(PreanalyticalAlert {
                code: "URINE_NORMALIZATION_CHECK".to_string(),
                severity: GuardrailSeverity::Warning,
                title: "Urine dilution normalization not declared".to_string(),
                detail: "Urinary omics should declare creatinine, osmolality, or PQN dilution normalization."
                    .to_string(),
                flagged_markers: Vec::new(),
            });
        }
    }
    if is_metabo && ctx.prep.deconjugation_protocol.is_none() {
        let prep_lower = ctx.prep.extraction_method.to_ascii_lowercase();
        if prep_lower.contains("uremic")
            || prep_lower.contains("toxin")
            || prep_lower.contains("sulfat")
        {
            badges.push("Deconjugation Unspecified".to_string());
            alerts.push(PreanalyticalAlert {
                code: "DECONJUGATION_SCALE_HAZARD".to_string(),
                severity: GuardrailSeverity::Blocking,
                title: "Conjugated metabolite deconjugation protocol missing".to_string(),
                detail: "Enzymatic deconjugation vs direct LC-MS alters sulfated/glucuronidated uremic toxins (e.g. pCS, IS) by >100-fold; cross-study absolute pooling is blocked until protocol is declared."
                    .to_string(),
                flagged_markers: vec!["PCS".to_string(), "IS".to_string(), "HIPPURATE".to_string()],
            });
        }
    }

    // 5. Species-specific biological & model guardrails
    let mut unadjusted_comorbidities = Vec::new();
    let mut all_declared_comorbidities = Vec::new();

    match &ctx.subject {
        SubjectProfile::Human(h) => {
            for c in &h.comorbidities {
                if c.role != ComorbidityRole::Excluded {
                    all_declared_comorbidities.push(c.name.clone());
                    if !c.adjusted_in_model {
                        unadjusted_comorbidities.push(c.name.clone());
                    }
                }
            }
            if !unadjusted_comorbidities.is_empty() {
                badges.push(format!(
                    "Unadjusted Comorbidities ({})",
                    unadjusted_comorbidities.len()
                ));
                alerts.push(PreanalyticalAlert {
                    code: "HUMAN_UNADJUSTED_COMORBIDITIES".to_string(),
                    severity: GuardrailSeverity::Warning,
                    title: "Unadjusted human comorbidities present".to_string(),
                    detail: format!(
                        "Comorbidities not adjusted in the statistical model ({}) will be cross-checked against KB signatures to compute Comorbidity Specificity Scores.",
                        unadjusted_comorbidities.join(", ")
                    ),
                    flagged_markers: Vec::new(),
                });
            }
        }
        SubjectProfile::Mouse(m) => {
            let strain_upper = m.strain.to_ascii_uppercase();
            if strain_upper.contains("C57BL/6J") || strain_upper.contains("B6J") {
                badges.push("C57BL/6J Nnt-null".to_string());
                alerts.push(PreanalyticalAlert {
                    code: "MOUSE_C57BL6J_NNT_DEFICIENCY".to_string(),
                    severity: GuardrailSeverity::Warning,
                    title: "C57BL/6J Nnt loss-of-function background".to_string(),
                    detail: "C57BL/6J carries a spontaneous Nnt deletion affecting mitochondrial NADPH/ROS handling and glucose-stimulated insulin secretion; interpret oxidative-stress pathways cautiously."
                        .to_string(),
                    flagged_markers: vec!["NNT".to_string()],
                });
            }
            if ctx.specimen.specimen_class.is_solid_tissue()
                && ctx.specimen.perfusion == Some(PerfusionState::Unperfused)
            {
                badges.push("Unperfused Mouse Tissue".to_string());
                alerts.push(PreanalyticalAlert {
                    code: "MOUSE_UNPERFUSED_BLOOD_CONTAM".to_string(),
                    severity: GuardrailSeverity::Warning,
                    title: "Unperfused mouse organ blood contamination risk".to_string(),
                    detail: "Unperfused vascularized mouse organs retain erythrocyte/plasma proteins (HBA1/HBB/ALB/CA1) that can confound oxidative and coagulation pathways."
                        .to_string(),
                    flagged_markers: vec![
                        "HBA1".to_string(),
                        "HBB".to_string(),
                        "ALB".to_string(),
                        "CA1".to_string(),
                    ],
                });
            }
            if is_metabo
                && matches!(
                    ctx.prep.euthanasia_anesthesia,
                    Some(EuthanasiaKind::Co2 | EuthanasiaKind::Isoflurane)
                )
            {
                alerts.push(PreanalyticalAlert {
                    code: "MOUSE_EUTHANASIA_METABOLIC_SHIFT".to_string(),
                    severity: GuardrailSeverity::Warning,
                    title: "Euthanasia/anesthesia acute metabolic shift".to_string(),
                    detail: "CO2 or isoflurane can acutely elevate circulating glucose, lactate, and hypoxia-axis metabolites prior to quenching."
                        .to_string(),
                    flagged_markers: vec!["LACTATE".to_string(), "GLUCOSE".to_string()],
                });
            }
        }
        SubjectProfile::PreclinicalAnimal(a) => {
            if a.species_taxon_id == 9823 {
                badges.push("Porcine -> Human HCOP".to_string());
                alerts.push(PreanalyticalAlert {
                    code: "PORCINE_ORTHOLOG_SLA_FILTER".to_string(),
                    severity: GuardrailSeverity::Info,
                    title: "Porcine ortholog mapping & SLA MHC caution".to_string(),
                    detail: "Porcine features map to human symbols via HCOP orthology; polymorphic SLA (MHC) proteins should be excluded from immune-infiltration scores."
                        .to_string(),
                    flagged_markers: vec!["SLA-1".to_string(), "SLA-DRA".to_string()],
                });
            }
        }
        SubjectProfile::InVitro(_) => {}
    }

    if ctx.technique.platform == AnalyticalPlatform::Sequencing16S {
        badges.push("16S Microbiome Layer".to_string());
    }

    ContextAnalysisPolicy {
        background_policy,
        disable_intracellular_tf_regulons,
        disable_cell_infiltration,
        separate_circulating_biomarker_from_tissue_target: is_biofluid,
        canvas_template,
        preanalytical_guardrails: alerts,
        unadjusted_comorbidities,
        all_declared_comorbidities,
        figure_badges: badges,
        figure_metadata_banner: ctx.figure_metadata_banner(),
    }
}
