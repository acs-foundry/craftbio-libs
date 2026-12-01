//! `BiologicalContext v2` — Species-discriminated deep phenotyping, specimen/organ anatomy,
//! pre-analytical sample preparation, and analytical platform metadata shared across
//! `CraftBio KB v3`, `PathCraft v2`, and the entire CraftBio suite.

use serde::{Deserialize, Serialize};

/// Schema identifier for `BiologicalContext v2` payloads.
pub const BIOLOGICAL_CONTEXT_VERSION: &str = "craftbio-context/2.0";

/// Severity of a context validation issue emitted by `BiologicalContext::validate`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ValidationSeverity {
    Error,
    Warning,
}

/// Structured validation diagnostic for `kb-lint` and `PathCraft` ingestion.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ContextValidationIssue {
    pub code: String,
    pub severity: ValidationSeverity,
    pub field: String,
    pub message: String,
}

/// Disease temporal course for human clinical studies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum DiseaseCourse {
    Acute,
    Subacute,
    #[default]
    Chronic,
    Recurrent,
    Unknown,
}

/// Primary human clinical condition anchored to MONDO / ICD-11 / HPO.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, Default)]
pub struct DiseaseSpec {
    #[serde(default)]
    pub mondo_id: Option<String>,
    #[serde(default)]
    pub icd11_code: Option<String>,
    pub name: String,
    #[serde(default)]
    pub stage_or_severity: Option<String>,
    #[serde(default)]
    pub endotype: Option<String>,
    #[serde(default)]
    pub course: DiseaseCourse,
    #[serde(default)]
    pub hpo_terms: Vec<String>,
}

/// Analytical role of a documented comorbidity in a human cohort contrast.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum ComorbidityRole {
    #[default]
    PresentUnadjusted,
    AdjustedConfounder,
    StratifiedSubgroup,
    Excluded,
}

/// Structured human comorbidity record separated cleanly from the primary disease.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ComorbidityRecord {
    #[serde(default)]
    pub mondo_id: Option<String>,
    #[serde(default)]
    pub icd11_code: Option<String>,
    pub name: String,
    #[serde(default)]
    pub prevalence_pct: Option<f64>,
    #[serde(default)]
    pub severity: Option<String>,
    #[serde(default)]
    pub adjusted_in_model: bool,
    #[serde(default)]
    pub role: ComorbidityRole,
}

/// Control arm definition for human clinical cohorts.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum HumanControlKind {
    #[default]
    HealthyVolunteer,
    DiseaseControlMatched,
    NestedCaseControlMatched,
    PairedAdjacentNormal,
    LongitudinalBaseline,
    Other,
}

/// Aggregate cohort demographics (never individual PII).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct CohortDemographics {
    #[serde(default)]
    pub n_cases: Option<u32>,
    #[serde(default)]
    pub n_controls: Option<u32>,
    #[serde(default)]
    pub female_pct: Option<f64>,
    #[serde(default)]
    pub age_mean_years: Option<f64>,
    #[serde(default)]
    pub bmi_mean: Option<f64>,
    #[serde(default)]
    pub ancestry: Option<String>,
    #[serde(default)]
    pub fasting_hours: Option<f64>,
}

/// Deep clinical phenotyping profile for *Homo sapiens* (`NCBITaxon:9606`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HumanClinicalProfile {
    pub primary_disease: DiseaseSpec,
    #[serde(default)]
    pub comorbidities: Vec<ComorbidityRecord>,
    #[serde(default)]
    pub concomitant_therapies: Vec<String>,
    #[serde(default)]
    pub control_definition: HumanControlKind,
    #[serde(default)]
    pub demographics: CohortDemographics,
    #[serde(default)]
    pub study_design: Option<String>,
}

/// Sex stratification for preclinical animal models.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum AnimalSex {
    Male,
    Female,
    #[default]
    Mixed,
}

/// Diet protocol for murine and preclinical animal models.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DietProtocol {
    pub diet_kind: String,
    #[serde(default)]
    pub kcal_fat_pct: Option<f64>,
    #[serde(default)]
    pub protein_pct: Option<f64>,
    #[serde(default)]
    pub adenine_pct: Option<f64>,
    #[serde(default)]
    pub cholesterol_pct: Option<f64>,
    #[serde(default)]
    pub sugar_water: Option<String>,
    #[serde(default)]
    pub duration_weeks: Option<f64>,
    #[serde(default)]
    pub fasting_hours: Option<f64>,
    #[serde(default)]
    pub supplier_code: Option<String>,
}

/// Experimental induction category in preclinical animal studies.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum InductionKind {
    #[default]
    None,
    Chemical,
    Dietary,
    Surgical,
    Genetic,
    Infectious,
    XenograftPdx,
    Immune,
    Combined,
}

/// Matched control arm type for mouse / animal experiments.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum AnimalControlArm {
    #[default]
    ChowMatched,
    Vehicle,
    Sham,
    LittermateWt,
    UntreatedControl,
    Other,
}

/// Experimental induction details (chemical, surgical, genetic, combined).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InductionProtocol {
    pub kind: InductionKind,
    pub agent_or_procedure: String,
    #[serde(default)]
    pub dose: Option<String>,
    #[serde(default)]
    pub route: Option<String>,
    #[serde(default)]
    pub schedule: Option<String>,
    #[serde(default)]
    pub weeks_post_induction: Option<f64>,
    #[serde(default)]
    pub control_arm: AnimalControlArm,
}

/// Deep phenotyping profile for *Mus musculus* (`NCBITaxon:10090`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MouseModelProfile {
    /// Exact strain and substrain (e.g. `"C57BL/6J"`, `"C57BL/6N"`, `"BTBR ob/ob"`, `"BKS"`).
    pub strain: String,
    /// Explicit genotype (e.g. `"WT"`, `"Lep^ob/Lep^ob"`, `"ApoE-/-"`).
    pub genotype: String,
    #[serde(default)]
    pub mgi_or_jax_id: Option<String>,
    #[serde(default)]
    pub sex: AnimalSex,
    #[serde(default)]
    pub age_weeks_start: Option<f64>,
    #[serde(default)]
    pub age_weeks_endpoint: Option<f64>,
    #[serde(default)]
    pub microbiome_status: Option<String>,
    #[serde(default)]
    pub diet: Option<DietProtocol>,
    #[serde(default)]
    pub induction: Option<InductionProtocol>,
    #[serde(default)]
    pub treatment_arm: Option<String>,
    #[serde(default)]
    pub n_cases: Option<u32>,
    #[serde(default)]
    pub n_controls: Option<u32>,
}

/// Profile for non-murine preclinical animal models (e.g. *Sus scrofa* 9823, *Rattus norvegicus* 10116).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PreclinicalAnimalProfile {
    pub species_taxon_id: u32,
    pub species_name: String,
    pub breed_or_strain: String,
    pub model_procedure: String,
    #[serde(default)]
    pub severity_stage: Option<String>,
    #[serde(default)]
    pub diet: Option<DietProtocol>,
    #[serde(default)]
    pub induction: Option<InductionProtocol>,
    #[serde(default)]
    pub control_arm: AnimalControlArm,
    #[serde(default)]
    pub n_cases: Option<u32>,
    #[serde(default)]
    pub n_controls: Option<u32>,
}

/// Profile for *in vitro* cellular or organoid systems.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InVitroProfile {
    pub species_taxon_id: u32,
    pub system_name: String,
    pub is_primary_human: bool,
    #[serde(default)]
    pub cell_type_cl_id: Option<String>,
    #[serde(default)]
    pub perturbation: Option<String>,
}

/// Species-discriminated biological subject profile.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "species_kind", rename_all = "snake_case")]
pub enum SubjectProfile {
    Human(HumanClinicalProfile),
    Mouse(MouseModelProfile),
    PreclinicalAnimal(PreclinicalAnimalProfile),
    InVitro(InVitroProfile),
}

impl SubjectProfile {
    #[must_use]
    pub fn taxon_id(&self) -> u32 {
        match self {
            Self::Human(_) => 9606,
            Self::Mouse(_) => 10090,
            Self::PreclinicalAnimal(p) => p.species_taxon_id,
            Self::InVitro(c) => c.species_taxon_id,
        }
    }

    #[must_use]
    pub fn species_label(&self) -> &str {
        match self {
            Self::Human(_) => "Homo sapiens",
            Self::Mouse(_) => "Mus musculus",
            Self::PreclinicalAnimal(p) => p.species_name.as_str(),
            Self::InVitro(c) => c.system_name.as_str(),
        }
    }
}

/// Canonical biological specimen class distinguishing solid tissue from acellular biofluids.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SpecimenClass {
    SolidTissueBiopsy,
    SolidTissueWholeOrgan,
    SolidTissueSubregion,
    Plasma,
    Serum,
    WholeBlood,
    Pbmc,
    UrineSpot,
    Urine24h,
    UrinaryEv,
    Csf,
    Balf,
    SynovialFluid,
    Stool,
    ExtracellularVesicles,
    SortedCells,
    Secretome,
}

impl SpecimenClass {
    /// True when the sample matrix is an acellular circulating/excreted biofluid where
    /// intracellular transcription-factor regulons and tissue cell-infiltration scores are invalid.
    #[must_use]
    pub const fn is_acellular_biofluid(self) -> bool {
        matches!(
            self,
            Self::Plasma
                | Self::Serum
                | Self::UrineSpot
                | Self::Urine24h
                | Self::UrinaryEv
                | Self::Csf
                | Self::Balf
                | Self::SynovialFluid
                | Self::ExtracellularVesicles
                | Self::Secretome
        )
    }

    #[must_use]
    pub const fn is_solid_tissue(self) -> bool {
        matches!(
            self,
            Self::SolidTissueBiopsy | Self::SolidTissueWholeOrgan | Self::SolidTissueSubregion
        )
    }

    #[must_use]
    pub const fn is_urine(self) -> bool {
        matches!(self, Self::UrineSpot | Self::Urine24h | Self::UrinaryEv)
    }

    #[must_use]
    pub const fn english_label(self) -> &'static str {
        match self {
            Self::SolidTissueBiopsy => "Solid tissue biopsy",
            Self::SolidTissueWholeOrgan => "Whole organ tissue",
            Self::SolidTissueSubregion => "Anatomical subregion tissue",
            Self::Plasma => "Plasma",
            Self::Serum => "Serum",
            Self::WholeBlood => "Whole blood",
            Self::Pbmc => "PBMC",
            Self::UrineSpot => "Spot urine",
            Self::Urine24h => "24h urine",
            Self::UrinaryEv => "Urinary EVs",
            Self::Csf => "CSF",
            Self::Balf => "BALF",
            Self::SynovialFluid => "Synovial fluid",
            Self::Stool => "Stool / fecal",
            Self::ExtracellularVesicles => "Extracellular vesicles",
            Self::SortedCells => "Sorted cells",
            Self::Secretome => "Conditioned secretome",
        }
    }
}

/// Anticoagulant tube chemistry for plasma / whole-blood collections.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Anticoagulant {
    Edta,
    LithiumHeparin,
    SodiumCitrate,
    None,
}

/// Tissue perfusion status prior to harvesting solid animal organs.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PerfusionState {
    PbsPerfused,
    HeparinPerfused,
    Unperfused,
    NotApplicable,
}

/// Anatomical organ, subregion, and matrix characterization of a sample.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SpecimenProfile {
    pub specimen_class: SpecimenClass,
    #[serde(default)]
    pub organ_uberon_id: Option<String>,
    pub organ_name: String,
    #[serde(default)]
    pub subregion: Option<String>,
    #[serde(default)]
    pub cell_type_cl_id: Option<String>,
    #[serde(default)]
    pub cell_type_name: Option<String>,
    #[serde(default)]
    pub anticoagulant: Option<Anticoagulant>,
    #[serde(default)]
    pub bleed_route: Option<String>,
    #[serde(default)]
    pub perfusion: Option<PerfusionState>,
}

/// Sample preservation and fixation method.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum PreservationKind {
    Fresh,
    #[default]
    SnapFrozenLn2,
    RnaLater,
    OctEmbedded,
    Ffpe,
    PfaFixed,
    MethanolQuenched,
    Other,
}

/// Anesthesia or euthanasia method for preclinical animal experiments.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EuthanasiaKind {
    Isoflurane,
    KetamineXylazine,
    Pentobarbital,
    Co2,
    CervicalDislocation,
    NotApplicable,
}

/// Pre-analytical sample preparation profile.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SamplePrepProfile {
    #[serde(default)]
    pub preservation: PreservationKind,
    #[serde(default)]
    pub euthanasia_anesthesia: Option<EuthanasiaKind>,
    pub extraction_method: String,
    /// Explicit deconjugation / hydrolysis step when measuring conjugated metabolites
    /// (e.g. sulfated/glucuronidated uremic toxins such as pCS/IS).
    #[serde(default)]
    pub deconjugation_protocol: Option<String>,
    #[serde(default)]
    pub depletion_or_enrichment: Option<String>,
    #[serde(default)]
    pub cold_ischemia_min: Option<f64>,
    #[serde(default)]
    pub freeze_thaw_cycles: Option<u32>,
    #[serde(default)]
    pub qc_notes: Option<String>,
}

/// Analytical measurement platform / instrument modality.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AnalyticalPlatform {
    BulkRnaSeq,
    ScRnaSeq,
    SnRnaSeq,
    SpatialTranscriptomics,
    QpcrPanel,
    LcMsProteomicsLfq,
    LcMsProteomicsDda,
    LcMsProteomicsDia,
    LcMsProteomicsTmt,
    OlinkPea,
    SomaScan,
    LcMsMetabolomics,
    LcMsLipidomics,
    GcMsMetabolomics,
    Nmr1H,
    FlowCytometry,
    CyTof,
    IhcIf,
    ElisaLuminex,
    Sequencing16S,
    WesternBlot,
}

impl AnalyticalPlatform {
    #[must_use]
    pub const fn is_metabolomics_or_lipidomics(self) -> bool {
        matches!(
            self,
            Self::LcMsMetabolomics | Self::LcMsLipidomics | Self::GcMsMetabolomics | Self::Nmr1H
        )
    }

    #[must_use]
    pub const fn is_targeted_panel_by_nature(self) -> bool {
        matches!(
            self,
            Self::QpcrPanel | Self::OlinkPea | Self::SomaScan | Self::ElisaLuminex
        )
    }

    #[must_use]
    pub const fn english_label(self) -> &'static str {
        match self {
            Self::BulkRnaSeq => "Bulk RNA-seq",
            Self::ScRnaSeq => "scRNA-seq",
            Self::SnRnaSeq => "snRNA-seq",
            Self::SpatialTranscriptomics => "Spatial transcriptomics",
            Self::QpcrPanel => "qPCR panel",
            Self::LcMsProteomicsLfq => "LC-MS/MS proteomics (LFQ)",
            Self::LcMsProteomicsDda => "LC-MS/MS proteomics (DDA)",
            Self::LcMsProteomicsDia => "LC-MS/MS proteomics (DIA)",
            Self::LcMsProteomicsTmt => "LC-MS/MS proteomics (TMT)",
            Self::OlinkPea => "Olink PEA",
            Self::SomaScan => "SomaScan",
            Self::LcMsMetabolomics => "LC-MS metabolomics",
            Self::LcMsLipidomics => "LC-MS lipidomics",
            Self::GcMsMetabolomics => "GC-MS metabolomics",
            Self::Nmr1H => "1H-NMR metabolomics",
            Self::FlowCytometry => "Flow cytometry",
            Self::CyTof => "CyTOF",
            Self::IhcIf => "IHC / IF",
            Self::ElisaLuminex => "ELISA / Luminex",
            Self::Sequencing16S => "16S rRNA sequencing",
            Self::WesternBlot => "Western blot",
        }
    }
}

/// Coverage scope of the assay.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum CoverageScope {
    #[default]
    Untargeted,
    SemiTargeted,
    TargetedPanel,
}

/// Measured statistical background universe scope (drives ORA/GSEA validity).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum UniverseScope {
    GenomeWide,
    #[default]
    ProteomeWideUnbiased,
    TargetedPanelBiased,
    LipidClassRestricted,
    PolarMetabolomeRestricted,
    SolubleSecretomeOnly,
    CustomMeasuredList,
}

/// Complete analytical technique and quantification characterization.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AnalyticalTechniqueProfile {
    pub platform: AnalyticalPlatform,
    #[serde(default)]
    pub chromatography: Option<String>,
    #[serde(default)]
    pub ionization: Option<String>,
    #[serde(default)]
    pub coverage: CoverageScope,
    #[serde(default)]
    pub measured_universe_scope: UniverseScope,
    #[serde(default)]
    pub quantification_pipeline: Option<String>,
    #[serde(default)]
    pub normalization: Option<String>,
}

/// Unified biological, pre-analytical, and analytical context attached to every
/// `CraftBio KB v3` study and `PathCraft v2` analysis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BiologicalContext {
    #[serde(default = "default_context_version")]
    pub schema_version: String,
    pub subject: SubjectProfile,
    pub specimen: SpecimenProfile,
    pub prep: SamplePrepProfile,
    pub technique: AnalyticalTechniqueProfile,
}

fn default_context_version() -> String {
    BIOLOGICAL_CONTEXT_VERSION.to_string()
}

impl BiologicalContext {
    /// Validate completeness and internal consistency of the phenotype/sample/prep/technique
    /// specification (`kb-lint` + `PathCraft` ingestion gate).
    #[must_use]
    pub fn validate(&self) -> Vec<ContextValidationIssue> {
        let mut issues = Vec::new();
        if self.specimen.organ_name.trim().is_empty() {
            issues.push(ContextValidationIssue {
                code: "CTX_MISSING_ORGAN".to_string(),
                severity: ValidationSeverity::Error,
                field: "specimen.organ_name".to_string(),
                message: "Specimen organ or biofluid compartment must be specified.".to_string(),
            });
        }
        if self.prep.extraction_method.trim().is_empty() {
            issues.push(ContextValidationIssue {
                code: "CTX_MISSING_EXTRACTION".to_string(),
                severity: ValidationSeverity::Error,
                field: "prep.extraction_method".to_string(),
                message: "Pre-analytical extraction/preparation method is required.".to_string(),
            });
        }

        match &self.subject {
            SubjectProfile::Human(h) => {
                if h.primary_disease.name.trim().is_empty() {
                    issues.push(ContextValidationIssue {
                        code: "CTX_HUMAN_MISSING_DISEASE".to_string(),
                        severity: ValidationSeverity::Error,
                        field: "subject.primary_disease.name".to_string(),
                        message: "Human clinical profile requires primary disease classification."
                            .to_string(),
                    });
                }
                if h.primary_disease.mondo_id.is_none() && h.primary_disease.icd11_code.is_none() {
                    issues.push(ContextValidationIssue {
                        code: "CTX_HUMAN_UNANCHORED_DISEASE".to_string(),
                        severity: ValidationSeverity::Warning,
                        field: "subject.primary_disease.mondo_id".to_string(),
                        message: "Primary human disease lacks a MONDO or ICD-11 ontology code."
                            .to_string(),
                    });
                }
            }
            SubjectProfile::Mouse(m) => {
                if m.strain.trim().is_empty() {
                    issues.push(ContextValidationIssue {
                        code: "CTX_MOUSE_MISSING_STRAIN".to_string(),
                        severity: ValidationSeverity::Error,
                        field: "subject.strain".to_string(),
                        message: "Mouse model requires exact strain/substrain (e.g. C57BL/6J, BTBR ob/ob, BKS)."
                            .to_string(),
                    });
                }
                if m.genotype.trim().is_empty() {
                    issues.push(ContextValidationIssue {
                        code: "CTX_MOUSE_MISSING_GENOTYPE".to_string(),
                        severity: ValidationSeverity::Error,
                        field: "subject.genotype".to_string(),
                        message: "Mouse model requires explicit genotype (e.g. WT, Lep^ob/Lep^ob)."
                            .to_string(),
                    });
                }
                if self.specimen.specimen_class.is_solid_tissue()
                    && self.specimen.perfusion.is_none()
                {
                    issues.push(ContextValidationIssue {
                        code: "CTX_MOUSE_UNSPECIFIED_PERFUSION".to_string(),
                        severity: ValidationSeverity::Warning,
                        field: "specimen.perfusion".to_string(),
                        message: "Solid mouse organ should specify perfusion state (PBS/heparin vs unperfused)."
                            .to_string(),
                    });
                }
            }
            SubjectProfile::PreclinicalAnimal(a) => {
                if a.species_name.trim().is_empty() || a.model_procedure.trim().is_empty() {
                    issues.push(ContextValidationIssue {
                        code: "CTX_ANIMAL_INCOMPLETE".to_string(),
                        severity: ValidationSeverity::Error,
                        field: "subject.model_procedure".to_string(),
                        message: "Preclinical animal profile requires species and model procedure."
                            .to_string(),
                    });
                }
            }
            SubjectProfile::InVitro(c) => {
                if c.system_name.trim().is_empty() {
                    issues.push(ContextValidationIssue {
                        code: "CTX_INVITRO_MISSING_SYSTEM".to_string(),
                        severity: ValidationSeverity::Error,
                        field: "subject.system_name".to_string(),
                        message:
                            "In vitro profile requires cell line, primary cell, or organoid name."
                                .to_string(),
                    });
                }
            }
        }

        if self.specimen.specimen_class == SpecimenClass::Plasma
            && self.specimen.anticoagulant.is_none()
        {
            issues.push(ContextValidationIssue {
                code: "CTX_PLASMA_MISSING_ANTICOAGULANT".to_string(),
                severity: ValidationSeverity::Warning,
                field: "specimen.anticoagulant".to_string(),
                message:
                    "Plasma sample should record anticoagulant (EDTA, lithium heparin, or citrate)."
                        .to_string(),
            });
        }

        if self.technique.platform.is_targeted_panel_by_nature()
            && self.technique.measured_universe_scope == UniverseScope::GenomeWide
        {
            issues.push(ContextValidationIssue {
                code: "CTX_TARGETED_WITH_GENOME_UNIVERSE".to_string(),
                severity: ValidationSeverity::Error,
                field: "technique.measured_universe_scope".to_string(),
                message: "Targeted panel platform cannot use GenomeWide ORA background; set TargetedPanelBiased."
                    .to_string(),
            });
        }

        issues
    }

    /// Format a standardized English publication metadata strip for PathCraft SVG/HTML/DOCX exports
    /// (aligned with English-only figure reporting conventions).
    #[must_use]
    pub fn figure_metadata_banner(&self) -> String {
        let subj = match &self.subject {
            SubjectProfile::Human(h) => {
                let stage = h
                    .primary_disease
                    .stage_or_severity
                    .as_deref()
                    .map(|s| format!(" ({s})"))
                    .unwrap_or_default();
                let comorb = if h.comorbidities.is_empty() {
                    "Comorbidities: none recorded".to_string()
                } else {
                    let names: Vec<String> = h
                        .comorbidities
                        .iter()
                        .map(|c| {
                            let tag = if c.adjusted_in_model { "adj" } else { "unadj" };
                            format!("{} [{tag}]", c.name)
                        })
                        .collect();
                    format!("Comorbidities: {}", names.join(", "))
                };
                format!(
                    "Homo sapiens | {}{stage} | {comorb}",
                    h.primary_disease.name
                )
            }
            SubjectProfile::Mouse(m) => {
                let mut parts = vec![format!("Mus musculus ({}, {})", m.strain, m.genotype)];
                if let Some(d) = &m.diet {
                    let dur = d
                        .duration_weeks
                        .map(|w| format!(" {w:.0}w"))
                        .unwrap_or_default();
                    parts.push(format!("Diet: {}{dur}", d.diet_kind));
                }
                if let Some(ind) = &m.induction
                    && ind.kind != InductionKind::None
                {
                    parts.push(format!("Induction: {}", ind.agent_or_procedure));
                }
                parts.join(" | ")
            }
            SubjectProfile::PreclinicalAnimal(a) => {
                format!(
                    "{} ({}) | {}",
                    a.species_name, a.breed_or_strain, a.model_procedure
                )
            }
            SubjectProfile::InVitro(c) => format!("In vitro | {}", c.system_name),
        };

        let loc = match &self.specimen.subregion {
            Some(sub) if !sub.trim().is_empty() => {
                format!(
                    "{} ({} / {sub})",
                    self.specimen.specimen_class.english_label(),
                    self.specimen.organ_name
                )
            }
            _ => format!(
                "{} ({})",
                self.specimen.specimen_class.english_label(),
                self.specimen.organ_name
            ),
        };

        let tech = match (&self.technique.chromatography, &self.technique.ionization) {
            (Some(c), Some(i)) => {
                format!("{} [{c}, {i}]", self.technique.platform.english_label())
            }
            (Some(c), None) => format!("{} [{c}]", self.technique.platform.english_label()),
            _ => self.technique.platform.english_label().to_string(),
        };

        format!(
            "{subj} | {loc} | Prep: {} | {tech}",
            self.prep.extraction_method
        )
    }
}
