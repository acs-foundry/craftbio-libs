//! `kb-schema/3.0` — Layered, ontology-anchored records for `CraftBio KB v3`.

use craftbio_compute::{DataTier, IpTier};
use serde::{Deserialize, Serialize};

use crate::context::BiologicalContext;

/// Version identifier of the CraftBio KB v3 pack & SQLite contract.
pub const KB_SCHEMA_VERSION: &str = "craftbio-kb/3.0";

/// Architectural provenance layer in the 3-layer CraftBio KB stack.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum KbLayer {
    /// Layer 0: reproducible public biological atlas (UniProt, OmniPath, Reactome, Human-GEM, HPA, etc.).
    Layer0PublicAtlas,
    /// Layer 1: curated deep-phenotyped literature packs (systematic reviews, trials, SAR, PK).
    Layer1LiteraturePhenotyped,
    /// Layer 2: private local overlay of proprietary clinical, preclinical, and wet-lab experimental data.
    Layer2PrivateOverlay,
}

impl KbLayer {
    #[must_use]
    pub const fn precedence_rank(self) -> u8 {
        match self {
            Self::Layer0PublicAtlas => 0,
            Self::Layer1LiteraturePhenotyped => 1,
            Self::Layer2PrivateOverlay => 2,
        }
    }

    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::Layer0PublicAtlas => "L0 Public Atlas",
            Self::Layer1LiteraturePhenotyped => "L1 Literature Pack",
            Self::Layer2PrivateOverlay => "L2 Private Overlay",
        }
    }
}

/// GRADE/Oxford-inspired scientific evidence strength hierarchy.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum EvidenceGrade {
    AHumanRct,
    BHumanCohortReplicated,
    CPrimaryHumanCellOrOrganoid,
    DAnimalModel,
    ECellLine,
    #[default]
    FInSilicoOrExploratory,
}

/// Bias risk assessment for curated literature or exploratory datasets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum RiskOfBias {
    Low,
    #[default]
    Moderate,
    High,
    Unclear,
}

/// Cryptographically traceable evidence record backing every study, signature, or measurement.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct EvidenceRecord {
    pub evidence_id: String,
    pub layer: KbLayer,
    /// PMID, DOI, NCT number, GEO accession, or internal capsule study identifier.
    pub source_ref: String,
    pub title: String,
    #[serde(default)]
    pub evidence_grade: EvidenceGrade,
    #[serde(default)]
    pub risk_of_bias: RiskOfBias,
    #[serde(default = "default_one")]
    pub replication_count: u32,
    #[serde(default)]
    pub curated_by: String,
    #[serde(default)]
    pub curated_utc: String,
    #[serde(default)]
    pub data_tier: DataTier,
    #[serde(default)]
    pub ip_tier: IpTier,
    #[serde(default)]
    pub license: String,
    #[serde(default)]
    pub provenance_sha256: String,
    #[serde(default)]
    pub verbatim_quote: Option<String>,
}

const fn default_one() -> u32 {
    1
}

/// Dual retention policy distinguishing public repository re-analyses (compact interpretation
/// only in Layer 1) from proprietary laboratory experiments (interpretation in Layer 2 plus
/// an immutable local audit bundle recording every reproducible pipeline step).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum StudyRetentionPolicy {
    /// Public literature or repository re-analysis (GEO, PRIDE, MetaboLights, Zenodo):
    /// stores ONLY structured biological interpretation (context, top signatures, pathway/regulon
    /// summaries, guardrails, accession, and parameters hash) in Layer 1 — never raw matrices.
    #[default]
    BiologicalInterpretationOnly,
    /// Proprietary / own laboratory experiment:
    /// stores biological interpretation in Layer 2 PLUS an immutable local audit bundle with
    /// every reproducible pipeline step and SHA-256 chain under
    /// `$CRAFT_DATA_DIR/knowledge/experiments/<study_id>/`.
    FullReproduciblePipeline,
}

/// Compact biological pathway / regulon interpretation stored inside a study's KB summary.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PathwayInterpretationSummary {
    pub pathway_id: String,
    pub pathway_name: String,
    /// Database or statistical module source (e.g. `Reactome`, `KEGG`, `CollecTRI_TF`, `PROGENy`).
    pub source: String,
    /// Qualitative direction (`activated`, `inhibited`, `perturbed`).
    #[serde(default)]
    pub direction: String,
    /// Enrichment score, NES, or signed activity z-score.
    pub score: f64,
    pub fdr: f64,
    #[serde(default)]
    pub leading_genes: Vec<String>,
}

/// One step artifact inside an immutable Layer 2 reproducible experiment bundle.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ReanalysisStepArtifact {
    pub step_index: u32,
    pub step_name: String,
    /// Relative path inside `$CRAFT_DATA_DIR/knowledge/experiments/<study_id>/`.
    pub relative_path: String,
    pub sha256: String,
    pub bytes: u64,
}

/// Structured provenance and biological interpretation attached to a PathCraft re-analyzed study.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReanalysisProvenance {
    pub retention_policy: StudyRetentionPolicy,
    /// Public accession (e.g. `GSE142025`, `PXD012345`, `MTBLS123`, `PMID:...`) or internal capsule ID.
    #[serde(default)]
    pub source_accession: Option<String>,
    pub engine_name: String,
    pub engine_version: String,
    pub executed_utc: String,
    #[serde(default)]
    pub input_sha256: Option<String>,
    pub params_sha256: String,
    #[serde(default)]
    pub suppressed_modules: Vec<String>,
    #[serde(default)]
    pub triggered_guardrails: Vec<String>,
    #[serde(default)]
    pub pathway_summaries: Vec<PathwayInterpretationSummary>,
    /// Populated ONLY when `retention_policy == FullReproduciblePipeline` (Layer 2 own experiments).
    #[serde(default)]
    pub artifact_bundle_relpath: Option<String>,
    /// Cumulative SHA-256 chain linking `input_sha256 -> params_sha256 -> steps[0..N]`.
    #[serde(default)]
    pub bundle_chain_sha256: Option<String>,
    #[serde(default)]
    pub steps: Vec<ReanalysisStepArtifact>,
}

/// A deeply phenotyped study/contrast stored in Layer 1 or Layer 2.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StudyRecord {
    pub study_id: String,
    pub title: String,
    pub contrast_name: String,
    pub layer: KbLayer,
    pub context: BiologicalContext,
    pub evidence: EvidenceRecord,
    #[serde(default)]
    pub notes: String,
    #[serde(default)]
    pub reanalysis: Option<ReanalysisProvenance>,
}

/// Signed direction of a molecular signature feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EffectDirection {
    Up,
    Down,
    Unchanged,
}

/// One harmonized molecular feature observation belonging to a phenotyped study.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SignatureEntry {
    pub study_id: String,
    /// Harmonized canonical symbol or metabolite ID (e.g. `KL`, `STAT3`, `HMDB0000682`, `PCS`).
    pub entity_symbol: String,
    #[serde(default)]
    pub raw_id: Option<String>,
    pub omic_layer: String,
    pub effect_size: f64,
    /// Metric name (`log2_fc`, `log_or`, `hedges_g`, `spearman_rho`, `vip_signed`).
    pub effect_metric: String,
    #[serde(default)]
    pub ci_low: Option<f64>,
    #[serde(default)]
    pub ci_high: Option<f64>,
    #[serde(default)]
    pub p_value: Option<f64>,
    #[serde(default)]
    pub fdr: Option<f64>,
    #[serde(default)]
    pub vip: Option<f64>,
    pub direction: EffectDirection,
    #[serde(default = "default_true")]
    pub in_background: bool,
}

const fn default_true() -> bool {
    true
}

/// Censored inequality operator for experimental bioactivity / assay measurements.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum CensoredOp {
    #[default]
    Exact,
    LessThan,
    GreaterThan,
}

/// Experimental bioactivity, SAR, or developability measurement (including negative results).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AssayMeasurement {
    pub measurement_id: String,
    pub study_id: String,
    pub candidate_id: String,
    #[serde(default)]
    pub smiles_or_sequence: Option<String>,
    #[serde(default)]
    pub target_symbol: Option<String>,
    pub assay_type: String,
    pub raw_value: f64,
    pub raw_unit: String,
    #[serde(default)]
    pub censored_op: CensoredOp,
    /// Normalized `-log10(M)` when concentration-based potency applies.
    #[serde(default)]
    pub p_activity: Option<f64>,
    #[serde(default)]
    pub is_negative_result: bool,
    #[serde(default)]
    pub failure_mode: Option<String>,
    #[serde(default)]
    pub notes: String,
}

/// Real clinical or preclinical pharmacokinetic/exposure anchor drug for PBPK calibration.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PkClinicalBenchmark {
    pub drug_name: String,
    #[serde(default)]
    pub chembl_id: Option<String>,
    #[serde(default)]
    pub target_symbol: Option<String>,
    #[serde(default)]
    pub indication_mondo: Option<String>,
    #[serde(default)]
    pub cl_ml_min_kg: Option<f64>,
    #[serde(default)]
    pub vss_l_kg: Option<f64>,
    #[serde(default)]
    pub fu_plasma: Option<f64>,
    #[serde(default)]
    pub bioavailability_pct: Option<f64>,
    #[serde(default)]
    pub half_life_h: Option<f64>,
    #[serde(default)]
    pub cmax_u_nm: Option<f64>,
    #[serde(default)]
    pub herg_margin: Option<f64>,
    pub evidence_id: String,
}

/// Signed metadata manifest inside every `.kbpack.zip` archive.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct KbPackManifest {
    #[serde(default = "default_kb_schema")]
    pub schema_version: String,
    pub pack_id: String,
    pub pack_name: String,
    pub layer: KbLayer,
    pub built_utc: String,
    pub data_tier: DataTier,
    pub ip_tier: IpTier,
    pub license: String,
    pub study_count: usize,
    pub signature_count: usize,
    pub measurement_count: usize,
    pub pk_benchmark_count: usize,
    #[serde(default)]
    pub source_sha256: String,
}

fn default_kb_schema() -> String {
    KB_SCHEMA_VERSION.to_string()
}

/// Complete deserialized Knowledge Base Pack (Layer 0, Layer 1, or Layer 2).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KbPack {
    pub manifest: KbPackManifest,
    pub studies: Vec<StudyRecord>,
    pub signatures: Vec<SignatureEntry>,
    #[serde(default)]
    pub measurements: Vec<AssayMeasurement>,
    #[serde(default)]
    pub pk_benchmarks: Vec<PkClinicalBenchmark>,
}
