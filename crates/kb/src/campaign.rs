//! Multi-Modality Discovery Campaign DAG (`.craftcampaign.json`) & Cryptographically Chained
//! Auditable Translational Dossier (HTML + Markdown) for **CraftBio v3**.
//!
//! Compares Small Molecule, Biologic/Peptide, and Oligo/CRISPR modalities side-by-side against
//! one shared `BiologicalContext v2`, maintaining an auditable SHA-256 provenance chain from
//! mounted Layer 0/1/2 KB packs through every step output to the final dossier.

use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::fmt::Write as _;

use craftbio_compute::sha256::sha256_hex;
use craftbio_report::escape_markup;
use serde::{Deserialize, Serialize};

use crate::context::BiologicalContext;
use crate::overlay::EntityEvidenceStack;
use crate::pack::KbError;
use crate::rules::{ContextAnalysisPolicy, GuardrailSeverity};
use crate::schema::KbPackManifest;

/// Schema version of portable `.craftcampaign.json` multi-modality DAG manifests.
pub const CAMPAIGN_SCHEMA_VERSION: &str = "craftbio-campaign/1.0";

/// Therapeutic modality track evaluated inside a multi-modality CraftBio campaign.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CampaignModality {
    SystemsBiology,
    SmallMolecule,
    BiologicPeptide,
    OligoCrispr,
}

impl CampaignModality {
    #[must_use]
    pub const fn label(self) -> &'static str {
        match self {
            Self::SystemsBiology => "Systems Biology & Target",
            Self::SmallMolecule => "Small Molecule",
            Self::BiologicPeptide => "Biologic / Peptide / NRP",
            Self::OligoCrispr => "Oligo / siRNA / ASO / CRISPR",
        }
    }
}

/// One node in the reproducible `.craftcampaign.json` execution DAG.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CampaignStepSpec {
    pub step_id: String,
    pub capability_id: String,
    pub modality: CampaignModality,
    pub description: String,
    #[serde(default)]
    pub args: Vec<String>,
    #[serde(default)]
    pub depends_on: Vec<String>,
}

/// Portable `.craftcampaign.json` specification tying one `BiologicalContext v2` and TPP to
/// parallel modality tracks across public & private CraftBio tools.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CraftCampaignSpec {
    #[serde(default = "default_campaign_schema")]
    pub schema_version: String,
    pub campaign_id: String,
    pub title: String,
    pub target_symbol: String,
    #[serde(default)]
    pub lead_smiles: Option<String>,
    #[serde(default)]
    pub construct_tag: Option<String>,
    #[serde(default)]
    pub tpp_notes: String,
    pub biological_context: BiologicalContext,
    pub steps: Vec<CampaignStepSpec>,
}

fn default_campaign_schema() -> String {
    CAMPAIGN_SCHEMA_VERSION.to_string()
}

impl CraftCampaignSpec {
    /// Construct a standard multi-modality campaign DAG comparing Small Molecule, Biologic/Peptide,
    /// and Oligo/CRISPR tracks against the same target and `BiologicalContext v2`.
    /// Note: `{context_json}` placeholder in `args` is resolved by `craftbiod campaign run` to the
    /// persisted campaign context JSON path inside the run output directory.
    #[must_use]
    pub fn build_default_multimodal(
        campaign_id: impl Into<String>,
        title: impl Into<String>,
        target_symbol: impl Into<String>,
        lead_smiles: Option<String>,
        construct_tag: Option<String>,
        biological_context: BiologicalContext,
    ) -> Self {
        let tgt = target_symbol.into().trim().to_ascii_uppercase();
        let mut steps = Vec::new();

        steps.push(CampaignStepSpec {
            step_id: "struct_target_dossier".to_string(),
            capability_id: "biomolcraft.kb_annotate".to_string(),
            modality: CampaignModality::BiologicPeptide,
            description: format!("3D structural target dossier & developability alerts for {tgt}"),
            args: vec![
                "--symbol".to_string(),
                tgt.clone(),
                "--context-json".to_string(),
                "{context_json}".to_string(),
            ],
            depends_on: Vec::new(),
        });

        steps.push(CampaignStepSpec {
            step_id: "dock_selectivity_brief".to_string(),
            capability_id: "dockcraft.kb_brief".to_string(),
            modality: CampaignModality::SmallMolecule,
            description: format!(
                "Phenotype-anchored organ anti-target selectivity brief for {tgt}"
            ),
            args: vec![
                "--target".to_string(),
                tgt.clone(),
                "--context-json".to_string(),
                "{context_json}".to_string(),
            ],
            depends_on: vec!["struct_target_dossier".to_string()],
        });

        if let Some(ref smi) = lead_smiles {
            steps.push(CampaignStepSpec {
                step_id: "chem_analog_radar".to_string(),
                capability_id: "chemcraft.kb_radar".to_string(),
                modality: CampaignModality::SmallMolecule,
                description: format!(
                    "KB Analog, Failure-Mode & Activity-Cliff Radar for {tgt} lead"
                ),
                args: vec![
                    "--smiles".to_string(),
                    smi.clone(),
                    "--target".to_string(),
                    tgt.clone(),
                ],
                depends_on: vec!["dock_selectivity_brief".to_string()],
            });
            steps.push(CampaignStepSpec {
                step_id: "admet_pk_calibration".to_string(),
                capability_id: "admetcraft.kb_calibrate".to_string(),
                modality: CampaignModality::SmallMolecule,
                description: format!(
                    "ADMET/QSAR evaluation calibrated with clinical PK anchors & comorbidity modifiers for {tgt}"
                ),
                args: vec![
                    "--smiles".to_string(),
                    smi.clone(),
                    "--target".to_string(),
                    tgt.clone(),
                    "--context-json".to_string(),
                    "{context_json}".to_string(),
                ],
                depends_on: vec!["chem_analog_radar".to_string()],
            });
        }

        steps.push(CampaignStepSpec {
            step_id: "seq_oligo_target_brief".to_string(),
            capability_id: "seqcraft.kb_target".to_string(),
            modality: CampaignModality::OligoCrispr,
            description: format!("Species/ortholog & isoform guidance for {tgt} siRNA/ASO/CRISPR"),
            args: vec![
                "--symbol".to_string(),
                tgt.clone(),
                "--context-json".to_string(),
                "{context_json}".to_string(),
            ],
            depends_on: Vec::new(),
        });

        let tag = construct_tag.clone().unwrap_or_else(|| tgt.clone());
        steps.push(CampaignStepSpec {
            step_id: "gene_wetlab_precedents".to_string(),
            capability_id: "genecraft.kb_precedents".to_string(),
            modality: CampaignModality::BiologicPeptide,
            description: format!("Layer 2/1 wet-lab construct & expression precedents for '{tag}'"),
            args: vec![
                "--tag".to_string(),
                tag,
                "--context-json".to_string(),
                "{context_json}".to_string(),
            ],
            depends_on: vec!["struct_target_dossier".to_string()],
        });

        Self {
            schema_version: CAMPAIGN_SCHEMA_VERSION.to_string(),
            campaign_id: campaign_id.into(),
            title: title.into(),
            target_symbol: tgt,
            lead_smiles,
            construct_tag,
            tpp_notes: "Multi-modality comparative translational evaluation anchored to BiologicalContext v2."
                .to_string(),
            biological_context,
            steps,
        }
    }

    /// Validate step uniqueness, dependency existence, and DAG acyclicity, returning a
    /// deterministic topological execution order of indices into `self.steps`.
    pub fn topological_order(&self) -> Result<Vec<usize>, KbError> {
        let mut idx_by_id: BTreeMap<&str, usize> = BTreeMap::new();
        for (idx, st) in self.steps.iter().enumerate() {
            if st.step_id.trim().is_empty() {
                return Err(KbError::Schema(
                    "campaign step has empty step_id".to_string(),
                ));
            }
            if idx_by_id.insert(st.step_id.as_str(), idx).is_some() {
                return Err(KbError::Schema(format!(
                    "duplicate campaign step_id '{}'",
                    st.step_id
                )));
            }
        }

        let n = self.steps.len();
        let mut indegree = vec![0usize; n];
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (idx, st) in self.steps.iter().enumerate() {
            let mut seen_deps = BTreeSet::new();
            for dep in &st.depends_on {
                let Some(&dep_idx) = idx_by_id.get(dep.as_str()) else {
                    return Err(KbError::Schema(format!(
                        "step '{}' depends on unknown step '{dep}'",
                        st.step_id
                    )));
                };
                if dep_idx == idx {
                    return Err(KbError::Schema(format!(
                        "step '{}' cannot depend on itself",
                        st.step_id
                    )));
                }
                if seen_deps.insert(dep_idx) {
                    adj[dep_idx].push(idx);
                    indegree[idx] += 1;
                }
            }
        }

        let mut queue: VecDeque<usize> = VecDeque::new();
        for (i, &deg) in indegree.iter().enumerate() {
            if deg == 0 {
                queue.push_back(i);
            }
        }
        let mut order = Vec::with_capacity(n);
        while let Some(u) = queue.pop_front() {
            order.push(u);
            for &v in &adj[u] {
                indegree[v] = indegree[v].saturating_sub(1);
                if indegree[v] == 0 {
                    queue.push_back(v);
                }
            }
        }
        if order.len() != n {
            return Err(KbError::Schema(
                "campaign DAG contains a dependency cycle".to_string(),
            ));
        }
        Ok(order)
    }

    /// Deterministic SHA-256 digest of the canonicalized campaign specification.
    pub fn spec_sha256(&self) -> Result<String, KbError> {
        let bytes = serde_json::to_vec(self)?;
        Ok(sha256_hex(&bytes))
    }
}

/// Execution outcome and cryptographic chain link for one campaign step.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CampaignStepOutcome {
    pub step_id: String,
    pub capability_id: String,
    pub modality: CampaignModality,
    pub description: String,
    pub status: String,
    pub exit_code: Option<i32>,
    pub output_sha256: String,
    pub chain_sha256: String,
    pub summary_json: serde_json::Value,
    #[serde(default)]
    pub error_message: Option<String>,
}

/// Complete auditable execution report for a multi-modality `.craftcampaign.json` run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CampaignExecutionReport {
    pub schema_version: String,
    pub campaign_id: String,
    pub title: String,
    pub executed_utc: String,
    pub target_symbol: String,
    #[serde(default)]
    pub lead_smiles: Option<String>,
    pub tpp_notes: String,
    pub context_banner: String,
    pub context_policy: ContextAnalysisPolicy,
    pub mounted_packs: Vec<KbPackManifest>,
    pub has_private_overlay: bool,
    pub external_network_allowed: bool,
    pub spec_sha256: String,
    pub final_chain_sha256: String,
    pub entity_evidence: EntityEvidenceStack,
    pub steps: Vec<CampaignStepOutcome>,
}

/// Compute the next SHA-256 link in the campaign provenance chain.
#[must_use]
pub fn advance_provenance_chain(prev_chain: &str, step_id: &str, output_sha256: &str) -> String {
    let payload = format!("{prev_chain}|{step_id}|{output_sha256}");
    sha256_hex(payload.as_bytes())
}

/// Compute the initial chain root from `spec_sha256` and every mounted KB pack's `source_sha256`.
#[must_use]
pub fn initial_provenance_chain(spec_sha256: &str, mounted_packs: &[KbPackManifest]) -> String {
    let mut seed = format!("craftbio-chain/1.0|{spec_sha256}");
    for m in mounted_packs {
        let _ = write!(seed, "|{}:{}", m.pack_id, m.source_sha256);
    }
    sha256_hex(seed.as_bytes())
}

impl CampaignExecutionReport {
    /// Verify the entire SHA-256 cryptographic provenance chain from mounted KB packs + spec
    /// through every executed step output to `final_chain_sha256`.
    #[must_use]
    pub fn verify_provenance_chain(&self) -> bool {
        let mut cursor = initial_provenance_chain(&self.spec_sha256, &self.mounted_packs);
        for st in &self.steps {
            cursor = advance_provenance_chain(&cursor, &st.step_id, &st.output_sha256);
            if cursor != st.chain_sha256 {
                return false;
            }
        }
        cursor == self.final_chain_sha256
    }
}

/// Render a clean, auditable Markdown translational dossier for a completed campaign.
#[must_use]
pub fn render_translational_dossier_markdown(report: &CampaignExecutionReport) -> String {
    let mut md = String::with_capacity(8192);
    let _ = writeln!(
        md,
        "# CraftBio Translational Campaign Dossier — {}\n",
        report.title
    );
    let _ = writeln!(md, "- **Campaign ID:** `{}`", report.campaign_id);
    let _ = writeln!(md, "- **Target:** `{}`", report.target_symbol);
    if let Some(ref smi) = report.lead_smiles {
        let _ = writeln!(md, "- **Lead SMILES:** `{smi}`");
    }
    let _ = writeln!(md, "- **Executed (UTC):** `{}`", report.executed_utc);
    let _ = writeln!(md, "- **Biological Context v2:** {}", report.context_banner);
    let _ = writeln!(
        md,
        "- **Privacy Boundary:** `has_private_overlay={}` · `external_network_allowed={}`",
        report.has_private_overlay, report.external_network_allowed
    );
    let _ = writeln!(
        md,
        "- **Cryptographic Provenance Chain:** `spec_sha256={}` → `final_chain_sha256={}` (verified=`{}`)\n",
        report.spec_sha256.chars().take(16).collect::<String>(),
        report
            .final_chain_sha256
            .chars()
            .take(16)
            .collect::<String>(),
        report.verify_provenance_chain()
    );

    let _ = writeln!(md, "## 1. Mounted Knowledge Base Layers\n");
    let _ = writeln!(
        md,
        "| Pack ID | Layer | Data Tier | IP Tier | Studies | Signatures | Measurements | PK Anchors |"
    );
    let _ = writeln!(
        md,
        "| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: |"
    );
    for m in &report.mounted_packs {
        let _ = writeln!(
            md,
            "| `{}` | {} | `{:?}` | `{:?}` | {} | {} | {} | {} |",
            m.pack_id,
            m.layer.label(),
            m.data_tier,
            m.ip_tier,
            m.study_count,
            m.signature_count,
            m.measurement_count,
            m.pk_benchmark_count
        );
    }

    let _ = writeln!(
        md,
        "\n## 2. Context-Dependent Guardrails (`BiologicalContext v2`)\n"
    );
    if report.context_policy.preanalytical_guardrails.is_empty() {
        let _ = writeln!(md, "- All pre-analytical and model guardrails passed.");
    } else {
        for g in &report.context_policy.preanalytical_guardrails {
            let _ = writeln!(
                md,
                "- **[{:?}] `{}`** — {}: {}",
                g.severity, g.code, g.title, g.detail
            );
        }
    }

    let _ = writeln!(
        md,
        "\n## 3. Target Evidence Stack (`{}`)\n",
        report.target_symbol
    );
    if report.entity_evidence.hits.is_empty() {
        let _ = writeln!(
            md,
            "- No signature hits recorded in mounted L1/L2 overlays."
        );
    } else {
        let _ = writeln!(
            md,
            "| Layer | Study ID | Species | Organ / Matrix | Direction | Effect | Source |"
        );
        let _ = writeln!(md, "| :--- | :--- | :--- | :--- | :---: | ---: | :--- |");
        for h in &report.entity_evidence.hits {
            let _ = writeln!(
                md,
                "| {} | `{}` | {} | {} ({}) | `{:?}` | {:.2} | `{}` |",
                h.layer.label(),
                h.study_id,
                h.species_label,
                h.organ_name,
                h.specimen_class.english_label(),
                h.direction,
                h.effect_size,
                h.source_ref
            );
        }
    }
    if !report.entity_evidence.conflicts.is_empty() {
        let _ = writeln!(md, "\n### Cross-Study Conflicts");
        for c in &report.entity_evidence.conflicts {
            let _ = writeln!(md, "- **{}**: {}", c.entity_symbol, c.reason);
        }
    }

    let _ = writeln!(
        md,
        "\n## 4. Multi-Modality Execution & Cryptographic Audit Trail\n"
    );
    let _ = writeln!(
        md,
        "| Step ID | Modality | Capability | Status | Output SHA-256 (12) | Chain SHA-256 (12) |"
    );
    let _ = writeln!(md, "| :--- | :--- | :--- | :---: | :--- | :--- |");
    for st in &report.steps {
        let out_short: String = st.output_sha256.chars().take(12).collect();
        let ch_short: String = st.chain_sha256.chars().take(12).collect();
        let _ = writeln!(
            md,
            "| `{}` | {} | `{}` | **{}** | `{}` | `{}` |",
            st.step_id,
            st.modality.label(),
            st.capability_id,
            st.status,
            out_short,
            ch_short
        );
    }
    md
}

/// Render a self-contained, offline, XSS-safe HTML Translational Campaign Dossier.
#[must_use]
pub fn render_translational_dossier_html(report: &CampaignExecutionReport) -> String {
    let mut html = String::with_capacity(12_288);
    let title_esc = escape_markup(&report.title);
    let cid_esc = escape_markup(&report.campaign_id);
    let tgt_esc = escape_markup(&report.target_symbol);
    let banner_esc = escape_markup(&report.context_banner);
    let chain_ok = report.verify_provenance_chain();
    let chain_badge = if chain_ok {
        r#"<span class="pill ok">SHA-256 Chain VERIFIED</span>"#
    } else {
        r#"<span class="pill err">SHA-256 Chain MISMATCH</span>"#
    };
    let priv_badge = if report.has_private_overlay {
        r#"<span class="pill warn">L2 PRIVATE · EXTERNAL NETWORK LOCKED</span>"#
    } else {
        r#"<span class="pill ok">PUBLIC-ONLY LAYERS</span>"#
    };

    let _ = writeln!(
        html,
        r##"<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>CraftBio Translational Dossier — {title_esc}</title>
<style>
  body {{ font-family: Inter, system-ui, -apple-system, sans-serif; margin: 0; background: #f8fafc; color: #0f172a; line-height: 1.5; }}
  header {{ background: #0f172a; color: #f8fafc; padding: 24px 36px; border-bottom: 4px solid #0d9488; }}
  header h1 {{ margin: 0 0 6px 0; font-size: 22px; }}
  header .sub {{ color: #cbd5e1; font-size: 13px; }}
  main {{ max-width: 1180px; margin: 24px auto; padding: 0 24px 48px; }}
  .card {{ background: #ffffff; border: 1px solid #e2e8f0; border-radius: 10px; padding: 18px 22px; margin-bottom: 18px; }}
  h2 {{ margin-top: 0; font-size: 16px; border-bottom: 1px solid #e2e8f0; padding-bottom: 6px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 13px; }}
  th, td {{ text-align: left; padding: 8px 10px; border-bottom: 1px solid #e2e8f0; vertical-align: top; }}
  th {{ background: #f1f5f9; font-weight: 700; }}
  code {{ background: #f1f5f9; padding: 2px 5px; border-radius: 4px; font-size: 12px; }}
  .pill {{ display: inline-block; padding: 3px 10px; border-radius: 999px; font-size: 11px; font-weight: 700; margin-right: 8px; margin-top: 8px; }}
  .pill.ok {{ background: #dcfce7; color: #166534; }}
  .pill.warn {{ background: #fef3c7; color: #92400e; }}
  .pill.err {{ background: #fee2e2; color: #991b1b; }}
  .pill.info {{ background: #e0f2fe; color: #075985; }}
  pre {{ background: #0f172a; color: #e2e8f0; padding: 12px; border-radius: 8px; overflow-x: auto; font-size: 11.5px; max-height: 260px; }}
</style>
</head>
<body>
<header>
  <h1>CraftBio v3 Translational Campaign Dossier · {title_esc}</h1>
  <div class="sub">Campaign: <code>{cid_esc}</code> · Target: <code>{tgt_esc}</code> · Executed: <code>{}</code></div>
  <div class="sub" style="margin-top:4px;">Context: {banner_esc}</div>
  <div>{chain_badge}{priv_badge}</div>
</header>
<main>"##,
        escape_markup(&report.executed_utc)
    );

    // Guardrails card
    let _ = writeln!(
        html,
        r#"  <section class="card"><h2>1. BiologicalContext v2 Policy &amp; Pre-Analytical Guardrails</h2>"#
    );
    if report.context_policy.preanalytical_guardrails.is_empty() {
        let _ = writeln!(
            html,
            "<p>All pre-analytical and model guardrails passed cleanly.</p>"
        );
    } else {
        let _ = writeln!(html, "<ul>");
        for g in &report.context_policy.preanalytical_guardrails {
            let cls = match g.severity {
                GuardrailSeverity::Blocking => "err",
                GuardrailSeverity::Warning => "warn",
                GuardrailSeverity::Info => "info",
            };
            let _ = writeln!(
                html,
                r#"<li><span class="pill {cls}">{}</span> <strong>{}</strong>: {}</li>"#,
                escape_markup(&g.code),
                escape_markup(&g.title),
                escape_markup(&g.detail)
            );
        }
        let _ = writeln!(html, "</ul>");
    }
    let _ = writeln!(html, "  </section>");

    // Mounted KB layers
    let _ = writeln!(
        html,
        r#"  <section class="card"><h2>2. Mounted Knowledge Base Layers (L0 + L1 + L2)</h2>
  <table><thead><tr><th>Pack ID</th><th>Layer</th><th>Data Tier</th><th>IP Tier</th><th>Studies</th><th>Signatures</th><th>Assays</th><th>PK Anchors</th></tr></thead><tbody>"#
    );
    for m in &report.mounted_packs {
        let _ = writeln!(
            html,
            "<tr><td><code>{}</code></td><td>{}</td><td><code>{:?}</code></td><td><code>{:?}</code></td><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>",
            escape_markup(&m.pack_id),
            escape_markup(m.layer.label()),
            m.data_tier,
            m.ip_tier,
            m.study_count,
            m.signature_count,
            m.measurement_count,
            m.pk_benchmark_count
        );
    }
    let _ = writeln!(html, "  </tbody></table></section>");

    // Multi-modality steps & cryptographic chain
    let _ = writeln!(
        html,
        r#"  <section class="card"><h2>3. Multi-Modality Execution Matrix &amp; Cryptographic Chain</h2>
  <p>Spec SHA-256: <code>{}</code> · Final Chain SHA-256: <code>{}</code></p>
  <table><thead><tr><th>Step</th><th>Modality</th><th>Capability</th><th>Status</th><th>Output SHA-256</th><th>Chain SHA-256</th></tr></thead><tbody>"#,
        escape_markup(&report.spec_sha256),
        escape_markup(&report.final_chain_sha256)
    );
    for st in &report.steps {
        let pill_cls = if st.status == "ok" {
            "ok"
        } else if st.status == "blocked_privacy" {
            "warn"
        } else {
            "err"
        };
        let _ = writeln!(
            html,
            r#"<tr><td><code>{}</code><br/><small>{}</small></td><td>{}</td><td><code>{}</code></td><td><span class="pill {pill_cls}">{}</span></td><td><code>{}</code></td><td><code>{}</code></td></tr>"#,
            escape_markup(&st.step_id),
            escape_markup(&st.description),
            escape_markup(st.modality.label()),
            escape_markup(&st.capability_id),
            escape_markup(&st.status),
            escape_markup(&st.output_sha256.chars().take(16).collect::<String>()),
            escape_markup(&st.chain_sha256.chars().take(16).collect::<String>())
        );
    }
    let _ = writeln!(html, "  </tbody></table></section>");

    // Step JSON details
    let _ = writeln!(
        html,
        r#"  <section class="card"><h2>4. Structured Step Outputs</h2>"#
    );
    for st in &report.steps {
        let pretty =
            serde_json::to_string_pretty(&st.summary_json).unwrap_or_else(|_| "{}".to_string());
        let clipped: String = if pretty.chars().count() > 2500 {
            format!(
                "{}…\n[truncated in HTML preview; see campaign_report.json]",
                pretty.chars().take(2500).collect::<String>()
            )
        } else {
            pretty
        };
        let _ = writeln!(
            html,
            "<h3><code>{}</code> ({})</h3><pre>{}</pre>",
            escape_markup(&st.step_id),
            escape_markup(&st.capability_id),
            escape_markup(&clipped)
        );
    }
    let _ = writeln!(html, "  </section>\n</main>\n</body>\n</html>");
    html
}
