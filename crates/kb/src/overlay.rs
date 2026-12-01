//! Multi-layer Knowledge Base mount (`Layer 0 + Layer 1 + Layer 2`), conflict detection,
//! human comorbidity specificity scoring, and animal <-> human translational concordance.

use std::collections::{BTreeMap, BTreeSet};

use craftbio_compute::{DataTier, IpTier};
use serde::{Deserialize, Serialize};

use crate::context::{BiologicalContext, ComorbidityRole, SpecimenClass, SubjectProfile};
use crate::pack::{KbError, assert_pack_allowed_for_network};
use crate::rules::evaluate_context_rules;
use crate::schema::{
    AssayMeasurement, EffectDirection, KbLayer, KbPack, KbPackManifest, PkClinicalBenchmark,
    SignatureEntry, StudyRecord,
};

/// Single entity evidence hit resolved across mounted KB layers with full study context.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EntityEvidenceHit {
    pub layer: KbLayer,
    pub pack_id: String,
    pub study_id: String,
    pub study_title: String,
    pub contrast_name: String,
    pub species_label: String,
    pub specimen_class: SpecimenClass,
    pub organ_name: String,
    pub platform_label: String,
    pub effect_size: f64,
    pub effect_metric: String,
    pub direction: EffectDirection,
    pub fdr: Option<f64>,
    pub source_ref: String,
    pub data_tier: DataTier,
    pub ip_tier: IpTier,
}

/// Explicit cross-layer or cross-protocol discrepancy alert (never silently overwritten).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct EvidenceConflictAlert {
    pub entity_symbol: String,
    pub reason: String,
    pub study_a: String,
    pub study_b: String,
}

/// Full multi-layer evidence stack returned for one biological entity (gene, protein, metabolite).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EntityEvidenceStack {
    pub entity_symbol: String,
    pub hits: Vec<EntityEvidenceHit>,
    pub assays: Vec<AssayMeasurement>,
    pub pk_benchmarks: Vec<PkClinicalBenchmark>,
    pub conflicts: Vec<EvidenceConflictAlert>,
}

/// Classification of a candidate hit relative to declared human comorbidities.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ComorbiditySpecificity {
    SpecificToPrimaryDisease,
    SharedWithAdjustedComorbidity,
    PotentialUnadjustedConfounder,
}

/// Comorbidity specificity evaluation for one entity in a human contrast.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ComorbiditySpecificityEntry {
    pub entity_symbol: String,
    pub classification: ComorbiditySpecificity,
    pub matched_comorbidities: Vec<String>,
    pub supporting_study_ids: Vec<String>,
}

/// Concordance category comparing one entity between a preclinical animal study and a human cohort.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ConcordanceKind {
    ConcordantUp,
    ConcordantDown,
    SpeciesDiscordant,
    AnimalOnly,
    HumanOnly,
}

/// Per-entity animal <-> human translational comparison row.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TranslationalEntityRow {
    pub entity_symbol: String,
    pub concordance: ConcordanceKind,
    pub animal_effect: Option<f64>,
    pub human_effect: Option<f64>,
}

/// Translational concordance report between a preclinical model study and a human study in KB.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TranslationalConcordanceReport {
    pub animal_study_id: String,
    pub human_study_id: String,
    pub animal_banner: String,
    pub human_banner: String,
    pub matrix_class_match: bool,
    pub organ_match: bool,
    pub concordant_up: usize,
    pub concordant_down: usize,
    pub species_discordant: usize,
    pub concordance_ratio: f64,
    pub model_caveats: Vec<String>,
    pub rows: Vec<TranslationalEntityRow>,
}

/// In-memory multi-layer KB view combining Layer 0 + Layer 1[] + Layer 2[] packs.
#[derive(Debug, Default, Clone)]
pub struct LayeredKb {
    manifests: Vec<KbPackManifest>,
    studies: BTreeMap<String, (String, StudyRecord)>,
    signatures_by_entity: BTreeMap<String, Vec<(String, SignatureEntry)>>,
    signatures_by_study: BTreeMap<String, Vec<SignatureEntry>>,
    assays_by_target: BTreeMap<String, Vec<AssayMeasurement>>,
    pk_by_target: BTreeMap<String, Vec<PkClinicalBenchmark>>,
    all_measurements: Vec<AssayMeasurement>,
    all_pk_benchmarks: Vec<PkClinicalBenchmark>,
}

impl LayeredKb {
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Mount a verified [`KbPack`] into the layered stack without overwriting lower layers.
    pub fn mount_pack(&mut self, pack: KbPack) {
        let pack_id = pack.manifest.pack_id.clone();
        self.manifests.push(pack.manifest);
        for st in pack.studies {
            self.studies
                .insert(st.study_id.clone(), (pack_id.clone(), st));
        }
        for sig in pack.signatures {
            let sym_key = sig.entity_symbol.trim().to_ascii_uppercase();
            self.signatures_by_entity
                .entry(sym_key)
                .or_default()
                .push((pack_id.clone(), sig.clone()));
            self.signatures_by_study
                .entry(sig.study_id.clone())
                .or_default()
                .push(sig);
        }
        for m in pack.measurements {
            self.all_measurements.push(m.clone());
            if let Some(ref tgt) = m.target_symbol {
                self.assays_by_target
                    .entry(tgt.trim().to_ascii_uppercase())
                    .or_default()
                    .push(m);
            }
        }
        for pk in pack.pk_benchmarks {
            self.all_pk_benchmarks.push(pk.clone());
            if let Some(ref tgt) = pk.target_symbol {
                self.pk_by_target
                    .entry(tgt.trim().to_ascii_uppercase())
                    .or_default()
                    .push(pk);
            }
        }
    }

    #[must_use]
    pub fn manifests(&self) -> &[KbPackManifest] {
        &self.manifests
    }

    #[must_use]
    pub fn study_count(&self) -> usize {
        self.studies.len()
    }

    #[must_use]
    pub fn studies(&self) -> Vec<&StudyRecord> {
        self.studies.values().map(|(_, st)| st).collect()
    }

    #[must_use]
    pub fn all_measurements(&self) -> &[AssayMeasurement] {
        &self.all_measurements
    }

    #[must_use]
    pub fn all_pk_benchmarks(&self) -> &[PkClinicalBenchmark] {
        &self.all_pk_benchmarks
    }

    #[must_use]
    pub fn has_private_overlay(&self) -> bool {
        self.manifests.iter().any(|m| {
            m.layer == KbLayer::Layer2PrivateOverlay
                || m.ip_tier == IpTier::Confidential
                || m.data_tier != DataTier::PublicOnly
        })
    }

    /// Guard external network calls: refuses if any mounted pack violates public-only constraints.
    pub fn assert_external_network_safe(&self) -> Result<(), KbError> {
        for m in &self.manifests {
            assert_pack_allowed_for_network(m)?;
        }
        Ok(())
    }

    /// Query all evidence stacked across Layer 2 > Layer 1 > Layer 0 for `entity_symbol`,
    /// flagging directional or matrix/protocol conflicts automatically.
    #[must_use]
    pub fn query_entity_evidence(&self, entity_symbol: &str) -> EntityEvidenceStack {
        let key = entity_symbol.trim().to_ascii_uppercase();
        let mut hits = Vec::new();
        if let Some(entries) = self.signatures_by_entity.get(&key) {
            for (pack_id, sig) in entries {
                if let Some((_, st)) = self.studies.get(&sig.study_id) {
                    hits.push(EntityEvidenceHit {
                        layer: st.layer,
                        pack_id: pack_id.clone(),
                        study_id: st.study_id.clone(),
                        study_title: st.title.clone(),
                        contrast_name: st.contrast_name.clone(),
                        species_label: st.context.subject.species_label().to_string(),
                        specimen_class: st.context.specimen.specimen_class,
                        organ_name: st.context.specimen.organ_name.clone(),
                        platform_label: st.context.technique.platform.english_label().to_string(),
                        effect_size: sig.effect_size,
                        effect_metric: sig.effect_metric.clone(),
                        direction: sig.direction,
                        fdr: sig.fdr,
                        source_ref: st.evidence.source_ref.clone(),
                        data_tier: st.evidence.data_tier,
                        ip_tier: st.evidence.ip_tier,
                    });
                }
            }
        }
        // Sort by Layer precedence descending (L2 > L1 > L0), then by |effect_size| descending.
        hits.sort_by(|a, b| {
            b.layer
                .precedence_rank()
                .cmp(&a.layer.precedence_rank())
                .then_with(|| b.effect_size.abs().total_cmp(&a.effect_size.abs()))
        });

        let mut conflicts = Vec::new();
        for i in 0..hits.len() {
            for j in (i + 1)..hits.len() {
                let a = &hits[i];
                let b = &hits[j];
                let opposite = matches!(
                    (a.direction, b.direction),
                    (EffectDirection::Up, EffectDirection::Down)
                        | (EffectDirection::Down, EffectDirection::Up)
                );
                if opposite && a.organ_name.eq_ignore_ascii_case(&b.organ_name) {
                    conflicts.push(EvidenceConflictAlert {
                        entity_symbol: key.clone(),
                        reason: format!(
                            "Opposite direction in '{}' ({:?} in {} [{}] vs {:?} in {} [{}])",
                            a.organ_name,
                            a.direction,
                            a.study_id,
                            a.specimen_class.english_label(),
                            b.direction,
                            b.study_id,
                            b.specimen_class.english_label()
                        ),
                        study_a: a.study_id.clone(),
                        study_b: b.study_id.clone(),
                    });
                }
            }
        }

        let assays = self.assays_by_target.get(&key).cloned().unwrap_or_default();
        let pk_benchmarks = self.pk_by_target.get(&key).cloned().unwrap_or_default();

        EntityEvidenceStack {
            entity_symbol: key,
            hits,
            assays,
            pk_benchmarks,
            conflicts,
        }
    }

    /// Score candidate entities against mounted KB signatures for every comorbidity declared in
    /// a human `BiologicalContext` (PathCraft v2 Comorbidity Specificity Score).
    #[must_use]
    pub fn evaluate_comorbidity_specificity(
        &self,
        entity_symbols: &[&str],
        human_ctx: &BiologicalContext,
    ) -> Vec<ComorbiditySpecificityEntry> {
        let SubjectProfile::Human(human) = &human_ctx.subject else {
            return entity_symbols
                .iter()
                .map(|s| ComorbiditySpecificityEntry {
                    entity_symbol: s.trim().to_ascii_uppercase(),
                    classification: ComorbiditySpecificity::SpecificToPrimaryDisease,
                    matched_comorbidities: Vec::new(),
                    supporting_study_ids: Vec::new(),
                })
                .collect();
        };

        // Map each declared non-excluded comorbidity name -> adjusted flag
        let active_comorbs: Vec<(String, bool)> = human
            .comorbidities
            .iter()
            .filter(|c| c.role != ComorbidityRole::Excluded)
            .map(|c| (c.name.to_ascii_lowercase(), c.adjusted_in_model))
            .collect();

        let mut out = Vec::with_capacity(entity_symbols.len());
        for raw_sym in entity_symbols {
            let sym = raw_sym.trim().to_ascii_uppercase();
            let mut matched = BTreeSet::new();
            let mut study_ids = BTreeSet::new();
            let mut has_unadjusted = false;

            if let Some(entries) = self.signatures_by_entity.get(&sym) {
                for (_, sig) in entries {
                    if sig.direction == EffectDirection::Unchanged {
                        continue;
                    }
                    if let Some((_, st)) = self.studies.get(&sig.study_id)
                        && let SubjectProfile::Human(ref st_h) = st.context.subject
                    {
                        let st_disease = st_h.primary_disease.name.to_ascii_lowercase();
                        for (cname, is_adj) in &active_comorbs {
                            if st_disease.contains(cname.as_str())
                                || cname.contains(st_disease.as_str())
                            {
                                matched.insert(st_h.primary_disease.name.clone());
                                study_ids.insert(st.study_id.clone());
                                if !is_adj {
                                    has_unadjusted = true;
                                }
                            }
                        }
                    }
                }
            }

            let classification = if matched.is_empty() {
                ComorbiditySpecificity::SpecificToPrimaryDisease
            } else if has_unadjusted {
                ComorbiditySpecificity::PotentialUnadjustedConfounder
            } else {
                ComorbiditySpecificity::SharedWithAdjustedComorbidity
            };

            out.push(ComorbiditySpecificityEntry {
                entity_symbol: sym,
                classification,
                matched_comorbidities: matched.into_iter().collect(),
                supporting_study_ids: study_ids.into_iter().collect(),
            });
        }
        out
    }

    /// Compare a mounted animal study against a mounted human study, accounting for specimen matrix,
    /// organ equivalence, and pre-analytical/strain caveats (`PathCraft v2` Translational Concordance).
    pub fn compute_translational_concordance(
        &self,
        animal_study_id: &str,
        human_study_id: &str,
    ) -> Result<TranslationalConcordanceReport, KbError> {
        let (_, animal_st) = self.studies.get(animal_study_id).ok_or_else(|| {
            KbError::Schema(format!("animal study '{animal_study_id}' not found in KB"))
        })?;
        let (_, human_st) = self.studies.get(human_study_id).ok_or_else(|| {
            KbError::Schema(format!("human study '{human_study_id}' not found in KB"))
        })?;

        let animal_sigs = self
            .signatures_by_study
            .get(animal_study_id)
            .cloned()
            .unwrap_or_default();
        let human_sigs = self
            .signatures_by_study
            .get(human_study_id)
            .cloned()
            .unwrap_or_default();

        let mut animal_map: BTreeMap<String, &SignatureEntry> = BTreeMap::new();
        for s in &animal_sigs {
            animal_map.insert(s.entity_symbol.trim().to_ascii_uppercase(), s);
        }
        let mut human_map: BTreeMap<String, &SignatureEntry> = BTreeMap::new();
        for s in &human_sigs {
            human_map.insert(s.entity_symbol.trim().to_ascii_uppercase(), s);
        }

        let mut all_syms: BTreeSet<String> = BTreeSet::new();
        all_syms.extend(animal_map.keys().cloned());
        all_syms.extend(human_map.keys().cloned());

        let mut rows = Vec::new();
        let mut concordant_up = 0usize;
        let mut concordant_down = 0usize;
        let mut species_discordant = 0usize;

        for sym in all_syms {
            match (animal_map.get(&sym), human_map.get(&sym)) {
                (Some(a), Some(h)) => {
                    let kind = match (a.direction, h.direction) {
                        (EffectDirection::Up, EffectDirection::Up) => {
                            concordant_up += 1;
                            ConcordanceKind::ConcordantUp
                        }
                        (EffectDirection::Down, EffectDirection::Down) => {
                            concordant_down += 1;
                            ConcordanceKind::ConcordantDown
                        }
                        (EffectDirection::Up, EffectDirection::Down)
                        | (EffectDirection::Down, EffectDirection::Up) => {
                            species_discordant += 1;
                            ConcordanceKind::SpeciesDiscordant
                        }
                        _ => ConcordanceKind::SpeciesDiscordant,
                    };
                    rows.push(TranslationalEntityRow {
                        entity_symbol: sym,
                        concordance: kind,
                        animal_effect: Some(a.effect_size),
                        human_effect: Some(h.effect_size),
                    });
                }
                (Some(a), None) => rows.push(TranslationalEntityRow {
                    entity_symbol: sym,
                    concordance: ConcordanceKind::AnimalOnly,
                    animal_effect: Some(a.effect_size),
                    human_effect: None,
                }),
                (None, Some(h)) => rows.push(TranslationalEntityRow {
                    entity_symbol: sym,
                    concordance: ConcordanceKind::HumanOnly,
                    animal_effect: None,
                    human_effect: Some(h.effect_size),
                }),
                (None, None) => {}
            }
        }

        let shared = concordant_up + concordant_down + species_discordant;
        let concordance_ratio = if shared == 0 {
            0.0
        } else {
            (concordant_up + concordant_down) as f64 / shared as f64
        };

        let matrix_class_match =
            animal_st.context.specimen.specimen_class == human_st.context.specimen.specimen_class;
        let organ_match = animal_st
            .context
            .specimen
            .organ_name
            .eq_ignore_ascii_case(&human_st.context.specimen.organ_name);

        let mut model_caveats = Vec::new();
        if !matrix_class_match {
            model_caveats.push(format!(
                "Matrix mismatch: animal '{}' vs human '{}'",
                animal_st.context.specimen.specimen_class.english_label(),
                human_st.context.specimen.specimen_class.english_label()
            ));
        }
        if !organ_match {
            model_caveats.push(format!(
                "Organ mismatch: animal '{}' vs human '{}'",
                animal_st.context.specimen.organ_name, human_st.context.specimen.organ_name
            ));
        }
        let animal_policy = evaluate_context_rules(&animal_st.context);
        for alert in animal_policy.preanalytical_guardrails {
            model_caveats.push(format!("[{}] {}", alert.code, alert.title));
        }

        Ok(TranslationalConcordanceReport {
            animal_study_id: animal_study_id.to_string(),
            human_study_id: human_study_id.to_string(),
            animal_banner: animal_st.context.figure_metadata_banner(),
            human_banner: human_st.context.figure_metadata_banner(),
            matrix_class_match,
            organ_match,
            concordant_up,
            concordant_down,
            species_discordant,
            concordance_ratio,
            model_caveats,
            rows,
        })
    }
}
