"""Common endpoint contract, modality registry, and WP-02 failed-model exclusion guards.

Invariants:
- // SCOPE-GUARD: Every assessment validates `(human_target, indication)` against WP-01
  `human_target_allowlist.json` and enforces `somatic_only=True` for editing/vector modalities.
- Hard exclusion of models that FAILED WP-02 on peptides (`admetcraft_qsar_peptide` and
  `seqcraft_solubility_peptide`) unless explicitly recalibrated and verified in WP-02.
- Every candidate x endpoint result MUST carry explicit `evidence_type`, `uncertainty`,
  `ad_status`, `abstain`, `verdict`, `reason`, and `provenance_sha256` (no opaque single score).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex

VALID_ENGINES: frozenset[str] = frozenset(
    {"deterministic_rule", "calibrated_model", "external_wrapper", "not_evaluated"}
)
VALID_EVIDENCE_TYPES: frozenset[str] = frozenset(
    {"computed", "predicted", "literature", "assumption"}
)
VALID_AD_STATUSES: frozenset[str] = frozenset(
    {"in_domain", "borderline", "out_of_domain", "unknown"}
)
VALID_VERDICTS: frozenset[str] = frozenset(
    {"pass", "flag", "fail", "abstain", "not_evaluated", "not_applicable"}
)
VALID_CALIBRATION_STATUSES: frozenset[str] = frozenset(
    {
        "calibrated_wp02",
        "conditional_wp02",
        "uncalibrated_pending_wp02",
        "not_evaluated",
        "excluded_wp02_fail",
    }
)


class ExcludedModelError(RuntimeError):
    """Raised when code attempts to invoke a model excluded due to confirmed WP-02 failure."""


class ContractViolationError(ValueError):
    """Raised when an EndpointResult violates WP-04 evidence/uncertainty/AD contract."""


# // SCOPE-GUARD: Models empirically proven to fail in WP-02 baseline on peptides.
EXCLUDED_WP02_FAIL_MODELS: dict[str, dict[str, Any]] = {
    "admetcraft_qsar_peptide": {
        "model": "admetcraft-cli 1.4.0 (admetcraft_tdc_v1.json v1.1.0)",
        "excluded_modality": "peptide",
        "wp02_tracks": ["admetcraft_peptide_domain_shift", "admetcraft_peptide_halflife_reg"],
        "wp02_evidence": (
            "bioavailability_ma ROC AUC=0.375, Brier=0.278, 100% native abstention; "
            "half_life_obach MAE=1.029 log10(h), Spearman rho=-0.143, 50% CI90 coverage vs 90% nominal, "
            "and 0% OOD abstention (38% InDomain / 62% Borderline)."
        ),
        "re_enable_requirement": "Peptide-specific QSAR training + OOD filter fix + passing WP-02 recalibration.",
    },
    "seqcraft_solubility_peptide": {
        "model": "seqcraft-cli 1.1.0 (analyze solubility_score_0_1)",
        "excluded_modality": "peptide",
        "wp02_tracks": ["seqcraft_peptide_solubility"],
        "wp02_evidence": (
            "ECE=0.335, Brier=0.245, F1=0.471, ROC AUC=0.686 on modified peptides because SeqCraft "
            "reads canonical linear amino acids only and ignores cyclization, D-aa, N-methylation, and lipidation."
        ),
        "re_enable_requirement": "Chemistry-aware peptide solubility model passing WP-02 anti-leakage benchmark.",
    },
}


def guard_against_excluded_model(model_key: str, modality: str) -> None:
    """// SCOPE-GUARD: Refuse invoking any WP-02 failed model on its excluded modality."""
    entry = EXCLUDED_WP02_FAIL_MODELS.get(model_key)
    if entry is None:
        return
    if entry["excluded_modality"] == "peptide" and (
        modality == "peptide" or modality.startswith("peptide_") or modality == "miniprotein"
    ):
        raise ExcludedModelError(
            f"BLOCKED [{model_key}]: {entry['model']} is excluded for modality '{modality}' due to "
            f"WP-02 failure ({entry['wp02_evidence']}). Requirement: {entry['re_enable_requirement']}"
        )


@dataclass(frozen=True)
class EndpointSpec:
    endpoint_id: str
    modality_family: str  # "peptide" | "nucleic_acid"
    supported_modalities: tuple[str, ...]
    endpoint: str
    direction: str  # "higher_is_better" | "lower_is_better" | "binary_safe_is_1" | "not_applicable"
    unit_or_scale: str
    threshold_pass: str
    threshold_flag: str
    engine: str  # deterministic_rule | calibrated_model | external_wrapper | not_evaluated
    version: str
    source_dataset: str
    applicability_domain: str
    uncertainty_method: str
    abstention_policy: str
    limitations: tuple[str, ...]
    calibration_status: str
    critical_for_g4: bool = True

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class EndpointResult:
    endpoint_id: str
    modality: str
    indication: str
    human_target: str
    value: float | str | bool | None
    unit: str
    evidence_type: str  # computed | predicted | literature | assumption
    uncertainty: dict[str, Any]
    ad_status: str  # in_domain | borderline | out_of_domain | unknown
    abstain: bool
    verdict: str  # pass | flag | fail | abstain | not_evaluated | not_applicable
    reason: str
    tool: str
    tool_version: str
    calibration_status: str
    provenance_sha256: str
    details: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def validate_endpoint_result(res: EndpointResult) -> None:
    """Enforce WP-04 contract: every endpoint result must declare evidence, uncertainty, AD, and hash."""
    if res.evidence_type not in VALID_EVIDENCE_TYPES:
        raise ContractViolationError(f"invalid evidence_type '{res.evidence_type}'")
    if res.ad_status not in VALID_AD_STATUSES:
        raise ContractViolationError(f"invalid ad_status '{res.ad_status}'")
    if res.verdict not in VALID_VERDICTS:
        raise ContractViolationError(f"invalid verdict '{res.verdict}'")
    if res.calibration_status not in VALID_CALIBRATION_STATUSES:
        raise ContractViolationError(f"invalid calibration_status '{res.calibration_status}'")
    if not isinstance(res.uncertainty, dict) or not str(res.uncertainty.get("method") or "").strip():
        raise ContractViolationError(
            f"endpoint '{res.endpoint_id}' missing required uncertainty.method"
        )
    if not str(res.uncertainty.get("summary") or "").strip():
        raise ContractViolationError(
            f"endpoint '{res.endpoint_id}' missing required uncertainty.summary"
        )
    if not str(res.reason or "").strip():
        raise ContractViolationError(f"endpoint '{res.endpoint_id}' missing required reason")
    if len(res.provenance_sha256) != 64:
        raise ContractViolationError(f"endpoint '{res.endpoint_id}' invalid provenance_sha256")
    # Invariant: uncalibrated / not_evaluated endpoint cannot silently pretend to be calibrated
    if res.verdict == "not_evaluated" and res.calibration_status == "calibrated_wp02":
        raise ContractViolationError(
            f"endpoint '{res.endpoint_id}' cannot be both not_evaluated and calibrated_wp02"
        )


def make_endpoint_result(
    *,
    endpoint_id: str,
    modality: str,
    indication: str,
    human_target: str,
    value: float | str | bool | None,
    unit: str,
    evidence_type: str,
    uncertainty: dict[str, Any],
    ad_status: str,
    abstain: bool,
    verdict: str,
    reason: str,
    tool: str,
    tool_version: str,
    calibration_status: str,
    details: dict[str, Any] | None = None,
) -> EndpointResult:
    det = dict(details or {})
    body = {
        "endpoint_id": endpoint_id,
        "modality": modality,
        "indication": indication,
        "human_target": human_target,
        "value": value,
        "unit": unit,
        "evidence_type": evidence_type,
        "uncertainty": uncertainty,
        "ad_status": ad_status,
        "abstain": abstain,
        "verdict": verdict,
        "reason": reason,
        "tool": tool,
        "tool_version": tool_version,
        "calibration_status": calibration_status,
        "details": det,
    }
    res = EndpointResult(
        endpoint_id=endpoint_id,
        modality=modality,
        indication=indication,
        human_target=human_target,
        value=value,
        unit=unit,
        evidence_type=evidence_type,
        uncertainty=uncertainty,
        ad_status=ad_status,
        abstain=abstain,
        verdict=verdict,
        reason=reason,
        tool=tool,
        tool_version=tool_version,
        calibration_status=calibration_status,
        provenance_sha256=canonical_sha256_hex(body),
        details=det,
    )
    validate_endpoint_result(res)
    return res


PEPTIDE_MODALITIES: tuple[str, ...] = (
    "peptide_linear",
    "peptide_cyclic",
    "peptide_stapled",
    "peptide_n_methylated",
    "peptide_d_amino",
    "peptide_nrp",
    "peptide_lipopeptide",
    "peptide_conjugate",
    "miniprotein",
)

NUCLEIC_MODALITIES: tuple[str, ...] = (
    "aso_gapmer",
    "aso_splice_switching",
    "sirna",
    "sirna_galnac",
    "mirna_mimic",
    "antagomir",
    "shrna",
    "mrna_linear",
    "sarna",
    "circrna",
    "aptamer",
    "decoy_odn",
    "somatic_crispr_cas9",
    "somatic_base_editing",
    "somatic_prime_editing",
    "somatic_cas12_cas13",
    "somatic_adar",
    "plasmid_dna_vector",
    "viral_vector_aav",
)

EDITING_MODALITIES: tuple[str, ...] = (
    "somatic_crispr_cas9",
    "somatic_base_editing",
    "somatic_prime_editing",
    "somatic_cas12_cas13",
    "somatic_adar",
)

ENDPOINT_REGISTRY: dict[str, EndpointSpec] = {
    # ---------------- PEPTIDE ENDPOINTS ----------------
    "pep_proteolytic_stability": EndpointSpec(
        endpoint_id="pep_proteolytic_stability",
        modality_family="peptide",
        supported_modalities=PEPTIDE_MODALITIES,
        endpoint="Proteolytic & serum stability shielding",
        direction="higher_is_better",
        unit_or_scale="calibrated_stability_prob_0_1",
        threshold_pass=">= 0.65 (protease-shielded)",
        threshold_flag="0.35..0.65 (partial vulnerability)",
        engine="calibrated_model",
        version="wp04-1.0.0 (genecraft-cli 0.4.2)",
        source_dataset="wp04_peptide_serum_stability_v1.jsonl + WP-02 peptides_proteolysis_bro5_v1",
        applicability_domain="Natural/NRP peptides of length 5..45 residues parseable by genecraft-cli nrp build",
        uncertainty_method="WP-02 split-conformal calibration + bootstrap CI over anti-leakage scaffold/k-mer splits",
        abstention_policy="Abstain when build fails, length > 45 aa, or score falls inside conformal uncertainty band",
        limitations=(
            "Does not model tissue-specific endopeptidases or intracellular lysosomal degradation.",
            "In vitro human serum t1/2 confirmation required at G7.",
        ),
        calibration_status="calibrated_wp02",
        critical_for_g4=True,
    ),
    "pep_bro5_permeability": EndpointSpec(
        endpoint_id="pep_bro5_permeability",
        modality_family="peptide",
        supported_modalities=PEPTIDE_MODALITIES,
        endpoint="bRo5 / passive membrane permeability proxy",
        direction="higher_is_better",
        unit_or_scale="recalibrated_bro5_prob_0_1",
        threshold_pass=">= 0.55 (bRo5 oral/permeable)",
        threshold_flag="0.30..0.55 (parenteral/SC preferred unless permeation-enhanced)",
        engine="calibrated_model",
        version="wp04-1.0.0 (genecraft-cli 0.4.2 + Platt/conformal recalibration)",
        source_dataset="WP-02 peptides_proteolysis_bro5_v1",
        applicability_domain="Peptides/macrocycles MW 400..2000 Da (parenteral SC candidates flagged, not auto-failed)",
        uncertainty_method="WP-02 split-conformal diagnostic on recalibrated bRo5 logistic transform",
        abstention_policy="Abstain when MW > 2500 Da or out-of-domain non-peptide polymer",
        limitations=(
            "bRo5 proxy does not replace PAMPA/Caco-2/MDCK permeability measurements.",
            "SC lipopeptides naturally score low on oral bRo5 without failing parenteral viability.",
        ),
        calibration_status="calibrated_wp02",
        critical_for_g4=False,
    ),
    "pep_renal_albumin_tmdd_pk": EndpointSpec(
        endpoint_id="pep_renal_albumin_tmdd_pk",
        modality_family="peptide",
        supported_modalities=PEPTIDE_MODALITIES,
        endpoint="Renal clearance, albumin binding/lipidation & TMDD/PD mechanism proxy",
        direction="higher_is_better",
        unit_or_scale="pk_retention_index_0_1",
        threshold_pass=">= 0.60 (protracted half-life mechanism present)",
        threshold_flag="0.30..0.60 (moderate clearance; dosing frequency risk)",
        engine="deterministic_rule",
        version="wp04-1.0.0",
        source_dataset="Biophysical glomerular filtration (<5 kDa vs >60 kDa albumin complex) & GPCR TMDD literature rules",
        applicability_domain="Systemic therapeutic peptides (IV/SC) targeting human receptors/secreted proteins",
        uncertainty_method="Explicit parametric assumption bounds (+/- 0.5 log10 h qualitative range; uncalibrated)",
        abstention_policy="Always marks evidence_type='assumption' and calibration_status='uncalibrated_pending_wp02'",
        limitations=(
            "Biophysical rule-of-thumb only; does not replace PBPK/TMDD modeling (WP-07) or animal/human PK.",
            "AdmetCraft half_life_obach QSAR is explicitly excluded due to WP-02 failure (50% CI90 coverage).",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=False,
    ),
    "pep_aggregation_formulation": EndpointSpec(
        endpoint_id="pep_aggregation_formulation",
        modality_family="peptide",
        supported_modalities=PEPTIDE_MODALITIES,
        endpoint="Aggregation propensity, chemical liabilities & basic formulation compatibility",
        direction="higher_is_better",
        unit_or_scale="formulation_readiness_0_1",
        threshold_pass=">= 0.65 (low aggregation & chemical liability)",
        threshold_flag="0.40..0.65 (buffer/pI or motif mitigation needed)",
        engine="deterministic_rule",
        version="wp04-1.0.0 (genecraft-cli 0.4.2 descriptors)",
        source_dataset="GeneCraft GRAVY, hydrophobic moment, pI, pH 7.4 charge & PTM/chemical liability rules",
        applicability_domain="Peptides/NRPs with computable physicochemical properties in genecraft-cli",
        uncertainty_method="Deterministic rule boundary margin; SeqCraft linear solubility explicitly excluded (WP-02 FAIL)",
        abstention_policy="Abstain if genecraft-cli build fails",
        limitations=(
            "Does not predict concentration-dependent fibrillization (ThT) or excipient stability (WP-08).",
            "SeqCraft linear solubility excluded due to WP-02 failure on modified peptides.",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=False,
    ),
    "pep_hemolysis_risk": EndpointSpec(
        endpoint_id="pep_hemolysis_risk",
        modality_family="peptide",
        supported_modalities=PEPTIDE_MODALITIES,
        endpoint="Erythrocyte hemolysis safety risk",
        direction="binary_safe_is_1",
        unit_or_scale="non_hemolytic_safety_prob_0_1",
        threshold_pass=">= 0.65 (low hemolytic risk)",
        threshold_flag="0.40..0.65 (borderline amphipathic/cationic risk)",
        engine="calibrated_model",
        version="wp04-1.0.0 (cationic-amphipathic biophysical index)",
        source_dataset="wp04_peptide_hemolysis_v1.jsonl",
        applicability_domain="Peptides of 5..45 residues evaluated via GeneCraft net charge, GRAVY & hydrophobic moment",
        uncertainty_method="WP-02 split-conformal coverage + bootstrap CI on anti-leakage scaffold/k-mer splits",
        abstention_policy="Abstain if build fails or conformal prediction set covers both classes",
        limitations=(
            "Heuristic cationic-amphipathic model; experimental human RBC hemolysis assay required at G7.",
            "Very hydrophobic lipopeptides may show surfactant lysis at high formulation concentration.",
        ),
        calibration_status="calibrated_wp02",
        critical_for_g4=True,
    ),
    "pep_mhc2_hla_drb1": EndpointSpec(
        endpoint_id="pep_mhc2_hla_drb1",
        modality_family="peptide",
        supported_modalities=PEPTIDE_MODALITIES,
        endpoint="MHC-II HLA-DRB1 T-cell epitope immunogenicity (8 global supertypes)",
        direction="binary_safe_is_1",
        unit_or_scale="low_immunogenicity_prob_0_1",
        threshold_pass=">= 0.65 (0 non-self promiscuous HLA-DRB1 hotspots)",
        threshold_flag="0.40..0.65 (1 non-self hotspot; verify in MAPPs/PBMC)",
        engine="calibrated_model",
        version="wp04-1.0.0 (BiomolCraft bio-develop TepitoPe 8-allele DRB1 port)",
        source_dataset="wp04_iedb_mhc2_peptides_v1.jsonl + BiomolCraft immunogenicity.rs pocket profiles",
        applicability_domain="Canonical L-aa peptide segments >= 9 residues (borderline for D-aa/NMe/macrocycles; OOD for < 9 aa)",
        uncertainty_method="WP-02 split-conformal coverage on IEDB-class binder vs human self-tolerized benchmark",
        abstention_policy="Abstain (out_of_domain) when canonical length < 9 aa; flag borderline for cyclic/D-aa/NMe modifications",
        limitations=(
            "TepitoPe pocket profiles model canonical L-amino acid linear 9-mer binding only; non-canonical D-aa/NMe/cyclic peptides reduce proteasomal/endosomal processing in ways not captured by PSSMs.",
            "Does not cover HLA-DQ/HLA-DP or clinical anti-drug antibody (ADA) titer prediction.",
        ),
        calibration_status="calibrated_wp02",
        critical_for_g4=True,
    ),
    "pep_mhc1_immunogenicity": EndpointSpec(
        endpoint_id="pep_mhc1_immunogenicity",
        modality_family="peptide",
        supported_modalities=PEPTIDE_MODALITIES,
        endpoint="MHC-I HLA-A/B/C cytotoxic T-cell epitope presentation",
        direction="not_applicable",
        unit_or_scale="not_evaluated",
        threshold_pass="not_evaluated (cannot approve G4)",
        threshold_flag="not_evaluated",
        engine="not_evaluated",
        version="unavailable_offline",
        source_dataset="none_installed (requires NetMHCpan 4.1 / MHCflurry 2.0 weights)",
        applicability_domain="Not installed in offline local environment",
        uncertainty_method="Not applicable (explicit not_evaluated; zero fabricated predictions)",
        abstention_policy="Always returns verdict='not_evaluated', abstain=True; prevents G4 unconditional pass",
        limitations=(
            "No licensed local MHC-I predictor (NetMHCpan/MHCflurry) installed in CraftBio offline environment.",
            "Declared explicitly as not_evaluated without inventing metrics.",
        ),
        calibration_status="not_evaluated",
        critical_for_g4=True,
    ),
    # ---------------- NUCLEIC ACID ENDPOINTS ----------------
    "nuc_innate_immunogenicity": EndpointSpec(
        endpoint_id="nuc_innate_immunogenicity",
        modality_family="nucleic_acid",
        supported_modalities=NUCLEIC_MODALITIES,
        endpoint="Innate immune sensor risk (TLR7/8, TLR9 CpG, RIG-I, PKR, OAS, dsRNA)",
        direction="binary_safe_is_1",
        unit_or_scale="innate_safety_prob_0_1",
        threshold_pass=">= 0.70 (low innate sensor burden across all 6 sensors)",
        threshold_flag="0.45..0.70 (moderate motif/structure burden; chemical mitigation required)",
        engine="calibrated_model",
        version="wp04-1.0.0 (biomolcraft-cli 1.3.0 + multi-sensor rule engine)",
        source_dataset="wp04_nucleic_innate_immunity_v1.jsonl",
        applicability_domain="Therapeutic RNA/DNA oligos & mRNA leaders <= 320 nt (BiomolCraft fold ceiling)",
        uncertainty_method="WP-02 split-conformal coverage + bootstrap CI on anti-leakage gene/seed splits",
        abstention_policy="Abstain (out_of_domain) when sequence length > 320 nt for 2D folding",
        limitations=(
            "BiomolCraft uses an in-house 2D stacking scale (not Turner-2004).",
            "Does not measure IVT dsRNA byproduct levels directly (requires HPLC/J2 dot-blot QC at WP-08).",
        ),
        calibration_status="calibrated_wp02",
        critical_for_g4=True,
    ),
    "nuc_serum_stability_chemistry": EndpointSpec(
        endpoint_id="nuc_serum_stability_chemistry",
        modality_family="nucleic_acid",
        supported_modalities=NUCLEIC_MODALITIES,
        endpoint="Nuclease / serum stability sensitive to 2'-OMe, 2'-F, 2'-MOE, PS & termini",
        direction="higher_is_better",
        unit_or_scale="chemistry_stability_prob_0_1",
        threshold_pass=">= 0.65 (nuclease-stabilized therapeutic chemistry)",
        threshold_flag="0.40..0.65 (partial stabilization; optimize PS/2'-modifications)",
        engine="calibrated_model",
        version="wp04-1.0.0",
        source_dataset="wp04_nucleic_serum_stability_v1.jsonl",
        applicability_domain="siRNA, ASO, miRNA, mRNA/circRNA, aptamers, and end-modified sgRNA/pegRNA descriptors",
        uncertainty_method="WP-02 split-conformal coverage + bootstrap CI on anti-leakage gene/seed splits",
        abstention_policy="Abstain when chemical modification descriptor is missing",
        limitations=(
            "Descriptor-level chemistry scoring; does not capture stereopure Rp/Sp PS kinetics or position-specific RISC tolerance (WP-05).",
        ),
        calibration_status="calibrated_wp02",
        critical_for_g4=True,
    ),
    "nuc_grch38_offtarget_specificity": EndpointSpec(
        endpoint_id="nuc_grch38_offtarget_specificity",
        modality_family="nucleic_acid",
        supported_modalities=NUCLEIC_MODALITIES,
        endpoint="Indexed GRCh38 off-target specificity (7-mer seed + Hamming extension)",
        direction="binary_safe_is_1",
        unit_or_scale="offtarget_clearance_score_0_1",
        threshold_pass="== 1.0 (0 non-target <=2mm hits; genome-wide status explicit)",
        threshold_flag="0.50..0.99 (seed-only or prototype-only coverage)",
        engine="deterministic_rule",
        version="wp04-1.0.0 (7-mer inverted index + seqcraft-cli 1.1.0 cross-check)",
        source_dataset="grch38_human_panel_47genes_v1.fasta (measured indexed prototype; supports full GRCh38 FASTA mount)",
        applicability_domain="Full clearance ONLY when complete Ensembl GRCh38 transcriptome/genome FASTA is mounted; prototype 47-gene panel is borderline",
        uncertainty_method="Exact mismatch count on mounted index + explicit coverage_scope declaration (never simulates full GRCh38)",
        abstention_policy="Marks ad_status='borderline' and caps G4 at 'conditional_pass' unless full GRCh38 FASTA (>20,000 transcripts) is mounted",
        limitations=(
            "Offline environment lacks full 3.1 Gb GRCh38 genome / ~200k Ensembl cDNA FASTA; default 47-gene human index is a measured prototype ONLY.",
            "Does not model DNA/RNA bulges or cell-type chromatin accessibility (GUIDE-seq / RNA-seq required at G7).",
        ),
        calibration_status="conditional_wp02",
        critical_for_g4=True,
    ),
    "nuc_somatic_editing_safety": EndpointSpec(
        endpoint_id="nuc_somatic_editing_safety",
        modality_family="nucleic_acid",
        supported_modalities=EDITING_MODALITIES,
        endpoint="Somatic editing safety (bystander window, indel/microhomology, translocation & poly-T)",
        direction="binary_safe_is_1",
        unit_or_scale="somatic_editing_safety_prob_0_1",
        threshold_pass=">= 0.70 (low bystander/indel/translocation risk; somatic_only=true)",
        threshold_flag="0.45..0.70 (moderate bystander or DSB risk; experimental NGS/GUIDE-seq required)",
        engine="calibrated_model",
        version="wp04-1.0.0 (seqcraft-cli 1.1.0 + somatic editing risk rules)",
        source_dataset="wp04_somatic_editing_safety_v1.jsonl",
        applicability_domain="Strictly somatic_only=True CRISPR Cas9/Cas12a, Base Editing, and Prime Editing spacers (18..24 nt)",
        uncertainty_method="WP-02 split-conformal coverage + bootstrap CI on anti-leakage gene/seed splits",
        abstention_policy="Hard fail if somatic_only != True; abstain if spacer missing or non-DNA",
        limitations=(
            "Rule-based bystander/microhomology/translocation triage; does not replace DeepSpCas9/BE-Hive/PRIDICT2 (stubs in WP-03) or empirical GUIDE-seq/CHANGE-seq/CAST-seq.",
        ),
        calibration_status="calibrated_wp02",
        critical_for_g4=True,
    ),
    "nuc_genotoxicity_reactogenicity": EndpointSpec(
        endpoint_id="nuc_genotoxicity_reactogenicity",
        modality_family="nucleic_acid",
        supported_modalities=NUCLEIC_MODALITIES,
        endpoint="Genotoxicity (DSB/integration) & systemic reactogenicity (LNP/PEG/PS/innate) triage",
        direction="higher_is_better",
        unit_or_scale="safety_margin_index_0_1",
        threshold_pass=">= 0.70 (non-DSB, non-integrating, low reactogenicity)",
        threshold_flag="0.45..0.70 (DSB editor, high-PS ASO, or LNP reactogenicity requires WP-06/G7 mitigation)",
        engine="deterministic_rule",
        version="wp04-1.0.0",
        source_dataset="ICH S2(R1)/FDA gene-therapy & oligo class safety rules (assumption/computed)",
        applicability_domain="All nucleic acid therapeutic classes; delivery/LNP reactogenicity explicitly marked pending_wp06",
        uncertainty_method="Explicit assumption-based risk tier (uncalibrated_pending_wp02 until tox datasets available)",
        abstention_policy="Always flags LNP/vector delivery reactogenicity as pending_wp06",
        limitations=(
            "Qualitative class-level safety rules; cannot predict idiosyncratic anti-PEG CARPA, complement activation, or hepatic ALT elevation without WP-06/WP-07 and wet-lab assays.",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=False,
    ),
}


def list_endpoint_registry(modality_family: str | None = None) -> list[dict[str, Any]]:
    out = []
    for spec in ENDPOINT_REGISTRY.values():
        if modality_family and spec.modality_family != modality_family:
            continue
        out.append(spec.to_dict())
    return out
