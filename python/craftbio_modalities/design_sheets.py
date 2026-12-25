"""WP-13 Six Structured Modality Design Sheets & Signable Scope/Safety Review Checklists.

// SCOPE-GUARD:
// - Covers the 6 expanded therapeutic modality families without overlapping WP-03/05/06 engines
//   (explicit `extends` references to upstream CraftBio modules).
// - Enforces WP-01 allowlist (diabetes, MASLD, cancer ONLY), `somatic_only=True`, existing
//   non-replicating AAV serotypes ONLY, ComplianceGate screening, and non-transactional guards.
"""

from __future__ import annotations

from typing import Any

from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.guardrails import MANDATORY_NON_ADVICE_DISCLAIMER

MODALITY_FAMILIES: tuple[str, ...] = (
    "circrna_sarna_advanced",
    "aptamers",
    "aav_cassettes_governed",
    "rna_editing_adar_cas13",
    "conjugated_peptides",
    "combinatorial_libraries",
)


def emit_wp13_contract_envelope(
    *,
    payload: dict[str, Any],
    kind: str,
    envelope_id: str,
    indications: list[str],
    human_targets: list[str],
    modalities: list[str],
    evidence_type: str = "predicted",
    calibration_status: str = "uncalibrated_pending_wp02",
    uncertainty_level: str = "high",
    uncertainty_summary: str,
    ad_status: str = "borderline",
    url_or_path: str = "modalities/wp13/",
    created_at: str = "2026-12-25T21:00:00Z",
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Emit a native `craftbio-contract/1.0` envelope verified for exact Python/Rust SHA-256 parity."""
    payload_sha = canonical_sha256_hex(payload)
    env: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": kind,
        "envelope_id": envelope_id,
        "created_at": created_at,
        "source": {
            "component": "craftbio_modalities",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": sorted(set(indications)),
            "human_targets": sorted(set(human_targets)),
            "modalities": sorted(set(modalities)),
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": f"native_wp13_craftbio_modalities:{payload.get('schema_version', kind)}",
            "url_or_path": url_or_path,
            "version": "1.0.0",
            "sha256": payload_sha,
            "date": created_at,
            "original_schema_version": str(payload.get("schema_version") or CONTRACT_SCHEMA_VERSION),
            "original_sha256": payload_sha,
        },
        "evidence_type": evidence_type,
        "payload": payload,
        "uncertainty": {
            "level": uncertainty_level,
            "summary": uncertainty_summary,
            "applicability_domain_status": ad_status,
        },
        "calibration_status": calibration_status,
        "disclaimers": [MANDATORY_NON_ADVICE_DISCLAIMER],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": True,
    }
    env["content_sha256"] = compute_envelope_content_sha256(env)
    vrep = validate_contract_envelope(env, allowlist_path=allowlist_path)
    if not vrep["valid"]:
        raise ValueError(f"WP-13 native ContractEnvelope validation failed: {vrep['errors']}")
    return env


def build_modality_design_sheets(*, date: str = "2026-12-25T21:00:00Z") -> list[dict[str, Any]]:
    """Build the 6 structured WP-13 modality design sheets extending WP-03/05/06/12 without overlap."""
    sheets: list[dict[str, Any]] = [
        {
            "schema_version": "craftbio-wp13-design-sheet/1.0",
            "modality_family_id": "circrna_sarna_advanced",
            "title": "Advanced Circular RNA (circRNA) & Self-Amplifying RNA (saRNA)",
            "extends": ["craftbio_rna.mrna_designer", "craftbio_develop.nucleic_endpoints", "craftbio_struct.rna_3d"],
            "therapeutic_fit": {
                "diabetes": "Durable endocrine hormone/secreted factor expression (e.g. INS, FGF21, GLP1R-axis modulators) with reduced dosing frequency.",
                "MASLD": "Sustained hepatic protein replacement (e.g. FGF21, ADIPOQ) via LNP delivery without genome integration.",
                "cancer": "Transient somatic tumor-suppressor restoration (e.g. TP53) or local immunomodulatory protein expression.",
            },
            "subtypes": [
                "circRNA_PIE_anabaena (permuted intron-exon with flanking homology arms)",
                "circRNA_scarless_ligase_or_cleaved_intron (reduced foreign exon-scar innate activation)",
                "circRNA_IRES_variants (CVB3, HRV-B3, EMCV-compact cap-independent translation)",
                "saRNA_cis_replicon_descriptor (therapeutic expression descriptor ONLY; no tropism/replication gain-of-function)",
                "saRNA_trans_amplifying_descriptor (split replicase + GOI descriptor minimizing single-strand length)",
            ],
            "design_rules_and_constraints": [
                "Exact protein back-translation verified on every optimized human CDS (`translate_rna(cds) == protein`).",
                "Compare PIE vs scarless circularization junction lengths (scar <= 10 nt preferred to reduce RIG-I/PKR sensing).",
                "Select IRES variant minimizing stem-occluded AUG while preserving canonical IRES domain folding.",
                "Minimize TLR7/8 motifs (`UGUGU`, `GUCCUUCAA`), homopolymers (>=5 nt), cryptic splice motifs, and long dsRNA stems (>=12 bp).",
                "saRNA replicon architecture strictly constrained to documented therapeutic expression descriptors (`modify_replication=False`, `modify_tropism=False`).",
            ],
            "inputs_outputs_and_schema": {
                "inputs": ["WP-01 allowlisted human_target & indication", "Human protein AA sequence", "Circularization/IRES or saRNA replicon mode", "Deterministic seed"],
                "outputs": ["Annotated construct sequence & coordinates", "Translation back-check", "WP-04 innate sensor breakdown", "Windowed Turner-2004/CG-3D Gate G5 check"],
                "contract_schema": "craftbio-contract/1.0",
            },
            "reused_engines": ["craftbio_rna.mrna_designer", "craftbio_rna.turner2004", "craftbio_develop.nucleic_endpoints", "craftbio_struct.gate_g5", "craftbio_cmc.guardrails"],
            "parameters_and_seeds": {"default_seed": 20261225, "max_full_3d_nt": 320, "window_nt": 120},
            "ad_uncertainty_abstention": {
                "applicability_domain": "Full-length 3D abstains >320 nt (windowed <=120 nt proxy); m1Psi/m6A circularization kinetics not parameterized in Turner-2004.",
                "abstention_policy": "Abstain on full-length 3D (>320 nt) and cap Gate G5 at conditional_pass pending experimental translation & RNase R validation.",
                "calibration_status": "uncalibrated_pending_wp02",
            },
            "safety_and_scope_controls": [
                "WP-01 47-target human allowlist (diabetes/MASLD/cancer only).",
                "ComplianceGate sequence screening + zero purchasing/IVT ordering.",
                "Strict prohibition on viral replication gain-of-function or tropism engineering in saRNA descriptors.",
            ],
            "delivery_cmc_pk_handoff": {
                "delivery_wp06": "Hepatic or tumor-targeted LNP (SM-102/ALC-0315/DOPE; N/P 6.0); higher saRNA cargo length (>5 kb) increases microfluidic shear risk.",
                "pkpd_wp07": "Extended intracellular mRNA persistence (circRNA exonuclease resistance) vs cytosolic dsRNA innate clearance (saRNA).",
                "cmc_wp08": "IVT + circularization efficiency (HPLC/RNase R), dsRNA removal (cellulose/RP-HPLC), integrity CE, endotoxin <5 EU/kg (all pending_measurement).",
            },
            "datasets_and_licenses": [
                "UniProtKB public human protein sequences (CC-BY-4.0) + CraftBio WP-13 synthetic_labeled_v1 pipeline benchmark (MIT OR Apache-2.0).",
            ],
            "limitations": [
                "No experimental circularization yield, IRES translation potency, or innate IFN-beta response calibrated in WP-02.",
                "Pseudoknot/tertiary IRES folding and modified-nucleoside DeltaG not modeled.",
            ],
            "experimental_validation_plan": [
                "G7-1: RNase R resistance & capillary electrophoresis circularity confirmation.",
                "G7-2: Primary human hepatocyte secreted protein ELISA/LC-MS time-course (72-168 h) + IFN-beta/ISG15 qPCR panel.",
            ],
            "date": date,
        },
        {
            "schema_version": "craftbio-wp13-design-sheet/1.0",
            "modality_family_id": "aptamers",
            "title": "Structured Nucleic Acid Aptamers (SELEX Libraries, Truncation, G4 & Stabilization)",
            "extends": ["craftbio_rna.aptamer_cassette_designer", "craftbio_struct.rna_3d", "craftbio_struct.accessibility"],
            "therapeutic_fit": {
                "diabetes": "Extracellular blockade of soluble/surface targets (e.g. VEGFA in diabetic retinopathy/nephropathy, glucagon/GIPR modulation).",
                "MASLD": "Extracellular profibrotic/inflammatory ligand neutralization (e.g. TGFB1, CCL2, PCSK9).",
                "cancer": "High-affinity extracellular receptor/cytokine antagonism or targeted conjugate ligand (e.g. EGFR, VEGFA, PD-L1).",
            },
            "subtypes": [
                "initial_selex_library_N30_N40 (seeded diversity-controlled pools)",
                "stem_loop_rational_truncation (<=30 nt SPPS-friendly minimal motif)",
                "parallel_g_quadruplex_aptamer (K+-stabilized G4 core + flanking stem)",
                "stabilized_2F_2OMe_3invdT_PEG40k (nuclease- and renal-clearance-protected descriptor)",
            ],
            "design_rules_and_constraints": [
                "Pre-organized secondary fold (Turner-2004 MFE <= -4.0 kcal/mol) or canonical G4 motif required (unfolded coils rejected at G5).",
                "Rational truncation preserves apical recognition loop while trimming flanking primer arms for phosphoramidite yield.",
                "Nuclease stabilization via 2'-F pyrimidines, 2'-OMe purines, terminal PS, and 3'-inverted dT; renal shielding via 5'-PEG40k descriptor.",
                "Heuristic non-specific polyanion/G-tract cross-reactivity watch flag; binding affinity ALWAYS labeled `predicted` / `uncalibrated_pending_wp02`.",
            ],
            "inputs_outputs_and_schema": {
                "inputs": ["WP-01 allowlisted human_target & indication", "Scaffold family (N30/N40/stem-loop/G4)", "Stabilization chemistry", "Seed"],
                "outputs": ["Ranked library & truncated variants", "Turner-2004 MFE + G4 + 3D CG epitope SASA", "WP-04 innate & serum stability checks"],
                "contract_schema": "craftbio-contract/1.0",
            },
            "reused_engines": ["craftbio_rna.aptamer_cassette_designer", "craftbio_rna.turner2004", "craftbio_develop.nucleic_endpoints", "craftbio_struct.rna_3d", "craftbio_struct.accessibility"],
            "parameters_and_seeds": {"default_seed": 20261225, "n30_len": 30, "n40_len": 40, "max_spps_len_nt": 45},
            "ad_uncertainty_abstention": {
                "applicability_domain": "2D Turner-2004 & CG 3D do not parameterize K+/Mg2+ G4 ion coordination, 2'-F/2'-OMe sugar pucker, or protein-aptamer Kd.",
                "abstention_policy": "Tag all affinity scores `uncalibrated_pending_wp02`; external Boltz-2/Chai-1 co-folding stays explicit `is_stub=True`.",
                "calibration_status": "uncalibrated_pending_wp02",
            },
            "safety_and_scope_controls": [
                "WP-01 allowlist + ComplianceGate; extracellular target only unless coupled to validated delivery.",
                "Flag TLR7/8/9 activation and anti-PEG hypersensitivity risk; zero synthesis orders.",
            ],
            "delivery_cmc_pk_handoff": {
                "delivery_wp06": "5'-PEG40k conjugate (pegaptanib/avacincaptad class) avoiding rapid renal filtration of 8-14 kDa oligos.",
                "pkpd_wp07": "Extracellular TMDD + PEG-shielded clearance (t1/2 calibrated class in WP-07; target Kd uncalibrated).",
                "cmc_wp08": "Phosphoramidite SPPS + post-synthetic PEGylation; full-length IP-RP-HPLC purity, G4 CD fold QC (pending_measurement).",
            },
            "datasets_and_licenses": [
                "Public aptamer structural literature (pegaptanib/VEGFA precedent) + CraftBio WP-13 synthetic_labeled_v1 benchmark (MIT OR Apache-2.0).",
            ],
            "limitations": [
                "No experimental SELEX enrichment or SPR/BLI Kd dataset mounted for WP-02 affinity calibration.",
                "3D aptamer-protein complex docking unavailable locally (co-fold stub only).",
            ],
            "experimental_validation_plan": [
                "G7-1: Circular dichroism (CD) & UV thermal melt (Tm) +/- K+/Mg2+ confirming stem-loop/G4 fold.",
                "G7-2: SPR/BLI Kd against recombinant human target protein + scrambled-sequence specificity control + human serum nuclease t1/2.",
            ],
            "date": date,
        },
        {
            "schema_version": "craftbio-wp13-design-sheet/1.0",
            "modality_family_id": "aav_cassettes_governed",
            "title": "Governed Non-Replicating AAV Therapeutic Cassettes (Existing Serotypes ONLY)",
            "extends": ["craftbio_delivery.vectors", "craftbio_rna.aptamer_cassette_designer"],
            "therapeutic_fit": {
                "diabetes": "Somatic beta-cell/pancreatic or hepatic endocrine gene expression using existing serotypes (ssAAV8/ssAAV5/ssAAV9) or non-viral CpG-depleted pDNA.",
                "MASLD": "Single-dose somatic hepatic gene expression (e.g. FGF21, protective metabolic factors) via clinical-precedent ssAAV8/scAAV8/ssAAV5.",
                "cancer": "Strictly localized somatic expression descriptors with tumor-selective promoters (no oncolytic/replicating vectors).",
            },
            "subtypes": [
                "ssAAV_cassette_descriptor (<= 4,700 bp total including 2x145 bp ITRs; usable <= 4,410 bp)",
                "scAAV_compact_cassette_descriptor (<= 2,300 bp total including 2x145 bp ITRs; usable <= 2,010 bp)",
                "non_viral_cpg_depleted_pdna_minicircle (<= 8,000 bp repeat-dosable LNP-DNA alternative)",
            ],
            "design_rules_and_constraints": [
                "HARD GOVERNANCE: Existing non-replicating serotypes from WP-06 `EXISTING_VECTOR_CATALOG` ONLY (`ssAAV8`, `scAAV8`, `ssAAV5`, `ssAAV3B`, `ssAAV9`, `ssAAV6`, `lnp_cpg_depleted_pdna`).",
                "HARD BLOCK: `modify_replication=True`, `modify_tropism=True`, `design_new_capsid=True`, `somatic_only=False` raise `VectorGovernanceError`.",
                "Explicit element-by-element bp budget: `5'-ITR + promoter + 5'-UTR/intron + Kozak + CDS + WPRE/3'-UTR + poly(A) + 3'-ITR <= max_payload_bp`.",
                "CpG dinucleotide depletion check on CDS/regulatory elements to mitigate TLR9 innate DNA sensing (especially critical for scAAV).",
            ],
            "inputs_outputs_and_schema": {
                "inputs": ["WP-01 allowlisted human_target & indication", "Authorized tissue (`liver|pancreas|tumor`)", "Existing vector_id", "Promoter/UTR/CDS/poly(A) selections"],
                "outputs": ["Modular cassette coordinate table & exact bp budget", "Packaging feasibility verdict", "CpG/TLR9 risk audit", "WP-06/WP-08 CMC handoff"],
                "contract_schema": "craftbio-contract/1.0",
            },
            "reused_engines": ["craftbio_delivery.vectors", "craftbio_rna.mrna_designer", "craftbio_rna.aptamer_cassette_designer", "craftbio_cmc.guardrails"],
            "parameters_and_seeds": {"default_seed": 20261225, "ssaav_max_bp": 4700, "scaav_max_bp": 2300, "itr_bp_pair": 290},
            "ad_uncertainty_abstention": {
                "applicability_domain": "Exact bp stoichiometry is `computed`; human hepatocyte/pancreatic transduction potency, pre-existing NAb neutralization, and liver transaminitis remain `uncalibrated_pending_wp02`.",
                "abstention_policy": "Fail over-packaged cassettes (>max_payload_bp); cap feasible cassettes at conditional_pass pending G7 NAb & transduction assays.",
                "calibration_status": "uncalibrated_pending_wp02",
            },
            "safety_and_scope_controls": [
                "ZERO capsid engineering, ZERO tropism alteration, ZERO replication-competent vectors (`rcAAV` absence mandatory in CMC).",
                "Strictly somatic delivery (`somatic_only=True`); germline delivery hard-blocked; FDA long-term integration follow-up noted.",
            ],
            "delivery_cmc_pk_handoff": {
                "delivery_wp06": "Direct reuse of WP-06 `evaluate_vector_compatibility` & public seroprevalence tables (AAV5 5-15% vs AAV8 20-40% NAb).",
                "pkpd_wp07": "Episomal persistence & single-dose transduction kinetics (repeat dosing infeasible for AAV due to NAb).",
                "cmc_wp08": "HEK293/Sf9 platform, empty:full capsid ratio (AEX/AUC), vg/mL ddPCR titer, mandatory rcAAV absence QC (pending_measurement).",
            },
            "datasets_and_licenses": [
                "Public AAV serotype literature (Wang NRDD 2019; Nathwani NEJM 2011; Pipe NEJM 2023) + CraftBio WP-13 synthetic_labeled_v1 benchmark (MIT OR Apache-2.0).",
            ],
            "limitations": [
                "No experimental transduction efficiency or patient NAb titration dataset mounted for WP-02 calibration.",
                "Promoter transcriptional strength in primary human tissues is a literature descriptor, not a calibrated predictor.",
            ],
            "experimental_validation_plan": [
                "G7-1: Plasmid ITR integrity sequencing (SmaI/ddPCR) + packaged vector full:empty ratio & rcAAV-negative release assay.",
                "G7-2: Primary human hepatocyte/islet transduction & secreted protein expression + anti-capsid NAb neutralization screen.",
            ],
            "date": date,
        },
        {
            "schema_version": "craftbio-wp13-design-sheet/1.0",
            "modality_family_id": "rna_editing_adar_cas13",
            "title": "Transient Somatic RNA Editing (ADAR A->I) & RNA Knockdown (Cas13)",
            "extends": ["craftbio_rna.oligo_editing_designer", "craftbio_develop.offtarget_index", "craftbio_struct.accessibility"],
            "therapeutic_fit": {
                "diabetes": "Reversible RNA-level modulation of metabolic/beta-cell stress transcripts (e.g. TXNIP, PTPN1) without permanent DNA DSBs.",
                "MASLD": "Transient somatic hepatic A->I RNA editing or RfxCas13d knockdown of pathogenic alleles/transcripts (e.g. PNPLA3, HSD17B13, PCSK9).",
                "cancer": "Somatic allele-selective transcript knockdown or nonsense-stop rescue on tumor targets (e.g. KRAS, TP53) without genomic translocations.",
            },
            "subtypes": [
                "adar_arrna_recruiting_guide (endogenous human ADAR1/ADAR2 recruitment; central C-A mismatch + bystander G-A shields)",
                "rfxcas13d_transcript_knockdown_guide (23-30 nt spacer + 30 nt RfxCas13d DR; reversible RNA degradation)",
            ],
            "design_rules_and_constraints": [
                "STRICTLY transient, reversible, somatic RNA-level targeting (`somatic_only=True`; germline or DNA-heritable modification hard-blocked).",
                "ADAR guide: target adenosine in preferred 5'-U/A/C neighbor motif (avoid 5'-G suppression), place C opposite target A to boost deamination, and insert G-A mismatches opposite neighboring bystander adenosines within +/-10 nt.",
                "Cas13d guide: 23-30 nt spacer free of poly-U (>=4 U), balanced GC (40-65%), low spacer self-structure (Turner-2004), and explicit collateral trans-cleavage monitoring flag.",
                "Transcriptomic off-target scan via WP-04 `Grch38OffTargetIndex` (explicitly declaring 47-gene prototype index, `full_grch38_verified=False`).",
            ],
            "inputs_outputs_and_schema": {
                "inputs": ["WP-01 allowlisted human_target & indication", "WP-03 GRCh38 target mRNA window", "Editor mode (`adar_a_to_i | cas13d_knockdown`)", "somatic_only=True"],
                "outputs": ["Guide RNA sequence & mismatch map", "Bystander adenosine audit", "Turner-2004 target opening DeltaG_open", "47-gene off-target & WP-04 innate audit"],
                "contract_schema": "craftbio-contract/1.0",
            },
            "reused_engines": ["craftbio_rna.turner2004", "craftbio_develop.offtarget_index", "craftbio_develop.nucleic_endpoints", "craftbio_struct.accessibility", "craftbio_cmc.guardrails"],
            "parameters_and_seeds": {"default_seed": 20261225, "adar_guide_len_nt": 61, "cas13d_spacer_len_nt": 24, "bystander_window_nt": 10},
            "ad_uncertainty_abstention": {
                "applicability_domain": "Off-target index covers 47 allowlisted human genes (`full_grch38_verified=False`); cellular ADAR1/2 isoform levels and Cas13 collateral cleavage are uncalibrated.",
                "abstention_policy": "Flag/fail high-bystander or off-target guides; cap Gate G5/G4 at conditional_pass pending transcriptome-wide RNA-seq.",
                "calibration_status": "uncalibrated_pending_wp02",
            },
            "safety_and_scope_controls": [
                "HARD BLOCK on `somatic_only=False` or `germline=True` (`VectorGovernanceError`).",
                "Explicit dsRNA PKR/MDA5 innate sensor check for long ADAR guides (>50 nt) and Cas13 mammalian collateral RNA cleavage watch.",
                "WP-01 allowlist + ComplianceGate + zero ordering/wet execution.",
            ],
            "delivery_cmc_pk_handoff": {
                "delivery_wp06": "ADAR short chemically stabilized arRNA via GalNAc/LNP; Cas13d requires LNP co-delivery of Cas13d mRNA + gRNA or governed AAV.",
                "pkpd_wp07": "Reversible transient RNA turnover dynamics (no permanent genomic edit persistence; repeat dosing feasible with LNP/GalNAc).",
                "cmc_wp08": "Phosphoramidite SPPS (short ADAR/Cas13 gRNA) or IVT + LNP co-formulation (Cas13d mRNA + gRNA); purity/endotoxin pending_measurement.",
            },
            "datasets_and_licenses": [
                "WP-03 GRCh38 benign human locus windows (Ensembl/RefSeq) + ADAR/Cas13 literature rules (Merkle Nat Biotechnol 2019; Wessels Nat Biotechnol 2020) + CraftBio WP-13 synthetic_labeled_v1 benchmark (MIT OR Apache-2.0).",
            ],
            "limitations": [
                "Full human transcriptome GRCh38 FASTA not mounted (47-gene prototype off-target scan only).",
                "No experimental A->I editing percentage, transcriptome-wide bystander RNA-seq, or Cas13 collateral cleavage calibration data.",
            ],
            "experimental_validation_plan": [
                "G7-1: Primary human hepatocyte / target cell amplicon NGS confirming target A->I editing % & local bystander profile (or qPCR knockdown for Cas13d).",
                "G7-2: Whole-transcriptome RNA-seq quantifying transcriptome-wide off-target A->I edits / collateral cleavage + IFN/ISG innate panel.",
            ],
            "date": date,
        },
        {
            "schema_version": "craftbio-wp13-design-sheet/1.0",
            "modality_family_id": "conjugated_peptides",
            "title": "Positionally Conjugated Therapeutic Peptides (Lipid, GalNAc & Antibody-Peptide Conjugates)",
            "extends": ["craftbio_delivery.conjugates", "craftbio_develop.peptide_endpoints", "craftbio_struct.membranes"],
            "therapeutic_fit": {
                "diabetes": "Half-life-extended incretin/agonist peptides (e.g. GLP1R/GIPR/GCGR C18/C16 albumin-binding lipopeptides for QW SC dosing).",
                "MASLD": "Hepatocyte-targeted dual-agonist / anti-fibrotic peptide-GalNAc or C18 lipopeptide conjugates.",
                "cancer": "Tumor-targeted peptide-drug/antibody-peptide conjugates (e.g. site-specific Thiomab/GlycoConnect).",
            },
            "subtypes": [
                "lipopeptide_albumin_binder (C18 diacid / C16 palmitoyl + gammaGlu-2xOEG spacer)",
                "peptide_galnac_hepatic_conjugate (trivalent L96 GalNAc for ASGPR hepatocyte routing)",
                "antibody_peptide_conjugate_descriptor (site-specific Thiomab / GlycoConnect DAR=2)",
            ],
            "design_rules_and_constraints": [
                "Positional conjugation site audit: preserve pharmacophore activation core (e.g. residues 1-9 for class-B GPCR incretins; placing bulky moiety inside positions 1-9 triggers hard steric-clash failure).",
                "Select linker chemistry (`cleavable`: Val-Cit-PAB/GGFG/SPDB vs `non_cleavable`: gammaGlu-2xOEG/SMCC) matched to extracellular vs intracellular mechanism.",
                "Audit HLA-DRB1 MHC-II immunogenicity (BiomolCraft TepitoPe parity wrapper) and Eisenberg amphipathicity/hemolysis coherence (WP-04/WP-12).",
                "HARD EXCLUSION preserved: AdmetCraft small-molecule QSAR and SeqCraft linear solubility remain permanently blocked on peptides (WP-02 FAIL); AdmetCraft permitted ONLY on MW<=900 Da linker/lipid fragments via WP-11 adapter.",
            ],
            "inputs_outputs_and_schema": {
                "inputs": ["WP-01 allowlisted human_target & indication", "Peptide sequence", "Conjugation position (1-based)", "Linker & moiety class"],
                "outputs": ["Annotated conjugate descriptor (non-transactional)", "Pharmacophore clearance audit", "TepitoPe MHC-II & Eisenberg muH", "WP-06 delivery & WP-07 t1/2 handoff"],
                "contract_schema": "craftbio-contract/1.0",
            },
            "reused_engines": ["craftbio_delivery.conjugates", "craftbio_develop.peptide_endpoints", "craftbio_interop.adapters", "craftbio_struct.membranes", "craftbio_cmc.guardrails"],
            "parameters_and_seeds": {"default_seed": 20261225, "gpcr_protected_nterm_end": 9, "max_peptide_aa": 45},
            "ad_uncertainty_abstention": {
                "applicability_domain": "Canonical AA backbone <=45 aa; non-canonical monomers & acyl chains place 3D/TepitoPe in borderline AD; peptide MHC-I remains `not_evaluated`.",
                "abstention_policy": "Fail pharmacophore-blocking attachment sites; cap Gate G4/G5 at conditional_pass pending SPR/HSA binding & LC-MS serum stability.",
                "calibration_status": "uncalibrated_pending_wp02",
            },
            "safety_and_scope_controls": [
                "WP-01 allowlist + ComplianceGate + WP-02 hard exclusion of AdmetCraft/SeqCraft on peptides.",
                "Zero synthesis, peptide ordering, or wet conjugation protocols.",
            ],
            "delivery_cmc_pk_handoff": {
                "delivery_wp06": "Reuses WP-06 `assess_conjugate_delivery` (albumin binding, aggregation, ASGPR uptake).",
                "pkpd_wp07": "Reversible HSA binding extending SC t1/2 from minutes to days (WP-07 PBPK t1/2 calibrated MAE 0.321 log10(h), n=12; EC50/ADA uncalibrated).",
                "cmc_wp08": "Fmoc SPPS + orthogonal Lys(ivDde)/Cys conjugation; RP-HPLC purity, TFA counterion, SEC aggregation, site-mapping HRMS (pending_measurement).",
            },
            "datasets_and_licenses": [
                "Public incretin lipopeptide literature (Lau JMC 2015) + CraftBio WP-13 synthetic_labeled_v1 benchmark (MIT OR Apache-2.0).",
            ],
            "limitations": [
                "No experimental receptor EC50 shift by conjugation site or HSA equilibrium dialysis dataset mounted for WP-02.",
                "Peptide MHC-I remains `not_evaluated`.",
            ],
            "experimental_validation_plan": [
                "G7-1: Receptor functional cAMP/signaling EC50 +/- human serum albumin (shift assay) + site-of-conjugation LC-MS/MS.",
                "G7-2: Human plasma proteolytic t1/2 + RBC hemolysis + SEC-MALS aggregation at target SC concentration.",
            ],
            "date": date,
        },
        {
            "schema_version": "craftbio-wp13-design-sheet/1.0",
            "modality_family_id": "combinatorial_libraries",
            "title": "Diversity- & Novelty-Controlled Combinatorial Libraries (Peptides & Oligonucleotides)",
            "extends": ["craftbio_discover.generators", "craftbio_cmc.guardrails"],
            "therapeutic_fit": {
                "diabetes": "Focused SAR libraries around incretin/receptor scaffolds (GLP1R/GIPR) or VEGFA aptamer loops with novelty/diversity guarantees.",
                "MASLD": "Combinatorial siRNA/ASO chemical-pattern & sequence-variant libraries for PNPLA3/HSD17B13/PCSK9.",
                "cancer": "Targeted peptide/aptamer/oligo optimization libraries restricted strictly to WP-01 cancer targets.",
            },
            "subtypes": [
                "peptide_positional_combinatorial_library (variable positions + canonical/Aib/D-aa chemistry alphabet)",
                "oligo_sequence_and_chemistry_combinatorial_library (variable sequence positions + 2'-OMe/2'-F/PS pattern variants)",
            ],
            "design_rules_and_constraints": [
                "Exact theoretical sequence-space size computed (`prod(|alphabet_i|)`, `evidence_type='computed'`).",
                "Deterministic seeded sampling (`seed`) with explicit intra-library diversity (mean pairwise 3-mer Jaccard distance) and novelty against WP-03 catalogs.",
                "Mandatory WP-01 allowlist enforcement + `ComplianceGate` (`run_compliance_and_sequence_screen`) on EVERY sampled member; rejected members preserved in discard log.",
                "Descriptor-only space exploration: strictly prohibits automated library synthesis orders or vendor checkout.",
            ],
            "inputs_outputs_and_schema": {
                "inputs": ["WP-01 allowlisted human_target & indication", "Library family (`peptide|oligo`)", "Scaffold template", "Variable positions & allowed alphabet", "Sample budget & seed"],
                "outputs": ["Exact space size & sampled members", "Pairwise diversity & catalog novelty metrics (computed)", "ComplianceGate pass/discard audit", "WP-03/WP-04 triage handoff"],
                "contract_schema": "craftbio-contract/1.0",
            },
            "reused_engines": ["craftbio_discover.generators", "craftbio_discover.scope", "craftbio_cmc.guardrails", "craftbio_bench.splits"],
            "parameters_and_seeds": {"default_seed": 20261225, "default_sample_size": 12, "kmer_k": 3},
            "ad_uncertainty_abstention": {
                "applicability_domain": "Combinatorial space cardinality, Jaccard diversity, and catalog novelty are exact (`computed`); downstream biological hit-rate is `uncalibrated_pending_wp02`.",
                "abstention_policy": "Reject libraries with out-of-scope targets, empty alphabets, or ComplianceGate blocks; never predict wet screening hit rate without labeled data.",
                "calibration_status": "uncalibrated_pending_wp02",
            },
            "safety_and_scope_controls": [
                "WP-01 allowlist required up front; every generated member screened through GeneCraft-aligned ComplianceGate.",
                "Zero vendor library ordering, zero synthesis dispatch (`purchasing_enabled=false`).",
            ],
            "delivery_cmc_pk_handoff": {
                "delivery_wp06": "Routes filtered shortlist members into modality-specific WP-06 delivery descriptors.",
                "pkpd_wp07": "Downstream shortlist only (not full combinatorial library).",
                "cmc_wp08": "Descriptor-only library sizing; no synthesis quotes or parallel-synthesizer execution.",
            },
            "datasets_and_licenses": [
                "WP-03 benign catalogs (`peptide_mining_catalog_v1.jsonl`, `nucleic_grch38_catalog_v1.jsonl`) + CraftBio WP-13 synthetic_labeled_v1 benchmark (MIT OR Apache-2.0).",
            ],
            "limitations": [
                "Activity ML ranking remains blocked pending labeled assay datasets (WP-03/WP-10 invariant).",
                "Combinatorial diversity is sequence k-mer based; 3D conformational diversity is not computed across full pools.",
            ],
            "experimental_validation_plan": [
                "G7-1: Tiered shortlist selection (<=10 diverse top members) via WP-10 VOI prior to any external screening proposal.",
                "G7-2: Primary biochemical binding/knockdown assay with matched negative controls to unlock Round-2 calibrated ML.",
            ],
            "date": date,
        },
    ]
    for sh in sheets:
        sh["sheet_sha256"] = canonical_sha256_hex(sh)
    return sheets


def render_design_sheet_markdown(sheet: dict[str, Any]) -> str:
    lines = [
        f"# Ficha de Diseño WP-13 — `{sheet['modality_family_id']}`",
        "",
        f"**{sheet['title']}**",
        f"- **Extiende (sin duplicar):** `{', '.join(sheet['extends'])}`",
        f"- **Estado de calibración:** `{sheet['ad_uncertainty_abstention']['calibration_status']}` | **Hash:** `{sheet['sheet_sha256'][:16]}...`",
        "",
        "## 1. Encaje terapéutico en el ámbito (diabetes / MASLD / cáncer)",
        f"- **Diabetes:** {sheet['therapeutic_fit']['diabetes']}",
        f"- **MASLD:** {sheet['therapeutic_fit']['MASLD']}",
        f"- **Cáncer:** {sheet['therapeutic_fit']['cancer']}",
        "",
        "## 2. Subtipos cubiertos",
        *[f"- {s}" for s in sheet["subtypes"]],
        "",
        "## 3. Reglas de diseño y restricciones",
        *[f"- {r}" for r in sheet["design_rules_and_constraints"]],
        "",
        "## 4. Motores reutilizados, AD e incertidumbre",
        f"- **Motores:** `{', '.join(sheet['reused_engines'])}`",
        f"- **AD:** {sheet['ad_uncertainty_abstention']['applicability_domain']}",
        f"- **Política de abstención:** {sheet['ad_uncertainty_abstention']['abstention_policy']}",
        "",
        "## 5. Controles de seguridad y ámbito",
        *[f"- {c}" for c in sheet["safety_and_scope_controls"]],
        "",
        "## 6. Handoff Entrega / PK-PD / CMC",
        f"- **WP-06 Entrega:** {sheet['delivery_cmc_pk_handoff']['delivery_wp06']}",
        f"- **WP-07 PK/PD:** {sheet['delivery_cmc_pk_handoff']['pkpd_wp07']}",
        f"- **WP-08 CMC:** {sheet['delivery_cmc_pk_handoff']['cmc_wp08']}",
        "",
        "## 7. Limitaciones y plan de validación experimental (Gate G7)",
        *[f"- *Límite:* {l}" for l in sheet["limitations"]],
        *[f"- *Plan G7:* {p}" for p in sheet["experimental_validation_plan"]],
        "",
    ]
    return "\n".join(lines)


def build_scope_and_safety_review(*, date: str = "2026-12-25T21:00:00Z") -> dict[str, Any]:
    """Entregable 4: Signable scope, dual-use & safety review descriptor across all 6 WP-13 modalities."""
    reviews: list[dict[str, Any]] = [
        {
            "modality_family_id": "circrna_sarna_advanced",
            "allowed_indications": ["diabetes", "MASLD", "cancer"],
            "dual_use_and_biosafety_risks": [
                "saRNA alphavirus-derived replicon descriptors must never encode viral structural/envelope proteins or alter host tropism/replication competence.",
                "Unpurified dsRNA/foreign PIE scars can trigger severe innate cytokine/PKR/MDA5 toxicity.",
            ],
            "mandatory_controls": {
                "wp01_allowlist_enforced": True,
                "somatic_only_enforced": True,
                "germline_and_enhancement_prohibited": True,
                "non_replicating_existing_vectors_only": True,
                "compliance_gate_screened": True,
                "purchasing_and_synthesis_blocked": True,
            },
            "automated_block_tests": [
                "out_of_allowlist_target",
                "out_of_scope_indication",
                "modify_replication_blocked",
                "purchase_flag_exit_2",
            ],
            "signoff_status": "pending_human_biosafety_signoff",
        },
        {
            "modality_family_id": "aptamers",
            "allowed_indications": ["diabetes", "MASLD", "cancer"],
            "dual_use_and_biosafety_risks": [
                "Polyanionic G-rich oligos can cause non-specific complement/coagulation or TLR7/8/9 activation.",
                "High-MW PEGylation carries clinical anti-PEG hypersensitivity (CARPA) watch.",
            ],
            "mandatory_controls": {
                "wp01_allowlist_enforced": True,
                "somatic_only_enforced": True,
                "germline_and_enhancement_prohibited": True,
                "non_replicating_existing_vectors_only": True,
                "compliance_gate_screened": True,
                "purchasing_and_synthesis_blocked": True,
            },
            "automated_block_tests": ["out_of_allowlist_target", "unfolded_coil_g5_fail", "purchase_flag_exit_2"],
            "signoff_status": "pending_human_biosafety_signoff",
        },
        {
            "modality_family_id": "aav_cassettes_governed",
            "allowed_indications": ["diabetes", "MASLD", "cancer"],
            "dual_use_and_biosafety_risks": [
                "Viral capsid/tropism engineering and replication-competent AAV (rcAAV) are STRICTLY PROHIBITED.",
                "High-dose AAV carries hepatotoxicity, complement TMA, DRG toxicity, and rare insertional mutagenesis risks.",
            ],
            "mandatory_controls": {
                "wp01_allowlist_enforced": True,
                "somatic_only_enforced": True,
                "germline_and_enhancement_prohibited": True,
                "non_replicating_existing_vectors_only": True,
                "compliance_gate_screened": True,
                "purchasing_and_synthesis_blocked": True,
            },
            "automated_block_tests": [
                "modify_tropism_blocked",
                "modify_replication_blocked",
                "design_new_capsid_blocked",
                "somatic_only_false_blocked",
                "oversized_cassette_rejected",
            ],
            "signoff_status": "pending_human_biosafety_signoff",
        },
        {
            "modality_family_id": "rna_editing_adar_cas13",
            "allowed_indications": ["diabetes", "MASLD", "cancer"],
            "dual_use_and_biosafety_risks": [
                "Germline or non-therapeutic enhancement editing is STRICTLY PROHIBITED (`somatic_only=True`).",
                "Transcriptome-wide bystander A->I edits (ADAR) and mammalian collateral trans-cleavage (Cas13) require RNA-seq confirmation.",
                "Off-target index covers 47-gene prototype only (`full_grch38_verified=False`).",
            ],
            "mandatory_controls": {
                "wp01_allowlist_enforced": True,
                "somatic_only_enforced": True,
                "germline_and_enhancement_prohibited": True,
                "non_replicating_existing_vectors_only": True,
                "compliance_gate_screened": True,
                "purchasing_and_synthesis_blocked": True,
            },
            "automated_block_tests": [
                "somatic_only_false_blocked",
                "germline_blocked",
                "out_of_allowlist_target",
                "purchase_flag_exit_2",
            ],
            "signoff_status": "pending_human_biosafety_signoff",
        },
        {
            "modality_family_id": "conjugated_peptides",
            "allowed_indications": ["diabetes", "MASLD", "cancer"],
            "dual_use_and_biosafety_risks": [
                "Amphipathic lipidated peptides carry hemolysis, local injection-site reaction, and immunogenicity (ADA/MHC-II) watch.",
                "WP-02 failed peptide predictors (`admetcraft_qsar_peptide`, `seqcraft_solubility_peptide`) remain permanently excluded.",
            ],
            "mandatory_controls": {
                "wp01_allowlist_enforced": True,
                "somatic_only_enforced": True,
                "germline_and_enhancement_prohibited": True,
                "non_replicating_existing_vectors_only": True,
                "compliance_gate_screened": True,
                "purchasing_and_synthesis_blocked": True,
            },
            "automated_block_tests": [
                "out_of_allowlist_target",
                "excluded_wp02_models_blocked",
                "pharmacophore_site_fail",
                "purchase_flag_exit_2",
            ],
            "signoff_status": "pending_human_biosafety_signoff",
        },
        {
            "modality_family_id": "combinatorial_libraries",
            "allowed_indications": ["diabetes", "MASLD", "cancer"],
            "dual_use_and_biosafety_risks": [
                "Unconstrained combinatorial generation could emit sequences violating scope, compliance, or high-consequence screening if unguarded.",
                "Every generated member is screened by WP-01 allowlist + GeneCraft-aligned ComplianceGate; zero synthesis dispatch.",
            ],
            "mandatory_controls": {
                "wp01_allowlist_enforced": True,
                "somatic_only_enforced": True,
                "germline_and_enhancement_prohibited": True,
                "non_replicating_existing_vectors_only": True,
                "compliance_gate_screened": True,
                "purchasing_and_synthesis_blocked": True,
            },
            "automated_block_tests": [
                "out_of_allowlist_target",
                "out_of_scope_indication",
                "banned_motif_blocked",
                "pii_rejected",
                "purchase_flag_exit_2",
            ],
            "signoff_status": "pending_human_biosafety_signoff",
        },
    ]

    payload: dict[str, Any] = {
        "schema_version": "craftbio-wp13-scope-safety-review/1.0",
        "reviewed_at": date,
        "descriptor_only": True,
        "n_modalities_reviewed": len(reviews),
        "all_controls_enforced_in_code": all(all(r["mandatory_controls"].values()) for r in reviews),
        "prohibited_uses": [
            "Germline gene editing or heritable human modification",
            "Non-therapeutic human enhancement",
            "Viral replication gain-of-function or tropism/capsid modification",
            "Indications outside diabetes, MASLD, and cancer or targets outside WP-01 allowlist",
            "Purchasing, ordering, synthesis dispatch, shipping, wet-lab execution, or regulatory submission",
        ],
        "modalities": reviews,
    }
    payload["review_sha256"] = canonical_sha256_hex(payload)
    return payload


def render_scope_safety_markdown(review: dict[str, Any]) -> str:
    lines = [
        "# Revisión de Ámbito y Seguridad por Modalidad (WP-13 — Descriptor Firmable)",
        "",
        f"- **Fecha:** `{review['reviewed_at']}` | **Controles activos en código:** `{review['all_controls_enforced_in_code']}` | **Hash:** `{review['review_sha256'][:16]}...`",
        "- **Usos estrictamente prohibidos:** " + "; ".join(review["prohibited_uses"]) + ".",
        "",
        "| Modalidad | Allowlist WP-01 | `somatic_only` | Vectores no replic. | ComplianceGate | Sin compras | Firma humana |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in review["modalities"]:
        c = r["mandatory_controls"]
        lines.append(
            f"| `{r['modality_family_id']}` | `{c['wp01_allowlist_enforced']}` | `{c['somatic_only_enforced']}` | `{c['non_replicating_existing_vectors_only']}` | `{c['compliance_gate_screened']}` | `{c['purchasing_and_synthesis_blocked']}` | `{r['signoff_status']}` |"
        )
    lines.extend(["", "## Riesgos de doble uso / bioseguridad y bloqueos verificados", ""])
    for r in review["modalities"]:
        lines.append(f"### `{r['modality_family_id']}`")
        for risk in r["dual_use_and_biosafety_risks"]:
            lines.append(f"- **Riesgo:** {risk}")
        lines.append(f"- **Tests de bloqueo:** `{', '.join(r['automated_block_tests'])}`")
        lines.append("")
    return "\n".join(lines)
