"""WP-07 PK/PD Endpoint Registry, Contract Helpers, and Privacy/Scope Constants.

Reuses `EndpointSpec`, `EndpointResult`, `make_endpoint_result`, `validate_endpoint_result`,
and `guard_against_excluded_model` from `craftbio_develop.registry` (WP-04), and
`AUTHORIZED_HUMAN_TISSUES`, `VectorGovernanceError` from `craftbio_delivery.registry` (WP-06).
"""

from __future__ import annotations

from typing import Any

from craftbio_delivery.registry import (
    ALL_MODALITIES,
    AUTHORIZED_HUMAN_TISSUES,
    VectorGovernanceError,
)
from craftbio_develop.registry import (
    EndpointResult,
    EndpointSpec,
    ExcludedModelError,
    guard_against_excluded_model,
    make_endpoint_result,
    validate_endpoint_result,
)

# // SCOPE-GUARD: Restricted local-private directories strictly off-limits to cloud/in-silico agents
RESTRICTED_PRIVACY_MARKERS: tuple[str, ...] = (
    "_privado",
    "_privada",
    "99_local_only",
    "00_raw",
    "raw data",
    "calificaciones",
    "exámenes",
    "examenes",
    "kaizen/reservados",
    "clin-viaobesidad_renditions",
    ".pi/agent/sessions",
)

# // SCOPE-GUARD: PII column names forbidden in any local anonymized PK/PD ingestion table
FORBIDDEN_PII_COLUMNS: frozenset[str] = frozenset(
    {
        "name",
        "full_name",
        "patient_name",
        "first_name",
        "last_name",
        "dni",
        "nie",
        "passport",
        "nhc",
        "mrn",
        "ssn",
        "email",
        "phone",
        "telephone",
        "address",
        "dob",
        "date_of_birth",
        "birth_date",
        "fecha_nacimiento",
    }
)

PKPD_ENDPOINT_REGISTRY: dict[str, EndpointSpec] = {
    "pkpd_systemic_pk_pbpk": EndpointSpec(
        endpoint_id="pkpd_systemic_pk_pbpk",
        modality_family="pkpd_pbpk",
        supported_modalities=ALL_MODALITIES,
        endpoint="Multi-compartment physiological PBPK mass balance, systemic t1/2, Cmax, AUC & target-tissue Kp",
        direction="higher_is_better",
        unit_or_scale="pk_exposure_readiness_0_1",
        threshold_pass=">= 0.65 (mass balance <1e-5, adequate t1/2 & target tissue exposure for intended regimen)",
        threshold_flag="0.40..0.65 (short t1/2 requiring frequent dosing or extrahepatic biodistribution caveat)",
        engine="deterministic_rule",
        version="wp07-1.0.0 (7-compartment human 70 kg PBPK ODE; consumes WP-06 handoff)",
        source_dataset=(
            "Human 70 kg physiology (Davies & Morris Pharm Res 1993; Brown Toxicol Ind Health 1997; "
            "Shah & Betts JPP 2012) + WP-02 peptides_halflife_regression_v1 + WP-07 literature PK anchors"
        ),
        applicability_domain=(
            "In-scope human modalities (peptides, lipopeptides, siRNA-GalNAc, ASO, LNP-mRNA/circRNA/saRNA, "
            "somatic editors, PEG-aptamers, governed existing AAV/pDNA) in liver, pancreas, and tumor"
        ),
        uncertainty_method=(
            "Exact ODE mass balance (<1e-6) + parametric sensitivity/uncertainty envelope (+/-50% CL/escape) "
            "+ WP-02/WP-07 anti-leakage regression benchmark on terminal t1/2"
        ),
        abstention_policy=(
            "Abstain when dose <= 0, MW outside modality domain, or upstream WP-06 delivery abstained; "
            "HARD-BLOCK AdmetCraft QSAR on peptides (WP-02 FAIL)"
        ),
        limitations=(
            "Physiological compartments lump vascular/interstitial sub-compartments; non-linear saturable renal "
            "reabsorption and disease-altered hepatic perfusion (MASLD cirrhosis) are approximated.",
            "Consumes WP-06 delivery proxies marked uncalibrated_pending_wp02 -> blocks unconditional G6 pass.",
        ),
        calibration_status="conditional_wp02",
        critical_for_g4=True,
    ),
    "pkpd_tmdd_and_duration": EndpointSpec(
        endpoint_id="pkpd_tmdd_and_duration",
        modality_family="pkpd_tmdd",
        supported_modalities=ALL_MODALITIES,
        endpoint="Modality PD duration mechanism: QSS TMDD RO%, ASGPR-RISC loading, mRNA translation, somatic editing persistence or AAV episomal durability",
        direction="higher_is_better",
        unit_or_scale="pd_duration_readiness_0_1",
        threshold_pass=">= 0.65 (sustained pharmacodynamic engagement matching target dosing interval)",
        threshold_flag="0.40..0.65 (modest trough durability, endosomal escape bottleneck, or TMDD sink)",
        engine="deterministic_rule",
        version="wp07-1.0.0 (aligned with BiomolCraft bio-adc QSS TMDD + nucleic RISC/translation/editing ODEs)",
        source_dataset=(
            "Mager & Krzyzanski QSS TMDD (2005); Nair/Prakash GalNAc-ASGPR RISC kinetics; "
            "clinical mRNA/circRNA/CRISPR-LNP/AAV durability literature"
        ),
        applicability_domain="In-scope human targets with modeled receptor/mRNA/protein/allele turnover dynamics",
        uncertainty_method="Deterministic parameter sensitivity (+/-50% escape, k_deg, EC50) -> [P5, P50, P95] PD bounds (uncalibrated_pending_wp02)",
        abstention_policy="Abstain on missing potency/mechanism or out-of-domain dosing regimen; block non-somatic editing/vector engineering",
        limitations=(
            "Candidate-specific Kd/EC50/IC50, intracellular RISC loading, and endosomal escape fraction (<1-5%) "
            "are unmeasured in silico assumptions requiring experimental G7 bioassays.",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=True,
    ),
    "pkpd_exposure_response_margin": EndpointSpec(
        endpoint_id="pkpd_exposure_response_margin",
        modality_family="pkpd_er",
        supported_modalities=ALL_MODALITIES,
        endpoint="Exposure-response (Hill Emax/IC50/EC50) biomarker engagement & therapeutic safety margin",
        direction="higher_is_better",
        unit_or_scale="exposure_margin_readiness_0_1",
        threshold_pass=">= 0.65 (target biomarker >=50% at trough and safety margin >=5x)",
        threshold_flag="0.40..0.65 (narrow therapeutic window or high dose/SC volume pressure)",
        engine="deterministic_rule",
        version="wp07-1.0.0",
        source_dataset="Hill sigmoid Emax PD equation + modality clinical dose-ceiling heuristics",
        applicability_domain="Candidate regimens within feasible IV/SC clinical dose envelopes",
        uncertainty_method="Propagated 90% exposure-response bounds from PK & potency uncertainty (uncalibrated_pending_wp02)",
        abstention_policy="Abstain when potency assumption is non-positive or exposure is out-of-domain",
        limitations=(
            "Safety margin ceiling is a class-level toxicology proxy, NOT a GLP NOAEL; actual TI requires "
            "in vitro potency (4PL IC50/EC50) and non-clinical tox studies.",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=True,
    ),
    "pkpd_interspecies_scaling": EndpointSpec(
        endpoint_id="pkpd_interspecies_scaling",
        modality_family="pkpd_translation",
        supported_modalities=ALL_MODALITIES,
        endpoint="Interspecies allometric/PBPK translation (mouse/rat/NHP -> human 70 kg) & species selection",
        direction="higher_is_better",
        unit_or_scale="translation_confidence_0_1",
        threshold_pass=">= 0.65 (defined preclinical species with target homology & physiological scaling)",
        threshold_flag="0.40..0.65 (species-specific divergence: human-only mRNA sequence, AAV3B, or mouse CARPA/FcRn gap)",
        engine="deterministic_rule",
        version="wp07-1.0.0",
        source_dataset="Davies & Morris 1993 multi-species physiology + modality-specific allometric exponents",
        applicability_domain="Preclinical mouse (0.025 kg), rat (0.25 kg), cynomolgus NHP (3.5 kg) -> adult human (70 kg)",
        uncertainty_method="Exponent range sensitivity (CL exponent +/-0.10) + species divergence flags (uncalibrated_pending_wp02)",
        abstention_policy="Abstain on unsupported species or non-positive body weight",
        limitations=(
            "Single-species allometry cannot capture species-specific ADA, human-restricted sequence mismatches "
            "(siRNA/ASO/CRISPR), or primate-specific LNP complement activation.",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=False,
    ),
    "pkpd_immunogenicity_pk_impact": EndpointSpec(
        endpoint_id="pkpd_immunogenicity_pk_impact",
        modality_family="pkpd_immuno",
        supported_modalities=ALL_MODALITIES,
        endpoint="Innate/adaptive immunogenicity impact on PK durability (ADA clearance, anti-PEG ABC, AAV NAb, IFN brake)",
        direction="higher_is_better",
        unit_or_scale="immuno_pk_resilience_0_1",
        threshold_pass=">= 0.65 (low predicted ADA/innate-driven clearance or expression silencing)",
        threshold_flag="0.40..0.65 (moderate MHC-II/anti-PEG/AAV-NAb risk affecting repeat-dose PK)",
        engine="deterministic_rule",
        version="wp07-1.0.0 (couples WP-04 MHC-II/innate & WP-06 CARPA/NAb profiles)",
        source_dataset="Coupled WP-04 & WP-06 immunogenicity/tolerability outputs + clinical PK attenuation rules",
        applicability_domain="Repeat-dose or single-dose human therapeutic regimens in diabetes, MASLD, and cancer",
        uncertainty_method="Coupled WP-04/WP-06 uncertainty propagation (uncalibrated_pending_wp02 for clinical ADA titers)",
        abstention_policy="Abstain/flag when upstream peptide MHC-I is not_evaluated or clinical NAb titer is unknown",
        limitations=(
            "Cannot predict patient-specific anti-drug antibody (ADA) incidence or neutralizing titers in vivo; "
            "peptide MHC-I remains not_evaluated.",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=False,
    ),
}


def list_pkpd_endpoints(family: str | None = None) -> list[dict[str, Any]]:
    rows = [
        spec.to_dict()
        for spec in PKPD_ENDPOINT_REGISTRY.values()
        if family is None or spec.modality_family == family
    ]
    return sorted(rows, key=lambda r: r["endpoint_id"])


__all__ = [
    "ALL_MODALITIES",
    "AUTHORIZED_HUMAN_TISSUES",
    "FORBIDDEN_PII_COLUMNS",
    "PKPD_ENDPOINT_REGISTRY",
    "RESTRICTED_PRIVACY_MARKERS",
    "EndpointResult",
    "EndpointSpec",
    "ExcludedModelError",
    "VectorGovernanceError",
    "guard_against_excluded_model",
    "list_pkpd_endpoints",
    "make_endpoint_result",
    "validate_endpoint_result",
]
