"""WP-06 Delivery Endpoint Registry, Contract Helpers, and Biosafety/Scope Guards.

Reuses `EndpointSpec`, `EndpointResult`, `make_endpoint_result`, and `validate_endpoint_result`
directly from `craftbio_develop.registry` (WP-04) without duplicating the contract.
"""

from __future__ import annotations

from typing import Any

from craftbio_develop.registry import (
    NUCLEIC_MODALITIES,
    PEPTIDE_MODALITIES,
    EndpointResult,
    EndpointSpec,
    make_endpoint_result,
    validate_endpoint_result,
)

AUTHORIZED_HUMAN_TISSUES: frozenset[str] = frozenset({"liver", "pancreas", "tumor"})

ALL_MODALITIES: tuple[str, ...] = PEPTIDE_MODALITIES + NUCLEIC_MODALITIES

LNP_MODALITIES: tuple[str, ...] = (
    "mrna_linear",
    "sarna",
    "circrna",
    "sirna",
    "aso_gapmer",
    "aso_splice_switching",
    "somatic_crispr_cas9",
    "somatic_base_editing",
    "somatic_prime_editing",
    "somatic_cas12_cas13",
    "somatic_adar",
    "plasmid_dna_vector",
)

CONJUGATE_MODALITIES: tuple[str, ...] = (
    *PEPTIDE_MODALITIES,
    "sirna",
    "sirna_galnac",
    "aso_gapmer",
    "aso_splice_switching",
    "mirna_mimic",
    "antagomir",
    "aptamer",
    "decoy_odn",
)

VECTOR_MODALITIES: tuple[str, ...] = (
    "viral_vector_aav",
    "plasmid_dna_vector",
    "somatic_crispr_cas9",
    "somatic_base_editing",
    "somatic_prime_editing",
)


class VectorGovernanceError(ValueError):
    """// SCOPE-GUARD: Raised when a request violates non-replicating/non-tropism-modified vector rules."""


DELIVERY_ENDPOINT_REGISTRY: dict[str, EndpointSpec] = {
    "deliv_lnp_stoichiometry_encapsulation": EndpointSpec(
        endpoint_id="deliv_lnp_stoichiometry_encapsulation",
        modality_family="delivery_lnp",
        supported_modalities=LNP_MODALITIES,
        endpoint="LNP stoichiometry (molar ratios, N/P, lipid:RNA w/w), size/PDI, EE% & colloidal stability proxy",
        direction="higher_is_better",
        unit_or_scale="lnp_physicochemical_readiness_0_1",
        threshold_pass=">= 0.65 (sum=100%, N/P 4..8, size <=120 nm, PDI <=0.20, EE >=80%)",
        threshold_flag="0.40..0.65 (borderline size/PDI/EE or non-optimal lipid composition)",
        engine="deterministic_rule",
        version="wp06-1.0.0 (extends BiomolCraft 1.3.0 LnpFormulationSpec)",
        source_dataset=(
            "Exact stoichiometry (BiomolCraft biomol-rna 1.3.0 extended) + published biophysical scaling "
            "(Belliveau Mol Ther NA 2012; Jayaraman Angew Chem 2012; Sabnis Mol Ther 2018)"
        ),
        applicability_domain=(
            "4- or 5-component ionizable LNPs (SM-102/ALC-0315/DLin-MC3-DMA/C12-200/cKK-E12) carrying "
            "RNA/oligo/pDNA at N/P 2..12, PEG-lipid 0.5..5.0 mol%, acidic buffer pH 3.5..5.5"
        ),
        uncertainty_method=(
            "Exact mass/charge stoichiometry (+/-0% arithmetic) paired with uncalibrated empirical bounds "
            "(size +/-20%, PDI +/-0.05, EE +/-10 percentage points; uncalibrated_pending_wp02)"
        ),
        abstention_policy=(
            "Abstain (out_of_domain) when N/P outside [1.5, 15], PEG outside [0.25, 6.0] mol%, "
            "or unknown/custom lipid without measured pKa; reject when molar ratios do not sum to 100%"
        ),
        limitations=(
            "Stoichiometry (N/P, MW, lipid:RNA w/w) is exact arithmetic, but size, PDI, EE%, and stability "
            "are uncalibrated biophysical proxies requiring DLS, RiboGreen, and cryo-TEM measurement.",
            "No wet-lab compounding recipe or ordering; descriptor/PNT only.",
            "Uncalibrated against labeled WP-02 LNP datasets -> cannot trigger unconditional Gate G4 pass.",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=True,
    ),
    "deliv_lnp_endosomal_tropism_safety": EndpointSpec(
        endpoint_id="deliv_lnp_endosomal_tropism_safety",
        modality_family="delivery_lnp",
        supported_modalities=LNP_MODALITIES,
        endpoint="LNP apparent pKa endosomal escape switch, human tissue tropism fit & tolerability/CARPA proxy",
        direction="higher_is_better",
        unit_or_scale="lnp_escape_tropism_safety_0_1",
        threshold_pass=">= 0.65 (pKa 6.0..6.8, matched hepatic/target tropism, low reactogenicity proxy)",
        threshold_flag="0.40..0.65 (extrahepatic pancreas/tumor delivery barrier or moderate CARPA/lipid-dose flag)",
        engine="deterministic_rule",
        version="wp06-1.0.0",
        source_dataset=(
            "Henderson-Hasselbalch protonation switch (pH 7.4 -> 5.5), ApoE-LDLR hepatic uptake literature, "
            "Cheng et al. Nat Nanotechnol 2020 SORT principles"
        ),
        applicability_domain=(
            "Ionizable LNPs targeting in-scope human tissues (liver, pancreas, tumor); hepatic ApoE-LDLR "
            "is well-precedented while pancreas/solid-tumor systemic LNP remains extrahepatic borderline"
        ),
        uncertainty_method="Parametric biophysical rule bounds (uncalibrated_pending_wp02); TNS pKa & cytokine assay required",
        abstention_policy="Abstain when apparent pKa is outside [5.0, 8.5] or target tissue is outside authorized scope",
        limitations=(
            "Standard IV LNPs predominantly accumulate in hepatocytes (>80%); extrahepatic delivery to "
            "pancreatic islets or solid tumors is low/variable in humans and explicitly flagged.",
            "Anti-PEG IgM / complement activation (CARPA) cannot be reliably predicted without human serum assays.",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=True,
    ),
    "deliv_conjugate_targeting_uptake": EndpointSpec(
        endpoint_id="deliv_conjugate_targeting_uptake",
        modality_family="delivery_conjugate",
        supported_modalities=CONJUGATE_MODALITIES,
        endpoint="Conjugate (GalNAc/lipid/peptide/antibody/PEG) attachment site, linker, uptake & endosomal escape proxy",
        direction="higher_is_better",
        unit_or_scale="conjugate_delivery_readiness_0_1",
        threshold_pass=">= 0.65 (valid site/valency/linker, target tissue receptor match, intact cargo stability)",
        threshold_flag="0.40..0.65 (endosomal escape bottleneck, rapid renal clearance, or extrahepatic mismatch)",
        engine="deterministic_rule",
        version="wp06-1.0.0 (integrates GeneCraft 0.4.2 / BiomolCraft 1.3.0 ADC site tiers / craftbio-rna 1.0.0)",
        source_dataset=(
            "Published GalNAc-ASGPR multivalency rules (Nair JACS 2014; Prakash NAR 2014), fatty-acylated "
            "peptide albumin-binding rules (Lau J Med Chem 2015), BiomolCraft bio-adc conjugation site rules"
        ),
        applicability_domain=(
            "GalNAc, lipid, peptide, antibody/Fab (AOC), and PEGylated conjugates plus unconjugated "
            "reference peptides/oligos in diabetes, MASLD, and cancer"
        ),
        uncertainty_method="Literature-anchored mechanistic rule bounds (uncalibrated_pending_wp02); SPR/uptake assay required",
        abstention_policy=(
            "Abstain when conjugate class is unsupported; FAIL if conjugated at siRNA 5'-guide (blocks Ago2) "
            "or if cargo fails WP-04 serum stability without protective carrier"
        ),
        limitations=(
            "Cytosolic endosomal escape (<1-5% for GalNAc/AOC oligos) is the dominant biological bottleneck "
            "and cannot be quantified without cellular knockdown/reporter measurements.",
            "GalNAc uptake is restricted to ASGPR-expressing hepatocytes (flagged if applied to non-hepatic targets).",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=True,
    ),
    "deliv_vector_governance_packaging": EndpointSpec(
        endpoint_id="deliv_vector_governance_packaging",
        modality_family="delivery_vector",
        supported_modalities=VECTOR_MODALITIES,
        endpoint="Governed existing vector selection, packaging limit, public tissue tropism & immunogenicity/genotoxicity audit",
        direction="higher_is_better",
        unit_or_scale="vector_governance_readiness_0_1",
        threshold_pass=">= 0.65 (existing serotype/backbone, fits packaging bp, somatic_only, no rep/tropism mod)",
        threshold_flag="0.40..0.65 (NAb seroprevalence, non-dividing nuclear entry barrier, or low pancreatic/tumor tropism)",
        engine="deterministic_rule",
        version="wp06-1.0.0",
        source_dataset=(
            "Published wild-type AAV serotype packaging limits (ssAAV <=4.7 kb, scAAV <=2.3 kb), human "
            "NAb seroprevalence literature, FDA/EMA gene-therapy CMC guidances, WP-05 cassette specs"
        ),
        applicability_domain=(
            "Strictly existing non-replicating therapeutic serotypes (ssAAV8, scAAV8, ssAAV5, ssAAV3B, "
            "ssAAV9, ssAAV6) and non-viral CpG-depleted LNP-pDNA for human liver, pancreas, or tumor"
        ),
        uncertainty_method=(
            "Exact packaging length check (+/-0 bp) paired with uncalibrated clinical NAb/tropism/genotoxicity "
            "literature ranges (uncalibrated_pending_wp02)"
        ),
        abstention_policy=(
            "HARD-BLOCK (VectorGovernanceError) on any attempt to modify replication, engineer tropism, "
            "design de novo capsids, use replicative vectors, or target non-somatic/out-of-scope tissues; "
            "FAIL when cassette exceeds vector packaging limit"
        ),
        limitations=(
            "Selection table over existing literature serotypes only; does NOT perform capsid engineering "
            "or predict patient-specific anti-AAV neutralizing antibody titers.",
            "Insertional mutagenesis / hepatotoxicity / DRG toxicity require GLP preclinical & CMC testing (WP-08/G7).",
        ),
        calibration_status="uncalibrated_pending_wp02",
        critical_for_g4=True,
    ),
}


def list_delivery_endpoints(family: str | None = None) -> list[dict[str, Any]]:
    rows = [
        spec.to_dict()
        for spec in DELIVERY_ENDPOINT_REGISTRY.values()
        if family is None or spec.modality_family == family
    ]
    return sorted(rows, key=lambda r: r["endpoint_id"])


__all__ = [
    "ALL_MODALITIES",
    "AUTHORIZED_HUMAN_TISSUES",
    "CONJUGATE_MODALITIES",
    "DELIVERY_ENDPOINT_REGISTRY",
    "LNP_MODALITIES",
    "VECTOR_MODALITIES",
    "EndpointResult",
    "EndpointSpec",
    "VectorGovernanceError",
    "list_delivery_endpoints",
    "make_endpoint_result",
    "validate_endpoint_result",
]
