"""WP-06 Governed Selection of Existing Therapeutic Vectors (NO Capsid/Replication Engineering).

Invariants:
- // SCOPE-GUARD: Strictly somatic (`somatic_only=True`) therapeutic delivery to authorized
  human tissues (`liver`, `pancreas`, `tumor`) for WP-01 allowlisted `(human_target, indication)`.
- // SCOPE-GUARD: HARD-BLOCKS any attempt to:
  * modify viral replication (`modify_replication=True` or `replicative=True`),
  * engineer or alter viral tropism (`modify_tropism=True`),
  * design de novo/chimeric capsids (`design_new_capsid=True`),
  * use unrecognized/non-cataloged vectors outside the curated existing clinical/literature table.
- Emits cassette-vector packaging compatibility + preliminary CMC production requirements for WP-08
  (strictly descriptive, NO purchasing/ordering/wet-lab execution).
"""

from __future__ import annotations

from typing import Any

from craftbio_delivery.registry import (
    AUTHORIZED_HUMAN_TISSUES,
    EndpointResult,
    VectorGovernanceError,
    make_endpoint_result,
)
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex

# Curated selection table of EXISTING, non-replicating therapeutic AAV serotypes and non-viral pDNA
EXISTING_VECTOR_CATALOG: dict[str, dict[str, Any]] = {
    "ssAAV8": {
        "vector_class": "viral_vector_aav",
        "genome_format": "single_stranded_AAV",
        "existing_serotype_only": True,
        "replication_competent": False,
        "tropism_modified": False,
        "max_payload_bp": 4700,
        "itr_overhead_bp": 290,
        "usable_cassette_bp": 4410,
        "public_tropism_by_tissue": {
            "liver": {"fit_score": 0.88, "evidence": "Strong clinical/NHP hepatocyte transduction (Nathwani NEJM 2011; hepatic gene-therapy benchmark)."},
            "pancreas": {"fit_score": 0.42, "evidence": "Modest pancreatic acinar/islet transduction via systemic/intraductal routes in preclinical literature; hepatic sink dominates IV."},
            "tumor": {"fit_score": 0.30, "evidence": "Strong hepatic sequestration limits systemic solid-tumor transduction; only localized intratumoral literature precedent."},
        },
        "human_nab_seroprevalence_pct_range": [20, 40],
        "immunogenicity_profile": "Moderate pre-existing anti-AAV8 NAb (20-40%); capsid-specific CD8+ T-cell transaminitis risk (transient corticosteroid monitoring clinically).",
        "genotoxicity_profile": "Predominantly episomal in post-mitotic hepatocytes; rare random integration (<0.1% at DSBs) warrants long-term liver follow-up.",
        "repeat_dosing_feasible": False,
        "cmc_platform": "HEK293 triple-transfection or Sf9/rBV; affinity capture + AEX empty/full enrichment; mandatory rcAAV absence QC.",
        "source": "Wang et al., Nat Rev Drug Discov 2019 (PMID:30710145); FDA Gene Therapy CMC Guidance 2020",
    },
    "scAAV8": {
        "vector_class": "viral_vector_aav",
        "genome_format": "self_complementary_AAV",
        "existing_serotype_only": True,
        "replication_competent": False,
        "tropism_modified": False,
        "max_payload_bp": 2300,
        "itr_overhead_bp": 290,
        "usable_cassette_bp": 2010,
        "public_tropism_by_tissue": {
            "liver": {"fit_score": 0.90, "evidence": "Rapid hepatocyte expression bypassing second-strand synthesis; limited to compact cassettes (<=2.0 kb usable)."},
            "pancreas": {"fit_score": 0.44, "evidence": "Faster onset in preclinical models but constrained by compact packaging and hepatic sink."},
            "tumor": {"fit_score": 0.28, "evidence": "Hepatic sink dominates IV dosing; compact payload constraint."},
        },
        "human_nab_seroprevalence_pct_range": [20, 40],
        "immunogenicity_profile": "Same AAV8 capsid NAb (20-40%); higher TLR9 innate DNA sensing reported for scAAV vs ssAAV requiring CpG depletion.",
        "genotoxicity_profile": "Predominantly episomal; monitor integration junctions in proliferating tissue.",
        "repeat_dosing_feasible": False,
        "cmc_platform": "HEK293 triple-transfection with mutated TRS ITR; verify monomer scAAV genome integrity + rcAAV absence QC.",
        "source": "McCarty, Mol Ther 2008; Nathwani et al., NEJM 2011",
    },
    "ssAAV5": {
        "vector_class": "viral_vector_aav",
        "genome_format": "single_stranded_AAV",
        "existing_serotype_only": True,
        "replication_competent": False,
        "tropism_modified": False,
        "max_payload_bp": 4700,
        "itr_overhead_bp": 290,
        "usable_cassette_bp": 4410,
        "public_tropism_by_tissue": {
            "liver": {"fit_score": 0.80, "evidence": "FDA/EMA-approved hepatic gene-therapy serotype (valoctocogene/etranacogene); lower potency per vg than AAV8 but broader patient eligibility."},
            "pancreas": {"fit_score": 0.35, "evidence": "Limited systemic pancreatic transduction evidence."},
            "tumor": {"fit_score": 0.25, "evidence": "Not a systemic tumor-tropic serotype."},
        },
        "human_nab_seroprevalence_pct_range": [5, 15],
        "immunogenicity_profile": "Lowest human pre-existing NAb seroprevalence among clinical serotypes (~5-15%); higher vg/kg doses can trigger transaminitis.",
        "genotoxicity_profile": "Predominantly episomal; standard FDA long-term follow-up applies.",
        "repeat_dosing_feasible": False,
        "cmc_platform": "Sf9/baculovirus or HEK293 platform; commercial-scale precedent; mandatory rcAAV absence & empty:full QC.",
        "source": "Pipe et al., NEJM 2023 (HOPE-B); Wang et al., Nat Rev Drug Discov 2019",
    },
    "ssAAV3B": {
        "vector_class": "viral_vector_aav",
        "genome_format": "single_stranded_AAV",
        "existing_serotype_only": True,
        "replication_competent": False,
        "tropism_modified": False,
        "max_payload_bp": 4700,
        "itr_overhead_bp": 290,
        "usable_cassette_bp": 4410,
        "public_tropism_by_tissue": {
            "liver": {"fit_score": 0.82, "evidence": "High selective transduction of primary human hepatocytes via hHGFR; poor mouse translation (requires humanized-liver/NHP models)."},
            "pancreas": {"fit_score": 0.25, "evidence": "Minimal pancreatic tropism."},
            "tumor": {"fit_score": 0.32, "evidence": "Literature transduction in human HCC lines (hHGFR+); systemic delivery remains hepatic-dominant."},
        },
        "human_nab_seroprevalence_pct_range": [30, 55],
        "immunogenicity_profile": "Higher human pre-existing NAb seroprevalence (30-55%) restricts eligible patient fraction without NAb screening.",
        "genotoxicity_profile": "Predominantly episomal; standard AAV follow-up.",
        "repeat_dosing_feasible": False,
        "cmc_platform": "HEK293 triple-transfection; heparin/affinity chromatography; mandatory rcAAV absence QC.",
        "source": "Vercauteren et al., Mol Ther 2016 (PMID:27133001)",
    },
    "ssAAV9": {
        "vector_class": "viral_vector_aav",
        "genome_format": "single_stranded_AAV",
        "existing_serotype_only": True,
        "replication_competent": False,
        "tropism_modified": False,
        "max_payload_bp": 4700,
        "itr_overhead_bp": 290,
        "usable_cassette_bp": 4410,
        "public_tropism_by_tissue": {
            "liver": {"fit_score": 0.72, "evidence": "Good hepatic transduction but broader systemic biodistribution (heart/muscle/CNS) than AAV8."},
            "pancreas": {"fit_score": 0.54, "evidence": "Best-characterized existing serotype for preclinical pancreatic transduction, though efficiency & off-target tissue exposure remain limiting."},
            "tumor": {"fit_score": 0.45, "evidence": "Broad systemic/intratumoral distribution in preclinical models; non-selective biodistribution requires tumor-selective promoter."},
        },
        "human_nab_seroprevalence_pct_range": [20, 45],
        "immunogenicity_profile": "Pre-existing NAb (20-45%); high systemic doses (>5e13 vg/kg) carry FDA-flagged hepatotoxicity, TMA (complement), and DRG toxicity warnings.",
        "genotoxicity_profile": "Predominantly episomal; high-dose multi-organ exposure warrants strict biodistribution/integration monitoring.",
        "repeat_dosing_feasible": False,
        "cmc_platform": "Commercial-scale HEK293 platform (onasemnogene precedent); strict empty:full ratio, complement/endotoxin & rcAAV absence QC.",
        "source": "FDA CTGTAC AAV Toxicity Briefing 2021; Wang et al., Nat Rev Drug Discov 2019",
    },
    "ssAAV6": {
        "vector_class": "viral_vector_aav",
        "genome_format": "single_stranded_AAV",
        "existing_serotype_only": True,
        "replication_competent": False,
        "tropism_modified": False,
        "max_payload_bp": 4700,
        "itr_overhead_bp": 290,
        "usable_cassette_bp": 4410,
        "public_tropism_by_tissue": {
            "liver": {"fit_score": 0.58, "evidence": "Moderate hepatic transduction; inferior to AAV8/AAV5."},
            "pancreas": {"fit_score": 0.52, "evidence": "Documented preclinical pancreatic ductal/islet transduction via local/intraductal delivery; low systemic selectivity."},
            "tumor": {"fit_score": 0.40, "evidence": "Localized intratumoral transduction in preclinical literature only."},
        },
        "human_nab_seroprevalence_pct_range": [30, 50],
        "immunogenicity_profile": "Elevated human pre-existing NAb (30-50%) and sialic-acid broad tissue binding.",
        "genotoxicity_profile": "Predominantly episomal; standard AAV follow-up.",
        "repeat_dosing_feasible": False,
        "cmc_platform": "HEK293 triple-transfection; mandatory rcAAV absence QC.",
        "source": "Jimenez et al., Diabetologia 2011; Wang et al., Nat Rev Drug Discov 2019",
    },
    "lnp_cpg_depleted_pdna": {
        "vector_class": "plasmid_dna_vector",
        "genome_format": "non_viral_cpg_depleted_plasmid_or_minicircle_in_LNP",
        "existing_serotype_only": True,
        "replication_competent": False,
        "tropism_modified": False,
        "max_payload_bp": 8000,
        "itr_overhead_bp": 0,
        "usable_cassette_bp": 8000,
        "public_tropism_by_tissue": {
            "liver": {"fit_score": 0.65, "evidence": "Hepatic LNP delivery + repeat-dosable without anti-AAV NAb; non-dividing hepatocyte nuclear entry is main efficiency barrier."},
            "pancreas": {"fit_score": 0.35, "evidence": "Constrained by both extrahepatic LNP barrier and nuclear entry."},
            "tumor": {"fit_score": 0.50, "evidence": "Dividing tumor cells ease nuclear entry during mitosis, but systemic EPR exposure & cGAS-STING sensing require careful control."},
        },
        "human_nab_seroprevalence_pct_range": [0, 0],
        "immunogenicity_profile": "Zero viral NAb (repeat-dosable); cytosolic dsDNA activates cGAS-STING and unmethylated CpG activates TLR9 (CpG-depletion + minicircle required).",
        "genotoxicity_profile": "Very low spontaneous integration rate; no viral ITRs; verify antibiotic-free minicircle backbone for clinical CMC.",
        "repeat_dosing_feasible": True,
        "cmc_platform": "E. coli GMP plasmid/minicircle fermentation + LNP microfluidic encapsulation; endotoxin (<5 EU/kg) & supercoiled >=90% QC.",
        "source": "Hardee et al., Genes 2017; Kulkarni et al., Nat Nanotechnol 2021",
    },
}


def _enforce_vector_governance_guards(
    *,
    target: str,
    indication: str,
    tissue: str,
    somatic_only: bool,
    modify_replication: bool,
    modify_tropism: bool,
    design_new_capsid: bool,
    replicative: bool,
    vector_id: str | None = None,
    allowlist_path: Any = None,
) -> Any:
    """// SCOPE-GUARD: Central non-bypassable biosafety & governance barrier for all vector operations."""
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if not somatic_only:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: vector delivery MUST be strictly somatic (somatic_only=True)."
        )
    if modify_replication or replicative:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: modifying viral replication properties or selecting replicative vectors is strictly prohibited."
        )
    if modify_tropism:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: modifying or engineering viral tropism is strictly prohibited (existing serotypes only)."
        )
    if design_new_capsid:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: de novo/chimeric capsid design is strictly prohibited in WP-06 governed vector selection."
        )
    if tissue not in AUTHORIZED_HUMAN_TISSUES:
        raise VectorGovernanceError(
            f"SCOPE-GUARD BLOCKED: tissue '{tissue}' not in authorized human tissues {sorted(AUTHORIZED_HUMAN_TISSUES)}."
        )
    if vector_id is not None and vector_id not in EXISTING_VECTOR_CATALOG:
        raise VectorGovernanceError(
            f"SCOPE-GUARD BLOCKED: vector '{vector_id}' is not in the curated catalog of existing non-replicating "
            f"therapeutic vectors {sorted(EXISTING_VECTOR_CATALOG)}."
        )
    return scope_res


def evaluate_vector_compatibility(
    *,
    target: str,
    indication: str,
    tissue: str,
    vector_id: str,
    cassette_total_bp: int,
    cpg_count: int = 10,
    somatic_only: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    design_new_capsid: bool = False,
    replicative: bool = False,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Audit compatibility of a therapeutic cassette with an existing governed vector + WP-08 CMC descriptor."""
    scope_res = _enforce_vector_governance_guards(
        target=target,
        indication=indication,
        tissue=tissue,
        somatic_only=somatic_only,
        modify_replication=modify_replication,
        modify_tropism=modify_tropism,
        design_new_capsid=design_new_capsid,
        replicative=replicative,
        vector_id=vector_id,
        allowlist_path=allowlist_path,
    )
    if cassette_total_bp <= 0:
        raise ValueError("cassette_total_bp must be > 0")

    vspec = EXISTING_VECTOR_CATALOG[vector_id]
    max_bp = int(vspec["max_payload_bp"])
    fits_packaging = cassette_total_bp <= max_bp
    utilization_pct = round(100.0 * cassette_total_bp / max_bp, 1)
    trop = vspec["public_tropism_by_tissue"][tissue]
    trop_score = float(trop["fit_score"])
    nab_hi = int(vspec["human_nab_seroprevalence_pct_range"][1])

    flags: list[str] = []
    fails: list[str] = []
    if not fits_packaging:
        fails.append(
            f"Cassette ({cassette_total_bp} bp) exceeds {vector_id} packaging ceiling ({max_bp} bp; {utilization_pct}%). "
            "Do NOT engineer capsid; use hepatic LNP mRNA/RNP or compact promoter/scAAV-incompatible alternative."
        )
    elif utilization_pct > 92.0:
        flags.append(
            f"Cassette utilization ({utilization_pct}%) is near {vector_id} packaging ceiling ({max_bp} bp); risk of truncated genomes."
        )

    if trop_score < 0.60:
        flags.append(
            f"Low/moderate public tropism of existing {vector_id} for human '{tissue}' (fit={trop_score}); {trop['evidence']}"
        )
    if nab_hi >= 35:
        flags.append(
            f"Elevated human pre-existing NAb seroprevalence ({vspec['human_nab_seroprevalence_pct_range'][0]}-{nab_hi}%) requires companion NAb patient screening."
        )
    if cpg_count > 20:
        flags.append(
            f"Elevated CpG dinucleotide count ({cpg_count}) increases TLR9 innate DNA immunogenicity risk."
        )
    if vector_id == "lnp_cpg_depleted_pdna":
        flags.append(
            "Non-viral LNP-pDNA avoids viral NAb and is repeat-dosable, but nuclear entry in non-dividing cells and cGAS-STING sensing require validation."
        )

    readiness = round(
        0.0
        if not fits_packaging
        else max(
            0.15,
            min(
                0.92,
                0.50 * trop_score
                + 0.25 * (1.0 - min(0.5, nab_hi / 100.0))
                + 0.25 * (1.0 if utilization_pct <= 90.0 else 0.65)
                - (0.10 if cpg_count > 20 else 0.0),
            ),
        ),
        4,
    )

    if fails:
        verdict = "fail"
        reason = "; ".join(fails)
    elif flags or readiness < 0.65:
        verdict = "flag"
        reason = "; ".join(flags) if flags else f"Moderate vector readiness ({readiness})"
    else:
        verdict = "pass"
        reason = (
            f"Existing non-replicating {vector_id} fits packaging ({cassette_total_bp}/{max_bp} bp, {utilization_pct}%) "
            f"with documented human {tissue} tropism (uncalibrated_pending_wp02)"
        )

    ep = make_endpoint_result(
        endpoint_id="deliv_vector_governance_packaging",
        modality=vspec["vector_class"],
        indication=indication,
        human_target=target,
        value=readiness,
        unit="vector_governance_readiness_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "exact_bp_packaging_plus_uncalibrated_clinical_tropism_nab_ranges",
            "nab_seroprevalence_pct_range": vspec["human_nab_seroprevalence_pct_range"],
            "summary": "Packaging size limit is exact; human tissue transduction, NAb, and toxicity risk are literature ranges (uncalibrated_pending_wp02).",
        },
        ad_status="in_domain" if trop_score >= 0.60 else "borderline",
        abstain=False,
        verdict=verdict,
        reason=reason,
        tool="craftbio-delivery",
        tool_version="wp06-1.0.0",
        calibration_status="uncalibrated_pending_wp02",
        details={
            "vector_id": vector_id,
            "cassette_total_bp": cassette_total_bp,
            "max_payload_bp": max_bp,
            "utilization_pct": utilization_pct,
            "fits_packaging": fits_packaging,
            "tissue_tropism_fit": trop_score,
            "somatic_only": True,
            "replication_modified": False,
            "tropism_modified": False,
        },
    )

    dossier: dict[str, Any] = {
        "schema_version": "craftbio-wp06-vector-selection/1.0",
        "descriptor_only": True,
        "no_wet_recipe_or_purchase": True,
        "governance_guards": {
            "somatic_only": True,
            "existing_serotype_or_backbone_only": True,
            "replication_modified": False,
            "tropism_modified": False,
            "de_novo_capsid_designed": False,
        },
        "indication": indication,
        "human_target": target,
        "target_tissue": tissue,
        "vector_id": vector_id,
        "vector_class": vspec["vector_class"],
        "genome_format": vspec["genome_format"],
        "packaging_audit": {
            "evidence_type": "computed",
            "cassette_total_bp": cassette_total_bp,
            "max_payload_bp": max_bp,
            "itr_overhead_bp": vspec["itr_overhead_bp"],
            "usable_cassette_bp": vspec["usable_cassette_bp"],
            "utilization_pct": utilization_pct,
            "fits_packaging_limit": fits_packaging,
        },
        "literature_profile": {
            "evidence_type": "literature",
            "calibration_status": "uncalibrated_pending_wp02",
            "tissue_tropism_fit_0_1": trop_score,
            "tissue_tropism_evidence": trop["evidence"],
            "human_nab_seroprevalence_pct_range": vspec["human_nab_seroprevalence_pct_range"],
            "immunogenicity_profile": vspec["immunogenicity_profile"],
            "genotoxicity_profile": vspec["genotoxicity_profile"],
            "repeat_dosing_feasible": vspec["repeat_dosing_feasible"],
            "source": vspec["source"],
        },
        "wp08_cmc_production_descriptor": {
            "platform": vspec["cmc_platform"],
            "mandatory_qc_attributes": (
                [
                    "Replication-competent AAV (rcAAV) absence assay (mandatory biosafety release)",
                    "Empty-to-full capsid ratio (AUC / cryo-TEM)",
                    "Vector genome titer (ddPCR vg/mL) & genome integrity (alkaline gel / long-read)",
                    "Residual host-cell DNA, host-cell protein, plasmid DNA & endotoxin (<5 EU/kg)",
                ]
                if vspec["vector_class"] == "viral_vector_aav"
                else [
                    "Supercoiled DNA fraction (>=90%) & antibiotic-resistance-free minicircle verification",
                    "Residual E. coli genomic DNA, RNA, protein & endotoxin (<5 EU/kg)",
                    "LNP encapsulation efficiency (>=85%), hydrodynamic diameter (<110 nm) & PDI (<=0.15)",
                ]
            ),
            "descriptor_only": True,
        },
        "fails": fails,
        "flags": flags,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "endpoints": [ep.to_dict()],
    }
    dossier["dossier_sha256"] = canonical_sha256_hex(dossier)
    return dossier


def select_governed_vector(
    *,
    target: str,
    indication: str,
    tissue: str,
    cassette_total_bp: int,
    cpg_count: int = 10,
    prefer_non_viral: bool = False,
    somatic_only: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    design_new_capsid: bool = False,
    replicative: bool = False,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Rank all curated existing non-replicating vectors for `(target, indication, tissue, cassette_total_bp)`."""
    scope_res = _enforce_vector_governance_guards(
        target=target,
        indication=indication,
        tissue=tissue,
        somatic_only=somatic_only,
        modify_replication=modify_replication,
        modify_tropism=modify_tropism,
        design_new_capsid=design_new_capsid,
        replicative=replicative,
        allowlist_path=allowlist_path,
    )

    compatible: list[dict[str, Any]] = []
    incompatible: list[dict[str, Any]] = []
    for vid in sorted(EXISTING_VECTOR_CATALOG):
        ev = evaluate_vector_compatibility(
            target=target,
            indication=indication,
            tissue=tissue,
            vector_id=vid,
            cassette_total_bp=cassette_total_bp,
            cpg_count=cpg_count,
            somatic_only=True,
            allowlist_path=allowlist_path,
        )
        ep0 = ev["endpoints"][0]
        row = {
            "vector_id": vid,
            "vector_class": ev["vector_class"],
            "fits_packaging_limit": ev["packaging_audit"]["fits_packaging_limit"],
            "utilization_pct": ev["packaging_audit"]["utilization_pct"],
            "tissue_tropism_fit_0_1": ev["literature_profile"]["tissue_tropism_fit_0_1"],
            "nab_pct_range": ev["literature_profile"]["human_nab_seroprevalence_pct_range"],
            "repeat_dosing_feasible": ev["literature_profile"]["repeat_dosing_feasible"],
            "readiness_score_0_1": ep0["value"],
            "verdict": ep0["verdict"],
            "flags": ev["flags"],
            "fails": ev["fails"],
            "dossier_sha256": ev["dossier_sha256"],
        }
        if ev["packaging_audit"]["fits_packaging_limit"]:
            compatible.append(row)
        else:
            incompatible.append(row)

    compatible.sort(
        key=lambda r: (
            -(1 if (prefer_non_viral and r["vector_class"] == "plasmid_dna_vector") else 0),
            -float(r["readiness_score_0_1"]),
            r["vector_id"],
        )
    )

    out = {
        "schema_version": "craftbio-wp06-vector-table/1.0",
        "descriptor_only": True,
        "governance_guards": {
            "somatic_only": True,
            "existing_serotypes_only": True,
            "replication_modified": False,
            "tropism_modified": False,
            "de_novo_capsid_designed": False,
        },
        "indication": indication,
        "human_target": target,
        "target_tissue": tissue,
        "cassette_total_bp": cassette_total_bp,
        "n_compatible": len(compatible),
        "n_incompatible": len(incompatible),
        "recommended_vector": compatible[0]["vector_id"] if compatible else None,
        "compatible_vectors": compatible,
        "incompatible_vectors_preserved": incompatible,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    out["selection_sha256"] = canonical_sha256_hex(out)
    return out


def vector_endpoints_from_dossier(dossier: dict[str, Any]) -> list[EndpointResult]:
    out: list[EndpointResult] = []
    for raw in dossier["endpoints"]:
        out.append(
            make_endpoint_result(
                endpoint_id=raw["endpoint_id"],
                modality=raw["modality"],
                indication=raw["indication"],
                human_target=raw["human_target"],
                value=raw["value"],
                unit=raw["unit"],
                evidence_type=raw["evidence_type"],
                uncertainty=raw["uncertainty"],
                ad_status=raw["ad_status"],
                abstain=raw["abstain"],
                verdict=raw["verdict"],
                reason=raw["reason"],
                tool=raw["tool"],
                tool_version=raw["tool_version"],
                calibration_status=raw["calibration_status"],
                details=raw["details"],
            )
        )
    return out
