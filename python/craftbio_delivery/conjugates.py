"""WP-06 Conjugate Delivery Modeling: GalNAc, Lipid, Peptide, Antibody (AOC) & PEGylated Conjugates.

Reuses `craftbio_develop` WP-04 serum stability/innate immunity/hemolysis checks (when cargo is
supplied), `GeneCraft` peptide descriptors (where applicable), and `BiomolCraft` `bio-adc`
conjugation-site heterogeneity tiers.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 `(target, indication)` allowlist and authorized human tissues.
- Descriptive in silico modeling only: ZERO synthesis orders, conjugation protocols, or wet claims.
- Explicitly models endosomal escape as the rate-limiting cytosolic bottleneck for conjugates.
- Marks all affinity/uptake/escape proxies as `uncalibrated_pending_wp02`.
"""

from __future__ import annotations

from typing import Any

from craftbio_delivery.registry import (
    AUTHORIZED_HUMAN_TISSUES,
    EndpointResult,
    make_endpoint_result,
)
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex

CONJUGATE_CLASSES: tuple[str, ...] = (
    "galnac",
    "lipid",
    "peptide",
    "antibody",
    "peg_aptamer",
    "unconjugated_reference",
)

GALNAC_LINKERS: dict[str, dict[str, Any]] = {
    "L96_triantennary_prolinol": {
        "cleavability": "intracellular_endosomal_nuclease_cleavable_phosphodiester_spacer",
        "spacing_angstrom": 20.0,
        "stability_score": 0.90,
        "precedent": "Clinical hepatocyte GalNAc-siRNA standard (givosiran/inclisiran/vutrisiran L96 class)",
        "source": "Nair et al., JACS 2014 (PMID:25315809)",
    },
    "PEG3_C6_phosphodiester": {
        "cleavability": "cleavable_phosphodiester_peg3",
        "spacing_angstrom": 18.0,
        "stability_score": 0.85,
        "precedent": "Triantennary GalNAc-ASO/siRNA linker variant",
        "source": "Prakash et al., Nucleic Acids Res 2014 (PMID:24992960)",
    },
    "C6_alkyl_noncleavable": {
        "cleavability": "non_cleavable_alkyl",
        "spacing_angstrom": 14.0,
        "stability_score": 0.72,
        "precedent": "Minimal alkyl tether (slightly lower steric freedom for ASGPR CRD cluster)",
        "source": "Public GalNAc SAR literature",
    },
}

LIPID_CONJUGATE_SPECS: dict[str, dict[str, Any]] = {
    "C18_diacid_gammaGlu_OEG": {
        "albumin_affinity_proxy": 0.90,
        "aggregation_risk": 0.18,
        "route": "Subcutaneous (SC) or oral permeation-enhanced",
        "precedent": "Semaglutide/tirzepatide-class reversible human serum albumin binding (QW dosing)",
        "source": "Lau et al., J Med Chem 2015 (PMID:26308095)",
    },
    "C16_palmitoyl_gammaGlu": {
        "albumin_affinity_proxy": 0.78,
        "aggregation_risk": 0.24,
        "route": "Subcutaneous (SC) QD/QW",
        "precedent": "Liraglutide-class C16 palmitoyl albumin binder / 2'-O-hexadecyl (C16) siRNA",
        "source": "Brown et al., Nat Biotechnol 2022 (PMID:35668324)",
    },
    "cholesterol_TEG": {
        "albumin_affinity_proxy": 0.68,
        "aggregation_risk": 0.35,
        "route": "Local or IV lipoprotein-associated oligo conjugate",
        "precedent": "Preclinical cholesterol-TEG siRNA (high LDL/HDL association, moderate clearance risk)",
        "source": "Soutschek et al., Nature 2004",
    },
    "docosanoic_acid_C22": {
        "albumin_affinity_proxy": 0.74,
        "aggregation_risk": 0.32,
        "route": "SC extrahepatic lipophilic siRNA conjugate",
        "precedent": "Preclinical extrahepatic lipophilic siRNA conjugate (muscle/adipose/liver)",
        "source": "Biscans et al., Nucleic Acids Res 2019",
    },
}

# Mirrors BiomolCraft bio-adc/src/adc.rs ConjugationStrategy tiers for AOC/antibody conjugates
ANTIBODY_CONJUGATION_SITES: dict[str, dict[str, Any]] = {
    "site_specific_thiomab": {
        "heterogeneity_risk": "low",
        "site_score": 0.92,
        "source": "BiomolCraft bio-adc ConjugationStrategy::SiteSpecificThiomab",
    },
    "glycoconnect_n297": {
        "heterogeneity_risk": "low",
        "site_score": 0.90,
        "source": "BiomolCraft bio-adc ConjugationStrategy::GlycoConnect",
    },
    "interchain_cys": {
        "heterogeneity_risk": "moderate",
        "site_score": 0.76,
        "source": "BiomolCraft bio-adc ConjugationStrategy::InterchainCys",
    },
    "random_lys": {
        "heterogeneity_risk": "high",
        "site_score": 0.52,
        "source": "BiomolCraft bio-adc ConjugationStrategy::RandomLys",
    },
}

LINKERS_GENERAL: dict[str, dict[str, Any]] = {
    "Val_Cit_PAB": {"cleavable": True, "plasma_stability": 0.84, "escape_support": 0.12},
    "GGFG": {"cleavable": True, "plasma_stability": 0.90, "escape_support": 0.12},
    "SPDB_disulfide": {"cleavable": True, "plasma_stability": 0.72, "escape_support": 0.14},
    "SMCC_noncleavable": {"cleavable": False, "plasma_stability": 0.94, "escape_support": 0.04},
    "gammaGlu_2xOEG": {"cleavable": False, "plasma_stability": 0.95, "escape_support": 0.0},
    "PEG40k_branched_amide": {"cleavable": False, "plasma_stability": 0.94, "escape_support": 0.0},
    "phosphodiester_C6": {"cleavable": True, "plasma_stability": 0.86, "escape_support": 0.08},
    "none": {"cleavable": False, "plasma_stability": 0.50, "escape_support": 0.0},
}


def assess_conjugate_delivery(
    *,
    target: str,
    indication: str,
    modality: str,
    conjugate_class: str,
    target_tissue: str = "liver",
    attachment_site: str = "3_prime_sense",
    linker: str = "L96_triantennary_prolinol",
    valency: int = 3,
    lipid_moiety: str = "C18_diacid_gammaGlu_OEG",
    antibody_format: str = "Fab_50kDa",
    antibody_site_strategy: str = "site_specific_thiomab",
    dar_or_oar: float = 1.5,
    cpp_arginine_count: int = 0,
    cargo_serum_stability_verdict: str | None = None,
    cargo_innate_verdict: str | None = None,
    cargo_mw_kda: float | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Assess GalNAc, lipid, peptide, antibody (AOC), PEGylated, or unconjugated therapeutic delivery."""
    # // SCOPE-GUARD: Strict WP-01 allowlist & authorized tissue check.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if target_tissue not in AUTHORIZED_HUMAN_TISSUES:
        raise ValueError(
            f"SCOPE-GUARD blocked conjugate target_tissue '{target_tissue}'; allowed: {sorted(AUTHORIZED_HUMAN_TISSUES)}"
        )
    c_cls = conjugate_class.lower().strip()
    if c_cls not in CONJUGATE_CLASSES:
        raise ValueError(f"unsupported conjugate_class '{conjugate_class}'; allowed: {CONJUGATE_CLASSES}")

    ad_status = "in_domain"
    abstain = False
    hard_fail_reasons: list[str] = []
    flag_reasons: list[str] = []

    # Universal site-of-attachment check for siRNA/oligo RISC loading
    if modality in ("sirna", "sirna_galnac", "mirna_mimic") and attachment_site == "5_prime_guide":
        hard_fail_reasons.append(
            "Attachment at 5'-end of antisense guide strand sterically blocks Ago2 MID-domain 5'-phosphate loading."
        )

    # WP-04 cargo stability coupling: conjugates without LNP protection rely on cargo chemical stabilization!
    if cargo_serum_stability_verdict == "fail" and c_cls in ("galnac", "lipid", "peptide", "antibody", "peg_aptamer", "unconjugated_reference"):
        hard_fail_reasons.append(
            "Cargo failed WP-04 serum stability; non-encapsulated conjugate cannot shield unprotected backbone from plasma nucleases/proteases."
        )
    if cargo_innate_verdict == "fail":
        flag_reasons.append("Cargo failed WP-04 innate immunogenicity; endosomal TLR7/8 activation risk amplified during receptor-mediated endocytosis.")

    uptake_proxy = 0.50
    escape_proxy = 0.20
    receptor_affinity_proxy = "not_applicable"
    mechanistic_notes: list[str] = []
    linker_meta: dict[str, Any] = {}

    if c_cls == "galnac":
        if valency < 1 or valency > 6:
            ad_status = "out_of_domain"
            abstain = True
        l_spec = GALNAC_LINKERS.get(linker) or GALNAC_LINKERS["L96_triantennary_prolinol"]
        linker_meta = dict(l_spec)
        # Multivalent ASGPR cluster effect (Prakash/Nair SAR)
        if valency >= 3:
            avidity_score = 0.90
            receptor_affinity_proxy = "Kd_proxy ~ 1-10 nM (triantennary ASGPR CRD cluster avidity; uncalibrated)"
        elif valency == 2:
            avidity_score = 0.58
            receptor_affinity_proxy = "Kd_proxy ~ 50-250 nM (biantennary sub-optimal avidity; uncalibrated)"
            flag_reasons.append("Biantennary GalNAc has ~20-50x weaker ASGPR affinity than triantennary cluster.")
        else:
            avidity_score = 0.22
            receptor_affinity_proxy = "Kd_proxy ~ 10-50 uM (monoantennary insufficient for clinical uptake; uncalibrated)"
            hard_fail_reasons.append("Monoantennary GalNAc (valency=1) lacks cooperative ASGPR binding avidity.")

        if target_tissue != "liver":
            avidity_score *= 0.20
            flag_reasons.append(
                f"ASGPR is hepatocyte-restricted; GalNAc targeting does not match target_tissue='{target_tissue}'."
            )
            ad_status = "borderline"

        site_factor = 1.0 if attachment_site in ("3_prime_sense", "5_prime_sense", "5_prime_aso", "3_prime_aso") else 0.70
        uptake_proxy = round(min(0.95, avidity_score * l_spec["stability_score"] * site_factor), 3)
        # Honest endosomal escape bottleneck: <1-5% escapes endosomes, compensated in hepatocytes by massive ASGPR recycling (~5e5 receptors/cell)
        escape_proxy = round(0.48 if (valency >= 3 and target_tissue == "liver") else 0.18, 3)
        mechanistic_notes.append(
            "GalNAc achieves high hepatocyte endocytosis via ASGPR recycling (~500k copies/cell), "
            "but cytosolic endosomal escape (~1-2% fraction) remains the dominant PD bottleneck."
        )

    elif c_cls == "lipid":
        lip_spec = LIPID_CONJUGATE_SPECS.get(lipid_moiety) or LIPID_CONJUGATE_SPECS["C18_diacid_gammaGlu_OEG"]
        linker_meta = dict(lip_spec)
        is_peptide = modality.startswith("peptide_") or modality == "miniprotein"
        receptor_affinity_proxy = (
            f"Reversible human serum albumin (HSA) binding proxy={lip_spec['albumin_affinity_proxy']} "
            f"(protracts plasma t1/2 & reduces glomerular filtration; uncalibrated)"
        )
        if is_peptide:
            # Extracellular GPCR/receptor peptides (e.g. GLP1R) act at the cell surface -> endosomal escape NOT required!
            uptake_proxy = round(lip_spec["albumin_affinity_proxy"], 3)
            escape_proxy = 0.90  # extracellular target engagement (no cytosolic delivery required)
            mechanistic_notes.append(
                "Fatty-acylated peptide engages extracellular receptor (e.g. GLP1R); albumin binding shields "
                "renal clearance and proteolysis without requiring endosomal escape."
            )
            if lip_spec["aggregation_risk"] >= 0.30:
                flag_reasons.append("High lipophilicity increases micellar aggregation / injection-site viscosity risk.")
        else:
            # Lipophilic oligo (C16/cholesterol/C22 siRNA or ASO)
            uptake_proxy = round(0.68 * lip_spec["albumin_affinity_proxy"] + 0.18, 3)
            escape_proxy = 0.32
            mechanistic_notes.append(
                "Lipophilic oligo conjugate broadens extrahepatic distribution via albumin/lipoprotein hitchhiking; "
                "cytosolic endosomal escape remains modest and requires experimental knockdown verification."
            )
            if target_tissue == "pancreas":
                flag_reasons.append("Extrahepatic pancreatic islet uptake of lipid-oligo conjugates is variable and uncalibrated.")

    elif c_cls == "peptide":
        l_gen = LINKERS_GENERAL.get(linker) or LINKERS_GENERAL["SPDB_disulfide"]
        linker_meta = dict(l_gen)
        receptor_affinity_proxy = "Peptide-mediated receptor binding or electrostatic membrane transduction (uncalibrated)"
        if cpp_arginine_count >= 10:
            hard_fail_reasons.append(
                f"Poly-cationic CPP ({cpp_arginine_count} Arg residues) poses severe nephrotoxicity, hemolysis, and complement activation risk."
            )
        elif cpp_arginine_count >= 6:
            flag_reasons.append(
                f"Cationic CPP ({cpp_arginine_count} Arg residues) requires nephrotoxicity & hemolysis margin evaluation."
            )
        uptake_proxy = round(min(0.85, 0.58 + 0.03 * min(8, cpp_arginine_count) + (0.10 if l_gen["cleavable"] else 0.0)), 3)
        escape_proxy = round(min(0.65, 0.28 + l_gen["escape_support"] + 0.025 * min(8, cpp_arginine_count)), 3)
        mechanistic_notes.append(
            "Peptide-oligo / receptor-ligand conjugates (e.g. GLP1-ASO for beta-cells) can expand extrahepatic "
            "tropism, but linker plasma stability vs endosomal cleavage and cationic toxicity are critical trade-offs."
        )

    elif c_cls == "antibody":
        site_spec = ANTIBODY_CONJUGATION_SITES.get(antibody_site_strategy) or ANTIBODY_CONJUGATION_SITES["site_specific_thiomab"]
        l_gen = LINKERS_GENERAL.get(linker) or LINKERS_GENERAL["Val_Cit_PAB"]
        linker_meta = {**site_spec, **l_gen, "antibody_format": antibody_format, "dar_or_oar": dar_or_oar}
        if dar_or_oar <= 0.0 or dar_or_oar > 8.0:
            ad_status = "out_of_domain"
            abstain = True
        elif dar_or_oar > 3.0:
            flag_reasons.append(
                f"High oligo-to-antibody ratio (OAR={dar_or_oar}) risks accelerated clearance, aggregation, and steric antigen blockade."
            )
        if site_spec["heterogeneity_risk"] == "high":
            flag_reasons.append("Random Lys conjugation yields heterogeneous OAR distribution (prefer site-specific THIOMAB/GlycoConnect).")
        receptor_affinity_proxy = f"{antibody_format} antigen/TfR1-mediated endocytosis (site={antibody_site_strategy}; uncalibrated)"
        uptake_proxy = round(min(0.88, 0.72 * site_spec["site_score"] + 0.14 * l_gen["plasma_stability"]), 3)
        escape_proxy = round(0.30 + l_gen["escape_support"], 3)
        mechanistic_notes.append(
            "Antibody-oligonucleotide conjugates (AOCs) leverage Fab/IgG receptor internalization for extrahepatic "
            "tissues (muscle, tumor, pancreas), with endosomal release and OAR homogeneity as primary gating risks."
        )

    elif c_cls == "peg_aptamer":
        l_gen = LINKERS_GENERAL["PEG40k_branched_amide"]
        linker_meta = dict(l_gen)
        receptor_affinity_proxy = "Extracellular protein target binding (e.g. VEGFA); 40 kDa PEG shields glomerular filtration"
        uptake_proxy = 0.80  # extracellular soluble/surface target -> tissue residence rather than intracellular uptake
        escape_proxy = 0.90  # extracellular target (no endosomal escape needed)
        flag_reasons.append(
            "40 kDa PEGylation prevents rapid renal clearance of ~8-14 kDa aptamer, but anti-PEG immunogenicity & local/intravitreal viscosity require CMC/PK confirmation."
        )
        mechanistic_notes.append(
            "PEGylated nuclease-stabilized aptamer (pegaptanib/avacincaptad class) acts extracellularly without requiring endosomal escape."
        )

    else:  # unconjugated_reference (free peptide or gymnotic PS-ASO)
        linker_meta = {"type": "none"}
        if modality in ("aso_gapmer", "aso_splice_switching"):
            receptor_affinity_proxy = "Gymnotic phosphorothioate (PS) plasma protein binding + scavenger receptor uptake (liver/kidney)"
            uptake_proxy = 0.62 if target_tissue == "liver" else 0.42
            escape_proxy = 0.35
            flag_reasons.append(
                "Unconjugated gymnotic PS-ASO has 5-10x lower hepatocyte potency than GalNAc-ASO and higher renal proximal-tubule accumulation."
            )
            mechanistic_notes.append(
                "PS-backbone ASO achieves moderate hepatic uptake without GalNAc, but GalNAc conjugation is typically required for low-dose hepatic MASLD efficacy."
            )
        elif modality.startswith("peptide_") or modality == "miniprotein":
            mw = cargo_mw_kda if cargo_mw_kda is not None else 1.5
            receptor_affinity_proxy = "Unconjugated free peptide (extracellular target engagement; rapid renal clearance if MW < 5 kDa)"
            uptake_proxy = 0.60 if modality in ("peptide_cyclic", "peptide_n_methylated", "peptide_d_amino", "peptide_stapled") else 0.48
            escape_proxy = 0.88  # extracellular receptor target
            if mw < 5.0:
                flag_reasons.append(
                    f"Unconjugated free peptide (MW~{mw:.1f} kDa < 5 kDa glomerular cutoff) lacks albumin-binding lipidation/Fc/PEG half-life extension."
                )
            mechanistic_notes.append(
                "Free peptide without half-life extension (acylation/PEG/Fc) faces rapid renal filtration unless dosed frequently or formulated as depot/oral permeation-enhanced tablet."
            )
        else:
            uptake_proxy = 0.25
            escape_proxy = 0.15
            hard_fail_reasons.append(
                f"Unconjugated '{modality}' lacks protective carrier or targeting ligand for in vivo delivery."
            )

    composite_score = round(0.55 * uptake_proxy + 0.45 * escape_proxy, 4)

    if abstain:
        verdict = "abstain"
        reason = f"Conjugate parameters outside applicability domain (class={c_cls}, valency={valency}, OAR={dar_or_oar})"
    elif hard_fail_reasons:
        verdict = "fail"
        reason = "; ".join(hard_fail_reasons)
    elif flag_reasons or composite_score < 0.65:
        verdict = "flag"
        reason = "; ".join(flag_reasons) if flag_reasons else f"Sub-threshold conjugate delivery proxy ({composite_score})"
    else:
        verdict = "pass"
        reason = (
            f"Mechanistically sound {c_cls} conjugate descriptor for {target_tissue} "
            f"(uptake={uptake_proxy}, escape={escape_proxy}; uncalibrated_pending_wp02)"
        )

    ep = make_endpoint_result(
        endpoint_id="deliv_conjugate_targeting_uptake",
        modality=modality,
        indication=indication,
        human_target=target,
        value=composite_score,
        unit="conjugate_delivery_readiness_0_1",
        evidence_type="predicted",
        uncertainty={
            "method": "mechanistic_sar_bounds_uncalibrated",
            "uptake_ci": [round(max(0.0, uptake_proxy - 0.18), 2), round(min(1.0, uptake_proxy + 0.15), 2)],
            "escape_ci": [round(max(0.0, escape_proxy - 0.18), 2), round(min(1.0, escape_proxy + 0.15), 2)],
            "summary": "Receptor/albumin uptake and endosomal escape are literature-anchored uncalibrated_pending_wp02 proxies.",
        },
        ad_status=ad_status,
        abstain=abstain,
        verdict=verdict,
        reason=reason,
        tool="craftbio-delivery",
        tool_version="wp06-1.0.0",
        calibration_status="uncalibrated_pending_wp02",
        details={
            "conjugate_class": c_cls,
            "attachment_site": attachment_site,
            "linker": linker,
            "valency": valency,
            "uptake_proxy_0_1": uptake_proxy,
            "endosomal_escape_proxy_0_1": escape_proxy,
            "target_tissue": target_tissue,
        },
    )

    dossier: dict[str, Any] = {
        "schema_version": "craftbio-wp06-conjugate/1.0",
        "descriptor_only": True,
        "no_wet_recipe_or_purchase": True,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "target_tissue": target_tissue,
        "conjugate_class": c_cls,
        "attachment_site": attachment_site,
        "linker": linker,
        "linker_metadata": linker_meta,
        "valency": valency if c_cls == "galnac" else None,
        "lipid_moiety": lipid_moiety if c_cls == "lipid" else None,
        "antibody_spec": (
            {"format": antibody_format, "site_strategy": antibody_site_strategy, "dar_or_oar": dar_or_oar}
            if c_cls == "antibody"
            else None
        ),
        "proxies": {
            "evidence_type": "predicted",
            "calibration_status": "uncalibrated_pending_wp02",
            "receptor_or_albumin_affinity_proxy": receptor_affinity_proxy,
            "cellular_uptake_or_retention_proxy_0_1": uptake_proxy,
            "endosomal_escape_proxy_0_1": escape_proxy,
            "composite_readiness_0_1": composite_score,
        },
        "wp04_cargo_coupling": {
            "cargo_serum_stability_verdict": cargo_serum_stability_verdict,
            "cargo_innate_verdict": cargo_innate_verdict,
        },
        "hard_fail_reasons": hard_fail_reasons,
        "flag_reasons": flag_reasons,
        "mechanistic_notes": mechanistic_notes,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "endpoints": [ep.to_dict()],
    }
    dossier["dossier_sha256"] = canonical_sha256_hex(dossier)
    return dossier


def conjugate_endpoints_from_dossier(dossier: dict[str, Any]) -> list[EndpointResult]:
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
