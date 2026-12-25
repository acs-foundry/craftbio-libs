"""WP-08 Stability Study Plan & Tech Transfer Descriptor Package (No Wet SOPs)."""

from __future__ import annotations

from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex


def build_stability_plan(
    *,
    target: str,
    indication: str,
    modality: str,
    delivery_route_class: str = "unspecified",
    target_sc_conc_mg_ml: float | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Generate modality-aligned stability conditions and sensitive CQAs (ICH Q1A/Q5C descriptors)."""
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    is_lnp = delivery_route_class in ("lnp_formulation", "lnp_plus_governed_pdna_vector") or modality in ("mrna_linear", "circrna", "sarna", "plasmid_dna_vector") or modality.startswith("somatic_")
    is_aav = modality == "viral_vector_aav"
    is_pep = modality.startswith("peptide_") or modality == "miniprotein"

    if is_lnp:
        storage = "-80 C or -20 C frozen (Tris-sucrose pH 7.4 cryoprotected; lyophilized option under development)"
        conditions = [
            {"study": "long_term", "condition": "-80 C (+/-10 C) or -20 C (+/-5 C)", "timepoints": "0, 1, 3, 6, 12, 24 months", "reference": "ICH Q1A(R2) / ICH Q5C frozen biologic principles"},
            {"study": "accelerated_refrigerated", "condition": "2-8 C (liquid/thawed)", "timepoints": "0, 7, 14, 30 days", "reference": "mRNA-LNP clinical stability literature"},
            {"study": "stress_freeze_thaw", "condition": "3-5 cycles (-80 C to 25 C)", "timepoints": "Cycle 0, 1, 3, 5", "reference": "LNP colloidal stability stress"},
            {"study": "stress_agitation_and_in_use", "condition": "Orbital agitation + 25 C infusion-bag hold 6-24 h", "timepoints": "0, 4, 8, 24 h", "reference": "IV in-use hold descriptor"},
            {"study": "photostability_and_pH", "condition": "ICH Q1B light screen + pH 6.8/7.4/8.0 hydrolysis screen", "timepoints": "Short-term stress", "reference": "ICH Q1B (1996) concept"},
        ]
        sensitive_cqas = [
            "RNA full-length integrity (phosphodiester strand scission & lipid-aldehyde adducts)",
            "LNP Z-average diameter & PDI (freeze-thaw aggregation)",
            "Encapsulation efficiency (RiboGreen EE% leakage)",
            "Ionizable lipid hydrolysis / oxidation products",
        ]
    elif is_aav:
        storage = "-80 C (+/-10 C) in buffered surfactant formulation (e.g. PBS/Poloxamer-188 pH 7.4)"
        conditions = [
            {"study": "long_term", "condition": "-80 C (+/-10 C)", "timepoints": "0, 3, 6, 12, 24 months", "reference": "ICH Q5C (1995) biologic stability principles"},
            {"study": "accelerated", "condition": "2-8 C and 25 C short-term", "timepoints": "0, 7, 14, 30 days", "reference": "AAV stability literature"},
            {"study": "stress_freeze_thaw_agitation", "condition": "3-5 freeze-thaw cycles + agitation", "timepoints": "Cycle 0, 1, 3, 5", "reference": "AAV capsid aggregation stress"},
        ]
        sensitive_cqas = [
            "Vector genome titer (ddPCR) & in vitro potency",
            "Capsid aggregation (SEC-MALS / DLS) & subvisible particles",
            "Full-to-empty ratio & genome leakage (DNA ejection)",
        ]
    elif is_pep:
        storage = "2-8 C (lyophilized DS or buffered SC solution; -20 C backup if Met/Asp-labile)"
        conditions = [
            {"study": "long_term", "condition": "2-8 C (or -20 C lyophilized DS)", "timepoints": "0, 3, 6, 12, 24 months", "reference": "ICH Q1A(R2) (2003) concept"},
            {"study": "accelerated", "condition": "25 C / 60% RH", "timepoints": "0, 1, 3, 6 months", "reference": "ICH Q1A(R2) (2003) concept"},
            {"study": "stress_pH_ionic_agitation", "condition": "pH 4.5-8.5, ionic strength sweep, agitation (ThT fibrillation), 3x freeze-thaw", "timepoints": "0, 3, 7, 14 days", "reference": "Peptide preformulation stress practice"},
            {"study": "photostability", "condition": "ICH Q1B confirmatory screen (Trp/Tyr photo-oxidation)", "timepoints": "Short-term stress", "reference": "ICH Q1B (1996) concept"},
        ]
        sensitive_cqas = [
            "RP-HPLC purity (Asp isomerization, Asn deamidation, Met/Trp oxidation)",
            "SEC-HPLC HMW aggregates & ThT amyloid fibrillation (especially lipopeptides)",
            "Solution viscosity & syringeability" + (f" at >= {target_sc_conc_mg_ml:.2f} mg/mL SC" if target_sc_conc_mg_ml else ""),
        ]
    else:  # Oligos (siRNA-GalNAc, ASO, Aptamer)
        storage = "2-8 C (buffered aqueous SC solution or -20 C lyophilized DS)"
        conditions = [
            {"study": "long_term", "condition": "2-8 C (DP) / -20 C (DS)", "timepoints": "0, 3, 6, 12, 24 months", "reference": "ICH Q1A(R2) (2003) concept"},
            {"study": "accelerated", "condition": "25 C / 60% RH and 40 C / 75% RH", "timepoints": "0, 1, 3, 6 months", "reference": "ICH Q1A(R2) (2003) concept"},
            {"study": "stress_pH_freeze_thaw", "condition": "Acidic depurination (pH 5.0), alkaline hydrolysis, 5x freeze-thaw, ICH Q1B light", "timepoints": "0, 7, 14, 28 days", "reference": "Oligonucleotide forced-degradation practice"},
        ]
        sensitive_cqas = [
            "IP-RP-UPLC FLP purity (depurination, PS -> PO desulfurization)",
            "Duplex dissociation (Tm) or aptamer G4/PEG integrity",
            "SC solution viscosity & subvisible particles" + (f" at >= {target_sc_conc_mg_ml:.2f} mg/mL" if target_sc_conc_mg_ml else ""),
        ]

    plan = {
        "schema_version": "craftbio-wp08-stability-plan/1.0",
        "descriptor_only": True,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "delivery_route_class": delivery_route_class,
        "storage_condition": storage,
        "conditions": conditions,
        "sensitive_cqas": sensitive_cqas,
        "calibration_status": "assumption_pending_experimental_stability",
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    plan["stability_sha256"] = canonical_sha256_hex(plan)
    return plan


def build_tech_transfer_package(
    *,
    route_comparison: dict[str, Any],
    qc_spec: dict[str, Any],
    stability_plan: dict[str, Any],
) -> dict[str, Any]:
    """Build high-level CMC Tech Transfer descriptor (CPPs, CQAs, IPCs, risks; NO wet-lab SOPs)."""
    selected = next(
        (r for r in route_comparison["routes_compared"] if r["route_id"] == route_comparison["selected_route_id"]),
        route_comparison["routes_compared"][0],
    )
    rid = selected["route_id"]
    if rid == "spps_fmoc_peptide":
        cpps = [
            {"cpp": "Coupling equivalents & reaction time (steric Aib/NMe cycles)", "target_control": "Monitored via IPC Kaiser/chloranil/LC-MS", "impacted_cqa": "n-1 deletions & purity"},
            {"cpp": "Cleavage temperature & scavenger ratio", "target_control": "Controlled thermal/time envelope", "impacted_cqa": "Trp/Met oxidation & side-chain adducts"},
            {"cpp": "RP-HPLC gradient & acetate exchange cycles", "target_control": "Fraction pooling IPC + IC TFA check", "impacted_cqa": "Purity >=95% & TFA <=0.5%"},
        ]
        ipcs = ["Coupling completion test", "Crude LC-MS identity/purity", "Pool purity before lyophilization", "Residual TFA IPC"]
    elif rid == "phosphoramidite_oligo":
        cpps = [
            {"cpp": "Detritylation acid exposure time", "target_control": "UV trityl conductivity/absorbance monitoring", "impacted_cqa": "Depurination & FLP%"},
            {"cpp": "Sulfurization reagent freshness & contact time", "target_control": "Inline oxidation/sulfurization control", "impacted_cqa": "P=O desulfurization impurities"},
            {"cpp": "Annealing stoichiometry & ionic strength (siRNA)", "target_control": "1:1 molar UV/IEX verification", "impacted_cqa": "Duplex % & single-strand excess"},
        ]
        ipcs = ["Trityl step-efficiency trace", "Crude FLP% by UPLC-MS", "Conjugation completion IPC", "Annealing ratio IPC"]
    elif rid == "ivt_rna_plus_lnp_formulation":
        cpps = [
            {"cpp": "IVT Mg2+/NTP/Cap1 molar ratio & temperature", "target_control": "Inline pH/temp control + IPC CGE", "impacted_cqa": "Cap1%, integrity & dsRNA load"},
            {"cpp": "dsRNA purification binding/elution load", "target_control": "dsRNA dot-blot/ELISA IPC", "impacted_cqa": "Innate immune safety (MDA5/PKR)"},
            {"cpp": "Microfluidic FRR, TFR, mixing pH & N/P ratio", "target_control": "Calibrated pumps + inline DLS IPC", "impacted_cqa": "LNP size 60-100 nm, PDI <=0.15, EE >=85%"},
            {"cpp": "TFF ethanol diafiltration diavolumes", "target_control": "Conductivity/pH & GC-HS IPC", "impacted_cqa": "Residual ethanol & colloidal stability"},
        ]
        ipcs = ["Linearized pDNA purity", "Crude IVT integrity & capping", "Post-purification dsRNA level", "Pre-filtration DLS size/PDI & RiboGreen EE%"]
    else:
        cpps = [
            {"cpp": "Transfection plasmid molar ratios / fermentation DO & pH", "target_control": "Automated bioreactor control", "impacted_cqa": "Vector titer & full/supercoiled fraction"},
            {"cpp": "AEX conductivity gradient (AAV) or alkaline lysis shear (pDNA)", "target_control": "UV260/280 ratio monitoring", "impacted_cqa": "Full:empty ratio or supercoiled >=90%"},
        ]
        ipcs = ["Harvest titer (ddPCR) or lysis CCC%", "Post-affinity recovery", "AEX full-capsid enrichment IPC", "Pre-sterile filtration bioburden"]

    cqas = [
        {"cqa": t["attribute"], "method": t["analytical_method"], "target": t["desired_specification"], "evidence_type": t["evidence_type"]}
        for t in qc_spec["tests"][:8]
    ]

    pkg = {
        "schema_version": "craftbio-wp08-tech-transfer/1.0",
        "descriptor_only": True,
        "operational_wet_sop_omitted": True,
        "no_purchasing_or_wet_execution": True,
        "indication": route_comparison["indication"],
        "human_target": route_comparison["human_target"],
        "modality": route_comparison["modality"],
        "selected_route_id": selected["route_id"],
        "selected_route_name": selected["route_name"],
        "unit_operations": selected["unit_steps"],
        "cpps": cpps,
        "cqas": cqas,
        "in_process_controls": ipcs,
        "release_criteria_ref": qc_spec["qc_spec_sha256"],
        "stability_plan_ref": stability_plan["stability_sha256"],
        "risks": list(selected["risks"]) + list(selected["bottlenecks"]),
        "missing_data_before_gmp_transfer": [
            "Lab-scale feasibility batch yield & impurity profile (currently in silico assumptions)",
            "Qualified analytical method verification (LOD/LOQ/linearity)",
            "Real-time stability & forced-degradation kinetics",
            "WP-09 regulatory agency alignment on phase-appropriate release limits",
        ],
    }
    pkg["tech_transfer_sha256"] = canonical_sha256_hex(pkg)
    return pkg
