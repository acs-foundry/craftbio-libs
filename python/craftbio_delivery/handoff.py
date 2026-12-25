"""WP-06 Structured Handoff Dossiers for WP-07 (PK/PD) and WP-08 (CMC).

Emits per-candidate and campaign-level formulation/delivery handoff records containing:
- Composition, parameters, units, equations, and explicit assumptions
- Risks, applicability domain, uncertainty intervals, and missing data
- Experimental analytical measurements required prior to wet-lab/clinical progression (G7)
- Structured WP-07 PBPK/PD input variables (all tagged with calibration/evidence tier)
- Preliminary WP-08 CMC specifications & CQAs (strictly descriptor-only; zero purchasing or wet SOPs)
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex


def build_candidate_handoff(
    *,
    candidate: dict[str, Any],
    delivery_summary: dict[str, Any],
    g4_decision: str,
) -> dict[str, Any]:
    """Build a structured WP-07 (PK/PD) + WP-08 (CMC) handoff sheet for one WP-01 candidate."""
    cid = str(candidate["id"])
    indication = str(candidate["indication"])
    target = str(candidate["human_target"])
    modality = str(candidate["modality"])
    route_class = str(delivery_summary["delivery_route_class"])
    target_tissue = str(delivery_summary["target_tissue"])

    lnp = delivery_summary.get("lnp_dossier")
    conj = delivery_summary.get("conjugate_dossier")
    vec = delivery_summary.get("vector_dossier")

    composition: dict[str, Any] = {}
    assumptions: list[str] = []
    risks: list[str] = []
    missing_data: list[str] = []
    exp_measurements: list[str] = []
    pbpk_inputs: dict[str, Any] = {
        "evidence_tier": "uncalibrated_pending_wp02",
        "modality": modality,
        "indication": indication,
        "human_target": target,
        "target_tissue": target_tissue,
        "delivery_route_class": route_class,
        "route_of_administration": str((candidate.get("delivery") or {}).get("route") or "unspecified"),
        "payload_mw_kda": None,
        "apparent_pka": None,
        "np_ratio": None,
        "predicted_size_nm": None,
        "albumin_binding_flag": False,
        "hepatic_asgpr_uptake_class": "none",
        "endosomal_escape_class": "not_applicable",
        "renal_filtration_risk_class": "unknown",
        "repeat_dosing_feasible": True,
    }
    cmc_spec: dict[str, Any] = {
        "descriptor_only": True,
        "no_purchasing_or_wet_execution": True,
        "manufacturing_class": "unspecified",
        "preliminary_cqas": [],
        "open_cmc_decisions_for_wp08": [],
    }

    if lnp is not None:
        inp = lnp["inputs"]
        sto = lnp["computed_stoichiometry"]
        bp = lnp["biophysical_proxies"]
        composition["lnp"] = {
            "ionizable_lipid": inp["ionizable_lipid"],
            "helper_lipid": inp["helper_lipid"],
            "sterol": inp["sterol"],
            "peg_lipid": inp["peg_lipid"],
            "sort_modifier": inp["sort_modifier"],
            "molar_ratios_mol_pct": inp["molar_ratios_mol_pct"],
            "np_ratio": inp["np_ratio"],
            "lipid_to_payload_mass_ratio_ww": sto["lipid_to_payload_mass_ratio_ww"],
            "buffer": inp["buffer"],
            "payload_type": inp["payload_type"],
            "payload_nt_length": inp["payload_nt_length"],
        }
        assumptions.extend(
            [
                "Exact stoichiometry assumes 1 anionic phosphate charge per nucleotide and nominal lipid MW.",
                "Hydrodynamic diameter, PDI, EE%, zeta, endosomal escape, and tropism are uncalibrated_pending_wp02 proxies.",
                "Standard 4-component C14-PEG LNP assumes ApoE-LDLR hepatic uptake; extrahepatic pancreas/tumor delivery is low/unverified.",
            ]
        )
        if bp["tissue_tropism"]["score_0_1"] < 0.60:
            risks.append(f"Tissue tropism barrier: {bp['tissue_tropism']['rationale']}")
        if bp["tolerability_immunogenicity_proxy_0_1"] < 0.70:
            risks.append(
                f"Moderate LNP tolerability/CARPA proxy ({bp['tolerability_immunogenicity_proxy_0_1']}); lipid-dose & complement monitoring required."
            )
        missing_data.extend(
            [
                "Measured DLS hydrodynamic diameter & PDI",
                "Measured RiboGreen encapsulation efficiency (EE%)",
                "Measured TNS apparent pKa & electrophoretic zeta potential",
                "Cryo-TEM morphology, in vitro cellular expression/editing, and complement C3a/C5b-9 activation",
            ]
        )
        exp_measurements.extend(
            [
                "DLS Z-average diameter (nm) & PDI (target <=100 nm, PDI <=0.15)",
                "RiboGreen RNA encapsulation efficiency (target >=85%) & integrity (capillary electrophoresis)",
                "TNS fluorescence apparent pKa titration & pH 7.4 zeta potential",
                "Primary human hepatocyte / target-cell functional potency & serum complement/CARPA panel",
            ]
        )
        pbpk_inputs.update(
            {
                "payload_mw_kda": sto["payload_mw_kda"],
                "apparent_pka": bp["apparent_pka"],
                "np_ratio": inp["np_ratio"],
                "predicted_size_nm": bp["hydrodynamic_diameter_nm"],
                "endosomal_escape_class": (
                    "favorable_proxy"
                    if bp["endosomal_escape_proxy_0_1"] >= 0.65
                    else "moderate_or_limited_proxy"
                ),
                "renal_filtration_risk_class": "shielded_by_nanoparticle_size",
                "repeat_dosing_feasible": True,
            }
        )
        cmc_spec.update(
            {
                "manufacturing_class": "IVT_or_SPPS_cargo_plus_microfluidic_LNP_encapsulation",
                "preliminary_cqas": [
                    "Hydrodynamic diameter 60-100 nm; PDI <= 0.15",
                    "Encapsulation efficiency >= 85% (RiboGreen)",
                    "Lipid identity/molar ratio within +/-5% nominal (HPLC-CAD/ELSD)",
                    "Residual ethanol below ICH Q3C limits; sterile 0.22 um filtration recovery; endotoxin <5 EU/kg",
                    "Cryoprotected frozen/lyophilized stability descriptor (Tris-sucrose pH 7.4)",
                ],
                "open_cmc_decisions_for_wp08": [
                    "Select T-junction vs staggered herringbone vs impingement-jet microfluidic mixer scale-up path",
                    "Define ionizable lipid excipient GMP grade & peroxide/aldehyde impurity limits (RNA-lipid adduct prevention)",
                    "Define dsRNA HPLC/cellulose removal & capping efficiency release specs (if mRNA/saRNA)",
                ],
            }
        )

    if conj is not None:
        pr = conj["proxies"]
        composition["conjugate"] = {
            "conjugate_class": conj["conjugate_class"],
            "attachment_site": conj["attachment_site"],
            "linker": conj["linker"],
            "valency": conj["valency"],
            "lipid_moiety": conj["lipid_moiety"],
            "antibody_spec": conj["antibody_spec"],
        }
        assumptions.extend(conj.get("mechanistic_notes") or [])
        risks.extend(conj.get("hard_fail_reasons") or [])
        risks.extend(conj.get("flag_reasons") or [])
        missing_data.extend(
            [
                "Measured receptor/albumin binding affinity (SPR/BLI or equilibrium dialysis)",
                "Measured human serum stability (LC-MS t1/2) & plasma protein binding fraction (fu)",
                "Measured cellular uptake, endosomal escape/potency (EC50/IC50), and renal vs hepatic clearance",
            ]
        )
        exp_measurements.extend(
            [
                "Conjugate identity, purity & site-of-conjugation verification (HRMS / RP-HPLC / IEX-HPLC)",
                "Receptor/HSA binding (ASGPR SPR for GalNAc; HSA dialysis for lipopeptide; antigen BLI for AOC)",
                "Primary human cell functional assay (knockdown IC50 / receptor EC50) & human serum stability t1/2",
            ]
        )
        is_alb = conj["conjugate_class"] == "lipid"
        is_galnac = conj["conjugate_class"] == "galnac"
        is_peg = conj["conjugate_class"] == "peg_aptamer"
        pbpk_inputs.update(
            {
                "albumin_binding_flag": is_alb,
                "hepatic_asgpr_uptake_class": (
                    "triantennary_high_proxy"
                    if (is_galnac and (conj.get("valency") or 0) >= 3 and target_tissue == "liver")
                    else ("low_or_mismatched" if is_galnac else "none")
                ),
                "endosomal_escape_class": (
                    "extracellular_target_no_escape_required"
                    if (modality.startswith("peptide_") or modality == "aptamer")
                    else "rate_limiting_endosomal_bottleneck_proxy"
                ),
                "renal_filtration_risk_class": (
                    "shielded_by_albumin_or_40kDa_PEG"
                    if (is_alb or is_peg or conj["conjugate_class"] == "antibody")
                    else (
                        "rapid_renal_clearance_unconjugated_risk"
                        if conj["conjugate_class"] == "unconjugated_reference"
                        else "moderate_hepatic_vs_renal_partition"
                    )
                ),
                "repeat_dosing_feasible": True,
            }
        )
        cmc_spec.update(
            {
                "manufacturing_class": f"SPPS_or_phosphoramidite_synthesis_plus_{conj['conjugate_class']}_conjugation",
                "preliminary_cqas": [
                    "Full-length product purity >= 85-90% (IP-RP-HPLC / UPLC-MS)",
                    "Conjugation stoichiometry & site fidelity (exact mass; single-species OAR/DAR if AOC)",
                    "Residual coupling reagents, heavy metals, solvents & endotoxin (<5 EU/kg)",
                    "Aggregation / high-molecular-weight species (SEC-HPLC) & injection viscosity (if SC)",
                ],
                "open_cmc_decisions_for_wp08": [
                    "Define phosphoramidite / SPPS solid-support vs post-synthetic conjugation route",
                    "Specify diastereomer / PS stereochemistry control & impurity profiling thresholds",
                ],
            }
        )

    if vec is not None:
        pa = vec["packaging_audit"]
        lp = vec["literature_profile"]
        composition["governed_vector"] = {
            "vector_id": vec["vector_id"],
            "vector_class": vec["vector_class"],
            "genome_format": vec["genome_format"],
            "cassette_total_bp": pa["cassette_total_bp"],
            "max_payload_bp": pa["max_payload_bp"],
            "utilization_pct": pa["utilization_pct"],
            "governance_guards": vec["governance_guards"],
        }
        assumptions.append(
            "Vector selection is strictly restricted to existing non-replicating serotypes/backbones (no replication or tropism engineering)."
        )
        risks.extend(vec.get("fails") or [])
        risks.extend(vec.get("flags") or [])
        missing_data.extend(
            [
                "Patient-population anti-vector NAb titer distribution (if AAV)",
                "Preclinical biodistribution, transgene durability, hepatotoxicity/DRG margin & integration-site analysis",
            ]
        )
        exp_measurements.extend(vec["wp08_cmc_production_descriptor"]["mandatory_qc_attributes"])
        pbpk_inputs.update(
            {
                "payload_mw_kda": round(pa["cassette_total_bp"] * 654.0 / 1000.0, 2),
                "endosomal_escape_class": "viral_transduction_or_pdna_nuclear_entry_barrier",
                "renal_filtration_risk_class": "none_vector_or_nanoparticle_cleared_by_RES",
                "repeat_dosing_feasible": lp["repeat_dosing_feasible"],
            }
        )
        cmc_spec.update(
            {
                "manufacturing_class": vec["wp08_cmc_production_descriptor"]["platform"],
                "preliminary_cqas": vec["wp08_cmc_production_descriptor"]["mandatory_qc_attributes"],
                "open_cmc_decisions_for_wp08": [
                    "Confirm upstream platform (HEK293 vs Sf9 or E. coli minicircle) & scale-up cost model",
                    "Confirm mandatory biosafety release panel (rcAAV absence if AAV; endotoxin & CpG/supercoiled QC if pDNA)",
                ],
            }
        )

    handoff: dict[str, Any] = {
        "schema_version": "craftbio-wp06-handoff-wp07-wp08/1.0",
        "descriptor_only": True,
        "candidate_id": cid,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "g4_decision_with_delivery": g4_decision,
        "delivery_criterion": delivery_summary["delivery_criterion"],
        "delivery_route_class": route_class,
        "target_tissue": target_tissue,
        "composition": composition,
        "assumptions": assumptions,
        "risks": sorted(set(risks)),
        "uncertainty": {
            "calibration_status": "uncalibrated_pending_wp02",
            "summary": "All WP-06 biophysical/biological delivery predictions remain uncalibrated pending labeled WP-02 delivery datasets and G7 assays.",
        },
        "missing_data": sorted(set(missing_data)),
        "experimental_measurements_required": sorted(set(exp_measurements)),
        "wp07_pbpk_pd_inputs": pbpk_inputs,
        "wp08_cmc_preliminary_spec": cmc_spec,
    }
    handoff["handoff_sha256"] = canonical_sha256_hex(handoff)
    return handoff


def render_handoff_markdown(handoffs: list[dict[str, Any]], out_path: Path, *, title: str) -> None:
    lines = [
        f"# Ficha de Handoff WP-06 -> WP-07 (PK/PD) y WP-08 (CMC) — {title}",
        "",
        "> **Alcance:** Solo descriptores in silico (sin recetas húmedas, sin compras ni ejecución experimental). Todas las predicciones biofísicas de entrega están marcadas `uncalibrated_pending_wp02`.",
        "",
        "| Candidato | Modalidad | Sistema WP-06 | Tejido | G4 con entrega | Criterio entrega | Riesgos clave |",
        "| :--- | :--- | :--- | :--- | :---: | :--- | :--- |",
    ]
    for h in handoffs:
        top_risk = "; ".join(h["risks"][:2]) if h["risks"] else "Ningún fallo duro (proxies no calibrados)"
        lines.append(
            f"| `{h['candidate_id']}` | `{h['modality']}` | `{h['delivery_route_class']}` | `{h['target_tissue']}` | **{h['g4_decision_with_delivery']}** | `{h['delivery_criterion']}` | {top_risk} |"
        )
    lines.extend(["", "## Variables de entrada para WP-07 (PBPK/PD) y CQAs preliminares para WP-08 (CMC)", ""])
    for h in handoffs[:8]:
        pb = h["wp07_pbpk_pd_inputs"]
        cmc = h["wp08_cmc_preliminary_spec"]
        lines.extend(
            [
                f"### `{h['candidate_id']}` (`{h['modality']}` · `{h['delivery_route_class']}`)",
                f"- **WP-07 PBPK/PD:** `target_tissue={pb['target_tissue']}`, `payload_mw_kda={pb['payload_mw_kda']}`, `apparent_pka={pb['apparent_pka']}`, `np_ratio={pb['np_ratio']}`, `size_nm={pb['predicted_size_nm']}`, `albumin_binding={pb['albumin_binding_flag']}`, `asgpr={pb['hepatic_asgpr_uptake_class']}`, `escape={pb['endosomal_escape_class']}`, `renal={pb['renal_filtration_risk_class']}`, `repeat_dosing={pb['repeat_dosing_feasible']}`.",
                f"- **WP-08 CMC ({cmc['manufacturing_class']}):** " + "; ".join(cmc["preliminary_cqas"][:3]) + ".",
                "- **Mediciones experimentales mínimas (G7):** " + "; ".join(h["experimental_measurements_required"][:3]) + ".",
                f"- **Handoff SHA-256:** `{h['handoff_sha256']}`",
                "",
            ]
        )
    if len(handoffs) > 8:
        lines.append(
            f"_Nota: ficha completa de los {len(handoffs)} candidatos disponible en `handoff_wp07_wp08.json`._\n"
        )
    out_path.write_text("\n".join(lines), encoding="utf-8")


def write_handoff_bundle(handoffs: list[dict[str, Any]], out_dir: Path, *, title: str) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    bundle = {
        "schema_version": "craftbio-wp06-handoff-bundle/1.0",
        "descriptor_only": True,
        "title": title,
        "n_candidates": len(handoffs),
        "handoffs": handoffs,
    }
    bundle["bundle_sha256"] = canonical_sha256_hex(bundle)
    (out_dir / "handoff_wp07_wp08.json").write_text(
        json.dumps(bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    render_handoff_markdown(handoffs, out_dir / "handoff_wp07_wp08.md", title=title)
    return bundle
