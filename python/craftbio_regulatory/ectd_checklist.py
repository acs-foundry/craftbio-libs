"""WP-09 eCTD Module 3 / IND-CTA Gap Checklist (Linked to WP-08 Hashes) & WP-10 Handoff Builder.

Strictly distinguishes:
- `in_silico_only`: descriptor generated in WP-05..WP-08 (with exact artifact SHA-256 hash).
- `requires_experimental_wp07_g7`: requires wet-lab / GLP / analytical batch data (Gate G7).
- `not_started`: no data or descriptor started yet (e.g. reference standards, container-closure, SEND).
Never simulates measured analytical, toxicology, or clinical data.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    assert_wp09_invariants,
    enforce_wp09_scope_and_modality,
)


def _file_sha256(path: Path | None) -> str | None:
    if path is None or not path.is_file():
        return None
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_ectd_module3_checklist(
    *,
    pilot_slug: str,
    target: str,
    indication: str,
    lead_candidate_id: str,
    modality: str,
    wp08_pilot_dir: Path | None,
    wp07_handoff: dict[str, Any] | None,
    guidance_map: dict[str, Any],
    fto_result: dict[str, Any],
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Generate eCTD Module 3 (3.2.S & 3.2.P) + Nonclinical/Clinical gap checklist linked to WP-08 file hashes."""
    scope_res = enforce_wp09_scope_and_modality(
        target=target, indication=indication, modality=modality, allowlist_path=allowlist_path
    )

    wp08_files = {}
    if wp08_pilot_dir and wp08_pilot_dir.is_dir():
        for fname in (
            "production_pnts.json",
            "route_comparison.csv",
            "qc_spec.json",
            "coa_template.json",
            "tech_transfer_package.json",
            "supplier_budget.json",
            "g8_summary.json",
            "g8_ledger.jsonl",
        ):
            fpath = wp08_pilot_dir / fname
            wp08_files[fname] = {
                "exists": fpath.is_file(),
                "path": str(fpath.name),
                "sha256": _file_sha256(fpath),
            }

    still_pend_cnt = guidance_map["pending_wp09_summary"]["still_pending"]
    resolved_cnt = guidance_map["pending_wp09_summary"]["resolved_by_source"]
    cmc_present = bool(wp08_files.get("production_pnts.json", {}).get("exists"))

    module3_sections = [
        {
            "ectd_section": "3.2.S.1 General Information",
            "topic": "Nomenclature, primary sequence/structure, chemical modifications, molecular weight",
            "status": "in_silico_only" if cmc_present else "not_started",
            "existing_evidence": "WP-01/03/05/08 ProductionPNT descriptor & ComplianceGate screening" if cmc_present else "Missing WP-08 ProductionPNT",
            "evidence_sha256": (wp08_files.get("production_pnts.json") or {}).get("sha256"),
            "pending_items": ["Confirm INN/USAN nomenclature and experimentally verified primary structure (LC-MS/MS, NMR)."],
        },
        {
            "ectd_section": "3.2.S.2 Manufacture",
            "topic": "Route selection, unit operations, CPPs, IPCs, batch formula & process validation",
            "status": "in_silico_only" if cmc_present else "not_started",
            "existing_evidence": "WP-08 route_comparison.csv & tech_transfer_package.json (CPPs/IPCs, no wet SOP)" if cmc_present else "Missing WP-08 tech transfer",
            "evidence_sha256": (wp08_files.get("tech_transfer_package.json") or {}).get("sha256"),
            "pending_items": [
                "Execute Gate G7 non-GMP feasibility batch to replace yield assumptions with measured process yields.",
                "Select qualified GMP CDMO (human procurement; outside CraftBio) and lock master batch record.",
            ],
        },
        {
            "ectd_section": "3.2.S.3 Characterisation",
            "topic": "Elucidation of structure, physicochemical properties & process/product-related impurities",
            "status": "requires_experimental_wp07_g7",
            "existing_evidence": "WP-08 expected impurity catalog & WP-04/WP-05 in silico structural/folding descriptors",
            "evidence_sha256": (wp08_files.get("qc_spec.json") or {}).get("sha256"),
            "pending_items": [
                "Experimental LC-HRMS/MS, impurity profiling (deletions/n-1/dsRNA/capping/empty capsids/ICH M7 mutagenic reagents).",
            ],
        },
        {
            "ectd_section": "3.2.S.4 Control of Drug Substance",
            "topic": "Specifications, analytical procedures, method validation & batch CoA analyses",
            "status": "requires_experimental_wp07_g7",
            "existing_evidence": f"WP-08 qc_spec.json + coa_template.json (100% pending_measurement) + WP-09 map ({resolved_cnt} resolved_by_source, {still_pend_cnt} still_pending)",
            "evidence_sha256": (wp08_files.get("coa_template.json") or {}).get("sha256"),
            "pending_items": [
                "Replace CoA pending_measurement with qualified analytical test results on tox and GMP clinical batches.",
                f"Resolve {still_pend_cnt} agency-dependent pending_wp09 specification items at Pre-IND / EMA Scientific Advice.",
            ],
        },
        {
            "ectd_section": "3.2.S.5 Reference Standards or Materials",
            "topic": "Primary & working reference standard qualification",
            "status": "not_started",
            "existing_evidence": "None (requires physical batch)",
            "evidence_sha256": None,
            "pending_items": ["Qualify characterized reference standard prior to GLP toxicology and Phase 1 release testing."],
        },
        {
            "ectd_section": "3.2.S.6 Container Closure System (DS)",
            "topic": "Primary storage containers, extractables/leachables & freeze-thaw compatibility",
            "status": "not_started",
            "existing_evidence": "None",
            "evidence_sha256": None,
            "pending_items": ["Define DS storage container (cryobags/HDPE/glass vials) and extractables/leachables study plan."],
        },
        {
            "ectd_section": "3.2.S.7 Stability (DS)",
            "topic": "Stability summary, ICH Q1 protocol & real-time/accelerated data",
            "status": "requires_experimental_wp07_g7",
            "existing_evidence": "WP-08 stability plan descriptor (storage/stress conditions & sensitive CQAs)",
            "evidence_sha256": (wp08_files.get("production_pnts.json") or {}).get("sha256"),
            "pending_items": ["Execute ICH Q1 (2026) real-time, accelerated, and freeze-thaw stability on feasibility and GMP lots."],
        },
        {
            "ectd_section": "3.2.P.1-3.2.P.4 Drug Product Description, Formulation & Excipients",
            "topic": "Composition, LNP/conjugate/vector delivery system, novel excipient safety & overages",
            "status": "in_silico_only" if cmc_present else "not_started",
            "existing_evidence": "WP-06 delivery composition/CQA handoff + WP-08 ProductionPNT (all proxies uncalibrated_pending_wp02)",
            "evidence_sha256": (wp08_files.get("g8_summary.json") or {}).get("sha256"),
            "pending_items": [
                "Verify novel excipient (ionizable lipid / PEG-lipid / GalNAc linker) DMF or standalone safety qualification.",
                "Confirm drug-device combination requirements (21 CFR Part 4 / EU MDR) if SC pen or intravitreal syringe used.",
            ],
        },
        {
            "ectd_section": "3.2.P.5-3.2.P.8 Control of Drug Product, Container Closure & Stability",
            "topic": "DP release specs (sterility USP <71>, LAL <85>, particulates <788>/<789>, DLS/EE%), validation & shelf life",
            "status": "requires_experimental_wp07_g7",
            "existing_evidence": "WP-08 DP QC specification & CoA template (100% pending_measurement)",
            "evidence_sha256": (wp08_files.get("coa_template.json") or {}).get("sha256"),
            "pending_items": [
                "Execute sterile filtration/aseptic media fills, LNP/DP stability, extractables/leachables, and compendial method suitability.",
            ],
        },
    ]

    nonclinical_clinical_roadmap = {
        "module_4_nonclinical": [
            {
                "workstream": "Primary & Secondary Pharmacology / Off-Target Specificity",
                "status": "requires_experimental_wp07_g7",
                "wp07_wp08_link": "WP-04/WP-05 in silico off-target (47-gene prototype only) & WP-07 uncalibrated EC50/IC50",
                "requirement": (
                    "Primary human cell potency, full GRCh38 RNA-seq / GUIDE-seq / CHANGE-seq unbiased off-target & translocation battery (FDA Jan 2024 Genome Editing)."
                    if modality.startswith("somatic_")
                    else "Primary human target-cell potency/selectivity (SPR/BLI or RT-qPCR/RNA-seq off-target) + safety pharmacology (ICH S7A/S7B)."
                ),
            },
            {
                "workstream": "Nonclinical PK, Biodistribution & Species Selection (ICH S6(R1) / M3(R2))",
                "status": "in_silico_only",
                "wp07_wp08_link": f"WP-07 PBPK/PD handoff ({(wp07_handoff or {}).get('handoff_sha256')}); t1/2 calibrated (n=12-14), Kp/f_esc/ADA uncalibrated_pending_wp02",
                "requirement": "Confirm pharmacologically relevant species, measure tissue Kp / plasma PK / ADA, and test WP-07 falsification triggers.",
            },
            {
                "workstream": "GLP Repeat-Dose Toxicology, Genotoxicity & CDISC/SEND",
                "status": "not_started",
                "wp07_wp08_link": "WP-07 safety margin falsification trigger (<3x NOAEL vs clinical dose)",
                "requirement": f"GLP tox per {'ICH S9 (oncology)' if indication == 'cancer' else 'ICH M3(R2) / S6(R1)'} with CDISC SENDIG v3.1.1 datasets and 3Rs minimization.",
            },
        ],
        "module_5_initial_clinical": [
            {
                "workstream": "Pre-IND / EMA Scientific Advice & FIH SAD/MAD Protocol",
                "status": "not_started",
                "wp07_wp08_link": f"WP-09 guidance map ({guidance_map['guidance_map_sha256'][:12]}) & FTO risk='{fto_result['fto_risk_label']}'",
                "requirement": "Human regulatory affairs briefing book, FIH MABEL/NOAEL starting dose, PD biomarker endpoints (HbA1c / MRI-PDFF / ALT / BCVA-CST), and LTFU plan if somatic editing.",
            }
        ],
        "cdisc_send_and_3rs_ref": {
            "cdisc_send_status": guidance_map["pre_ind_scientific_advice_outline"]["cdisc_send_readiness"]["status"],
            "three_rs_status": guidance_map["pre_ind_scientific_advice_outline"]["three_rs_plan"]["status"],
        },
    }

    counts = {
        "in_silico_only": sum(1 for s in module3_sections if s["status"] == "in_silico_only"),
        "requires_experimental_wp07_g7": sum(1 for s in module3_sections if s["status"] == "requires_experimental_wp07_g7"),
        "not_started": sum(1 for s in module3_sections if s["status"] == "not_started"),
    }

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp09-ectd-checklist/1.0",
        "descriptor_only": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "pilot_slug": pilot_slug,
        "lead_candidate_id": lead_candidate_id,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "wp08_source_artifacts_verified": wp08_files,
        "module3_status_counts": counts,
        "ectd_module3_sections": module3_sections,
        "nonclinical_clinical_roadmap": nonclinical_clinical_roadmap,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    out["checklist_sha256"] = canonical_sha256_hex(out)
    assert_wp09_invariants(out)
    return out


def build_wp10_handoff(
    *,
    portfolio: dict[str, Any],
    pilot_summaries: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Generate structured `regulatory/wp09/handoff_wp10.json` for WP-10 Campaign Orchestrator & Active Learning."""
    per_pilot_inputs = []
    for row in portfolio["pilots"]:
        slug = row["pilot_slug"]
        ps = pilot_summaries[slug]
        per_pilot_inputs.append(
            {
                "pilot_slug": slug,
                "human_target": row["human_target"],
                "indication": row["indication"],
                "lead_candidate_id": row["lead_candidate_id"],
                "lead_modality": row["lead_modality"],
                "g9_decision": ps["campaign_g9_decision"],
                "fto_risk_label": row["fto_risk_label"],
                "pending_wp09_still_pending": row["pending_wp09_still_pending_count"],
                "base_scenario_recommendation": row["sensitivity_scenarios"]["base"]["recommendation"],
                "g9_summary_sha256": ps["summary_sha256"],
                "g9_ledger_final_chain_sha256": ps["ledger"]["final_chain_sha256"],
            }
        )

    handoff: dict[str, Any] = {
        "schema_version": "craftbio-wp09-to-wp10-handoff/1.0",
        "descriptor_only": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "portfolio_sha256": portfolio["portfolio_sha256"],
        "pilots": per_pilot_inputs,
        "open_questions_for_wp10_dbtl": [
            "Which Gate G7 wet-lab assay yields highest expected information gain (VOI) to recalibrate WP-02/04/06/07 models currently marked uncalibrated_pending_wp02 (endosomal escape f_esc, hepatic Kp, IC50/EC50, dsRNA/cytokine reactogenicity)?",
            "How should WP-10 Bayesian optimization / active-learning acquisition functions penalize high FTO encumbrance (CleanCap, PIE circRNA, SM-102/ALC-0315, CRISPR/BE/PE, US8129343) vs design-around routes?",
            "How will WP-10 bind physical G7 assay results and CDISC/SEND tables into the WP-01 SHA-256 Campaign ledger to automatically re-evaluate G4/G6/G8/G9 gates?",
        ],
        "inherited_assumptions_and_blockers": [
            "Zero unconditional pass decisions across G4, G6, G8, and G9; all 5 pilots remain conditional_pass pending Gate G7 experimental measurements.",
            "CoA templates are 100% pending_measurement; CMC yields/budgets are order-of-magnitude in silico assumptions.",
            "Preliminary FTO screening used curated offline public snapshots and NEVER replaces formal sequence/Markush legal FTO clearance by patent counsel.",
            "Unresolved limits: pep_mhc1_immunogenicity=not_evaluated; off-target index on 47-gene prototype (full_grch38_verified=False); turner2004.py lacks pseudoknots & m1Psi parameters.",
        ],
        "priority_missing_data_for_recalibration": [
            "Paired experimental DLS/EE%/transfection datasets for LNP calibration (WP-06 -> WP-02).",
            "Measured human/NHP PK Kp, ADA/NAb titers, and primary hepatocyte/islet EC50/IC50 for WP-07 recalibration.",
            "Full GRCh38 transcriptome/genome FASTA mounted locally for full-scale off-target verification.",
            "Live credentials/network run of EPO OPS (EPO_OPS_KEY/SECRET), SureChEMBL, ClinicalTrials.gov v2, and formal patent-attorney sequence search.",
        ],
    }
    handoff["handoff_sha256"] = canonical_sha256_hex(handoff)
    assert_wp09_invariants(handoff)
    return handoff
