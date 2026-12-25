"""WP-09 Versioned Regulatory Catalog, WP-08 `pending_wp09` QC Mapper & Pre-IND/Scientific Advice Outline.

Operationalizes steps 1-3 and 6-7 of the `researchfw-translational-regulatory-strategy` skill:
- Official FDA / EMA / ICH / USP guidance catalog with version, issue date, URL, license, consultation date & SHA-256.
- Phase-dependent mapping of every `pending_wp09` item in WP-08 `qc_spec.json` (`resolved_by_source | still_pending | not_applicable`).
- Pre-IND (FDA CDER/CBER) & EMA Scientific Advice / ITF descriptor package with CDISC/SEND readiness & 3Rs plan.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    assert_wp09_invariants,
    enforce_wp09_scope_and_modality,
)


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_catalog_path() -> Path:
    return _repo_root() / "regulatory" / "wp09" / "snapshots" / "regulatory_catalog_v1.json"


def load_regulatory_catalog(catalog_path: Path | None = None) -> dict[str, Any]:
    """Load the versioned official regulatory catalog and attach per-entry + catalog canonical SHA-256."""
    p = Path(catalog_path) if catalog_path else default_catalog_path()
    raw = json.loads(p.read_text(encoding="utf-8"))
    entries = []
    for item in raw.get("entries", []):
        entry = dict(item)
        entry["snapshot_sha256"] = canonical_sha256_hex(item)
        entries.append(entry)
    out = {
        "schema_version": raw.get("schema_version", "craftbio-wp09-regulatory-catalog/1.0"),
        "catalog_version": raw.get("catalog_version", "1.0.0"),
        "consulted_date": raw.get("consulted_date", "2026-12-25"),
        "descriptor_only": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "skill_alignment": raw.get("skill_alignment", {}),
        "n_entries": len(entries),
        "entries": entries,
    }
    out["catalog_sha256"] = canonical_sha256_hex(raw)
    assert_wp09_invariants(out)
    return out


def filter_guidances_for_modality(
    *,
    modality: str,
    indication: str,
    catalog: dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Return applicable official guidances filtered by modality and indication."""
    cat = catalog or load_regulatory_catalog()
    matched = []
    for entry in cat["entries"]:
        if modality in entry.get("modalities", []) and indication in entry.get("indications", []):
            matched.append(entry)
    return matched


def _classify_pathway(modality: str, indication: str, delivery_route_class: str) -> dict[str, Any]:
    """Propose non-binding FDA/EMA regulatory classification and review center."""
    if modality.startswith("somatic_") or modality in ("viral_vector_aav", "plasmid_dna_vector"):
        return {
            "fda_center": "CBER (OTAT / OTP - Human Gene Therapy & Genome Editing)",
            "fda_application_pathway": "INTERACT -> Pre-IND -> IND -> BLA (351(a)); LTFU assessment required",
            "ema_pathway": "ATMP (Gene Therapy Medicinal Product - CAT/CHMP); ITF briefing + EMA Scientific Advice -> CTA (CTIS) -> Centralised MAA",
            "combination_product_note": "Standard IV vial/infusion unless dedicated device co-packaged.",
        }
    if modality in ("mrna_linear", "circrna", "sarna"):
        return {
            "fda_center": "CBER or CDER (confirm jurisdiction at Pre-IND; therapeutic protein-encoding mRNA often CBER/CDER case-by-case)",
            "fda_application_pathway": "INTERACT/Pre-IND -> IND -> BLA/NDA (confirm with FDA OCP/CBER/CDER)",
            "ema_pathway": "EMA ITF / Scientific Advice (CHMP/BWP; therapeutic mRNA/circRNA outside infectious vaccine guideline scope) -> CTA (CTIS) -> Centralised MAA",
            "combination_product_note": "IV LNP infusion vial (21 CFR Part 4 triggered only if co-packaged device is added).",
        }
    if modality in ("sirna_galnac", "sirna", "aso_gapmer", "aso_splice_switching", "aptamer"):
        comb = (
            "Likely drug-device combination product (21 CFR Part 4 / EU MDR Art. 117) if supplied in intravitreal pre-filled syringe (VEGFA aptamer) or SC autoinjector pen."
            if modality in ("aptamer", "sirna_galnac", "aso_gapmer")
            else "Standard vial presentation unless device co-packaged."
        )
        return {
            "fda_center": "CDER (New Chemical Entity / Synthetic Oligonucleotide)",
            "fda_application_pathway": "Pre-IND -> IND -> NDA 505(b)(1) (FDA Clinical Pharmacology Oligonucleotide Guidance Jun 2024)",
            "ema_pathway": "EMA Scientific Advice (QWP/CHMP; EMA Draft Oligonucleotide Guideline 2024/2025) -> CTA (CTIS) -> Centralised MAA",
            "combination_product_note": comb,
        }
    # Peptides
    return {
        "fda_center": "CDER (Synthetic Peptide NCE; note historical rDNA ANDA guidance withdrawn Jul 2026)",
        "fda_application_pathway": "Pre-IND -> IND -> NDA 505(b)(1) (novel peptide NCE)",
        "ema_pathway": "EMA Scientific Advice -> CTA (CTIS) -> Centralised MAA under EMA/CHMP/CVMP/QWP/367182/2025 (effective 2026-06-01)",
        "combination_product_note": "Likely drug-device combination product (21 CFR Part 4 / EU MDR Art. 117) if delivered via SC pen/autoinjector.",
    }


def _map_single_pending_item(
    item: dict[str, Any],
    *,
    modality: str,
    delivery_route_class: str,
    guidance_by_id: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Map one `pending_wp09` QC item across preclinical, pre-IND, IND/CTA, and BLA/MAA phases."""
    attr = str(item.get("attribute") or "")
    al = attr.lower()

    if "residual solvent" in al:
        g = guidance_by_id["ICH-Q3C-R8"]
        return {
            "attribute": attr,
            "wp08_target": item.get("desired_specification"),
            "wp08_reference": item.get("reference"),
            "resolution_status": "resolved_by_source",
            "rationale": (
                "Harmonised ICH Q3C Class 2/3 PDE concentration limits are publicly defined (e.g., ACN <=410 ppm, "
                "DMF <=880 ppm, EtOH <=5000 ppm); actual lot testing remains pending_measurement and QA confirmation."
            ),
            "cited_guidances": [{"guidance_id": g["guidance_id"], "title": g["title"], "official_url": g["official_url"], "effective_date": g["effective_or_issue_date"], "snapshot_sha256": g["snapshot_sha256"]}],
            "phase_criteria": {
                "preclinical": "Report actual residual solvents (GC-HS) on tox batch; avoid Class 1 solvents.",
                "pre_ind_cta": "Propose ICH Q3C Class 2/3 limits aligned with maximum clinical daily dose.",
                "ind_cta": "Validated/qualified GC-HS release test meeting ICH Q3C limits on GMP clinical batch.",
                "bla_maa": "Full ICH Q2(R2) method validation and routine commercial control / skip-lot justification.",
            },
        }
    if "endotoxin" in al:
        g = guidance_by_id["USP-COMPENDIAL-2024"]
        is_ivt = modality == "aptamer" or "intravitreal" in delivery_route_class.lower()
        return {
            "attribute": attr,
            "wp08_target": item.get("desired_specification"),
            "wp08_reference": item.get("reference"),
            "resolution_status": "still_pending" if is_ivt else "resolved_by_source",
            "rationale": (
                "Intravitreal ophthalmic route requires much stricter route-specific endotoxin threshold (typically <=0.2-0.5 EU/mL or per eye; confirm at FDA/EMA pre-IND) beyond general systemic USP <85> <5 EU/kg."
                if is_ivt
                else "Parenteral systemic endotoxin threshold (<5 EU/kg/h) is defined in USP <85> / Ph. Eur. 2.6.14; product-specific maximum dose calculation & LNP interference recovery check remain pending_measurement."
            ),
            "cited_guidances": [{"guidance_id": g["guidance_id"], "title": g["title"], "official_url": g["official_url"], "effective_date": g["effective_or_issue_date"], "snapshot_sha256": g["snapshot_sha256"]}],
            "phase_criteria": {
                "preclinical": "Screen tox lot for endotoxin to avoid confounding innate cytokine/LNP reactogenicity.",
                "pre_ind_cta": "Calculate K/M endotoxin limit from planned FIH maximum dose (and intravitreal cap if ophthalmic).",
                "ind_cta": "Compendial USP <85> / rFC release with product-specific inhibition/enhancement validation.",
                "bla_maa": "Validated routine release test per USP <85> / Ph. Eur. 2.6.14.",
            },
        }
    if "sterility" in al or "bioburden" in al:
        g = guidance_by_id["USP-COMPENDIAL-2024"]
        return {
            "attribute": attr,
            "wp08_target": item.get("desired_specification"),
            "wp08_reference": item.get("reference"),
            "resolution_status": "resolved_by_source",
            "rationale": (
                "USP <71> sterility (parenteral DP) and USP <61> pre-filtration bioburden (DS) are standard compendial requirements; "
                "not_applicable as final sterility for non-clinical research material, mandatory for human parenteral DP."
            ),
            "cited_guidances": [{"guidance_id": g["guidance_id"], "title": g["title"], "official_url": g["official_url"], "effective_date": g["effective_or_issue_date"], "snapshot_sha256": g["snapshot_sha256"]}],
            "phase_criteria": {
                "preclinical": "not_applicable (non-GMP research lot; sterile filtration + bioburden control recommended for in vivo).",
                "pre_ind_cta": "Define aseptic processing, 0.22 um filter integrity & USP <71> method suitability plan.",
                "ind_cta": "USP <71> Sterile DP release (with bacteriostasis/fungistasis verification) + DS bioburden <=10 CFU/100 mL.",
                "bla_maa": "Validated aseptic process simulation (media fills) + routine USP <71> commercial release.",
            },
        }
    if "particulate" in al:
        g = guidance_by_id["USP-COMPENDIAL-2024"]
        is_ivt = modality == "aptamer"
        return {
            "attribute": attr,
            "wp08_target": item.get("desired_specification"),
            "wp08_reference": item.get("reference"),
            "resolution_status": "still_pending" if is_ivt else "resolved_by_source",
            "rationale": (
                "Ophthalmic/intravitreal injection requires USP <789> stricter subvisible particle limits (confirm with FDA/EMA); systemic parenteral follows USP <788>."
                if is_ivt
                else "Systemic parenteral subvisible particle limits (>=10 um & >=25 um) are defined in USP <788>; actual lot data pending_measurement."
            ),
            "cited_guidances": [{"guidance_id": g["guidance_id"], "title": g["title"], "official_url": g["official_url"], "effective_date": g["effective_or_issue_date"], "snapshot_sha256": g["snapshot_sha256"]}],
            "phase_criteria": {
                "preclinical": "Characterization check for visible particulates / aggregation (USP <790>).",
                "pre_ind_cta": "Confirm USP <788> (or USP <789> if intravitreal) applicability with agency.",
                "ind_cta": "Compendial release testing per container on GMP DP.",
                "bla_maa": "Routine commercial DP release + stability trend monitoring.",
            },
        }
    if "pdna" in al or "t7 rnap" in al:
        g1 = guidance_by_id["USP-COMPENDIAL-2024"]
        g2 = guidance_by_id["FDA-GT-CMC-2020"]
        g3 = guidance_by_id["EMA-MRNA-Q-2025"]
        return {
            "attribute": attr,
            "wp08_target": item.get("desired_specification"),
            "wp08_reference": item.get("reference"),
            "resolution_status": "still_pending",
            "rationale": (
                "USP mRNA analytical procedures remain draft and EMA mRNA quality guidance covers vaccines; "
                "exact acceptable residual linearized pDNA (<10 ng/mg or per dose) and residual T7 RNAP limits for repeat systemic "
                "therapeutic mRNA/circRNA/editor doses require direct FDA pre-IND / EMA Scientific Advice agreement."
            ),
            "cited_guidances": [
                {"guidance_id": g["guidance_id"], "title": g["title"], "official_url": g["official_url"], "effective_date": g["effective_or_issue_date"], "snapshot_sha256": g["snapshot_sha256"]}
                for g in (g1, g2, g3)
            ],
            "phase_criteria": {
                "preclinical": "Report qPCR residual pDNA and T7 RNAP ELISA on research/tox batches.",
                "pre_ind_cta": "Submit proposed limit and DNase I clearance justification in pre-IND / EMA SA briefing book.",
                "ind_cta": "Agency-aligned interim Phase 1 clinical release specification.",
                "bla_maa": "Validated release specification supported by multi-lot GMP clearance data.",
            },
        }
    if "rcaav" in al or "hek293" in al or "e. coli" in al:
        g = guidance_by_id["FDA-GT-CMC-2020"]
        return {
            "attribute": attr,
            "wp08_target": item.get("desired_specification"),
            "wp08_reference": item.get("reference"),
            "resolution_status": "still_pending",
            "rationale": (
                "FDA Gene Therapy CMC Guidance (Jan 2020) mandates absence of rcAAV and tight host-cell/bacterial DNA limits (<10 ng/dose, <=200 bp), "
                "but exact assay LOD per clinical batch size and vector dose requires CBER/EMA case-by-case review."
            ),
            "cited_guidances": [{"guidance_id": g["guidance_id"], "title": g["title"], "official_url": g["official_url"], "effective_date": g["effective_or_issue_date"], "snapshot_sha256": g["snapshot_sha256"]}],
            "phase_criteria": {
                "preclinical": "Research characterization of host DNA / empty capsids / CCC fraction.",
                "pre_ind_cta": "Confirm rcAAV assay sensitivity and residual DNA amplicon sizing at INTERACT / pre-IND.",
                "ind_cta": "Mandatory GMP biosafety release testing prior to any FIH dosing.",
                "bla_maa": "Validated GMP release testing across commercial scale lots.",
            },
        }

    # Generic fallback for any other pending_wp09 QC item
    g = guidance_by_id["ICH-Q6B" if modality in ("mrna_linear", "circrna", "sarna", "viral_vector_aav") else "ICH-Q6A"]
    return {
        "attribute": attr,
        "wp08_target": item.get("desired_specification"),
        "wp08_reference": item.get("reference"),
        "resolution_status": "still_pending",
        "rationale": "Requires phase-appropriate agency confirmation at pre-IND / EMA Scientific Advice.",
        "cited_guidances": [{"guidance_id": g["guidance_id"], "title": g["title"], "official_url": g["official_url"], "effective_date": g["effective_or_issue_date"], "snapshot_sha256": g["snapshot_sha256"]}],
        "phase_criteria": {
            "preclinical": "Report analytical characterization.",
            "pre_ind_cta": "Confirm phase-appropriate acceptance criteria with agency.",
            "ind_cta": "Qualified Phase 1 release specification.",
            "bla_maa": "Validated commercial specification.",
        },
    }


def map_pending_wp09_qc_items(
    *,
    qc_spec: dict[str, Any],
    catalog: dict[str, Any] | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Map every `pending_wp09` item in a WP-08 `qc_spec` to phase-dependent official guidance references."""
    target = str(qc_spec["human_target"])
    indication = str(qc_spec["indication"])
    modality = str(qc_spec["modality"])
    delivery_class = str(qc_spec.get("delivery_route_class") or "unspecified")
    scope_res = enforce_wp09_scope_and_modality(
        target=target, indication=indication, modality=modality, allowlist_path=allowlist_path
    )
    cat = catalog or load_regulatory_catalog()
    by_id = {e["guidance_id"]: e for e in cat["entries"]}
    applicable_guidances = filter_guidances_for_modality(
        modality=modality, indication=indication, catalog=cat
    )

    mapped_items = []
    for t in qc_spec.get("tests", []):
        if t.get("evidence_type") == "pending_wp09":
            mapped_items.append(
                _map_single_pending_item(
                    t, modality=modality, delivery_route_class=delivery_class, guidance_by_id=by_id
                )
            )

    n_resolved = sum(1 for m in mapped_items if m["resolution_status"] == "resolved_by_source")
    n_still_pending = sum(1 for m in mapped_items if m["resolution_status"] == "still_pending")
    n_na = sum(1 for m in mapped_items if m["resolution_status"] == "not_applicable")

    pathway = _classify_pathway(modality, indication, delivery_class)
    pre_ind_package = build_pre_ind_scientific_advice_package(
        target=target,
        indication=indication,
        modality=modality,
        delivery_route_class=delivery_class,
        pathway=pathway,
        applicable_guidances=applicable_guidances,
        still_pending_items=[m["attribute"] for m in mapped_items if m["resolution_status"] == "still_pending"],
    )

    res: dict[str, Any] = {
        "schema_version": "craftbio-wp09-guidance-map/1.0",
        "descriptor_only": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "delivery_route_class": delivery_class,
        "source_qc_spec_sha256": qc_spec.get("qc_spec_sha256"),
        "catalog_version": cat["catalog_version"],
        "catalog_sha256": cat["catalog_sha256"],
        "consulted_date": cat["consulted_date"],
        "applicable_guidances_count": len(applicable_guidances),
        "applicable_guidances": [
            {
                "guidance_id": g["guidance_id"],
                "authority": g["authority"],
                "document_code": g["document_code"],
                "title": g["title"],
                "version_or_status": g["version_or_status"],
                "effective_or_issue_date": g["effective_or_issue_date"],
                "official_url": g["official_url"],
                "consulted_date": g["consulted_date"],
                "snapshot_sha256": g["snapshot_sha256"],
            }
            for g in applicable_guidances
        ],
        "pathway_classification": pathway,
        "pending_wp09_summary": {
            "total_pending_wp09_items": len(mapped_items),
            "resolved_by_source": n_resolved,
            "still_pending": n_still_pending,
            "not_applicable": n_na,
            "all_require_human_qa_and_experimental_measurement": True,
        },
        "pending_wp09_mappings": mapped_items,
        "pre_ind_scientific_advice_outline": pre_ind_package,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    res["guidance_map_sha256"] = canonical_sha256_hex(res)
    assert_wp09_invariants(res)
    return res


def build_pre_ind_scientific_advice_package(
    *,
    target: str,
    indication: str,
    modality: str,
    delivery_route_class: str,
    pathway: dict[str, Any],
    applicable_guidances: list[dict[str, Any]],
    still_pending_items: list[str],
) -> dict[str, Any]:
    """Build non-submittable Pre-IND / EMA Scientific Advice outline + CDISC/SEND & 3Rs (skill steps 1-3, 6-7)."""
    agency_questions = [
        f"Does the agency concur with the proposed pharmacologically relevant nonclinical species selection under ICH S6(R1)/M3(R2) for human {target} ({modality}) in {indication}?",
        "Does the agency agree with the proposed FIH starting-dose derivation (MABEL/NOAEL) and translational biomarker panel prior to GLP tox initiation?",
        f"Does the agency concur with the phase-appropriate Phase 1 CMC release specifications and control strategy for delivery platform '{delivery_route_class}'?",
    ]
    if still_pending_items:
        agency_questions.append(
            f"Confirm agency expectations for unresolved specification items: {', '.join(still_pending_items)}."
        )
    if modality.startswith("somatic_"):
        agency_questions.append(
            "Confirm acceptable unbiased genome-wide off-target assay battery (GUIDE-seq/CHANGE-seq/hybrid capture), translocation/large-deletion threshold, and LTFU monitoring duration under FDA Genome Editing Guidance (Jan 2024)."
        )
    if modality in ("mrna_linear", "circrna", "sarna"):
        agency_questions.append(
            "Confirm regulatory review division (CBER vs CDER) and repeat-dose dsRNA/residual pDNA/lipid-adduct thresholds for chronic systemic therapeutic RNA (outside infectious vaccine scope)."
        )

    return {
        "not_submittable_without_human_review": True,
        "skill_source": "researchfw-translational-regulatory-strategy (steps 1-3, 6-7)",
        "product_profile_summary": {
            "human_target": target,
            "indication": indication,
            "modality": modality,
            "delivery_route_class": delivery_route_class,
            "intended_stage": "Pre-IND / EMA ITF or Scientific Advice (pre-G7 in silico planning)",
            "jurisdictions_targeted": ["US (FDA)", "EU (EMA / CTIS)"],
        },
        "proposed_regulatory_interactions": [
            pathway["fda_application_pathway"],
            pathway["ema_pathway"],
        ],
        "briefing_book_sections": [
            "1. Executive Summary, Product Description & Target Product Profile (TPP)",
            "2. Quality / CMC Summary (Module 3.2.S & 3.2.P descriptors from WP-08 + pending_measurement gaps)",
            "3. Nonclinical Pharmacology, PBPK/PD (WP-07) & Proposed GLP Toxicology Plan (ICH M3/S6/S9)",
            "4. Preliminary First-in-Human (FIH) Clinical Protocol Synopsis & Biomarker Strategy",
            "5. Specific Agency Questions & Sponsor Position Statements",
        ],
        "questions_for_agency": agency_questions,
        "cdisc_send_readiness": {
            "status": "not_started",
            "standard": "CDISC SENDIG v3.1.1 / SENDIG-Gene Therapy (where applicable) + SDTM/ADaM for future clinical",
            "gaps": [
                "No GLP toxicology studies executed (G7 pending); define SEND dataset validation rules & MedDRA/SEND controlled terminology before CRO contracting.",
                "Traceability from raw CRO laboratory outputs to WP-01 SHA-256 ledger not yet bound to wet-lab assay files.",
            ],
        },
        "three_rs_plan": {
            "status": "in_silico_only",
            "replacement": "Prioritize primary human hepatocytes / human pancreatic islets / human iPSC organoids and in silico PBPK/off-target triage (WP-04..WP-07) to eliminate non-viable candidates prior to any animal study.",
            "reduction": "Confirm single pharmacologically relevant species justification under ICH S6(R1) when sequence specificity precludes rodent cross-reactivity; use sparse PK sampling & adaptive power calculations.",
            "refinement": "Apply non-invasive PD biomarkers (MRI-PDFF, plasma ALT/AST/cytokines/FGF21/HbA1c) and humane endpoints.",
        },
        "guidances_referenced": [g["guidance_id"] for g in applicable_guidances],
    }
