"""WP-09 Preliminary Patent Landscape & Technical FTO Screening (Descriptor-Only, NEVER Legal Advice).

// SCOPE-GUARD: Operationalizes steps 4-5 of `researchfw-translational-regulatory-strategy`:
// - Maps public patent families, priority/expiry anchors, jurisdictions, and literal/cited Claim 1 excerpts.
// - Produces element-by-element preliminary claim chart, explainable FTO risk tag
//   (`high | medium | low | unclear | not_searched`), design-around technical options, and patent-attorney questions.
// - Strictly forbids asserting "free of infringement" / "libre de infracción" / "patentable".
// - Preserves zero-hit negative searches and unavailable-connector states transparently.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.connectors import query_public_connector
from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    assert_wp09_invariants,
    enforce_wp09_scope_and_modality,
)


def _extract_technology_elements(
    *,
    target: str,
    modality: str,
    modifications_summary: str,
    delivery_route_class: str,
) -> list[dict[str, Any]]:
    """Decompose candidate into auditable technical features for preliminary FTO element mapping."""
    ms = modifications_summary.lower()
    dr = delivery_route_class.lower()
    elements: list[dict[str, Any]] = []

    if modality == "peptide_lipopeptide" or ("c16" in ms or "c18" in ms or "lipid" in ms or "acylated" in ms):
        elements.append(
            {
                "element_id": "EL-PEP-LIPO",
                "feature": f"Acylated / fatty-diacid albumin-binding {target} peptide analogue",
                "search_terms": ["acylated_glp1", "peptide_lipopeptide", target] if target == "GLP1R" else ["peptide_lipopeptide", target],
                "design_around_options": [
                    "Evaluate non-overlapping sequence scaffold, alternative linker/diacid position, or cyclic/D-amino backbone outside US8129343 Markush scope (verify with patent counsel).",
                    "Note US8129343 Orange Book expiration anchor is 2031-12-05 (commercial launch window planning).",
                ],
            }
        )
    elif modality.startswith("peptide_"):
        elements.append(
            {
                "element_id": "EL-PEP-SEQ",
                "feature": f"Synthetic modified {modality} agonist/binder targeting human {target}",
                "search_terms": [modality, f"{target.lower()}_peptide", target],
                "design_around_options": [
                    "Perform full sequence-patent search (STN/GenomeQuest/Lens) because public keyword snapshots cannot clear peptide sequence homology claims.",
                ],
            }
        )

    if modality == "sirna_galnac" or "galnac" in dr or "galnac" in ms:
        elements.append(
            {
                "element_id": "EL-GALNAC-SIRNA",
                "feature": "Triantennary GalNAc hepatocyte conjugate + positional 2'-OMe/2'-F siRNA chemical pattern",
                "search_terms": ["sirna_galnac", "galnac_l96", "2ome_2f_sirna_pattern"],
                "design_around_options": [
                    "Evaluate alternative non-L96 GalNAc cluster geometry/linker or monomeric distributed GalNAc scaffolds and non-overlapping 2'-OMe/2'-F/PS positional patterns (attorney FTO required).",
                    "Assess target-specific PNPLA3 siRNA sequence patents (e.g., Janssen/Arrowhead ARO-PNPLA3 family) in full sequence database.",
                ],
            }
        )

    if modality in ("aso_gapmer", "aso_splice_switching"):
        elements.append(
            {
                "element_id": "EL-ASO-CHEM",
                "feature": f"{modality} chemically modified oligonucleotide (2'-MOE/LNA/PS) targeting human {target}",
                "search_terms": [modality, f"{target}_aso_unindexed_check"],
                "design_around_options": [
                    "Public keyword snapshot does not index Ionis/AstraZeneca target-specific PNPLA3 ASO sequence claims (AZD2693); mandatory sequence-level STN/GenomeQuest FTO required.",
                ],
            }
        )

    if "lnp" in dr or modality in ("mrna_linear", "circrna", "sarna") or modality.startswith("somatic_"):
        elements.append(
            {
                "element_id": "EL-LNP-IONIZABLE",
                "feature": "4-component ionizable LNP delivery formulation (SM-102/ALC-0315/MC3 class + helper/Chol/PEG-lipid)",
                "search_terms": ["lnp_formulation", "ionizable_lipid_sm102", "ionizable_lipid_alc0315", "ionizable_lipid_mc3"],
                "design_around_options": [
                    "Use proprietary de novo ionizable lipid scaffold outside Moderna/Acuitas/Arbutus Markush claims or budget for commercial LNP license.",
                    "Confirm molar ratio windows (helper/Chol/PEG-lipid) against Protiva/Arbutus US9364435 family.",
                ],
            }
        )

    if modality in ("mrna_linear", "sarna") and "uncapped" not in ms:
        elements.append(
            {
                "element_id": "EL-IVT-CAP1",
                "feature": "Co-transcriptional 5'-Cap1 RNA capping (CleanCap AG class) + modified nucleosides (m1Psi)",
                "search_terms": ["cleancap_cap1", "ivt_capping"],
                "design_around_options": [
                    "Technical design-around: evaluate post-transcriptional enzymatic Vaccinia capping + 2'-O-methyltransferase (avoids TriLink co-transcriptional trinucleotide primer claims US10519189/US10913768, trade-off in extra process steps/cost).",
                    "Verify m1Psi therapeutic mRNA patent status (UPenn/Kariko-Weissman family expiries and regional continuations) with patent counsel.",
                ],
            }
        )

    if modality == "circrna" or "pie" in ms:
        elements.append(
            {
                "element_id": "EL-CIRCRNA-PIE",
                "feature": "Permuted Intron-Exon (PIE) Group I intron self-splicing circular RNA + IRES/spacer elements",
                "search_terms": ["circrna", "pie_circularization", "ires_circrna"],
                "design_around_options": [
                    "Technical design-around: evaluate T4 RNA ligase enzymatic splinted ligation or trans-splicing ribozyme circularization outside MIT/Orna WO2019118919 / US11603396 PIE spacer claims.",
                ],
            }
        )

    if modality == "somatic_crispr_cas9":
        elements.append(
            {
                "element_id": "EL-CRISPR-CAS9",
                "feature": "Eukaryotic engineered CRISPR-Cas9 somatic genome editing complex (mRNA/RNP + sgRNA)",
                "search_terms": ["somatic_crispr_cas9", "crispr_eukaryotic"],
                "design_around_options": [
                    "Evaluate non-SpCas9 proprietary Type V / compact nucleases outside Broad (US8697359) & CVC foundational estates, or budget multi-party CRISPR license.",
                ],
            }
        )
    elif modality == "somatic_base_editing":
        elements.append(
            {
                "element_id": "EL-BASE-EDIT",
                "feature": "Cas9-nickase adenosine/cytosine deaminase base editor (ABE/CBE) somatic editing system",
                "search_terms": ["somatic_base_editing", "abe_base_editor", "crispr_eukaryotic"],
                "design_around_options": [
                    "High platform density (Harvard/Broad/Beam US10113163 & Cas9 foundational estates); requires licensing strategy or non-Cas9 deaminase architecture.",
                ],
            }
        )
    elif modality == "somatic_prime_editing":
        elements.append(
            {
                "element_id": "EL-PRIME-EDIT",
                "feature": "Cas9-nickase + reverse transcriptase prime editor programmed by pegRNA (PBS/RTT)",
                "search_terms": ["somatic_prime_editing", "pegrna_prime_editor", "crispr_eukaryotic"],
                "design_around_options": [
                    "Foundational Broad/Harvard/HHMI prime editing estate (US11447770B1, licensed to Prime Medicine) runs to ~2040; commercial use likely requires license.",
                ],
            }
        )

    if modality == "aptamer":
        elements.append(
            {
                "element_id": "EL-APTAMER-PEG",
                "feature": f"2'-modified / G4 PEGylated nucleic acid aptamer against human {target}",
                "search_terms": ["aptamer", "vegfa_aptamer", "pegylated_aptamer"],
                "design_around_options": [
                    "Foundational NeXstar VEGF165 aptamer patent US6051698A (1997 priority) is expired, creating prior-art space for base 2'-F/2'-OMe VEGF aptamers; however, novel truncated/G4 sequence patentability and later PEG-carrier/ophthalmic formulation claims remain unsearched and require attorney clearance.",
                ],
            }
        )

    if modality in ("viral_vector_aav", "plasmid_dna_vector"):
        elements.append(
            {
                "element_id": "EL-VECTOR-CAPS",
                "feature": f"Existing non-replicating {modality} delivery cassette targeting human {target}",
                "search_terms": [modality, f"{target}_vector_unindexed_check"],
                "design_around_options": [
                    "Verify natural AAV serotype expiration status (e.g., AAV8/AAV9 historical Penn/REGENXBIO families) and CpG-depleted minicircle/promoter claims with patent counsel.",
                ],
            }
        )

    return elements


def run_preliminary_fto_screening(
    *,
    candidate_id: str,
    target: str,
    indication: str,
    modality: str,
    modifications_summary: str = "",
    delivery_route_class: str = "unspecified",
    connector_mode: str = "offline_snapshot",
    patent_snapshot_path: Path | None = None,
    fixture_records: list[dict[str, Any]] | None = None,
    allowlist_path: Any = None,
    consulted_at: str = "2026-12-25T16:00:00Z",
) -> dict[str, Any]:
    """Run preliminary technical FTO screening across candidate technology elements with claim chart."""
    # // SCOPE-GUARD: Enforce WP-01 scope + somatic/vector invariants before searching
    scope_res = enforce_wp09_scope_and_modality(
        target=target, indication=indication, modality=modality, allowlist_path=allowlist_path
    )
    elements = _extract_technology_elements(
        target=target,
        modality=modality,
        modifications_summary=modifications_summary,
        delivery_route_class=delivery_route_class,
    )

    connector_queries: list[dict[str, Any]] = []
    negative_zero_hit_queries: list[dict[str, Any]] = []
    matched_patents_by_id: dict[str, dict[str, Any]] = {}
    claim_chart: list[dict[str, Any]] = []
    any_unavailable = False
    any_active_high = False
    any_expired_only = False
    any_zero_hit = False

    # Execute targeted patent queries across public connectors
    for el in elements:
        # Query primary patent snapshot connector + secondary check for sequence/target specificity
        resp = query_public_connector(
            connector_id="surechembl" if ("LNP" in el["element_id"] or "GALNAC" in el["element_id"]) else (
                "fda_orange_purple_book" if ("PEP" in el["element_id"] or "APTAMER" in el["element_id"]) else "espacenet_ops"
            ),
            query_terms=el["search_terms"],
            mode=connector_mode,
            snapshot_path=patent_snapshot_path,
            fixture_records=fixture_records,
            consulted_at=consulted_at,
        )
        connector_queries.append(
            {
                "element_id": el["element_id"],
                "connector_id": resp["connector_id"],
                "status": resp["status"],
                "unavailable_reason": resp["unavailable_reason"],
                "query_terms": el["search_terms"],
                "query_sha256": resp["query_sha256"],
                "response_sha256": resp["response_sha256"],
                "hits": resp["pagination"]["returned_hits"],
                "is_negative_zero_hit": resp["is_negative_zero_hit"],
            }
        )
        if resp["status"] != "ok":
            any_unavailable = True
            claim_chart.append(
                {
                    "element_id": el["element_id"],
                    "candidate_feature": el["feature"],
                    "matched_patent_id": None,
                    "overlap_assessment": "not_searched",
                    "rationale": resp["unavailable_reason"] or "Connector unavailable; FTO screening could not execute.",
                    "claim_excerpt_type": "none",
                    "cited_claim_excerpt": "",
                    "url": "",
                    "design_around_options": el["design_around_options"],
                }
            )
            continue

        if not resp["records"]:
            any_zero_hit = True
            negative_zero_hit_queries.append(
                {
                    "element_id": el["element_id"],
                    "feature": el["feature"],
                    "query_terms": el["search_terms"],
                    "connector_id": resp["connector_id"],
                    "query_sha256": resp["query_sha256"],
                    "interpretation": (
                        "Zero hits in curated public keyword snapshot; absence of hits does NOT indicate "
                        "absence of third-party patents (sequence/Markush databases like STN/GenomeQuest not searched)."
                    ),
                }
            )
            claim_chart.append(
                {
                    "element_id": el["element_id"],
                    "candidate_feature": el["feature"],
                    "matched_patent_id": None,
                    "overlap_assessment": "unclear",
                    "rationale": (
                        "Zero matching records in public snapshot; requires full sequence & Markush FTO search by qualified patent counsel."
                    ),
                    "claim_excerpt_type": "none",
                    "cited_claim_excerpt": "",
                    "url": "",
                    "design_around_options": el["design_around_options"],
                }
            )
            continue

        for rec in resp["records"]:
            matched_patents_by_id[rec["record_id"]] = rec
            is_expired = "expired" in str(rec.get("legal_status_public", "")).lower()
            if is_expired:
                any_expired_only = True
                overlap = "medium"
                rat = (
                    f"Public foundational reference {rec['record_id']} ({rec['applicant']}) appears expired in public metadata, "
                    "creating prior-art context; however, later continuations, formulation, and sequence claims remain unsearched."
                )
            else:
                any_active_high = True
                overlap = "high"
                rat = (
                    f"Active public patent family {rec['record_id']} ({rec['family']}, {rec['applicant']}) overlaps technical element "
                    f"'{el['feature']}'; estimated anchor: {rec['dates'].get('estimated_expiry_or_anchor')}."
                )
            claim_chart.append(
                {
                    "element_id": el["element_id"],
                    "candidate_feature": el["feature"],
                    "matched_patent_id": rec["record_id"],
                    "family_id": rec["family"],
                    "assignee": rec["applicant"],
                    "jurisdictions": rec["jurisdiction"],
                    "priority_date": rec["dates"].get("priority"),
                    "estimated_expiry_or_anchor": rec["dates"].get("estimated_expiry_or_anchor"),
                    "legal_status_public": rec["legal_status_public"],
                    "overlap_assessment": overlap,
                    "rationale": rat,
                    "claim_excerpt_type": rec["claim_excerpt_type"],
                    "cited_claim_excerpt": rec["claim_1_excerpt"],
                    "url": rec["url"],
                    "design_around_options": el["design_around_options"],
                }
            )

    # Always run an explicit target-sequence negative check so zero-hit sequence gaps are preserved in ledger
    seq_check = query_public_connector(
        connector_id="surechembl",
        query_terms=[f"EXACT_CANDIDATE_SEQUENCE_{candidate_id}"],
        mode=connector_mode,
        snapshot_path=patent_snapshot_path,
        fixture_records=fixture_records,
        consulted_at=consulted_at,
    )
    if seq_check["status"] == "ok" and seq_check["is_negative_zero_hit"]:
        negative_zero_hit_queries.append(
            {
                "element_id": "EL-EXACT-SEQUENCE-GAP",
                "feature": f"Exact primary sequence/structure clearance for {candidate_id}",
                "query_terms": [f"EXACT_CANDIDATE_SEQUENCE_{candidate_id}"],
                "connector_id": seq_check["connector_id"],
                "query_sha256": seq_check["query_sha256"],
                "interpretation": (
                    "Exact candidate sequence homology search against commercial sequence-patent corpora (STN/GenomeQuest/PatBase) "
                    "is NOT covered by public REST snapshots; retained as explicit negative/gap record."
                ),
            }
        )

    # Explainable FTO risk rule (high | medium | low | unclear | not_searched)
    if any_unavailable and not matched_patents_by_id:
        fto_risk = "not_searched"
        fto_rule = "All patent connectors unavailable; zero public records retrieved."
    elif any_active_high:
        fto_risk = "high"
        fto_rule = (
            "One or more active public foundational platform/composition patent families directly overlap core candidate "
            "features (licensing or technical design-around required; formal legal FTO opinion mandatory)."
        )
    elif any_expired_only and not any_zero_hit:
        fto_risk = "medium"
        fto_rule = (
            "Foundational public reference appears expired, reducing legacy blocking risk, but secondary formulation, "
            "conjugation, and exact-sequence claims were not cleared (attorney FTO search required)."
        )
    else:
        fto_risk = "unclear"
        fto_rule = (
            "Zero active blocking hits in curated public snapshot or incomplete connector coverage; absence of hits "
            "NEVER implies absence of infringement risk (full sequence/Markush legal FTO search required)."
        )

    attorney_questions = [
        f"Perform full sequence-homology and Markush FTO search (STN/GenomeQuest/EPO/USPTO) for {candidate_id} ({modality}, human {target}/{indication}) in US, EP, JP, and CN.",
        "Verify current legal status, maintenance fees, terminal disclaimers, Patent Term Adjustments (PTA), and SPC extensions for every cited patent family.",
        "Assess whether technical design-around options listed in the preliminary claim chart avoid literal and Doctrine of Equivalents claim scope.",
        "Evaluate patentability (novelty, inventive step / non-obviousness under 35 U.S.C. 103 & EPC Art. 56) of the candidate sequence, chemical pattern, and formulation before public disclosure.",
    ]

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp09-fto-landscape/1.0",
        "descriptor_only": True,
        "preliminary_technical_fto_screening_not_legal_opinion": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "candidate_id": candidate_id,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "delivery_route_class": delivery_route_class,
        "connector_mode": connector_mode,
        "consulted_at": consulted_at,
        "fto_risk_label": fto_risk,  # high | medium | low | unclear | not_searched
        "fto_risk_rule_rationale": fto_rule,
        "requires_qualified_patent_counsel_review": True,
        "n_elements_screened": len(elements),
        "n_public_patent_families_matched": len(matched_patents_by_id),
        "n_negative_zero_hit_queries_preserved": len(negative_zero_hit_queries),
        "connector_queries": connector_queries,
        "matched_patent_families": list(matched_patents_by_id.values()),
        "negative_zero_hit_queries": negative_zero_hit_queries,
        "preliminary_claim_chart": claim_chart,
        "questions_for_patent_attorney": attorney_questions,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    out["fto_sha256"] = canonical_sha256_hex(out)
    assert_wp09_invariants(out)
    return out
