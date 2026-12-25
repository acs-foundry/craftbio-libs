"""WP-06 Gate G4 Integration, Candidate Delivery Routing, Before/After Pilot Re-Evaluation & Ledger Export.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 `(human_target, indication)` allowlist and non-replicating/non-tropism-modified vector guards.
- Replaces `delivery_criterion="pending_wp06"` with real WP-06 delivery assessment per candidate
  WITHOUT forcing `conditional_pass` into `pass` when delivery proxies are `uncalibrated_pending_wp02`,
  `borderline`/`out_of_domain`, `flagged`, or `abstained`.
- Preserves ALL discarded/failed/negative candidates (`is_negative_result=True`) in verifiable
  WP-01 SHA-256 append-only JSONL ledgers (verified in both Python and Rust).
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Any

from craftbio_delivery.conjugates import (
    assess_conjugate_delivery,
    conjugate_endpoints_from_dossier,
)
from craftbio_delivery.handoff import build_candidate_handoff, write_handoff_bundle
from craftbio_delivery.lnp import assess_lnp_formulation, lnp_endpoints_from_dossier
from craftbio_delivery.registry import EndpointResult, validate_endpoint_result
from craftbio_delivery.vectors import (
    evaluate_vector_compatibility,
    vector_endpoints_from_dossier,
)
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist

_BP_RE = re.compile(r"(\d+)\s*bp", re.IGNORECASE)

# Realistic co-formulated editor mRNA + guide length assumptions (explicitly logged)
_EDITOR_MRNA_ASSUMPTION_NT: dict[str, int] = {
    "somatic_crispr_cas9": 4600,
    "somatic_base_editing": 5200,
    "somatic_prime_editing": 6400,
    "somatic_cas12_cas13": 4300,
    "somatic_adar": 3800,
}


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _infer_target_tissue(candidate: dict[str, Any]) -> str:
    """Map candidate delivery metadata + indication to an authorized human tissue (`liver`, `pancreas`, `tumor`)."""
    deliv = candidate.get("delivery") or {}
    txt = f"{deliv.get('target_tissue', '')} {candidate.get('mechanism', '')}".lower()
    if "pancreas" in txt or "beta" in txt or "islet" in txt:
        return "pancreas"
    if "tumor" in txt or "oncolog" in txt or "cancer" in txt:
        return "tumor"
    if "liver" in txt or "hepat" in txt:
        return "liver"
    ind = str(candidate.get("indication") or "").strip()
    if ind == "MASLD":
        return "liver"
    if ind == "cancer":
        return "tumor"
    return "pancreas"


def _compute_delivery_criterion(delivery_endpoints: list[EndpointResult]) -> str:
    """Derive honest candidate-level `delivery_criterion` replacing `pending_wp06`."""
    if not delivery_endpoints:
        return "pending_wp06"
    for ep in delivery_endpoints:
        validate_endpoint_result(ep)
    if any(ep.verdict == "fail" for ep in delivery_endpoints):
        return "wp06_fail"
    if any(ep.verdict == "abstain" or ep.abstain for ep in delivery_endpoints):
        return "wp06_abstain"
    if any(
        ep.calibration_status in ("uncalibrated_pending_wp02", "not_evaluated")
        for ep in delivery_endpoints
    ):
        return "wp06_conditional_uncalibrated"
    if any(ep.verdict in ("flag", "not_evaluated") or ep.ad_status != "in_domain" for ep in delivery_endpoints):
        return "wp06_conditional_flagged"
    return "wp06_pass"


def _extract_wp04_cargo_verdicts(wp04_endpoints: list[EndpointResult] | None) -> tuple[str | None, str | None]:
    if not wp04_endpoints:
        return None, None
    stab_v: str | None = None
    inn_v: str | None = None
    for ep in wp04_endpoints:
        if ep.endpoint_id in ("nuc_serum_stability_chemistry", "pep_proteolytic_stability"):
            stab_v = ep.verdict
        elif ep.endpoint_id in ("nuc_innate_immunogenicity",):
            inn_v = ep.verdict
    return stab_v, inn_v


def _estimate_peptide_mw_kda(candidate: dict[str, Any]) -> float:
    seq = str(candidate.get("sequence_or_structure") or "")
    # Rough monomer count from HELM or linear AA
    if "PEPTIDE1{" in seq:
        inner = seq.split("PEPTIDE1{", 1)[1].split("}", 1)[0]
        n_res = len([tok for tok in inner.split(".") if tok and tok not in ("[am]", "[ac]")])
    else:
        n_res = max(5, len([c for c in seq if c.isalpha()]))
    return round(n_res * 115.0 / 1000.0, 2)


def assess_candidate_delivery(
    candidate: dict[str, Any],
    *,
    wp04_endpoints: list[EndpointResult] | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Route a WP-01 TherapeuticCandidate through the appropriate WP-06 delivery evaluator(s)."""
    target = str(candidate["human_target"])
    indication = str(candidate["indication"])
    modality = str(candidate["modality"])
    enforce_scope(target, indication, allowlist_path=allowlist_path)

    tissue = _infer_target_tissue(candidate)
    deliv = candidate.get("delivery") or {}
    deliv_sys = str(deliv.get("system") or "").lower()
    chem = candidate.get("modifications_chemistry") or {}
    chem_text = f"{chem.get('summary', '')} {' '.join(chem.get('modifications') or [])}".lower()
    seq = str(candidate.get("sequence_or_structure") or "")
    stab_v, inn_v = _extract_wp04_cargo_verdicts(wp04_endpoints)

    endpoints: list[EndpointResult] = []
    lnp_dossier: dict[str, Any] | None = None
    conj_dossier: dict[str, Any] | None = None
    vec_dossier: dict[str, Any] | None = None

    # Route 1: Viral AAV vector
    if modality == "viral_vector_aav" or deliv_sys == "aav_serotype":
        route_class = "governed_viral_vector"
        m = _BP_RE.search(str(chem.get("summary") or ""))
        cassette_bp = int(m.group(1)) if m else max(1500, len(seq))
        backbone_raw = str(chem.get("backbone") or "")
        vid = (
            "scAAV8"
            if "scaav8" in backbone_raw.lower()
            else ("ssAAV5" if "aav5" in backbone_raw.lower() else ("ssAAV9" if "aav9" in backbone_raw.lower() else "ssAAV8"))
        )
        vec_dossier = evaluate_vector_compatibility(
            target=target,
            indication=indication,
            tissue=tissue,
            vector_id=vid,
            cassette_total_bp=cassette_bp,
            cpg_count=seq.upper().count("CG"),
            somatic_only=True,
            allowlist_path=allowlist_path,
        )
        endpoints.extend(vector_endpoints_from_dossier(vec_dossier))

    # Route 2: Non-viral plasmid DNA cassette in LNP -> BOTH Governed Vector audit + LNP pDNA audit
    elif modality == "plasmid_dna_vector":
        route_class = "lnp_plus_governed_pdna_vector"
        m = _BP_RE.search(str(chem.get("summary") or ""))
        cassette_bp = int(m.group(1)) if m else max(1500, len(seq))
        vec_dossier = evaluate_vector_compatibility(
            target=target,
            indication=indication,
            tissue=tissue,
            vector_id="lnp_cpg_depleted_pdna",
            cassette_total_bp=cassette_bp,
            cpg_count=seq.upper().count("CG"),
            somatic_only=True,
            allowlist_path=allowlist_path,
        )
        lnp_dossier = assess_lnp_formulation(
            target=target,
            indication=indication,
            payload_type="pdna",
            payload_nt_length=cassette_bp,
            ionizable_lipid="SM-102",
            helper_lipid="DSPC",
            sterol="cholesterol",
            peg_lipid="DSG-PEG2000" if tissue == "tumor" else "DMG-PEG2000",
            np_ratio=6.0,
            target_tissue=tissue,
            probe_biomolcraft=False,
            allowlist_path=allowlist_path,
        )
        endpoints.extend(vector_endpoints_from_dossier(vec_dossier))
        endpoints.extend(lnp_endpoints_from_dossier(lnp_dossier))

    # Route 3: LNP RNA / Somatic Editor mRNA+sgRNA co-formulation
    elif deliv_sys == "lnp" or modality in (
        "mrna_linear",
        "circrna",
        "sarna",
        "somatic_crispr_cas9",
        "somatic_base_editing",
        "somatic_prime_editing",
        "somatic_cas12_cas13",
        "somatic_adar",
    ):
        route_class = "lnp_formulation"
        if modality in _EDITOR_MRNA_ASSUMPTION_NT:
            p_type = "crispr_mrna_sgrna"
            nt_len = _EDITOR_MRNA_ASSUMPTION_NT[modality]
            probe_seq = None
        elif modality == "circrna":
            p_type = "circrna"
            nt_len = max(200, len(seq))
            probe_seq = seq
        elif modality == "sarna":
            p_type = "sarna"
            nt_len = max(500, len(seq))
            probe_seq = seq
        elif modality == "sirna":
            p_type = "sirna"
            nt_len = max(19, len(seq))
            probe_seq = seq
        else:
            p_type = "mrna"
            nt_len = max(200, len(seq))
            probe_seq = seq

        peg_choice = "DSG-PEG2000" if tissue == "tumor" else "DMG-PEG2000"
        ratios = (
            {"ionizable": 48.0, "helper": 10.0, "sterol": 39.5, "peg": 2.5, "sort": 0.0}
            if tissue == "tumor"
            else {"ionizable": 50.0, "helper": 10.0, "sterol": 38.5, "peg": 1.5, "sort": 0.0}
        )
        lnp_dossier = assess_lnp_formulation(
            target=target,
            indication=indication,
            payload_type=p_type,
            payload_nt_length=nt_len,
            payload_sequence=probe_seq,
            ionizable_lipid="SM-102",
            helper_lipid="DSPC",
            sterol="cholesterol",
            peg_lipid=peg_choice,
            molar_ratios=ratios,
            np_ratio=6.0,
            target_tissue=tissue,
            probe_biomolcraft=probe_seq is not None and len(probe_seq) <= 320,
            allowlist_path=allowlist_path,
        )
        endpoints.extend(lnp_endpoints_from_dossier(lnp_dossier))

    # Route 4: GalNAc conjugate (siRNA-GalNAc / GalNAc-ASO)
    elif modality == "sirna_galnac" or deliv_sys == "galnac_conjugate":
        route_class = "galnac_conjugate"
        conj_dossier = assess_conjugate_delivery(
            target=target,
            indication=indication,
            modality=modality,
            conjugate_class="galnac",
            target_tissue=tissue,
            attachment_site="3_prime_sense",
            linker="L96_triantennary_prolinol",
            valency=3,
            cargo_serum_stability_verdict=stab_v,
            cargo_innate_verdict=inn_v,
            allowlist_path=allowlist_path,
        )
        endpoints.extend(conjugate_endpoints_from_dossier(conj_dossier))

    # Route 5: Lipid-acylated peptide (lipopeptide)
    elif modality == "peptide_lipopeptide" or deliv_sys == "albumin_binding_acylation":
        route_class = "lipid_conjugate"
        lip_moiety = "C18_diacid_gammaGlu_OEG" if ("c18" in chem_text or "diacid" in chem_text or "stear" in chem_text) else "C16_palmitoyl_gammaGlu"
        conj_dossier = assess_conjugate_delivery(
            target=target,
            indication=indication,
            modality=modality,
            conjugate_class="lipid",
            target_tissue=tissue,
            attachment_site="Lys_sidechain",
            linker="gammaGlu_2xOEG",
            lipid_moiety=lip_moiety,
            cargo_serum_stability_verdict=stab_v,
            cargo_mw_kda=_estimate_peptide_mw_kda(candidate),
            allowlist_path=allowlist_path,
        )
        endpoints.extend(conjugate_endpoints_from_dossier(conj_dossier))

    # Route 6: Aptamer (40 kDa PEGylated vs unmodified negative)
    elif modality == "aptamer":
        mods = [m.lower() for m in (chem.get("modifications") or [])]
        is_unmod = ("unmodified" in mods) or (stab_v == "fail")
        if is_unmod:
            route_class = "unconjugated_reference"
            conj_dossier = assess_conjugate_delivery(
                target=target,
                indication=indication,
                modality=modality,
                conjugate_class="unconjugated_reference",
                target_tissue=tissue,
                attachment_site="none",
                linker="none",
                cargo_serum_stability_verdict=stab_v or "fail",
                cargo_innate_verdict=inn_v,
                allowlist_path=allowlist_path,
            )
        else:
            route_class = "peg_aptamer_conjugate"
            conj_dossier = assess_conjugate_delivery(
                target=target,
                indication=indication,
                modality=modality,
                conjugate_class="peg_aptamer",
                target_tissue=tissue,
                attachment_site="5_prime_aptamer",
                linker="PEG40k_branched_amide",
                cargo_serum_stability_verdict=stab_v,
                cargo_innate_verdict=inn_v,
                allowlist_path=allowlist_path,
            )
        endpoints.extend(conjugate_endpoints_from_dossier(conj_dossier))

    # Route 7: Peptide conjugate
    elif modality == "peptide_conjugate":
        route_class = "peptide_conjugate"
        conj_dossier = assess_conjugate_delivery(
            target=target,
            indication=indication,
            modality=modality,
            conjugate_class="peptide",
            target_tissue=tissue,
            attachment_site="N_term",
            linker="SPDB_disulfide",
            cargo_serum_stability_verdict=stab_v,
            cargo_mw_kda=_estimate_peptide_mw_kda(candidate),
            allowlist_path=allowlist_path,
        )
        endpoints.extend(conjugate_endpoints_from_dossier(conj_dossier))

    # Route 8: Free peptides & gymnotic PS-ASOs
    else:
        route_class = "unconjugated_reference"
        conj_dossier = assess_conjugate_delivery(
            target=target,
            indication=indication,
            modality=modality,
            conjugate_class="unconjugated_reference",
            target_tissue=tissue,
            attachment_site="none",
            linker="none",
            cargo_serum_stability_verdict=stab_v,
            cargo_innate_verdict=inn_v,
            cargo_mw_kda=_estimate_peptide_mw_kda(candidate) if modality.startswith("peptide_") else None,
            allowlist_path=allowlist_path,
        )
        endpoints.extend(conjugate_endpoints_from_dossier(conj_dossier))

    delivery_criterion = _compute_delivery_criterion(endpoints)
    return {
        "candidate_id": candidate["id"],
        "delivery_route_class": route_class,
        "target_tissue": tissue,
        "delivery_criterion": delivery_criterion,
        "delivery_endpoints": endpoints,
        "lnp_dossier": lnp_dossier,
        "conjugate_dossier": conj_dossier,
        "vector_dossier": vec_dossier,
    }


def _emit_wp06_g4_ledger(
    *,
    assessment: dict[str, Any],
    before_map: dict[str, dict[str, Any]],
    out_dir: Path,
    pilot_slug: str,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Write verifiable WP-01 SHA-256 ledger containing WP-06 ModelCard, EvidenceItems, and GateDecisions."""
    al = load_allowlist(allowlist_path)
    ledger_path = out_dir / "g4_delivery_ledger.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()

    author = str(assessment.get("author") or "CraftBio WP-06 Delivery & Gate G4 Pipeline")
    date = str(assessment.get("assessed_utc") or "2026-12-25T13:15:00Z")
    primary_target = assessment["human_targets"][0]
    primary_ind = assessment["indications"][0]
    modalities = sorted({c["modality"] for c in assessment["candidates"]})
    mc_id = f"MC-WP06-DELIV-{pilot_slug.upper()}"

    mc_doc: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": mc_id,
        "engine": "CraftBio WP-06 Delivery & Formulation Evaluator (LNP + Conjugates + Governed Vectors) integrated into WP-04 Gate G4",
        "version": "wp06-1.0.0 (craftbio-delivery 1.0.0; craftbio-develop 1.0.0; biomolcraft-cli 1.3.0)",
        "dataset": {
            "name": "Public biophysical LNP/GalNAc/AAV literature catalogs + WP-04 calibrated developability datasets",
            "version": "1.0.0",
            "source": "delivery/wp06/README.md; developability/wp04/datasets/manifest.json",
            "data_tier": "synthetic",
            "split_strategy": "Stoichiometry exact; biophysical delivery proxies uncalibrated_pending_wp02",
        },
        "applicability_domain": {
            "modalities": modalities,
            "indications": list(assessment["indications"]),
            "human_targets": list(assessment["human_targets"]),
            "description": (
                "In silico LNP stoichiometry/biophysics, GalNAc/lipid/peptide/antibody/PEG conjugates, "
                "and governed selection of existing non-replicating vectors for liver, pancreas, and tumor."
            ),
            "out_of_domain_policy": "abstain",
        },
        "calibration_coverage": {
            "calibrated": False,
            "method": (
                "WP-06 delivery biophysical proxies (size/PDI/EE/pKa escape/tropism/CARPA/ASGPR uptake) are "
                "explicitly uncalibrated_pending_wp02 and therefore NEVER allow unconditional Gate G4 pass."
            ),
            "coverage_pct": None,
            "ece": None,
            "abstention_rate": None,
            "benchmark_ref": "uncalibrated_pending_wp02",
        },
        "limits": [
            "All WP-06 biophysical/biological delivery predictions remain uncalibrated_pending_wp02 (zero invented calibration metrics).",
            "Standard IV LNPs accumulate predominantly in hepatocytes; extrahepatic pancreas/tumor delivery is explicitly flagged.",
            "Vector selection is strictly governed to existing non-replicating serotypes/backbones (zero replication or tropism modification).",
            "Descriptor/PNT only: zero wet-lab compounding recipes, purchasing, or clinical dosing claims.",
        ],
        "gate_ref": "G4",
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp06_g4_reeval:{pilot_slug}",
            "sha256": "0" * 64,
            "tool": "craftbio-delivery",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
    }
    mc_doc["provenance"]["sha256"] = canonical_sha256_hex(
        {k: v for k, v in mc_doc.items() if k != "provenance"}
    )
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP06-MC-{pilot_slug.upper()}",
        entity_type="ModelCard",
        payload=mc_doc,
        author=author,
        date=date,
        source=f"wp06_g4_reeval:{pilot_slug}",
        allowlist=al,
    )

    ev_refs: list[str] = []
    for c in assessment["candidates"]:
        cid = c["candidate_id"]
        after_dec = c["g4_decision"]
        before_dec = str((before_map.get(cid) or {}).get("g4_decision") or "unknown")
        deliv_crit = c["delivery_criterion"]
        is_neg = after_dec == "fail"
        ev_id = f"EV-WP06-G4-{cid}"
        ev_refs.append(ev_id)

        ev_item = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": ev_id,
            "indication": c["indication"],
            "human_target": c["human_target"],
            "type": "predicted",
            "value": after_dec,
            "unit": "g4_with_wp06_delivery_verdict",
            "source": f"wp06_g4_reeval:{pilot_slug}:{cid}",
            "tool": "craftbio-delivery+craftbio-develop",
            "tool_version": "1.0.0",
            "sha256": canonical_sha256_hex(c),
            "date": date,
            "interpretation": (
                f"G4 before(pending_wp06)={before_dec} -> after(WP-06)={after_dec} "
                f"[delivery_criterion={deliv_crit}; pass={c['counts']['pass']}, flag={c['counts']['flag']}, "
                f"fail={c['counts']['fail']}, abstain={c['counts']['abstain']}, not_eval={c['counts']['not_evaluated']}]; "
                f"{'; '.join(c['reasons'])}"
            ),
            "model_card_ref": mc_id,
            "gate_ref": "G4",
            "is_negative_result": is_neg,
            "provenance_author": author,
            "uncertainty_note": f"delivery_criterion={deliv_crit}; uncalibrated={c['uncalibrated_or_missing_endpoints']}",
            "synthetic_pilot": True,
        }
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP06-EV-{cid}",
            entity_type="EvidenceItem",
            payload=ev_item,
            author=author,
            date=date,
            source=f"wp06_g4_reeval:{pilot_slug}:{cid}",
            allowlist=al,
        )

        gd_cand: dict[str, Any] = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-WP06-G4-{cid}",
            "gate": "G4",
            "decision": after_dec,
            "criterion": (
                "WP-04 developability/safety + WP-06 delivery/formulation endpoints evaluated; zero hard failures "
                "required, and uncalibrated/flagged/abstained delivery strictly prevents unconditional G4 pass."
            ),
            "evidence_refs": [ev_id, mc_id],
            "responsible": "CraftBio Human Delivery & Developability Lead",
            "date": date,
            "indication": c["indication"],
            "human_target": c["human_target"],
            "candidate_id": cid,
            "provenance": {
                "author": author,
                "date": date,
                "source": f"wp06_g4_reeval:{pilot_slug}:{cid}",
                "tool": "craftbio-delivery",
                "tool_version": "1.0.0",
            },
            "rationale": (
                f"before={before_dec} (pending_wp06) -> after={after_dec} ({deliv_crit}); "
                + "; ".join(c["reasons"])
            ),
            "compliance_gate_verified": True,
            "synthetic_pilot": True,
        }
        gd_cand["sha256"] = canonical_sha256_hex(gd_cand)
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP06-GD-{cid}",
            entity_type="GateDecision",
            payload=gd_cand,
            author=author,
            date=date,
            source=f"wp06_g4_reeval:{pilot_slug}:{cid}",
            allowlist=al,
        )

    gd_camp: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"GD-WP06-G4-CAMPAIGN-{pilot_slug.upper()}",
        "gate": "G4",
        "decision": assessment["campaign_g4_decision"],
        "criterion": (
            "Campaign Gate G4 re-evaluated with WP-06 delivery endpoints replacing pending_wp06; "
            "honest gate preserved (uncalibrated delivery prevents unconditional pass; all failures/negatives retained)."
        ),
        "evidence_refs": ev_refs + [mc_id],
        "responsible": "CraftBio Human Delivery & Developability Lead",
        "date": date,
        "indication": primary_ind,
        "human_target": primary_target,
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp06_g4_campaign:{pilot_slug}",
            "tool": "craftbio-delivery",
            "tool_version": "1.0.0",
        },
        "rationale": (
            f"Pilot '{pilot_slug}' ({primary_target}/{primary_ind}): total={assessment['counts']['total']}, "
            f"g4_pass={assessment['counts']['g4_pass']}, g4_conditional_pass={assessment['counts']['g4_conditional_pass']}, "
            f"g4_fail={assessment['counts']['g4_fail']}, delivery_criterion={assessment['delivery_criterion']}."
        ),
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }
    gd_camp["sha256"] = canonical_sha256_hex(gd_camp)
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP06-GD-CAMPAIGN-{pilot_slug.upper()}",
        entity_type="GateDecision",
        payload=gd_camp,
        author=author,
        date=date,
        source=f"wp06_g4_campaign:{pilot_slug}",
        allowlist=al,
    )

    ver = verify_ledger_file(ledger_path, allowlist=al)
    if not ver.valid:
        raise RuntimeError(f"WP-06 G4 ledger failed verification: {ver.errors}")
    return {
        "path": ledger_path.name,
        "verified": ver.valid,
        "entries_checked": ver.entries_checked,
        "negative_results_preserved": ver.negative_results_preserved,
        "gate_decisions_preserved": ver.gate_decisions_preserved,
        "final_chain_sha256": ver.final_chain_sha256,
    }


def reevaluate_pilot_with_delivery(
    *,
    pilot_slug: str,
    candidates_path: Path,
    before_assessment_path: Path | None,
    out_dir: Path,
    allowlist_path: Any = None,
    date: str = "2026-12-25T13:15:00Z",
) -> dict[str, Any]:
    """Re-evaluate an existing WP-03/WP-05 pilot with live WP-06 delivery endpoints and before/after diff."""
    from craftbio_develop.triage import assess_candidates

    candidates = json.loads(candidates_path.read_text(encoding="utf-8"))
    before_doc: dict[str, Any] | None = (
        json.loads(before_assessment_path.read_text(encoding="utf-8"))
        if before_assessment_path and before_assessment_path.is_file()
        else None
    )
    if before_doc is None:
        before_doc = assess_candidates(
            candidates,
            allowlist_path=allowlist_path,
            delivery_status="pending_wp06",
            evaluate_delivery=False,
            date=date,
        )

    after_doc = assess_candidates(
        candidates,
        allowlist_path=allowlist_path,
        evaluate_delivery=True,
        author="CraftBio WP-06 Delivery & Gate G4 Pipeline",
        date=date,
    )

    before_map = {c["candidate_id"]: c for c in before_doc["candidates"]}
    cand_by_id = {c["id"]: c for c in candidates}
    deliv_dossiers = after_doc.get("delivery_dossiers") or {}

    diffs: list[dict[str, Any]] = []
    handoffs: list[dict[str, Any]] = []
    n_changed_g4 = 0
    for c_after in after_doc["candidates"]:
        cid = c_after["candidate_id"]
        c_before = before_map.get(cid) or {}
        b_dec = str(c_before.get("g4_decision") or "unknown")
        a_dec = str(c_after["g4_decision"])
        if b_dec != a_dec:
            n_changed_g4 += 1
        deliv_eps = [
            ep for ep in c_after["endpoint_results"] if ep["endpoint_id"].startswith("deliv_")
        ]
        diffs.append(
            {
                "candidate_id": cid,
                "modality": c_after["modality"],
                "before_g4_decision": b_dec,
                "after_g4_decision": a_dec,
                "g4_decision_changed": b_dec != a_dec,
                "before_delivery_criterion": str(c_before.get("delivery_criterion") or "pending_wp06"),
                "after_delivery_criterion": c_after["delivery_criterion"],
                "delivery_route_class": (deliv_dossiers.get(cid) or {}).get("delivery_route_class"),
                "target_tissue": (deliv_dossiers.get(cid) or {}).get("target_tissue"),
                "delivery_endpoint_verdicts": {ep["endpoint_id"]: ep["verdict"] for ep in deliv_eps},
                "after_reasons": c_after["reasons"],
            }
        )
        handoffs.append(
            build_candidate_handoff(
                candidate=cand_by_id[cid],
                delivery_summary=deliv_dossiers[cid],
                g4_decision=a_dec,
            )
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "g4_with_delivery_assessment.json").write_text(
        json.dumps(after_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # Flat CSV matrix of all candidate x endpoint (WP-04 + WP-06)
    csv_rows: list[dict[str, Any]] = []
    for c in after_doc["candidates"]:
        for ep in c["endpoint_results"]:
            csv_rows.append(
                {
                    "candidate_id": c["candidate_id"],
                    "modality": c["modality"],
                    "g4_decision": c["g4_decision"],
                    "delivery_criterion": c["delivery_criterion"],
                    "endpoint_id": ep["endpoint_id"],
                    "value": ep["value"],
                    "verdict": ep["verdict"],
                    "ad_status": ep["ad_status"],
                    "abstain": ep["abstain"],
                    "calibration_status": ep["calibration_status"],
                    "reason": ep["reason"],
                }
            )
    with (out_dir / "g4_delivery_matrix.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        for row in csv_rows:
            w.writerow(row)

    ledger_info = _emit_wp06_g4_ledger(
        assessment=after_doc,
        before_map=before_map,
        out_dir=out_dir,
        pilot_slug=pilot_slug,
        allowlist_path=allowlist_path,
    )
    handoff_bundle = write_handoff_bundle(
        handoffs,
        out_dir,
        title=f"{pilot_slug} ({'/'.join(after_doc['human_targets'])} / {'/'.join(after_doc['indications'])})",
    )

    before_after: dict[str, Any] = {
        "schema_version": "craftbio-wp06-before-after-g4/1.0",
        "pilot_slug": pilot_slug,
        "indications": after_doc["indications"],
        "human_targets": after_doc["human_targets"],
        "before": {
            "delivery_criterion": before_doc["delivery_criterion"],
            "campaign_g4_decision": before_doc["campaign_g4_decision"],
            "counts": before_doc["counts"],
        },
        "after": {
            "delivery_criterion": after_doc["delivery_criterion"],
            "campaign_g4_decision": after_doc["campaign_g4_decision"],
            "counts": after_doc["counts"],
        },
        "n_candidates_g4_decision_changed": n_changed_g4,
        "candidate_diffs": diffs,
        "handoff_bundle_sha256": handoff_bundle["bundle_sha256"],
        "assessment_canonical_sha256": after_doc["assessment_canonical_sha256"],
        "ledger": ledger_info,
    }
    before_after["summary_sha256"] = canonical_sha256_hex(before_after)
    (out_dir / "before_after_g4.json").write_text(
        json.dumps(before_after, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    md_lines = [
        f"# Reevaluación Gate G4 con Entrega WP-06 — `{pilot_slug}`",
        "",
        f"- **Diana / Indicación:** `{'/'.join(after_doc['human_targets'])}` / `{'/'.join(after_doc['indications'])}`",
        f"- **Antes (sin WP-06):** `campaign_g4={before_doc['campaign_g4_decision']}` · `delivery={before_doc['delivery_criterion']}` · `pass={before_doc['counts']['g4_pass']}, cond_pass={before_doc['counts']['g4_conditional_pass']}, fail={before_doc['counts']['g4_fail']}`",
        f"- **Después (con WP-06):** `campaign_g4={after_doc['campaign_g4_decision']}` · `delivery={after_doc['delivery_criterion']}` · `pass={after_doc['counts']['g4_pass']}, cond_pass={after_doc['counts']['g4_conditional_pass']}, fail={after_doc['counts']['g4_fail']}`",
        f"- **Cambios de decisión G4 por candidato:** `{n_changed_g4}` / `{after_doc['counts']['total']}` (nota: ningún `conditional_pass` se fuerza a `pass` porque los proxies de entrega son `uncalibrated_pending_wp02`).",
        f"- **Ledger WP-01:** `{ledger_info['path']}` (`verified={ledger_info['verified']}`, `entries={ledger_info['entries_checked']}`, `negatives={ledger_info['negative_results_preserved']}`, `gates={ledger_info['gate_decisions_preserved']}`, `chain={ledger_info['final_chain_sha256']}`)",
        "",
        "| Candidato | Modalidad | Antes G4 | Después G4 | Criterio entrega WP-06 | Sistema entrega | Veredictos entrega |",
        "| :--- | :--- | :---: | :---: | :--- | :--- | :--- |",
    ]
    for d in diffs:
        dv = ", ".join(f"{k}={v}" for k, v in d["delivery_endpoint_verdicts"].items())
        md_lines.append(
            f"| `{d['candidate_id']}` | `{d['modality']}` | `{d['before_g4_decision']}` | **{d['after_g4_decision']}** | `{d['after_delivery_criterion']}` | `{d['delivery_route_class']}` | `{dv}` |"
        )
    (out_dir / "before_after_g4.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    return before_after


EXISTING_PILOTS_MANIFEST: tuple[tuple[str, str, str], ...] = (
    (
        "peptide_glp1r_diabetes",
        "discovery/wp03/pilots/peptide_glp1r_diabetes/candidates_wp01.json",
        "developability/wp04/pilots/peptide_glp1r_diabetes/assessment.json",
    ),
    (
        "nucleic_pnpla3_masld",
        "discovery/wp03/pilots/nucleic_pnpla3_masld/candidates_wp01.json",
        "developability/wp04/pilots/nucleic_pnpla3_masld/assessment.json",
    ),
    (
        "mrna_fgf21_masld",
        "design/wp05/pilots/mrna_fgf21_masld/candidates_wp01.json",
        "design/wp05/pilots/mrna_fgf21_masld/g4_assessment.json",
    ),
    (
        "somatic_editing_pnpla3_masld",
        "design/wp05/pilots/somatic_editing_pnpla3_masld/candidates_wp01.json",
        "design/wp05/pilots/somatic_editing_pnpla3_masld/g4_assessment.json",
    ),
    (
        "aptamer_vegfa_diabetes",
        "design/wp05/pilots/aptamer_vegfa_diabetes/candidates_wp01.json",
        "design/wp05/pilots/aptamer_vegfa_diabetes/g4_assessment.json",
    ),
)


def reevaluate_all_existing_pilots(
    *,
    out_root: Path | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Re-evaluate all 5 existing WP-03/WP-05 pilots with WP-06 delivery and write index JSON."""
    root = _repo_root()
    target_root = out_root or (root / "delivery" / "wp06" / "pilots")
    results: dict[str, Any] = {}
    for slug, cand_rel, before_rel in EXISTING_PILOTS_MANIFEST:
        res = reevaluate_pilot_with_delivery(
            pilot_slug=slug,
            candidates_path=root / cand_rel,
            before_assessment_path=root / before_rel,
            out_dir=target_root / slug,
            allowlist_path=allowlist_path,
        )
        results[slug] = res

    index = {
        "schema_version": "craftbio-wp06-pilots-index/1.0",
        "pilots_reevaluated": len(results),
        "pilots": {
            slug: {
                "human_targets": r["human_targets"],
                "indications": r["indications"],
                "before": r["before"],
                "after": r["after"],
                "n_candidates_g4_decision_changed": r["n_candidates_g4_decision_changed"],
                "ledger": r["ledger"],
                "handoff_bundle_sha256": r["handoff_bundle_sha256"],
                "summary_sha256": r["summary_sha256"],
            }
            for slug, r in results.items()
        },
    }
    index["index_sha256"] = canonical_sha256_hex(index)
    target_root.mkdir(parents=True, exist_ok=True)
    (target_root / "pilots_reevaluation_index.json").write_text(
        json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return index
