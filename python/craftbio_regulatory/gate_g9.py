"""WP-09 Gate G9 Evaluator, Five-Pilot Regulatory/FTO/Portfolio Runner & WP-01 SHA-256 Ledger.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 allowlist, WP-05 somatic-only, WP-06 vector governance, WP-08
  non-transactional guards, and WP-09 non-advice/anti-certainty/privacy invariants.
- Consumes `cmc/wp08/handoff_wp09_regulatory.json`, WP-08 pilot artifacts (`qc_spec.json`,
  `g8_summary.json`, `production_pnts.json`), WP-07 `handoff_wp08_cmc.json`, and WP-06 handoffs.
- Gate G9 honesty: NEVER forces `pass` when `still_pending` regulatory items remain, FTO is
  `high|medium|unclear|not_searched`, CoA is `pending_measurement`, WP-06/WP-07 retains
  `uncalibrated_pending_wp02`, or Gate G7 experimental validation is absent.
- Preserves all failed/discarded candidates AND negative/zero-hit patent searches in `g9_ledger.jsonl`
  (verified with exact Python/Rust SHA-256 parity).
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from craftbio_delivery.triage_integration import EXISTING_PILOTS_MANIFEST
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_regulatory.catalog import load_regulatory_catalog, map_pending_wp09_qc_items
from craftbio_regulatory.ectd_checklist import build_ectd_module3_checklist, build_wp10_handoff
from craftbio_regulatory.fto import run_preliminary_fto_screening
from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    assert_wp09_invariants,
    enforce_wp09_scope_and_modality,
)
from craftbio_regulatory.tpp_portfolio import build_competitive_tpp, compare_portfolio_explainable


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def assess_candidate_regulatory_g9(
    *,
    candidate: dict[str, Any],
    qc_spec: dict[str, Any],
    upstream_g8_decision: str,
    connector_mode: str = "offline_snapshot",
    catalog: dict[str, Any] | None = None,
    patent_snapshot_path: Path | None = None,
    fixture_patent_records: list[dict[str, Any]] | None = None,
    allowlist_path: Any = None,
    consulted_at: str = "2026-12-25T16:00:00Z",
) -> dict[str, Any]:
    """Evaluate 1 candidate across regulatory guidance mapping, preliminary FTO screening & Gate G9."""
    cid = str(candidate["id"])
    target = str(candidate["human_target"])
    indication = str(candidate["indication"])
    modality = str(candidate["modality"])
    enforce_wp09_scope_and_modality(
        target=target, indication=indication, modality=modality, allowlist_path=allowlist_path
    )

    chem = candidate.get("modifications_chemistry") or {}
    mod_summary = str(chem.get("summary") or "")
    deliv_class = str(qc_spec.get("delivery_route_class") or "unspecified")

    gm = map_pending_wp09_qc_items(
        qc_spec=qc_spec, catalog=catalog, allowlist_path=allowlist_path
    )
    fto = run_preliminary_fto_screening(
        candidate_id=cid,
        target=target,
        indication=indication,
        modality=modality,
        modifications_summary=mod_summary,
        delivery_route_class=deliv_class,
        connector_mode=connector_mode,
        patent_snapshot_path=patent_snapshot_path,
        fixture_records=fixture_patent_records,
        allowlist_path=allowlist_path,
        consulted_at=consulted_at,
    )

    # Honest Gate G9 rules (NEVER force unconditional `pass`)
    reasons: list[str] = []
    if upstream_g8_decision == "fail":
        g9_decision = "fail"
        reasons.append("Inherited hard failure from upstream WP-08 Gate G8 (fail).")
    elif fto["fto_risk_label"] == "not_searched":
        g9_decision = "fail"
        reasons.append(
            "Preliminary FTO could not be evaluated (all public patent connectors unavailable / not_searched); "
            "refusing to approve Gate G9 without public IP sources."
        )
    else:
        g9_decision = "conditional_pass"
        still_pend = gm["pending_wp09_summary"]["still_pending"]
        reasons.append(
            f"Regulatory landscape ({gm['applicable_guidances_count']} official guidances), preliminary FTO "
            f"(risk={fto['fto_risk_label']}, matched_families={fto['n_public_patent_families_matched']}), "
            f"and WP-08 eCTD gap linkage completed; unconditional G9 pass strictly blocked by: "
            f"requires qualified patent counsel FTO, pending_wp09 still_pending={still_pend}, "
            "CoA pending_measurement, upstream uncalibrated_pending_wp02, and absent Gate G7 experimental validation."
        )

    out = {
        "candidate_id": cid,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "upstream_g8_decision": upstream_g8_decision,
        "g9_decision": g9_decision,
        "g9_reasons": reasons,
        "fto_risk_label": fto["fto_risk_label"],
        "pending_wp09_resolved": gm["pending_wp09_summary"]["resolved_by_source"],
        "pending_wp09_still_pending": gm["pending_wp09_summary"]["still_pending"],
        "guidance_map": gm,
        "fto": fto,
    }
    return out


def run_pilot_wp09_g9(
    *,
    pilot_slug: str,
    candidates_path: Path,
    wp08_pilot_dir: Path,
    wp07_handoff_path: Path | None,
    out_dir: Path,
    connector_mode: str = "offline_snapshot",
    allowlist_path: Any = None,
    date: str = "2026-12-25T16:00:00Z",
) -> dict[str, Any]:
    """Run WP-09 Regulatory, FTO, TPP, eCTD checklist & Gate G9 on 1 pilot, with Python/Rust SHA-256 ledger."""
    al = load_allowlist(allowlist_path)
    cat = load_regulatory_catalog()
    candidates = json.loads(candidates_path.read_text(encoding="utf-8"))

    qc_bundle = json.loads((wp08_pilot_dir / "qc_spec.json").read_text(encoding="utf-8"))
    qc_by_cand = qc_bundle.get("specs_by_candidate") or {}
    wp08_summary = json.loads((wp08_pilot_dir / "g8_summary.json").read_text(encoding="utf-8"))

    # Recover per-candidate G8 verdicts from WP-08 route_comparison.csv
    g8_by_cand: dict[str, str] = {}
    with (wp08_pilot_dir / "route_comparison.csv").open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            g8_by_cand[row["candidate_id"]] = row["g8_decision"]

    ho7: dict[str, dict[str, Any]] = {}
    if wp07_handoff_path and wp07_handoff_path.is_file():
        ho7 = {
            h["candidate_id"]: h
            for h in (json.loads(wp07_handoff_path.read_text(encoding="utf-8")).get("handoffs") or [])
        }

    evals: list[dict[str, Any]] = []
    for cand in candidates:
        cid = cand["id"]
        evals.append(
            assess_candidate_regulatory_g9(
                candidate=cand,
                qc_spec=qc_by_cand[cid],
                upstream_g8_decision=g8_by_cand.get(cid, "conditional_pass"),
                connector_mode=connector_mode,
                catalog=cat,
                allowlist_path=allowlist_path,
                consulted_at=date,
            )
        )

    n_pass = sum(1 for e in evals if e["g9_decision"] == "pass")
    n_cond = sum(1 for e in evals if e["g9_decision"] == "conditional_pass")
    n_fail = sum(1 for e in evals if e["g9_decision"] == "fail")
    camp_dec = (
        "pass"
        if (n_pass > 0 and n_fail == 0 and n_cond == 0)
        else ("conditional_pass" if (n_pass + n_cond) > 0 else "fail")
    )

    lead_eval = next((e for e in evals if e["g9_decision"] != "fail"), evals[0])
    lead_cand = next(c for c in candidates if c["id"] == lead_eval["candidate_id"])
    primary_target = lead_eval["human_target"]
    primary_ind = lead_eval["indication"]

    tpp_doc = build_competitive_tpp(
        pilot_slug=pilot_slug,
        target=primary_target,
        indication=primary_ind,
        lead_candidate=lead_cand,
        wp07_handoff=ho7.get(lead_cand["id"]),
        wp08_summary=wp08_summary,
        fto_result=lead_eval["fto"],
        guidance_map=lead_eval["guidance_map"],
        connector_mode=connector_mode,
        allowlist_path=allowlist_path,
        consulted_at=date,
    )
    ectd_doc = build_ectd_module3_checklist(
        pilot_slug=pilot_slug,
        target=primary_target,
        indication=primary_ind,
        lead_candidate_id=lead_cand["id"],
        modality=lead_cand["modality"],
        wp08_pilot_dir=wp08_pilot_dir,
        wp07_handoff=ho7.get(lead_cand["id"]),
        guidance_map=lead_eval["guidance_map"],
        fto_result=lead_eval["fto"],
        allowlist_path=allowlist_path,
    )

    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. regulatory_guidance_map.json
    gm_bundle = {
        "schema_version": "craftbio-wp09-pilot-guidance-maps/1.0",
        "pilot_slug": pilot_slug,
        "descriptor_only": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "lead_candidate_id": lead_cand["id"],
        "maps_by_candidate": {e["candidate_id"]: e["guidance_map"] for e in evals},
    }
    assert_wp09_invariants(gm_bundle)
    (out_dir / "regulatory_guidance_map.json").write_text(
        json.dumps(gm_bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 2. fto_landscape.json
    fto_bundle = {
        "schema_version": "craftbio-wp09-pilot-fto-landscapes/1.0",
        "pilot_slug": pilot_slug,
        "descriptor_only": True,
        "preliminary_technical_fto_screening_not_legal_opinion": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "lead_candidate_id": lead_cand["id"],
        "fto_by_candidate": {e["candidate_id"]: e["fto"] for e in evals},
    }
    assert_wp09_invariants(fto_bundle)
    (out_dir / "fto_landscape.json").write_text(
        json.dumps(fto_bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 3. tpp_competitive.json
    (out_dir / "tpp_competitive.json").write_text(
        json.dumps(tpp_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 4. ectd_module3_checklist.json
    (out_dir / "ectd_module3_checklist.json").write_text(
        json.dumps(ectd_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 5. g9_matrix.csv
    matrix_rows = []
    for e in evals:
        matrix_rows.append(
            {
                "candidate_id": e["candidate_id"],
                "human_target": e["human_target"],
                "indication": e["indication"],
                "modality": e["modality"],
                "upstream_g8_decision": e["upstream_g8_decision"],
                "g9_decision": e["g9_decision"],
                "fto_risk_label": e["fto_risk_label"],
                "public_patents_matched": e["fto"]["n_public_patent_families_matched"],
                "negative_zero_hit_queries": e["fto"]["n_negative_zero_hit_queries_preserved"],
                "guidances_mapped": e["guidance_map"]["applicable_guidances_count"],
                "pending_wp09_resolved_by_source": e["pending_wp09_resolved"],
                "pending_wp09_still_pending": e["pending_wp09_still_pending"],
            }
        )
    with (out_dir / "g9_matrix.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(matrix_rows[0].keys()))
        w.writeheader()
        for row in matrix_rows:
            w.writerow(row)

    # 6. g9_ledger.jsonl (WP-01 SHA-256 verifiable append-only ledger: ModelCard + EvidenceItems incl. negatives + GateDecisions G9)
    ledger_path = out_dir / "g9_ledger.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()

    author = "CraftBio WP-09 Regulatory, FTO & Portfolio Pipeline"
    mc_id = f"MC-WP09-REG-FTO-{pilot_slug.upper()}"
    mc_doc: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": mc_id,
        "engine": "CraftBio WP-09 Deterministic Regulatory Guidance Mapper, Preliminary FTO Screener & Explainable Portfolio Comparator",
        "version": "wp09-1.0.0 (catalog v1.0.0; researchfw-translational-regulatory-strategy checklist)",
        "dataset": {
            "name": "Verified public FDA/EMA/ICH/USP regulatory catalog + USPTO/Orange Book patent snapshot + ClinicalTrials.gov v2/EuropePMC snapshot",
            "version": "1.0.0",
            "source": "regulatory/wp09/snapshots/",
            "data_tier": "public_only",
            "split_strategy": "Deterministic rule-based screening over cited public records (NOT legal/regulatory/investment advice; uncalibrated qualitative prioritization)",
        },
        "applicability_domain": {
            "modalities": sorted({e["modality"] for e in evals}),
            "indications": sorted({e["indication"] for e in evals}),
            "human_targets": sorted({e["human_target"] for e in evals}),
            "description": "In silico program decision support for human diabetes, MASLD, and cancer targets on WP-01 allowlist; NEVER legal opinion or regulatory submission.",
            "out_of_domain_policy": "abstain",
        },
        "calibration_coverage": {
            "calibrated": False,
            "method": "Rule-based public citation mapping and qualitative scenario sensitivity; no legal certainty or unconditional G9 pass permitted.",
            "coverage_pct": None,
            "ece": None,
            "abstention_rate": 0.0,
            "benchmark_ref": "non_statistical_public_citation_screening",
        },
        "limits": [
            "NOT legal, regulatory, or investment advice; preliminary FTO uses curated public snapshots and omits commercial sequence-patent corpora (STN/GenomeQuest).",
            "Absence of patent hits is labeled 'unclear' (never 'free of infringement') and preserved as negative evidence.",
            "Regulatory pathway and phase-appropriate limits require direct FDA Pre-IND / EMA Scientific Advice and human regulatory review.",
            "Inherits WP-04/06/07 uncalibrated_pending_wp02 and WP-08 pending_measurement CoA gaps until Gate G7 execution.",
        ],
        "gate_ref": "G9",
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp09_g9_regulatory:{pilot_slug}",
            "sha256": "0" * 64,
            "tool": "craftbio-regulatory",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
    }
    mc_doc["provenance"]["sha256"] = canonical_sha256_hex(
        {k: v for k, v in mc_doc.items() if k != "provenance"}
    )
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP09-MC-{pilot_slug.upper()}",
        entity_type="ModelCard",
        payload=mc_doc,
        author=author,
        date=date,
        source=f"wp09_g9_regulatory:{pilot_slug}",
        allowlist=al,
    )

    ev_refs: list[str] = []
    for e in evals:
        cid = e["candidate_id"]
        g9_dec = e["g9_decision"]
        is_neg = g9_dec == "fail"
        ev_id = f"EV-WP09-G9-{cid}"
        ev_refs.append(ev_id)
        comb_sha = canonical_sha256_hex({"fto_sha": e["fto"]["fto_sha256"], "gm_sha": e["guidance_map"]["guidance_map_sha256"]})

        ev_item = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": ev_id,
            "indication": e["indication"],
            "human_target": e["human_target"],
            "type": "literature",
            "value": f"{g9_dec}|fto:{e['fto_risk_label']}",
            "unit": "g9_regulatory_fto_verdict",
            "source": f"wp09_g9_regulatory:{pilot_slug}:{cid}",
            "tool": "craftbio-regulatory",
            "tool_version": "1.0.0",
            "sha256": comb_sha,
            "date": date,
            "interpretation": (
                f"G9={g9_dec} (upstream G8={e['upstream_g8_decision']}); FTO_risk={e['fto_risk_label']} "
                f"(matched={e['fto']['n_public_patent_families_matched']}, zero_hit_gaps={e['fto']['n_negative_zero_hit_queries_preserved']}); "
                f"pending_wp09 resolved={e['pending_wp09_resolved']}, still_pending={e['pending_wp09_still_pending']}; "
                "NOT legal/regulatory advice."
            ),
            "model_card_ref": mc_id,
            "gate_ref": "G9",
            "is_negative_result": is_neg,
            "provenance_author": author,
            "uncertainty_note": "Preliminary technical screening only; requires patent counsel FTO, agency advice & Gate G7 data.",
            "synthetic_pilot": True,
        }
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP09-EV-{cid}",
            entity_type="EvidenceItem",
            payload=ev_item,
            author=author,
            date=date,
            source=f"wp09_g9_regulatory:{pilot_slug}:{cid}",
            allowlist=al,
        )

        # Preserve explicit negative zero-hit patent query record in ledger when present
        if e["fto"]["negative_zero_hit_queries"]:
            neg_id = f"EV-WP09-FTO-NEG-{cid}"
            ev_refs.append(neg_id)
            neg_ev = {
                "schema_version": PNT_SCHEMA_VERSION,
                "id": neg_id,
                "indication": e["indication"],
                "human_target": e["human_target"],
                "type": "literature",
                "value": f"zero_hit_queries:{len(e['fto']['negative_zero_hit_queries'])}",
                "unit": "fto_negative_search_preservation",
                "source": f"wp09_fto_zero_hit:{pilot_slug}:{cid}",
                "tool": "craftbio-regulatory",
                "tool_version": "1.0.0",
                "sha256": canonical_sha256_hex(e["fto"]["negative_zero_hit_queries"]),
                "date": date,
                "interpretation": (
                    "Preserved zero-hit negative patent queries (including unindexed primary-sequence homology gap); "
                    "absence of hits NEVER clears infringement risk."
                ),
                "model_card_ref": mc_id,
                "gate_ref": "G9",
                "is_negative_result": True,
                "provenance_author": author,
                "uncertainty_note": "Commercial sequence-patent databases (STN/GenomeQuest) not searched in offline snapshot.",
                "synthetic_pilot": True,
            }
            append_ledger_entry(
                ledger_path,
                entry_id=f"WP09-FTO-NEG-{cid}",
                entity_type="EvidenceItem",
                payload=neg_ev,
                author=author,
                date=date,
                source=f"wp09_fto_zero_hit:{pilot_slug}:{cid}",
                allowlist=al,
            )

        gd_cand: dict[str, Any] = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-WP09-G9-{cid}",
            "gate": "G9",
            "decision": g9_dec,
            "criterion": (
                "Gate G9 regulatory/IP/TPP readiness audit (non-legal descriptor): official guidance mapping, "
                "preliminary FTO claim chart with cited public sources & disclaimers, eCTD Module 3 gap checklist; "
                "unconditional pass blocked until patent counsel FTO, agency alignment & G7 experimental measurements."
            ),
            "evidence_refs": [ev_id, mc_id],
            "responsible": "CraftBio Human Regulatory, IP & Portfolio Lead",
            "date": date,
            "indication": e["indication"],
            "human_target": e["human_target"],
            "candidate_id": cid,
            "provenance": {
                "author": author,
                "date": date,
                "source": f"wp09_g9_regulatory:{pilot_slug}:{cid}",
                "tool": "craftbio-regulatory",
                "tool_version": "1.0.0",
            },
            "rationale": "; ".join(e["g9_reasons"]),
            "compliance_gate_verified": True,
            "synthetic_pilot": True,
        }
        gd_cand["sha256"] = canonical_sha256_hex(gd_cand)
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP09-GD-{cid}",
            entity_type="GateDecision",
            payload=gd_cand,
            author=author,
            date=date,
            source=f"wp09_g9_regulatory:{pilot_slug}:{cid}",
            allowlist=al,
        )

    gd_camp: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"GD-WP09-G9-CAMPAIGN-{pilot_slug.upper()}",
        "gate": "G9",
        "decision": camp_dec,
        "criterion": (
            "Campaign Gate G9 regulatory, IP/FTO, competitive TPP & eCTD Module 3 go/no-go descriptor prior to "
            "high-cost candidate investment; preserves all upstream failures and zero-hit FTO gaps and blocks unconditional pass."
        ),
        "evidence_refs": ev_refs + [mc_id],
        "responsible": "CraftBio Human Regulatory, IP & Portfolio Lead",
        "date": date,
        "indication": primary_ind,
        "human_target": primary_target,
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp09_g9_campaign:{pilot_slug}",
            "tool": "craftbio-regulatory",
            "tool_version": "1.0.0",
        },
        "rationale": (
            f"Pilot '{pilot_slug}' ({primary_target}/{primary_ind}): total={len(evals)}, "
            f"g9_pass={n_pass}, g9_conditional_pass={n_cond}, g9_fail={n_fail}; "
            f"lead FTO risk='{lead_eval['fto_risk_label']}'; NOT legal/regulatory/investment advice."
        ),
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }
    gd_camp["sha256"] = canonical_sha256_hex(gd_camp)
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP09-GD-CAMPAIGN-{pilot_slug.upper()}",
        entity_type="GateDecision",
        payload=gd_camp,
        author=author,
        date=date,
        source=f"wp09_g9_campaign:{pilot_slug}",
        allowlist=al,
    )

    ver = verify_ledger_file(ledger_path, allowlist=al)
    if not ver.valid:
        raise RuntimeError(f"WP-09 G9 ledger failed verification: {ver.errors}")

    ledger_info = {
        "path": ledger_path.name,
        "verified": ver.valid,
        "entries_checked": ver.entries_checked,
        "negative_results_preserved": ver.negative_results_preserved,
        "gate_decisions_preserved": ver.gate_decisions_preserved,
        "final_chain_sha256": ver.final_chain_sha256,
    }

    # 7. g9_report.md (with prominent mandatory disclaimer)
    md_lines = [
        f"# Dossier Regulatorio, FTO Preliminar, TPP y Gate G9 (WP-09) — `{pilot_slug}`",
        "",
        f"> **{MANDATORY_NON_ADVICE_DISCLAIMER}**",
        "",
        f"- **Diana humana / Indicación:** `{primary_target}` / `{primary_ind}`",
        f"- **Candidato líder:** `{lead_cand['id']}` (`{lead_cand['modality']}`)",
        f"- **Decisión de campaña Gate G9:** **`{camp_dec}`** (`pass={n_pass}`, `conditional_pass={n_cond}`, `fail={n_fail}` / `{len(evals)}`)",
        f"- **Vía regulatoria propuesta (no vinculante):** FDA `{lead_eval['guidance_map']['pathway_classification']['fda_center']}` | EMA `{lead_eval['guidance_map']['pathway_classification']['ema_pathway']}`",
        f"- **FTO técnico preliminar (líder):** riesgo **`{lead_eval['fto_risk_label']}`** (`{lead_eval['fto']['n_public_patent_families_matched']}` familias públicas citadas; `{lead_eval['fto']['n_negative_zero_hit_queries_preserved']}` búsquedas negativas/huecos preservados)",
        f"- **eCTD Módulo 3 (WP-08):** `in_silico_only={ectd_doc['module3_status_counts']['in_silico_only']}`, `requires_experimental_wp07_g7={ectd_doc['module3_status_counts']['requires_experimental_wp07_g7']}`, `not_started={ectd_doc['module3_status_counts']['not_started']}`",
        f"- **Ledger WP-01:** `{ledger_info['path']}` (`verified={ledger_info['verified']}`, `entries={ledger_info['entries_checked']}`, `negatives={ledger_info['negative_results_preserved']}`, `gates={ledger_info['gate_decisions_preserved']}`, `chain={ledger_info['final_chain_sha256']}`)",
        "",
        "## Matriz de candidatos (Gate G8 → G9)",
        "",
        "| Candidato | Modalidad | G8→G9 | Riesgo FTO | Familias públicas | Negativos/zero-hit | `pending_wp09` resueltos / pendientes |",
        "| :--- | :--- | :---: | :---: | ---: | ---: | :---: |",
    ]
    for e in evals:
        md_lines.append(
            f"| `{e['candidate_id']}` | `{e['modality']}` | `{e['upstream_g8_decision']}` → **{e['g9_decision']}** | `{e['fto_risk_label']}` | {e['fto']['n_public_patent_families_matched']} | {e['fto']['n_negative_zero_hit_queries_preserved']} | {e['pending_wp09_resolved']} / {e['pending_wp09_still_pending']} |"
        )
    (out_dir / "g9_report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # 8. g9_summary.json
    summary: dict[str, Any] = {
        "schema_version": "craftbio-wp09-g9-summary/1.0",
        "descriptor_only": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "pilot_slug": pilot_slug,
        "human_targets": sorted({e["human_target"] for e in evals}),
        "indications": sorted({e["indication"] for e in evals}),
        "campaign_g8_decision": wp08_summary["campaign_g8_decision"],
        "campaign_g9_decision": camp_dec,
        "counts": {"total": len(evals), "g9_pass": n_pass, "g9_conditional_pass": n_cond, "g9_fail": n_fail},
        "lead_candidate_id": lead_cand["id"],
        "lead_modality": lead_cand["modality"],
        "lead_fto_risk_label": lead_eval["fto_risk_label"],
        "lead_pending_wp09_summary": lead_eval["guidance_map"]["pending_wp09_summary"],
        "ectd_module3_status_counts": ectd_doc["module3_status_counts"],
        "tpp_sha256": tpp_doc["tpp_sha256"],
        "ectd_checklist_sha256": ectd_doc["checklist_sha256"],
        "ledger": ledger_info,
    }
    summary["summary_sha256"] = canonical_sha256_hex(summary)
    assert_wp09_invariants(summary)
    (out_dir / "g9_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    return {
        "summary": summary,
        "portfolio_bundle": {
            "pilot_slug": pilot_slug,
            "human_target": primary_target,
            "indication": primary_ind,
            "lead_candidate_id": lead_cand["id"],
            "campaign_g9_decision": camp_dec,
            "wp08_summary": wp08_summary,
            "tpp": tpp_doc,
            "fto": lead_eval["fto"],
            "guidance_map": lead_eval["guidance_map"],
        },
    }


def run_all_five_pilots_wp09(
    *,
    out_root: Path | None = None,
    connector_mode: str = "offline_snapshot",
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Run WP-09 Regulatory, FTO, TPP, Portfolio, eCTD checklist & Gate G9 across all 5 pilots + WP-10 handoff."""
    root = _repo_root()
    reg_root = out_root or (root / "regulatory" / "wp09")
    pilots_out = reg_root / "pilots"

    wp08_handoff_path = root / "cmc" / "wp08" / "handoff_wp09_regulatory.json"
    wp08_handoff = json.loads(wp08_handoff_path.read_text(encoding="utf-8"))

    summaries: dict[str, dict[str, Any]] = {}
    portfolio_bundles: list[dict[str, Any]] = []
    for slug, cand_rel, _ in EXISTING_PILOTS_MANIFEST:
        res = run_pilot_wp09_g9(
            pilot_slug=slug,
            candidates_path=root / cand_rel,
            wp08_pilot_dir=root / "cmc" / "wp08" / "pilots" / slug,
            wp07_handoff_path=root / "pkpd" / "wp07" / "pilots" / slug / "handoff_wp08_cmc.json",
            out_dir=pilots_out / slug,
            connector_mode=connector_mode,
            allowlist_path=allowlist_path,
        )
        summaries[slug] = res["summary"]
        portfolio_bundles.append(res["portfolio_bundle"])

    portfolio = compare_portfolio_explainable(pilot_bundles=portfolio_bundles)
    reg_root.mkdir(parents=True, exist_ok=True)
    (reg_root / "portfolio_comparison.json").write_text(
        json.dumps(portfolio, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # Human-readable portfolio_comparison.md
    pmd = [
        "# Comparativa Explicable de Portafolio y Sensibilidad por Escenarios (WP-09)",
        "",
        f"> **{MANDATORY_NON_ADVICE_DISCLAIMER}**",
        "",
        "- **Metodología:** evaluación por criterios explícitos y umbrales (`pass | conditional | high_risk | pending_data`); **sin score agregado opaco**.",
        "",
        "| Piloto | Diana / Ind. | Líder (Modalidad) | G9 | Diferenciación SoC | CMC est. base (USD, supuesto) | Riesgo FTO | `pending_wp09` pend. | Recomendación escenario base (descriptor) |",
        "| :--- | :--- | :--- | :---: | :---: | ---: | :---: | ---: | :--- |",
    ]
    for row in portfolio["pilots"]:
        b_base = row["cmc_budget_usd_min_base_high_assumption"][1] if len(row["cmc_budget_usd_min_base_high_assumption"]) >= 2 else 0.0
        pmd.append(
            f"| `{row['pilot_slug']}` | `{row['human_target']}` / `{row['indication']}` | `{row['lead_candidate_id']}` (`{row['lead_modality']}`) | **{row['campaign_g9_decision']}** | `{row['criteria']['clinical_differentiation_vs_soc']['status']}` | ${b_base:,.0f} | `{row['fto_risk_label']}` | {row['pending_wp09_still_pending_count']} | `{row['sensitivity_scenarios']['base']['recommendation']}` |"
        )
    pmd.extend(["", "## Observaciones estratégicas transversales (soporte de decisión, no inversión)", ""])
    for obs in portfolio["cross_pilot_strategic_observations"]:
        pmd.append(f"- {obs}")
    (reg_root / "portfolio_comparison.md").write_text("\n".join(pmd) + "\n", encoding="utf-8")

    wp10_handoff = build_wp10_handoff(portfolio=portfolio, pilot_summaries=summaries)
    (reg_root / "handoff_wp10.json").write_text(
        json.dumps(wp10_handoff, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    index: dict[str, Any] = {
        "schema_version": "craftbio-wp09-pilots-index/1.0",
        "descriptor_only": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "consumed_wp08_handoff_sha256": wp08_handoff.get("handoff_sha256"),
        "pilots_evaluated": len(summaries),
        "portfolio_sha256": portfolio["portfolio_sha256"],
        "wp10_handoff_sha256": wp10_handoff["handoff_sha256"],
        "pilots": summaries,
    }
    index["index_sha256"] = canonical_sha256_hex(index)
    assert_wp09_invariants(index)
    pilots_out.mkdir(parents=True, exist_ok=True)
    (pilots_out / "pilots_g9_index.json").write_text(
        json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return index
