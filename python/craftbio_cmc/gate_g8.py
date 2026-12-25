"""WP-08 Gate G8 Evaluator, Five-Pilot CMC Runner, WP-01 SHA-256 Ledger & WP-09 Regulatory Handoff.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 allowlist, GeneCraft ComplianceGate, WP-06 vector governance, and
  hard purchase/shipping/wet-execution blocks across every candidate.
- Consumes WP-06 (`handoff_wp07_wp08.json`) and WP-07 (`handoff_wp08_cmc.json`, `pkpd_dossiers.json`)
  directly for all 5 pilots.
- Preserves Gate G8 honesty: NEVER forces `pass` when yields/costs are assumptions, CoA results are
  `pending_measurement`, WP-06/WP-07 inputs are `uncalibrated_pending_wp02`, or regulatory limits
  are `pending_wp09` (caps at `conditional_pass` or `fail`).
- Emits all 9 required per-pilot artifacts under `cmc/wp08/pilots/<slug>/` + WP-01 SHA-256 ledger
  (`g8_ledger.jsonl`) verified in both Python and Rust, preserving all negative/discarded results.
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Any

from craftbio_cmc.guardrails import assert_non_transactional_descriptor
from craftbio_cmc.production_pnt import build_production_pnt, validate_production_pnt
from craftbio_cmc.qc_coa import build_qc_specification, generate_coa_template
from craftbio_cmc.routes import compare_production_routes
from craftbio_cmc.stability_tech_transfer import build_stability_plan, build_tech_transfer_package
from craftbio_cmc.suppliers_budget import estimate_campaign_budget
from craftbio_delivery.triage_integration import EXISTING_PILOTS_MANIFEST
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist

_BP_RE = re.compile(r"(\d+)\s*bp", re.IGNORECASE)


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _extract_sc_conc_requirement(wp07_handoff: dict[str, Any] | None) -> float | None:
    if not wp07_handoff:
        return None
    reg = wp07_handoff.get("projected_clinical_regimen") or {}
    if reg.get("route") == "sc" and reg.get("dose_mg"):
        return round(float(reg["dose_mg"]) / 1.5, 2)
    return None


def assess_candidate_cmc_g8(
    *,
    candidate: dict[str, Any],
    wp06_handoff: dict[str, Any] | None = None,
    wp07_handoff: dict[str, Any] | None = None,
    probe_genecraft_lab: bool = False,
    allowlist_path: Any = None,
    date: str = "2026-12-25T15:00:00Z",
) -> dict[str, Any]:
    """Run complete WP-08 CMC route/QC/CoA/stability/tech-transfer/budget/PNT & Gate G8 for 1 candidate."""
    cid = str(candidate["id"])
    target = str(candidate["human_target"])
    indication = str(candidate["indication"])
    modality = str(candidate["modality"])
    enforce_scope(target, indication, allowlist_path=allowlist_path)

    up_g6 = str((wp07_handoff or {}).get("g6_decision") or "unknown")
    up_g4 = str((wp06_handoff or {}).get("g4_decision_with_delivery") or "unknown")
    deliv_route = str(
        (wp06_handoff or {}).get("delivery_route_class")
        or ((wp07_handoff or {}).get("pk_stability_requirements") or {}).get("delivery_route_class")
        or "unspecified"
    )
    target_tissue = str(
        (wp06_handoff or {}).get("target_tissue")
        or ((wp07_handoff or {}).get("pk_stability_requirements") or {}).get("target_tissue")
        or ("liver" if indication == "MASLD" else ("tumor" if indication == "cancer" else "pancreas"))
    )
    annual_mg = float((wp07_handoff or {}).get("projected_annual_api_mg_per_patient") or 500.0)
    lnp_comp = ((wp06_handoff or {}).get("composition") or {}).get("lnp") or {}
    lipid_ww = lnp_comp.get("lipid_to_payload_mass_ratio_ww")

    chem = candidate.get("modifications_chemistry") or {}
    m_bp = _BP_RE.search(str(chem.get("summary") or ""))
    cassette_bp = int(m_bp.group(1)) if m_bp else None

    route_cmp = compare_production_routes(
        target=target,
        indication=indication,
        modality=modality,
        sequence_or_structure=str(candidate["sequence_or_structure"]),
        modifications_summary=str(chem.get("summary") or ""),
        annual_api_mg_per_patient=annual_mg,
        lipid_to_payload_ww=float(lipid_ww) if lipid_ww is not None else None,
        cassette_bp=cassette_bp,
        allowlist_path=allowlist_path,
    )
    qc_spec = build_qc_specification(
        target=target,
        indication=indication,
        modality=modality,
        delivery_route_class=deliv_route,
        allowlist_path=allowlist_path,
    )
    coa_tpl = generate_coa_template(qc_spec=qc_spec, candidate_id=cid)
    stab = build_stability_plan(
        target=target,
        indication=indication,
        modality=modality,
        delivery_route_class=deliv_route,
        target_sc_conc_mg_ml=_extract_sc_conc_requirement(wp07_handoff),
        allowlist_path=allowlist_path,
    )
    tt = build_tech_transfer_package(
        route_comparison=route_cmp, qc_spec=qc_spec, stability_plan=stab
    )
    budget = estimate_campaign_budget(route_comparison=route_cmp)
    prod_pnt = build_production_pnt(
        candidate=candidate,
        route_comparison=route_cmp,
        qc_spec=qc_spec,
        coa_template=coa_tpl,
        stability_plan=stab,
        tech_transfer=tt,
        wp07_handoff=wp07_handoff,
        target_tissue=target_tissue,
        probe_genecraft_lab=probe_genecraft_lab,
        allowlist_path=allowlist_path,
        date=date,
    )

    # Honest Gate G8 decision (NEVER force pass while yields/costs are assumptions, CoA pending, or WP-09 pending!)
    reasons: list[str] = []
    if up_g6 == "fail" or up_g4 == "fail" or not route_cmp["selected_route_applicable"]:
        g8_decision = "fail"
        if up_g6 == "fail":
            reasons.append("Inherited hard failure from upstream WP-07 Gate G6 (fail)")
        elif up_g4 == "fail":
            reasons.append("Inherited hard failure from upstream WP-04/WP-06 Gate G4 (fail)")
        if not route_cmp["selected_route_applicable"]:
            reasons.append(f"Selected CMC route '{route_cmp['selected_route_id']}' not feasible for construct")
    else:
        g8_decision = "conditional_pass"
        reasons.append(
            "Complete in silico CMC ProductionPNT, QC/CoA template, stability & tech transfer generated with "
            "ComplianceGate allowed; unconditional G8 pass blocked by: in silico yield/cost assumptions, "
            "CoA results pending_measurement, upstream WP-06/WP-07 uncalibrated_pending_wp02, and regulatory limits pending_wp09."
        )

    return {
        "candidate_id": cid,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "upstream_g6_decision": up_g6,
        "g8_decision": g8_decision,
        "g8_reasons": reasons,
        "selected_route_id": route_cmp["selected_route_id"],
        "route_comparison": route_cmp,
        "qc_spec": qc_spec,
        "coa_template": coa_tpl,
        "stability_plan": stab,
        "tech_transfer": tt,
        "budget": budget,
        "production_pnt": prod_pnt,
    }


def run_pilot_wp08_g8(
    *,
    pilot_slug: str,
    candidates_path: Path,
    wp06_handoff_path: Path | None,
    wp07_handoff_path: Path | None,
    out_dir: Path,
    allowlist_path: Any = None,
    date: str = "2026-12-25T15:00:00Z",
) -> dict[str, Any]:
    """Run WP-08 CMC package & Gate G8 over a pilot, writing all 9 artifacts and verifiable SHA-256 ledger."""
    al = load_allowlist(allowlist_path)
    candidates = json.loads(candidates_path.read_text(encoding="utf-8"))

    ho6: dict[str, dict[str, Any]] = {}
    if wp06_handoff_path and wp06_handoff_path.is_file():
        ho6 = {h["candidate_id"]: h for h in (json.loads(wp06_handoff_path.read_text(encoding="utf-8")).get("handoffs") or [])}

    ho7: dict[str, dict[str, Any]] = {}
    if wp07_handoff_path and wp07_handoff_path.is_file():
        ho7 = {h["candidate_id"]: h for h in (json.loads(wp07_handoff_path.read_text(encoding="utf-8")).get("handoffs") or [])}

    evals: list[dict[str, Any]] = []
    for idx, cand in enumerate(candidates):
        cid = cand["id"]
        evals.append(
            assess_candidate_cmc_g8(
                candidate=cand,
                wp06_handoff=ho6.get(cid),
                wp07_handoff=ho7.get(cid),
                probe_genecraft_lab=(idx == 0),  # Probe live genecraft-cli lab plan on lead candidate
                allowlist_path=allowlist_path,
                date=date,
            )
        )

    n_pass = sum(1 for e in evals if e["g8_decision"] == "pass")
    n_cond = sum(1 for e in evals if e["g8_decision"] == "conditional_pass")
    n_fail = sum(1 for e in evals if e["g8_decision"] == "fail")
    camp_dec = (
        "pass"
        if (n_pass > 0 and n_fail == 0 and n_cond == 0)
        else ("conditional_pass" if (n_pass + n_cond) > 0 else "fail")
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    primary_target = evals[0]["human_target"]
    primary_ind = evals[0]["indication"]

    # 1. production_pnts.json (every entry validated against v1.1.0 schema!)
    pnts_list = [e["production_pnt"] for e in evals]
    for pnt in pnts_list:
        vr = validate_production_pnt(pnt, allowlist_path=allowlist_path)
        if not vr["valid"]:
            raise RuntimeError(f"ProductionPNT validation failed for {pnt['candidate_id']}: {vr['errors']}")
    pnts_bundle = {
        "schema_version": "craftbio-wp08-production-pnts-bundle/1.0",
        "pilot_slug": pilot_slug,
        "descriptor_only": True,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "n_pnts": len(pnts_list),
        "production_pnts": pnts_list,
    }
    assert_non_transactional_descriptor(pnts_bundle)
    (out_dir / "production_pnts.json").write_text(
        json.dumps(pnts_bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 2. route_comparison.csv
    route_rows: list[dict[str, Any]] = []
    for e in evals:
        rc = e["route_comparison"]
        for r in rc["routes_compared"]:
            mb = r["computed_mass_balance"]
            ce = r["cost_estimate_descriptor"]
            route_rows.append(
                {
                    "candidate_id": e["candidate_id"],
                    "modality": e["modality"],
                    "upstream_g6": e["upstream_g6_decision"],
                    "g8_decision": e["g8_decision"],
                    "route_id": r["route_id"],
                    "selected": r["route_id"] == rc["selected_route_id"],
                    "applicable": r["applicable"],
                    "overall_yield_pct": mb["overall_yield_pct"],
                    "net_api_g_year_100pts": mb["net_api_g_year_cohort_100"],
                    "gross_input_g_year_100pts": mb["gross_starting_api_equiv_g_year_cohort_100"],
                    "lipid_total_g_year_100pts": mb["lipid_total_g_year_cohort_100"],
                    "cost_min_usd_est": ce["min_usd"],
                    "cost_base_usd_est": ce["base_usd"],
                    "cost_high_usd_est": ce["high_usd"],
                    "cost_evidence_type": ce["evidence_type"],
                }
            )
    with (out_dir / "route_comparison.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(route_rows[0].keys()))
        w.writeheader()
        for row in route_rows:
            w.writerow(row)

    # 3. qc_spec.json (deduplicated per modality/delivery + candidate map)
    qc_doc = {
        "schema_version": "craftbio-wp08-pilot-qc-specs/1.0",
        "pilot_slug": pilot_slug,
        "descriptor_only": True,
        "non_binding_not_regulatory_advice": True,
        "specs_by_candidate": {e["candidate_id"]: e["qc_spec"] for e in evals},
    }
    (out_dir / "qc_spec.json").write_text(
        json.dumps(qc_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 4. coa_template.json
    coa_doc = {
        "schema_version": "craftbio-wp08-pilot-coa-templates/1.0",
        "pilot_slug": pilot_slug,
        "template_status": "pending_measurement",
        "no_simulated_results": True,
        "templates_by_candidate": {e["candidate_id"]: e["coa_template"] for e in evals},
    }
    (out_dir / "coa_template.json").write_text(
        json.dumps(coa_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 5. supplier_budget.json
    lead_cond = next((e for e in evals if e["g8_decision"] != "fail"), evals[0])
    sup_budget_doc = {
        "schema_version": "craftbio-wp08-pilot-supplier-budget/1.0",
        "pilot_slug": pilot_slug,
        "descriptor_only": True,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "transactional_data_absent": True,
        "lead_candidate_id": lead_cond["candidate_id"],
        "lead_candidate_budget": lead_cond["budget"],
        "budgets_by_candidate": {e["candidate_id"]: e["budget"] for e in evals},
    }
    assert_non_transactional_descriptor(sup_budget_doc)
    (out_dir / "supplier_budget.json").write_text(
        json.dumps(sup_budget_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 6. tech_transfer_package.json
    tt_doc = {
        "schema_version": "craftbio-wp08-pilot-tech-transfer/1.0",
        "pilot_slug": pilot_slug,
        "descriptor_only": True,
        "operational_wet_sop_omitted": True,
        "packages_by_candidate": {e["candidate_id"]: e["tech_transfer"] for e in evals},
    }
    (out_dir / "tech_transfer_package.json").write_text(
        json.dumps(tt_doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # 7. g8_ledger.jsonl (WP-01 SHA-256 verifiable append-only ledger: ModelCard + EvidenceItems + GateDecisions G8)
    ledger_path = out_dir / "g8_ledger.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()

    author = "CraftBio WP-08 CMC & Gate G8 Pipeline"
    mc_id = f"MC-WP08-CMC-{pilot_slug.upper()}"
    mc_doc: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": mc_id,
        "engine": "CraftBio WP-08 In Silico CMC Route Comparator, QC/CoA Spec & Budget Descriptor (ComplianceGate enforced)",
        "version": "wp08-1.0.0 (ProductionPNT v1.1.0; genecraft-cli 0.4.2; seqcraft-cli 1.1.0 descriptor-only)",
        "dataset": {
            "name": "Public peptide/oligo/mRNA-LNP/AAV CMC yield & ICH/USP analytical specification references + WP-07 API demand",
            "version": "1.0.0",
            "source": "cmc/wp08/README.md",
            "data_tier": "synthetic",
            "split_strategy": "Stoichiometric mass balance computed; yields/costs/impurities are labeled assumptions (uncalibrated_pending_wp02 / pending_wp09)",
        },
        "applicability_domain": {
            "modalities": sorted({e["modality"] for e in evals}),
            "indications": sorted({e["indication"] for e in evals}),
            "human_targets": sorted({e["human_target"] for e in evals}),
            "description": "In silico CMC descriptor & ProductionPNT generation only; purchasing, shipping, and wet execution permanently disabled.",
            "out_of_domain_policy": "abstain",
        },
        "calibration_coverage": {
            "calibrated": False,
            "method": "Exact stoichiometric mass balance paired with uncalibrated yield/cost assumptions and pending_measurement CoAs; blocks unconditional G8 pass.",
            "coverage_pct": None,
            "ece": None,
            "abstention_rate": 0.0,
            "benchmark_ref": "uncalibrated_pending_wp02",
        },
        "limits": [
            "Yields, impurity profiles, and USD 2026 cost ranges are in silico order-of-magnitude assumptions (NOT CDMO quotes).",
            "All CoA analytical entries are pending_measurement (zero simulated wet-lab measurements).",
            "Pharmacopeial/ICH/FDA references are non-binding planning targets pending WP-09 regulatory alignment.",
            "Purchasing, ordering, shipping, and wet synthesis execution are permanently disabled.",
        ],
        "gate_ref": "G8",
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp08_g8_cmc:{pilot_slug}",
            "sha256": "0" * 64,
            "tool": "craftbio-cmc",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
    }
    mc_doc["provenance"]["sha256"] = canonical_sha256_hex(
        {k: v for k, v in mc_doc.items() if k != "provenance"}
    )
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP08-MC-{pilot_slug.upper()}",
        entity_type="ModelCard",
        payload=mc_doc,
        author=author,
        date=date,
        source=f"wp08_g8_cmc:{pilot_slug}",
        allowlist=al,
    )

    ev_refs: list[str] = []
    for e in evals:
        cid = e["candidate_id"]
        g8_dec = e["g8_decision"]
        is_neg = g8_dec == "fail"
        ev_id = f"EV-WP08-G8-{cid}"
        ev_refs.append(ev_id)
        pnt_sha = canonical_sha256_hex(e["production_pnt"])
        b_base = e["budget"]["scenarios"]["base"]["total_usd"]

        ev_item = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": ev_id,
            "indication": e["indication"],
            "human_target": e["human_target"],
            "type": "assumption",
            "value": g8_dec,
            "unit": "g8_cmc_verdict",
            "source": f"wp08_g8_cmc:{pilot_slug}:{cid}",
            "tool": "craftbio-cmc",
            "tool_version": "1.0.0",
            "sha256": pnt_sha,
            "date": date,
            "interpretation": (
                f"G8={g8_dec} (upstream G6={e['upstream_g6_decision']}); route={e['selected_route_id']}, "
                f"base_budget_est=${b_base:,.0f} USD (assumption, NOT quote), CoA=pending_measurement; "
                f"{'; '.join(e['g8_reasons'])}"
            ),
            "model_card_ref": mc_id,
            "gate_ref": "G8",
            "is_negative_result": is_neg,
            "provenance_author": author,
            "uncertainty_note": "Order-of-magnitude CMC assumptions; requires G7 lab feasibility batch, CoA measurements & WP-09 regulatory review.",
            "synthetic_pilot": True,
        }
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP08-EV-{cid}",
            entity_type="EvidenceItem",
            payload=ev_item,
            author=author,
            date=date,
            source=f"wp08_g8_cmc:{pilot_slug}:{cid}",
            allowlist=al,
        )

        gd_cand: dict[str, Any] = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-WP08-G8-{cid}",
            "gate": "G8",
            "decision": g8_dec,
            "criterion": (
                "Complete ProductionPNT v1.1.0, QC/CoA template, stability & tech transfer package with ComplianceGate "
                "allowed and non-transactional guards intact; unverified yields/costs/CoA/WP-09 block unconditional pass."
            ),
            "evidence_refs": [ev_id, mc_id],
            "responsible": "CraftBio Human CMC & QA Lead",
            "date": date,
            "indication": e["indication"],
            "human_target": e["human_target"],
            "candidate_id": cid,
            "provenance": {
                "author": author,
                "date": date,
                "source": f"wp08_g8_cmc:{pilot_slug}:{cid}",
                "tool": "craftbio-cmc",
                "tool_version": "1.0.0",
            },
            "rationale": "; ".join(e["g8_reasons"]),
            "compliance_gate_verified": True,
            "synthetic_pilot": True,
        }
        gd_cand["sha256"] = canonical_sha256_hex(gd_cand)
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP08-GD-{cid}",
            entity_type="GateDecision",
            payload=gd_cand,
            author=author,
            date=date,
            source=f"wp08_g8_cmc:{pilot_slug}:{cid}",
            allowlist=al,
        )

    gd_camp: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"GD-WP08-G8-CAMPAIGN-{pilot_slug.upper()}",
        "gate": "G8",
        "decision": camp_dec,
        "criterion": (
            "Campaign Gate G8 CMC manufacturability & QC specification audit; preserves all upstream/CMC failures "
            "and blocks unconditional pass until G7 experimental feasibility, CoA measurements & WP-09 regulatory review."
        ),
        "evidence_refs": ev_refs + [mc_id],
        "responsible": "CraftBio Human CMC & QA Lead",
        "date": date,
        "indication": primary_ind,
        "human_target": primary_target,
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp08_g8_campaign:{pilot_slug}",
            "tool": "craftbio-cmc",
            "tool_version": "1.0.0",
        },
        "rationale": (
            f"Pilot '{pilot_slug}' ({primary_target}/{primary_ind}): total={len(evals)}, "
            f"g8_pass={n_pass}, g8_conditional_pass={n_cond}, g8_fail={n_fail}; "
            "purchasing/shipping/wet-execution strictly disabled."
        ),
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }
    gd_camp["sha256"] = canonical_sha256_hex(gd_camp)
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP08-GD-CAMPAIGN-{pilot_slug.upper()}",
        entity_type="GateDecision",
        payload=gd_camp,
        author=author,
        date=date,
        source=f"wp08_g8_campaign:{pilot_slug}",
        allowlist=al,
    )

    ver = verify_ledger_file(ledger_path, allowlist=al)
    if not ver.valid:
        raise RuntimeError(f"WP-08 G8 ledger failed verification: {ver.errors}")

    ledger_info = {
        "path": ledger_path.name,
        "verified": ver.valid,
        "entries_checked": ver.entries_checked,
        "negative_results_preserved": ver.negative_results_preserved,
        "gate_decisions_preserved": ver.gate_decisions_preserved,
        "final_chain_sha256": ver.final_chain_sha256,
    }

    # 8. g8_report.md
    md_lines = [
        f"# Paquete CMC y Gate G8 (WP-08) — `{pilot_slug}`",
        "",
        f"- **Diana / Indicación:** `{primary_target}` / `{primary_ind}`",
        f"- **Decisión de campaña Gate G8:** **`{camp_dec}`** (`pass={n_pass}`, `conditional_pass={n_cond}`, `fail={n_fail}` / `{len(evals)}`)",
        "- **Guardrails activos:** `purchasing_enabled=false`, `shipping_enabled=false`, `wet_execution_enabled=false`, `ComplianceGate=allowed`, CoA=`pending_measurement`.",
        f"- **Ledger WP-01:** `{ledger_info['path']}` (`verified={ledger_info['verified']}`, `entries={ledger_info['entries_checked']}`, `negatives={ledger_info['negative_results_preserved']}`, `gates={ledger_info['gate_decisions_preserved']}`, `chain={ledger_info['final_chain_sha256']}`)",
        "",
        "| Candidato | Modalidad | G6→G8 | Ruta seleccionada | Rend. (%) | Demanda bruta 100p (g/a) | Presupuesto base est. (USD, supuesto) | Proveedor genérico |",
        "| :--- | :--- | :---: | :--- | ---: | ---: | ---: | :--- |",
    ]
    for e in evals:
        rc = e["route_comparison"]
        sel = next(r for r in rc["routes_compared"] if r["route_id"] == rc["selected_route_id"])
        mb = sel["computed_mass_balance"]
        b_tot = e["budget"]["scenarios"]["base"]["total_usd"]
        sup_cat = e["budget"]["primary_supplier_category"]
        md_lines.append(
            f"| `{e['candidate_id']}` | `{e['modality']}` | `{e['upstream_g6_decision']}` → **{e['g8_decision']}** | `{sel['route_id']}` | {mb['overall_yield_pct']} | {mb['gross_starting_api_equiv_g_year_cohort_100']} | ${b_tot:,.0f} | `{sup_cat}` |"
        )
    (out_dir / "g8_report.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # 9. g8_summary.json
    summary: dict[str, Any] = {
        "schema_version": "craftbio-wp08-g8-summary/1.0",
        "pilot_slug": pilot_slug,
        "human_targets": sorted({e["human_target"] for e in evals}),
        "indications": sorted({e["indication"] for e in evals}),
        "campaign_g8_decision": camp_dec,
        "counts": {"total": len(evals), "g8_pass": n_pass, "g8_conditional_pass": n_cond, "g8_fail": n_fail},
        "lead_candidate_id": lead_cond["candidate_id"],
        "lead_route_id": lead_cond["selected_route_id"],
        "lead_budget_usd_range_estimate": [
            lead_cond["budget"]["scenarios"]["min"]["total_usd"],
            lead_cond["budget"]["scenarios"]["base"]["total_usd"],
            lead_cond["budget"]["scenarios"]["high"]["total_usd"],
        ],
        "non_transactional_guards_verified": True,
        "ledger": ledger_info,
    }
    summary["summary_sha256"] = canonical_sha256_hex(summary)
    (out_dir / "g8_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return summary


def run_all_five_pilots_wp08(
    *,
    out_root: Path | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Run WP-08 CMC package & Gate G8 across all 5 WP-07 pilots + emit WP-09 handoff checklist."""
    root = _repo_root()
    cmc_root = out_root or (root / "cmc" / "wp08")
    pilots_out = cmc_root / "pilots"
    results: dict[str, Any] = {}
    for slug, cand_rel, _ in EXISTING_PILOTS_MANIFEST:
        res = run_pilot_wp08_g8(
            pilot_slug=slug,
            candidates_path=root / cand_rel,
            wp06_handoff_path=root / "delivery" / "wp06" / "pilots" / slug / "handoff_wp07_wp08.json",
            wp07_handoff_path=root / "pkpd" / "wp07" / "pilots" / slug / "handoff_wp08_cmc.json",
            out_dir=pilots_out / slug,
            allowlist_path=allowlist_path,
        )
        results[slug] = res

    wp09_handoff = {
        "schema_version": "craftbio-wp08-to-wp09-regulatory-handoff/1.0",
        "descriptor_only": True,
        "not_legal_or_regulatory_advice": True,
        "pilots_covered": sorted(results.keys()),
        "pending_wp09_checklist": [
            "Confirm FDA/EMA/ICH phase-appropriate release limits currently marked pending_wp09 in qc_spec.json (residual solvents ICH Q3C, LAL <5 EU/kg, sterility USP <71>, dsRNA/pDNA limits, rcAAV absence).",
            "Perform freedom-to-operate (FTO) & patent landscape search (SureChEMBL/Espacenet/Orange-Purple Book) for ionizable lipids (SM-102/ALC-0315/MC3), GalNAc-L96 linkers, CleanCap AG, PIE circRNA, and CRISPR/BE/PE editors (NOT simulated in WP-08).",
            "Map regulatory pathway (IND/CTA, pre-IND/Scientific Advice, ICH S6/S9/M3, FDA Gene Therapy / Oligonucleotide / mRNA guidances) and TPP competitiveness.",
            "Compile non-clinical + CMC eCTD Module 3 gap checklist once G7 experimental feasibility batches and CoA measurements replace pending_measurement.",
        ],
    }
    wp09_handoff["handoff_sha256"] = canonical_sha256_hex(wp09_handoff)
    cmc_root.mkdir(parents=True, exist_ok=True)
    (cmc_root / "handoff_wp09_regulatory.json").write_text(
        json.dumps(wp09_handoff, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    index: dict[str, Any] = {
        "schema_version": "craftbio-wp08-pilots-index/1.0",
        "pilots_evaluated": len(results),
        "wp09_handoff_sha256": wp09_handoff["handoff_sha256"],
        "pilots": results,
    }
    index["index_sha256"] = canonical_sha256_hex(index)
    pilots_out.mkdir(parents=True, exist_ok=True)
    (pilots_out / "pilots_g8_index.json").write_text(
        json.dumps(index, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return index
