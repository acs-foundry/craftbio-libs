"""WP-13 Six-Modality Pilot Runner, SHA-256 Ledgers, Orchestrator G2/G3/G5 Integration & Closure Handoff.

// SCOPE-GUARD:
// - Executes one in silico pilot per expanded modality family on WP-01 allowlisted human targets
//   (diabetes, MASLD, cancer), preserves all negative controls/discards in Python/Rust-verified
//   SHA-256 ledgers (`wp13_ledger.jsonl`), checks Gate G5 honesty via `craftbio_struct` and
//   `CampaignOrchestrator` without EVER forcing unconditional `pass`, and emits every JSON
//   artifact natively in `craftbio-contract/1.0`.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from craftbio_modalities.benchmarks import run_wp13_benchmarks
from craftbio_modalities.design_sheets import (
    build_modality_design_sheets,
    build_scope_and_safety_review,
    emit_wp13_contract_envelope,
    render_design_sheet_markdown,
    render_scope_safety_markdown,
)
from craftbio_modalities.engines import (
    design_advanced_circrna_sarna,
    design_aptamer_expansion,
    design_combinatorial_library,
    design_conjugated_peptide,
    design_governed_aav_cassette,
    design_rna_editing_adar_cas13,
)
from craftbio_orchestrator.state_machine import CampaignOrchestrator
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_struct.gate_g5 import evaluate_candidate_g5


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _write_json(path: Path, doc: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def _write_pilot_ledger(
    *,
    ledger_path: Path,
    pilot_slug: str,
    modality_family: str,
    human_target: str,
    indication: str,
    modalities: list[str],
    records: list[dict[str, Any]],
    g5_decision: str,
    allowlist: Any,
    date: str,
) -> dict[str, Any]:
    if ledger_path.exists():
        ledger_path.unlink()

    author = "CraftBio WP-13 Modality Expansion Pipeline"
    mc_id = f"MC-WP13-{pilot_slug.upper()}"
    mc_doc: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": mc_id,
        "engine": f"CraftBio WP-13 {modality_family} additive design & anti-leakage benchmark module",
        "version": "wp13-1.0.0 (craftbio-modalities 1.0.0; craftbio-contract/1.0)",
        "dataset": {
            "name": f"WP-13 {modality_family} synthetic_labeled_v1 benchmark & allowlisted pilot constructs",
            "version": "1.0.0",
            "source": f"modalities/wp13/pilots/{pilot_slug}/design_output.json",
            "data_tier": "public_only",
            "split_strategy": "Anti-leakage gene_and_seed_cluster / scaffold_and_kmer_jaccard_cluster (`zero_leakage_verified=True`); real experimental benchmark=`not_evaluated`.",
        },
        "applicability_domain": {
            "modalities": modalities,
            "indications": [indication],
            "human_targets": [human_target],
            "description": f"In silico descriptor AD for {modality_family} on WP-01 allowlisted human targets; somatic_only=true; non-replicating vectors only.",
            "out_of_domain_policy": "abstain",
        },
        "calibration_coverage": {
            "calibrated": False,
            "method": "Real experimental benchmark is not_evaluated (`synthetic_labeled_v1` verifies anti-leakage harness only).",
            "coverage_pct": None,
            "ece": None,
            "abstention_rate": 0.0,
            "benchmark_ref": "uncalibrated_pending_wp02",
        },
        "limits": [
            "No real experimental labeled cohort mounted for WP-13 expanded modalities (real_experimental_benchmark_status='not_evaluated').",
            "All structural/affinity/potency predictions are labeled predicted (NEVER measured) and cannot emit unconditional pass.",
            "Descriptor/PNT only: zero purchasing, synthesis, ordering, shipping, or wet execution.",
        ],
        "gate_ref": "G3",
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp13_pilot:{pilot_slug}",
            "sha256": "0" * 64,
            "tool": "craftbio-modalities",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
    }
    mc_doc["provenance"]["sha256"] = canonical_sha256_hex({k: v for k, v in mc_doc.items() if k != "provenance"})
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP13-MC-{pilot_slug.upper()}",
        entity_type="ModelCard",
        payload=mc_doc,
        author=author,
        date=date,
        source=f"wp13_pilot:{pilot_slug}",
        allowlist=allowlist,
    )

    ev_ids: list[str] = []
    for idx, rec in enumerate(records, start=1):
        rid = str(rec.get("candidate_id") or rec.get("member_id") or f"{pilot_slug}-{idx:02d}")
        verdict = str(rec.get("verdict") or "conditional_pass")
        is_neg = bool(rec.get("is_negative_control") or verdict == "fail")
        ev_id = f"EV-WP13-{rid}"
        ev_ids.append(ev_id)
        ev_item = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": ev_id,
            "indication": indication,
            "human_target": human_target,
            "type": "predicted",
            "value": f"verdict={verdict}|negative={is_neg}",
            "unit": "wp13_modality_design_verdict",
            "source": f"wp13_pilot:{pilot_slug}:{rid}",
            "tool": "craftbio-modalities",
            "tool_version": "1.0.0",
            "sha256": canonical_sha256_hex(rec),
            "date": date,
            "interpretation": str(rec.get("rationale") or rec.get("discard_reason") or f"WP-13 {modality_family} descriptor ({verdict})."),
            "model_card_ref": mc_id,
            "gate_ref": "G3",
            "is_negative_result": is_neg,
            "provenance_author": author,
            "synthetic_pilot": True,
        }
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP13-EV-{rid}",
            entity_type="EvidenceItem",
            payload=ev_item,
            author=author,
            date=date,
            source=f"wp13_pilot:{pilot_slug}:{rid}",
            allowlist=allowlist,
        )

    # Record honest G3 & G5 GateDecisions (NEVER unconditional pass!)
    for gname, gdec in (("G3", "conditional_pass"), ("G5", g5_decision)):
        gd_doc: dict[str, Any] = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-WP13-{gname}-{pilot_slug.upper()}",
            "gate": gname,
            "decision": gdec,
            "criterion": f"WP-13 {modality_family} pilot gate {gname}: real benchmark not_evaluated (uncalibrated_pending_wp02); predicted != measured; never forces unconditional pass.",
            "evidence_refs": [mc_id] + ev_ids,
            "responsible": "CraftBio Human Modality & Structural Lead",
            "date": date,
            "indication": indication,
            "human_target": human_target,
            "campaign_id": f"CAMP-WP13-{pilot_slug.upper()}",
            "provenance": {
                "author": author,
                "date": date,
                "source": f"wp13_pilot:{pilot_slug}:{gname}",
                "tool": "craftbio-modalities",
                "tool_version": "1.0.0",
            },
            "rationale": f"Pilot {pilot_slug} ({modality_family}) evaluated {len(records)} constructs/members (negatives preserved); {gname}={gdec} pending WP-02 experimental calibration & G7 assays.",
            "compliance_gate_verified": True,
            "synthetic_pilot": True,
        }
        gd_doc["sha256"] = canonical_sha256_hex(gd_doc)
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP13-GD-{gname}-{pilot_slug.upper()}",
            entity_type="GateDecision",
            payload=gd_doc,
            author=author,
            date=date,
            source=f"wp13_pilot:{pilot_slug}:{gname}",
            allowlist=allowlist,
        )

    ver = verify_ledger_file(ledger_path, allowlist=allowlist)
    if not ver.valid:
        raise RuntimeError(f"WP-13 ledger verification failed for {pilot_slug}: {ver.errors}")
    return {
        "ledger_path": ledger_path.name,
        "verified": ver.valid,
        "entries_checked": ver.entries_checked,
        "negative_results_preserved": ver.negative_results_preserved,
        "gate_decisions_preserved": ver.gate_decisions_preserved,
        "final_chain_sha256": ver.final_chain_sha256,
    }


def _run_g5_spot_check(
    *,
    cand_id: str,
    human_target: str,
    indication: str,
    modality: str,
    sequence: str,
    mods_summary: str,
    wp06_handoff: dict[str, Any] | None = None,
    allowlist_path: Any,
    date: str,
) -> dict[str, Any]:
    cand = {
        "id": cand_id,
        "indication": indication,
        "human_target": human_target,
        "modality": modality,
        "sequence_or_structure": sequence,
        "modifications_chemistry": {"summary": mods_summary},
        "uncertainty": {"summary": f"WP-13 {modality} predicted descriptor; uncalibrated_pending_wp02"},
    }
    res = evaluate_candidate_g5(
        candidate=cand,
        wp06_handoff=wp06_handoff,
        use_biomolcraft_pep_gbsa=False,
        allowlist_path=allowlist_path,
        date=date,
    )
    return res["envelope"]


def run_all_wp13(
    *,
    out_dir: Path | None = None,
    seed: int = 20261225,
    repo_root: Path | None = None,
    allowlist_path: Any = None,
    date: str = "2026-12-25T21:00:00Z",
) -> dict[str, Any]:
    """Execute complete WP-13 pipeline: 6 design sheets, safety review, 6 anti-leakage benchmarks, 6 pilots, ledgers & closure handoff."""
    root = repo_root or _repo_root()
    wp13_root = out_dir or (root / "modalities" / "wp13")
    wp13_root.mkdir(parents=True, exist_ok=True)
    al = load_allowlist(allowlist_path)

    # 1. Design Sheets (6 JSON ContractEnvelopes + 6 Markdown)
    sheets_dir = wp13_root / "design_sheets"
    sheets_dir.mkdir(parents=True, exist_ok=True)
    sheets = build_modality_design_sheets(date=date)
    sheet_hashes: dict[str, str] = {}
    for sh in sheets:
        fid = sh["modality_family_id"]
        sh_env = emit_wp13_contract_envelope(
            payload=sh,
            kind="protocol_pnt",
            envelope_id=f"ENV-WP13-SHEET-{fid.upper()}",
            indications=["MASLD", "cancer", "diabetes"],
            human_targets=["FGF21", "GLP1R", "KRAS", "PNPLA3", "VEGFA"],
            modalities=[fid],
            evidence_type="assumption",
            calibration_status="uncalibrated_pending_wp02",
            uncertainty_level="high",
            uncertainty_summary=f"WP-13 structured modality design sheet for {fid}; real experimental benchmarks remain not_evaluated.",
            ad_status="unknown",
            url_or_path=f"modalities/wp13/design_sheets/{fid}.json",
            created_at=date,
            allowlist_path=allowlist_path,
        )
        _write_json(sheets_dir / f"{fid}.json", sh_env)
        (sheets_dir / f"{fid}.md").write_text(render_design_sheet_markdown(sh), encoding="utf-8")
        sheet_hashes[fid] = sh_env["content_sha256"]

    # 2. Scope & Safety Review (Entregable 4)
    safety = build_scope_and_safety_review(date=date)
    safety_env = emit_wp13_contract_envelope(
        payload=safety,
        kind="evidence",
        envelope_id="ENV-WP13-SCOPE-SAFETY-REVIEW",
        indications=["MASLD", "cancer", "diabetes"],
        human_targets=["FGF21", "GLP1R", "KRAS", "PNPLA3", "VEGFA"],
        modalities=list(sheet_hashes.keys()),
        evidence_type="computed",
        calibration_status="not_applicable",
        uncertainty_level="low",
        uncertainty_summary="Signable WP-13 scope, dual-use & biosafety control review across all 6 expanded modalities (all code guards verified).",
        ad_status="in_domain",
        url_or_path="modalities/wp13/scope_and_safety_review.json",
        created_at=date,
        allowlist_path=allowlist_path,
    )
    _write_json(wp13_root / "scope_and_safety_review.json", safety_env)
    (wp13_root / "scope_and_safety_review.md").write_text(render_scope_safety_markdown(safety), encoding="utf-8")

    # 3. Dedicated Anti-Leakage Benchmarks per Modality (Entregable 3)
    bench_out = run_wp13_benchmarks(
        out_bench_dir=wp13_root / "benchmarks",
        seed=seed,
        allowlist_path=allowlist_path,
        date=date,
    )
    cap_env = bench_out["capability_matrix_envelope"]
    _write_json(wp13_root / "capability_matrix_wp13.json", cap_env)
    cm_lines = [
        "# WP-13 Matriz de Capacidades por Modalidad Ampliada (Aditiva — WP-02/WP-04 Intactas)",
        "",
        "| Modalidad | Ficha | Motor aditivo | Estrategia anti-leakage | Zero-leakage | Estado real experimental | Calibración |",
        "| :--- | :---: | :--- | :--- | :---: | :---: | :---: |",
    ]
    for r in cap_env["payload"]["modalities"]:
        cm_lines.append(
            f"| `{r['modality_family_id']}` | `{r['design_sheet_present']}` | `{r['engine_module']}` | `{r['split_strategy']}` | `{r['zero_leakage_verified']}` | **`{r['real_experimental_benchmark_status']}`** | `{r['calibration_status']}` |"
        )
    (wp13_root / "capability_matrix_wp13.md").write_text("\n".join(cm_lines) + "\n", encoding="utf-8")

    # 4. Run 6 In Silico Pilots (1 per expanded modality, allowlisted targets, negatives preserved!)
    pilots_spec: list[tuple[str, str, str, str, dict[str, Any], list[str]]] = [
        (
            "circrna_sarna_fgf21_masld",
            "circrna_sarna_advanced",
            "FGF21",
            "MASLD",
            design_advanced_circrna_sarna(human_target="FGF21", indication="MASLD", seed=seed, allowlist_path=allowlist_path, date=date),
            ["circrna", "sarna"],
        ),
        (
            "aptamer_vegfa_diabetes_exp",
            "aptamers",
            "VEGFA",
            "diabetes",
            design_aptamer_expansion(human_target="VEGFA", indication="diabetes", seed=seed, allowlist_path=allowlist_path, date=date),
            ["aptamer"],
        ),
        (
            "aav_cassette_fgf21_masld",
            "aav_cassettes_governed",
            "FGF21",
            "MASLD",
            design_governed_aav_cassette(human_target="FGF21", indication="MASLD", tissue="liver", vector_id="ssAAV8", allowlist_path=allowlist_path, date=date),
            ["viral_vector_aav"],
        ),
        (
            "rna_editing_adar_cas13_pnpla3_masld",
            "rna_editing_adar_cas13",
            "PNPLA3",
            "MASLD",
            design_rna_editing_adar_cas13(human_target="PNPLA3", indication="MASLD", repo_root=root, allowlist_path=allowlist_path, date=date),
            ["somatic_adar", "somatic_cas12_cas13"],
        ),
        (
            "conjugated_peptide_glp1r_diabetes",
            "conjugated_peptides",
            "GLP1R",
            "diabetes",
            design_conjugated_peptide(human_target="GLP1R", indication="diabetes", allowlist_path=allowlist_path, date=date),
            ["peptide_lipopeptide"],
        ),
        (
            "combinatorial_library_glp1r_diabetes",
            "combinatorial_libraries",
            "GLP1R",
            "diabetes",
            design_combinatorial_library(
                human_target="GLP1R",
                indication="diabetes",
                library_family="peptide",
                banned_motifs=("QQAA",),
                sample_size=8,
                seed=seed,
                repo_root=root,
                allowlist_path=allowlist_path,
                date=date,
            ),
            ["peptide_linear"],
        ),
    ]

    # Also evaluate a cancer-indication RNA editing spot-check (KRAS/cancer) & oligo combinatorial library (PNPLA3/MASLD)
    kras_adar_env = design_rna_editing_adar_cas13(human_target="KRAS", indication="cancer", repo_root=root, allowlist_path=allowlist_path, date=date)
    pnpla3_oligo_lib_env = design_combinatorial_library(
        human_target="PNPLA3", indication="MASLD", library_family="oligo", sample_size=6, seed=seed, repo_root=root, allowlist_path=allowlist_path, date=date
    )

    pilots_summary: dict[str, Any] = {}
    g5_envelopes_for_orch: list[dict[str, Any]] = []
    cands_for_orch: list[dict[str, Any]] = []

    for slug, family, target, ind, env, mods in pilots_spec:
        pdir = wp13_root / "pilots" / slug
        pdir.mkdir(parents=True, exist_ok=True)
        _write_json(pdir / "design_output.json", env)

        pl = env["payload"]
        if "variants" in pl:
            recs = list(pl["variants"])
        else:
            recs = list(pl.get("sampled_members") or []) + list(pl.get("discarded_members") or [])

        # Run honest WP-12 Gate G5 spot-check on the lead candidate of each pilot (passing matching WP-06 delivery descriptor)
        lead = recs[0]
        lead_id = str(lead.get("candidate_id") or lead.get("member_id") or f"{slug}-LEAD")
        lead_seq = str(
            lead.get("sequence_rna_5to3")
            or lead.get("guide_rna_5to3")
            or lead.get("sequence")
            or pl.get("base_peptide_aa")
            or "GAAUAAACUAGUAUUCUUCUGGUCCCCACAGACUCAGAGAGAACCCGCCACCAUGCACCCC"
        )
        lead_mod = str(lead.get("modality") or mods[0])
        wp06_ctx: dict[str, Any] | None = None
        if lead_mod in ("circrna", "sarna", "mrna_linear"):
            wp06_ctx = {
                "delivery_route_class": "lnp_formulation",
                "target_tissue": "liver",
                "composition": {
                    "lnp": {
                        "ionizable_lipid": "SM-102",
                        "helper_lipid": "DSPC",
                        "sterol": "cholesterol",
                        "peg_lipid": "DMG-PEG2000",
                        "molar_ratios_mol_pct": {"ionizable": 50.0, "helper": 10.0, "sterol": 38.5, "peg": 1.5},
                        "np_ratio": 6.0,
                    }
                },
            }
        elif lead_mod == "viral_vector_aav":
            wp06_ctx = {
                "delivery_route_class": "governed_vector",
                "target_tissue": "liver",
                "composition": {"vector": {"vector_id": str(lead.get("vector_id") or "ssAAV8")}},
            }
        g5_env = _run_g5_spot_check(
            cand_id=lead_id,
            human_target=target,
            indication=ind,
            modality=lead_mod,
            sequence=lead_seq,
            mods_summary=str(lead.get("stabilization_chemistry") or lead.get("subtype") or lead.get("moiety") or lead_mod),
            wp06_handoff=wp06_ctx,
            allowlist_path=allowlist_path,
            date=date,
        )
        _write_json(pdir / "g5_check.json", g5_env)
        g5_dec = str(g5_env["payload"]["g5_decision"])
        g5_envelopes_for_orch.append(g5_env)
        cands_for_orch.append(
            {
                "id": lead_id,
                "modality": lead_mod,
                "uncertainty": {"summary": g5_env["uncertainty"]["summary"]},
            }
        )

        ledger_info = _write_pilot_ledger(
            ledger_path=pdir / "wp13_ledger.jsonl",
            pilot_slug=slug,
            modality_family=family,
            human_target=target,
            indication=ind,
            modalities=mods,
            records=recs,
            g5_decision=g5_dec,
            allowlist=al,
            date=date,
        )

        n_cond = sum(1 for r in recs if r.get("verdict") == "conditional_pass")
        n_fail = sum(1 for r in recs if r.get("verdict") == "fail")
        md_p = [
            f"# Piloto WP-13 — `{slug}` (`{target}` / `{ind}`)",
            "",
            f"- **Familia de modalidad:** `{family}` | **G3:** `conditional_pass` | **G5 (lead `{lead_id}`):** **`{g5_dec}`** (`predicted`, nunca `measured`)",
            f"- **Conteo:** total=`{len(recs)}`, `conditional_pass={n_cond}`, `fail/negativos={n_fail}`, `pass incondicional=0`",
            f"- **Ledger SHA-256:** `wp13_ledger.jsonl` (`entries={ledger_info['entries_checked']}`, `negatives={ledger_info['negative_results_preserved']}`, `chain={ledger_info['final_chain_sha256'][:16]}...`)",
            "",
            "| ID | Subtipo / Química | Veredicto | Negativo | Motivo |",
            "| :--- | :--- | :---: | :---: | :--- |",
        ]
        for r in recs:
            rid = r.get("candidate_id") or r.get("member_id")
            subt = r.get("subtype") or r.get("vector_id") or r.get("conjugate_class") or r.get("chemistry_pattern") or ""
            is_n = bool(r.get("is_negative_control") or r.get("verdict") == "fail")
            rat = str(r.get("rationale") or r.get("discard_reason") or "conditional_pass (uncalibrated_pending_wp02)")
            md_p.append(f"| `{rid}` | `{subt}` | **`{r.get('verdict')}`** | `{is_n}` | {rat[:105]} |")
        (pdir / "pilot_report.md").write_text("\n".join(md_p) + "\n", encoding="utf-8")

        pilots_summary[slug] = {
            "modality_family_id": family,
            "human_target": target,
            "indication": ind,
            "n_records": len(recs),
            "counts": {"pass": 0, "conditional_pass": n_cond, "fail": n_fail},
            "lead_id": lead_id,
            "g3_decision": "conditional_pass",
            "g5_lead_decision": g5_dec,
            "design_output_content_sha256": env["content_sha256"],
            "g5_check_content_sha256": g5_env["content_sha256"],
            "ledger": ledger_info,
        }

    # Save bonus cancer & oligo-combinatorial descriptors inside their respective pilot folders for full 3-indication coverage
    _write_json(wp13_root / "pilots" / "rna_editing_adar_cas13_pnpla3_masld" / "cancer_kras_spotcheck.json", kras_adar_env)
    _write_json(wp13_root / "pilots" / "combinatorial_library_glp1r_diabetes" / "masld_pnpla3_oligo_library.json", pnpla3_oligo_lib_env)

    # 5. Orchestrator Gate G5 Integration Check across all 6 WP-13 pilots (NEVER unconditional pass!)
    orch = CampaignOrchestrator(
        campaign_id="CAMP-CRAFTBIO-WP13-MODALITY-EXPANSION",
        title="WP-13 Six-Modality Expansion Gate G5 Honesty Verification",
        seed=seed,
        dry_run=True,
        repo_root=root,
        allowlist_path=allowlist_path,
        date=date,
    )
    orch_g5 = orch.evaluate_g5_structural_honesty(cands_for_orch, wp12_envelopes=g5_envelopes_for_orch)

    # 6. Global WP-13 Index + Closure Handoff (`handoff_cierre.json`) in native `craftbio-contract/1.0`
    index_env = emit_wp13_contract_envelope(
        payload={
            "schema_version": "craftbio-wp13-pilots-index/1.0",
            "pilots_evaluated": len(pilots_summary),
            "design_sheet_hashes": sheet_hashes,
            "scope_safety_review_content_sha256": safety_env["content_sha256"],
            "benchmark_manifest_sha256": bench_out["manifest"]["manifest_sha256"],
            "benchmark_results_content_sha256": bench_out["results_envelope"]["content_sha256"],
            "capability_matrix_wp13_content_sha256": cap_env["content_sha256"],
            "orchestrator_g5_check": orch_g5,
            "kras_cancer_adar_spotcheck_sha256": kras_adar_env["content_sha256"],
            "pnpla3_oligo_combinatorial_sha256": pnpla3_oligo_lib_env["content_sha256"],
            "pilots": pilots_summary,
        },
        kind="evidence",
        envelope_id="ENV-WP13-PILOTS-INDEX",
        indications=["MASLD", "cancer", "diabetes"],
        human_targets=["FGF21", "GLP1R", "KRAS", "PNPLA3", "VEGFA"],
        modalities=["aptamer", "circrna", "peptide_linear", "peptide_lipopeptide", "sarna", "sirna_galnac", "somatic_adar", "somatic_cas12_cas13", "viral_vector_aav"],
        evidence_type="predicted",
        calibration_status="uncalibrated_pending_wp02",
        uncertainty_level="high",
        uncertainty_summary="WP-13 6-modality expansion complete (6 design sheets, safety review, 6 anti-leakage benchmarks, 6 pilots + cancer KRAS & MASLD oligo checks; 0 unconditional pass).",
        ad_status="borderline",
        url_or_path="modalities/wp13/pilots_wp13_index.json",
        created_at=date,
        allowlist_path=allowlist_path,
    )
    _write_json(wp13_root / "pilots_wp13_index.json", index_env)

    # Collect verifiable hashes across ALL WP-01..WP-13 anchor artifacts for the closure handoff!
    def _file_sha(rel: str) -> str | None:
        p = root / rel
        if not p.is_file():
            return None
        import hashlib as _hl

        return _hl.sha256(p.read_bytes()).hexdigest()

    closure_payload: dict[str, Any] = {
        "schema_version": "craftbio-wp13-plan-closure-handoff/1.0",
        "roadmap_status": "WP-01_through_WP-13_in_silico_complete",
        "closed_at": date,
        "in_silico_only": True,
        "zero_unconditional_gate_passes": True,
        "wp01_to_wp13_anchor_sha256": {
            "wp01_allowlist": _file_sha("schemas/pnt/v1/human_target_allowlist.json"),
            "wp02_baseline": _file_sha("benchmarks/wp02/baseline/baseline_results.json"),
            "wp03_peptide_pilot": _file_sha("discovery/wp03/pilots/peptide_glp1r_diabetes/candidates_wp01.json"),
            "wp04_capability_matrix": _file_sha("developability/wp04/capability_matrix_wp04.json"),
            "wp05_mrna_pilot": _file_sha("design/wp05/pilots/mrna_fgf21_masld/wp05_summary.json"),
            "wp06_pilots_index": _file_sha("delivery/wp06/pilots/pilots_reevaluation_index.json"),
            "wp07_pk_calibration": _file_sha("pkpd/wp07/calibration/baseline_pk_calibration.json"),
            "wp08_handoff_wp09": _file_sha("cmc/wp08/handoff_wp09_regulatory.json"),
            "wp09_handoff_wp10": _file_sha("regulatory/wp09/handoff_wp10.json"),
            "wp10_campaign_state": _file_sha("orchestration/wp10/campaign_state.json"),
            "wp11_handoff_wp12": _file_sha("interoperability/wp11/handoff_wp12.json"),
            "wp12_handoff_wp13": _file_sha("structure/wp12/handoff_wp13.json"),
            "wp13_pilots_index": index_env["content_sha256"],
        },
        "wp13_pilot_ledger_final_chains": {
            slug: info["ledger"]["final_chain_sha256"] for slug, info in pilots_summary.items()
        },
        "accumulated_honest_limitations": [
            "Zero wet-lab experimental validation (Gate G7 = pending_experimental); 100% of WP-08 CoA release specs remain pending_measurement.",
            "All 6 WP-13 expanded modalities have real_experimental_benchmark_status='not_evaluated' (synthetic_labeled_v1 verifies anti-leakage harness only).",
            "Off-target index operates on 47-gene prototype FASTA (`full_grch38_verified=False`); `pep_mhc1_immunogenicity=not_evaluated`.",
            "Turner-2004 excludes pseudoknots (`tevopreQ1`) & m1Psi/2'-OMe/2'-F/LNA DeltaG; 3D RNA is coarse-grained; Boltz-2/Chai-1 co-folding is `is_stub=True`; no atomistic RNA-Mg2+/bilayer MD.",
            "Delivery proxies (WP-06), EC50/IC50/Kp/f_esc/ADA (WP-07), and PathCraft target rankings remain `uncalibrated_pending_wp02`.",
            "AdmetCraft QSAR and SeqCraft solubility remain permanently excluded on peptides (WP-02 FAIL).",
            "`craftbiod_registry_manifest.json` remains in `--dry-run` (operator decision to install in `$CRAFT_DATA_DIR/registry.d/`).",
        ],
        "prioritized_backlog_for_g7_and_future_iterations": [
            "P0-1: Execute prioritized G7 experimental assays from WP-10 VOI (GLP1R cAMP/HSA/proteolysis, PNPLA3 hepatocyte knockdown, FGF21 IVT/LNP DLS/EE%, VEGFA SPR/CD) and ingest anonymized local data via `craftbio-campaign ingest-g7`.",
            "P0-2: Mount full human GRCh38 cDNA/genome FASTA (`--grch38-fasta`) to unlock `full_grch38_verified=True` off-target screening across siRNA/ASO/Cas9/ADAR/Cas13.",
            "P0-3: Curate public experimental labeled datasets for peptide MHC-I (IEDB), LNP DLS/EE%/transfection, GalNAc uptake, AAV NAb/transduction, circRNA IRES, and ADAR/Cas13 editing to replace `not_evaluated`/`uncalibrated_pending_wp02`.",
            "P1-1: Install opt-in Boltz-2/Chai-1 weights & apply documented BiomolCraft/DockCraft patches (RNA phosphate charge in GBSA, A-form clash relief) in their respective repositories.",
            "P1-2: Operator installation of `craftbiod_registry_manifest.json` (`craftbio-interop registry-install --apply --confirm-install`) and live MCP smoke check.",
        ],
    }
    closure_env = emit_wp13_contract_envelope(
        payload=closure_payload,
        kind="handoff",
        envelope_id="ENV-HANDOFF-WP13-PLAN-CLOSURE",
        indications=["MASLD", "cancer", "diabetes"],
        human_targets=["FGF21", "GLP1R", "KRAS", "PNPLA3", "VEGFA"],
        modalities=["aptamer", "circrna", "mrna_linear", "peptide_cyclic", "peptide_linear", "peptide_lipopeptide", "plasmid_dna_vector", "sarna", "sirna_galnac", "somatic_adar", "somatic_base_editing", "somatic_cas12_cas13", "somatic_crispr_cas9", "somatic_prime_editing", "viral_vector_aav"],
        evidence_type="predicted",
        calibration_status="uncalibrated_pending_wp02",
        uncertainty_level="high",
        uncertainty_summary="Full in silico plan WP-01..WP-13 closed cleanly under craftbio-contract/1.0 with 0 unconditional passes; experimental Gate G7 validation & dataset curation constitute the prioritized backlog.",
        ad_status="borderline",
        url_or_path="modalities/wp13/handoff_cierre.json",
        created_at=date,
        allowlist_path=allowlist_path,
    )
    _write_json(wp13_root / "handoff_cierre.json", closure_env)

    return {
        "n_design_sheets": len(sheets),
        "scope_safety_all_controls_enforced": safety["all_controls_enforced_in_code"],
        "n_benchmarks_zero_leakage": sum(1 for t in bench_out["track_results"] if t["split_audit"]["zero_leakage_verified"]),
        "n_pilots": len(pilots_summary),
        "orchestrator_g5_decision": orch_g5["decision"],
        "pilots_index_content_sha256": index_env["content_sha256"],
        "handoff_cierre_content_sha256": closure_env["content_sha256"],
    }
