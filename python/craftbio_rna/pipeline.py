"""WP-05 Integration Pipeline: Explainable Scoring -> WP-01 Export -> WP-04 Gate G4 -> SHA-256 Ledger.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 human target allowlist + somatic_only=True on editing/vectors.
- Keeps 100% backward compatibility with WP-01 v1.0.0 `TherapeuticCandidate` schema (no schema break)
  while linking every candidate to its full WP-05 construct descriptor via `construct_sha256`.
- Runs REAL WP-04 `craftbio_develop.triage.assess_candidates` and emits `ModelCard`,
  `TherapeuticCandidate`s, `EvidenceItem`s (preserving all discards/negatives), and BOTH
  `GateDecision` G3 (design) and `GateDecision` G4 (triage) in an append-only SHA-256 ledger.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any

from craftbio_develop.triage import assess_candidates
from craftbio_discover.generators import SOMATIC_ONLY_MODALITIES
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry, verify_ledger_file
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_pnt.validator import validate_entity


def _build_wp05_model_card(
    *,
    mc_id: str,
    target: str,
    indication: str,
    modalities: list[str],
    author: str,
    date: str,
) -> dict[str, Any]:
    doc: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": mc_id,
        "engine": "CraftBio WP-05 RNA Construct / Positional Oligo / Somatic Editing / Aptamer Designer (Turner-2004 + SeqCraft + BiomolCraft + WP-04 G4)",
        "version": "wp05-1.0.0 (Turner-2004 NNDB; seqcraft-cli 1.1.0; biomolcraft-cli 1.3.0; craftbio-develop 1.0.0)",
        "dataset": {
            "name": "Turner-2004 NNDB parameters + WP-03 GRCh38 catalog + WP-04 calibration benchmarks",
            "version": "1.0.0",
            "source": "Mathews et al. PNAS 2004; Ensembl GRCh38.p14; CraftBio WP-04/WP-05",
            "data_tier": "synthetic",
            "split_strategy": "gene_and_seed_cluster (WP-04 calibrated endpoints)",
        },
        "applicability_domain": {
            "modalities": sorted(set(modalities)),
            "indications": [indication],
            "human_targets": [target],
            "description": (
                "In silico design of human therapeutic RNA constructs, positional oligos, strictly somatic "
                "editing guides/pegRNAs, aptamers, and therapeutic vector cassettes. Delivery remains pending_wp06."
            ),
            "out_of_domain_policy": "abstain",
        },
        "calibration_coverage": {
            "calibrated": False,
            "method": (
                "WP-04 calibrated endpoints (innate ECE=0.070, chemistry stability ECE=0.153, somatic editing ECE=0.163) "
                "paired with uncalibrated structural/translation/aptamer design heuristics (uncalibrated_pending_wp02)."
            ),
            "coverage_pct": 93.8,
            "ece": 0.129,
            "abstention_rate": 0.0,
            "benchmark_ref": "developability/wp04/calibration/baseline_results.json",
        },
        "limits": [
            "Turner-2004 implementation omits pseudoknots, Mg2+ tertiary folding, and m1Psi thermodynamic delta-G shifts.",
            "GRCh38 off-target uses measured 47-gene human prototype unless full GRCh38 FASTA is mounted.",
            "Aptamer affinity proxy and cellular translation/editing efficiency are uncalibrated predictions (wet-lab G7 required).",
            "Delivery/formulation criteria remain pending_wp06 without simulation.",
        ],
        "gate_ref": "G3",
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp05_design:{target}:{indication}",
            "sha256": "0" * 64,
            "tool": "craftbio-rna",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
    }
    doc["provenance"]["sha256"] = canonical_sha256_hex(
        {k: v for k, v in doc.items() if k != "provenance"}
    )
    return doc


def _design_item_to_wp01_candidate(
    item: dict[str, Any],
    *,
    model_card_id: str,
    author: str,
    date: str,
) -> dict[str, Any]:
    """Convert any WP-05 design dict (mRNA/oligo/editing/aptamer/cassette) into a valid WP-01 TherapeuticCandidate."""
    cid = str(item.get("construct_id") or item.get("design_id"))
    indication = str(item["indication"])
    target = str(item["human_target"])
    modality = str(item["modality"])
    somatic_only = modality in SOMATIC_ONLY_MODALITIES
    construct_hash = str(item.get("construct_sha256") or item.get("design_sha256") or canonical_sha256_hex(item))
    is_neg = bool(item.get("is_negative_control", False))

    # Resolve primary sequence & representation
    if item.get("sequence_rna_5to3"):
        seq = str(item["sequence_rna_5to3"])
        seq_rep = "rna_5_to_3"
    elif item.get("guide_rna_5to3"):
        seq = str(item["guide_rna_5to3"])
        seq_rep = "dna_5_to_3" if modality.startswith("aso_") else "rna_5_to_3"
    elif item.get("spacer_dna_5to3"):
        seq = (
            str(item["spacer_dna_5to3"]) + str(item.get("pbs_dna_5to3") or "") + str(item.get("rtt_dna_5to3") or "")
            if modality == "somatic_prime_editing"
            else str(item["spacer_dna_5to3"])
        )
        seq_rep = "dna_5_to_3"
    elif item.get("cds_dna_5to3"):
        seq = str(item["cds_dna_5to3"])
        seq_rep = "dna_5_to_3"
    else:
        raise ValueError(f"WP-05 design '{cid}' missing primary sequence field")

    # Resolve modifications_chemistry
    if modality in ("mrna_linear", "circrna", "sarna"):
        cap = item.get("capping") or {}
        pa = item.get("poly_a") or {}
        nc = item.get("nucleoside_chemistry") or {}
        mods = [
            f"capping:{cap.get('type', 'unknown')}",
            f"poly_a:{pa.get('type', 'none')}",
            str(nc.get("modification", "unmodified")),
        ]
        if nc.get("tlr7_8_silencing"):
            mods.append("m1Psi")
        if cap.get("rig_i_evasion"):
            mods.append("Cap1" if modality != "circrna" else "circRNA_PIE")
        chem = {
            "summary": f"{item.get('variant_name', modality)} | capping={cap.get('type')} | nucleoside={nc.get('modification')}",
            "backbone": "IVT therapeutic RNA construct" if modality != "circrna" else "Covalently closed PIE circRNA",
            "termini_or_cap": str(cap.get("cap_structure") or "none"),
            "modifications": mods,
        }
        deliv = {
            "system": "lnp",
            "route": "IV or IM (delivery formulation pending_wp06)",
            "target_tissue": f"Human {indication} target tissue",
            "formulation_notes": "Delivery optimization deferred to WP-06; descriptor only.",
        }
        mech = f"Therapeutic protein expression of human {target} via {modality} ({indication})"
    elif modality in ("viral_vector_aav", "plasmid_dna_vector"):
        chem = {
            "summary": f"Somatic non-replicating {item.get('backbone')} cassette ({item.get('total_cassette_bp')} bp; CpG_depleted_guard)",
            "backbone": str(item.get("backbone")),
            "modifications": ["CpG_depleted_backbone" if item.get("cds_cpg_count", 0) <= 20 else "standard_dna", "somatic_only_guard"],
        }
        deliv = {
            "system": "aav_serotype" if modality == "viral_vector_aav" else "lnp",
            "route": "Somatic targeted therapeutic delivery (pending_wp06)",
            "target_tissue": f"Human {item.get('tissue', 'liver')} somatic tissue",
            "formulation_notes": "Existing therapeutic serotype/backbone only; no replication or tropism modification.",
        }
        mech = f"Somatic therapeutic expression of human {target} in {item.get('tissue', 'liver')} ({indication})"
    else:
        mods_list = list(item.get("modifications_list") or ["unmodified"])
        chem = {
            "summary": str(item.get("modifications_summary") or f"WP-05 {modality} chemistry descriptor"),
            "backbone": "Phosphorothioate / modified nucleic acid descriptor",
            "modifications": mods_list,
        }
        deliv_sys = (
            "galnac_conjugate"
            if modality == "sirna_galnac"
            else ("other_therapeutic_delivery" if modality in ("aptamer", "aso_gapmer", "aso_splice_switching") else "lnp")
        )
        deliv = {
            "system": deliv_sys,
            "route": "Subcutaneous (SC) or IV (delivery formulation pending_wp06)",
            "target_tissue": f"Human {target} target tissue ({indication})",
            "formulation_notes": "Delivery/formulation optimization deferred to WP-06.",
        }
        mech = f"WP-05 {modality} therapeutic modulation of human {target} in {indication}"

    ev_item = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"EV-WP05-DESIGN-{cid}",
        "indication": indication,
        "human_target": target,
        "type": "predicted",
        "value": "negative_control" if is_neg else "designed_descriptor",
        "unit": "wp05_design_descriptor",
        "source": f"wp05_construct_json#{construct_hash}",
        "tool": "craftbio-rna",
        "tool_version": "1.0.0",
        "sha256": construct_hash,
        "date": date,
        "interpretation": (
            f"WP-05 negative control retained for G3/G4 falsification (construct_sha256={construct_hash[:12]})"
            if is_neg
            else f"WP-05 {modality} descriptor linked to constructs_wp05.json (construct_sha256={construct_hash[:12]})"
        ),
        "model_card_ref": model_card_id,
        "gate_ref": "G3",
        "is_negative_result": is_neg,
        "provenance_author": author,
        "uncertainty_note": "In silico descriptor using Turner-2004 folding & positional rules; wet-lab potency/expression pending G7.",
        "synthetic_pilot": True,
    }

    cand: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": cid,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "sequence_or_structure": seq,
        "sequence_representation": seq_rep,
        "modifications_chemistry": chem,
        "mechanism": mech,
        "delivery": deliv,
        "TPP": {
            "id": f"TPP-WP05-{target}-{indication.upper()}",
            "target_indication": indication,
            "route_of_administration": deliv["route"],
            "dosing_frequency": "Modality-dependent therapeutic schedule (pending WP-06/WP-07)",
            "potency_target": f"Therapeutic functional modulation/expression of human {target} (pending G7 assay)",
            "selectivity_target": "Zero <=2mm off-target hits; full GRCh38 scan required prior to G7",
            "safety_margin_target": "Pass WP-04 innate immunity, stability & somatic safety rules; delivery pending_wp06",
            "cmc_constraints": "Descriptor/PNT only; IVT/SPPS purification & QC specs deferred to WP-08",
        },
        "stage": "stage_3",
        "gate_ref": "G3",
        "evidence": [ev_item],
        "uncertainty": {
            "level": "high" if is_neg else "moderate",
            "applicability_domain_status": "borderline",
            "abstention_recommended": is_neg,
            "summary": (
                f"WP-05 descriptor linked by construct_sha256={construct_hash}; Turner-2004 secondary structure "
                "and WP-04 safety checks computed offline; cellular activity/PK and delivery pending WP-06/WP-07/G7."
            ),
            "missing_data": [
                "Experimental cellular translation/knockdown/editing/SPR measurement (G7)",
                "Full GRCh38 transcriptome/genome FASTA off-target scan (--grch38-fasta)",
                "Delivery & formulation optimization (pending_wp06)",
            ],
        },
        "next_action": {
            "action": (
                "Retain as negative/discarded control in WP-01 ledger; do not advance"
                if is_neg
                else "Run WP-04 Gate G4 triage, mount full GRCh38 off-target reference, and hand off to WP-06 delivery"
            ),
            "falsification_criterion": "Fail G4 if any WP-04 developability/safety endpoint fails or if back-translation/scope check breaks",
            "target_gate": "G4",
            "owner": "CraftBio Human RNA Design Lead",
        },
        "scope_flags": {
            "in_silico_only": True,
            "descriptor_only": True,
            "human_target_confirmed": True,
            "human_approval_required": True,
            "somatic_only": somatic_only,
            "privacy_tier": "synthetic",
            "compliance_gate_status": "allowed",
        },
        "provenance": {
            "author": author,
            "date": date,
            "source": f"craftbio-rna:wp05:{modality}:{target}:{indication}",
            "sha256": "0" * 64,
            "tool": "craftbio-rna",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": True,
        "notes": f"construct_sha256={construct_hash}; is_negative_control={is_neg}",
    }
    cand["provenance"]["sha256"] = canonical_sha256_hex(
        {k: v for k, v in cand.items() if k != "provenance"}
    )
    return cand


def export_and_triage_wp05_batch(
    *,
    batch_name: str,
    target: str,
    indication: str,
    designs: list[dict[str, Any]],
    out_dir: Path,
    grch38_fasta: Path | None = None,
    allowlist_path: Path | None = None,
    author: str = "CraftBio WP-05 RNA Design Pipeline",
    date: str = "2026-12-25T12:45:00Z",
) -> dict[str, Any]:
    """Export WP-05 constructs -> validate WP-01 -> run WP-04 Gate G4 -> emit G3+G4 SHA-256 ledger."""
    # // SCOPE-GUARD: Strict target + indication allowlist check before export.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    al = load_allowlist(allowlist_path)
    out_dir.mkdir(parents=True, exist_ok=True)
    ledger_path = out_dir / "wp05_ledger.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()

    modalities = [str(d["modality"]) for d in designs]
    mc_id = f"MC-WP05-{batch_name.upper()}-{target}"
    mc_doc = _build_wp05_model_card(
        mc_id=mc_id,
        target=target,
        indication=indication,
        modalities=modalities,
        author=author,
        date=date,
    )
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP05-MC-{target}",
        entity_type="ModelCard",
        payload=mc_doc,
        author=author,
        date=date,
        source=f"wp05_batch:{batch_name}:{target}",
        allowlist=al,
    )

    # 1. Convert all designs to strict WP-01 TherapeuticCandidates and validate
    wp01_candidates: list[dict[str, Any]] = []
    for d in designs:
        c = _design_item_to_wp01_candidate(d, model_card_id=mc_id, author=author, date=date)
        v = validate_entity(c, "TherapeuticCandidate", allowlist=al)
        if not v.valid:
            raise RuntimeError(
                f"WP-05 candidate '{c['id']}' failed WP-01 validation: "
                + "; ".join(f"[{e.code}] {e.message}" for e in v.errors)
            )
        wp01_candidates.append(c)

    # 2. Run REAL WP-04 Gate G4 triage on all candidates
    g4_assessment = assess_candidates(
        wp01_candidates,
        grch38_fasta=grch38_fasta,
        allowlist_path=allowlist_path,
        delivery_status="pending_wp06",
        author=author,
        date=date,
    )
    g4_by_id = {c["candidate_id"]: c for c in g4_assessment["candidates"]}

    # 3. Record TherapeuticCandidate, G3 design EvidenceItem, WP-04 G4 EvidenceItem, and per-candidate G4 GateDecision
    design_ev_refs: list[str] = []
    g4_ev_refs: list[str] = []
    for cand in wp01_candidates:
        cid = cand["id"]
        g4_eval = g4_by_id[cid]
        g4_dec = g4_eval["g4_decision"]

        append_ledger_entry(
            ledger_path,
            entry_id=f"WP05-CAND-{cid}",
            entity_type="TherapeuticCandidate",
            payload=cand,
            author=author,
            date=date,
            source=f"wp05_batch:{batch_name}:{cid}",
            allowlist=al,
        )
        design_ev = cand["evidence"][0]
        design_ev_refs.append(design_ev["id"])
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP05-DES-EV-{cid}",
            entity_type="EvidenceItem",
            payload=design_ev,
            author=author,
            date=date,
            source=f"wp05_batch:{batch_name}:{cid}",
            allowlist=al,
        )

        g4_ev_id = f"EV-WP05-G4-{cid}"
        g4_ev_refs.append(g4_ev_id)
        g4_ev = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": g4_ev_id,
            "indication": indication,
            "human_target": target,
            "type": "predicted",
            "value": g4_dec,
            "unit": "wp04_g4_triage_verdict",
            "source": f"craftbio-develop:wp04_g4:{cid}",
            "tool": "craftbio-develop",
            "tool_version": "1.0.0",
            "sha256": canonical_sha256_hex(g4_eval),
            "date": date,
            "interpretation": f"WP-04 G4={g4_dec} (pass={g4_eval['counts']['pass']}, flag={g4_eval['counts']['flag']}, fail={g4_eval['counts']['fail']}, abstain={g4_eval['counts']['abstain']}); {'; '.join(g4_eval['reasons'])}",
            "model_card_ref": mc_id,
            "gate_ref": "G4",
            "is_negative_result": g4_dec == "fail",
            "provenance_author": author,
            "uncertainty_note": f"delivery={g4_eval['delivery_criterion']}; uncalibrated={g4_eval['uncalibrated_or_missing_endpoints']}",
            "synthetic_pilot": True,
        }
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP05-G4-EV-{cid}",
            entity_type="EvidenceItem",
            payload=g4_ev,
            author=author,
            date=date,
            source=f"wp05_batch:{batch_name}:{cid}",
            allowlist=al,
        )

        gd_c: dict[str, Any] = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-WP05-G4-{cid}",
            "gate": "G4",
            "decision": g4_dec,
            "criterion": "WP-04 modality developability & safety triage; unconditional pass blocked if uncalibrated/not_evaluated or delivery=pending_wp06",
            "evidence_refs": [design_ev["id"], g4_ev_id, mc_id],
            "responsible": "CraftBio Human RNA Design Lead",
            "date": date,
            "indication": indication,
            "human_target": target,
            "candidate_id": cid,
            "provenance": {
                "author": author,
                "date": date,
                "source": f"wp05_batch:{batch_name}:{cid}",
                "tool": "craftbio-rna+craftbio-develop",
                "tool_version": "1.0.0",
            },
            "rationale": "; ".join(g4_eval["reasons"]),
            "compliance_gate_verified": True,
            "synthetic_pilot": True,
        }
        gd_c["sha256"] = canonical_sha256_hex(gd_c)
        append_ledger_entry(
            ledger_path,
            entry_id=f"WP05-G4-GD-{cid}",
            entity_type="GateDecision",
            payload=gd_c,
            author=author,
            date=date,
            source=f"wp05_batch:{batch_name}:{cid}",
            allowlist=al,
        )

    # Campaign-level GateDecision G3 (Design) & GateDecision G4 (Developability/Safety)
    gd_g3: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"GD-WP05-G3-{batch_name.upper()}-{target}",
        "gate": "G3",
        "decision": "conditional_pass",
        "criterion": "Constructs designed within WP-01 allowlist with Turner-2004 folding, verified back-translation/positional chemistry/somatic_only, and explainable scores",
        "evidence_refs": design_ev_refs + [mc_id],
        "responsible": "CraftBio Human RNA Design Lead",
        "date": date,
        "indication": indication,
        "human_target": target,
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp05_batch:{batch_name}:{target}",
            "tool": "craftbio-rna",
            "tool_version": "1.0.0",
        },
        "rationale": (
            f"Generated {len(wp01_candidates)} WP-05 descriptors for ({target}, {indication}) under allowlist v{scope_res.allowlist_version}; "
            "conditional_pass pending wet-lab validation (G7) and delivery specification (WP-06)."
        ),
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }
    gd_g3["sha256"] = canonical_sha256_hex(gd_g3)
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP05-G3-CAMPAIGN-{target}",
        entity_type="GateDecision",
        payload=gd_g3,
        author=author,
        date=date,
        source=f"wp05_batch:{batch_name}:{target}",
        allowlist=al,
    )

    gd_g4: dict[str, Any] = {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": f"GD-WP05-G4-CAMPAIGN-{batch_name.upper()}-{target}",
        "gate": "G4",
        "decision": g4_assessment["campaign_g4_decision"],
        "criterion": "WP-04 Gate G4 campaign triage; unconditional pass forbidden while delivery=pending_wp06 or full GRCh38/calibrated endpoints remain incomplete",
        "evidence_refs": g4_ev_refs + [mc_id],
        "responsible": "CraftBio Human Developability Lead",
        "date": date,
        "indication": indication,
        "human_target": target,
        "provenance": {
            "author": author,
            "date": date,
            "source": f"wp05_batch:{batch_name}:{target}",
            "tool": "craftbio-rna+craftbio-develop",
            "tool_version": "1.0.0",
        },
        "rationale": (
            f"WP-04 triage on {g4_assessment['counts']['total']} WP-05 constructs: "
            f"g4_pass={g4_assessment['counts']['g4_pass']}, g4_conditional_pass={g4_assessment['counts']['g4_conditional_pass']}, "
            f"g4_fail={g4_assessment['counts']['g4_fail']} (all discards/negatives preserved). Delivery={g4_assessment['delivery_criterion']}."
        ),
        "compliance_gate_verified": True,
        "synthetic_pilot": True,
    }
    gd_g4["sha256"] = canonical_sha256_hex(gd_g4)
    append_ledger_entry(
        ledger_path,
        entry_id=f"WP05-G4-CAMPAIGN-{target}",
        entity_type="GateDecision",
        payload=gd_g4,
        author=author,
        date=date,
        source=f"wp05_batch:{batch_name}:{target}",
        allowlist=al,
    )

    led_ver = verify_ledger_file(ledger_path, allowlist=al)
    if not led_ver.valid:
        raise RuntimeError(f"WP-05 ledger failed verification: {led_ver.errors}")

    # Write constructs JSON, WP-01 candidates JSON, WP-04 assessment JSON, CSV matrix, and Markdown dossier
    constructs_bundle = {
        "schema_version": "craftbio-wp05-constructs-bundle/1.0",
        "batch_name": batch_name,
        "indication": indication,
        "human_target": target,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "designs": designs,
    }
    constructs_bundle["bundle_sha256"] = canonical_sha256_hex(constructs_bundle)
    (out_dir / "constructs_wp05.json").write_text(
        json.dumps(constructs_bundle, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (out_dir / "candidates_wp01.json").write_text(
        json.dumps(wp01_candidates, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (out_dir / "g4_assessment.json").write_text(
        json.dumps(g4_assessment, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # Flat CSV matrix combining WP-05 construct hash + WP-04 G4 verdicts
    csv_rows: list[dict[str, Any]] = []
    for d, cand in zip(designs, wp01_candidates):
        cid = cand["id"]
        g4 = g4_by_id[cid]
        csv_rows.append(
            {
                "candidate_id": cid,
                "indication": indication,
                "human_target": target,
                "modality": cand["modality"],
                "is_negative_control": bool(d.get("is_negative_control", False)),
                "construct_sha256": d.get("construct_sha256") or d.get("design_sha256"),
                "g3_decision": "conditional_pass" if not d.get("is_negative_control") else "fail_control",
                "g4_decision": g4["g4_decision"],
                "wp04_pass": g4["counts"]["pass"],
                "wp04_flag": g4["counts"]["flag"],
                "wp04_fail": g4["counts"]["fail"],
                "wp04_abstain": g4["counts"]["abstain"],
                "delivery_criterion": g4["delivery_criterion"],
                "g4_reasons": "; ".join(g4["reasons"]),
            }
        )
    with (out_dir / "wp05_matrix.csv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(csv_rows[0].keys()))
        w.writeheader()
        for row in csv_rows:
            w.writerow(row)

    summary = {
        "schema_version": "craftbio-wp05-pilot-summary/1.0",
        "batch_name": batch_name,
        "indication": indication,
        "human_target": target,
        "n_constructs": len(designs),
        "g3_campaign_decision": gd_g3["decision"],
        "g4_campaign_decision": g4_assessment["campaign_g4_decision"],
        "g4_counts": g4_assessment["counts"],
        "delivery_criterion": g4_assessment["delivery_criterion"],
        "constructs_bundle_sha256": constructs_bundle["bundle_sha256"],
        "g4_assessment_sha256": g4_assessment["assessment_canonical_sha256"],
        "ledger": {
            "path": ledger_path.name,
            "verified": led_ver.valid,
            "entries_checked": led_ver.entries_checked,
            "negative_results_preserved": led_ver.negative_results_preserved,
            "gate_decisions_preserved": led_ver.gate_decisions_preserved,
            "final_chain_sha256": led_ver.final_chain_sha256,
        },
        "out_dir": str(out_dir),
    }
    (out_dir / "wp05_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    _write_wp05_report_md(out_dir / "wp05_report.md", summary, csv_rows)
    return summary


def _write_wp05_report_md(path: Path, summary: dict[str, Any], rows: list[dict[str, Any]]) -> None:
    lines = [
        f"# Informe Piloto WP-05 — `{summary['batch_name']}` (`{summary['human_target']}` / {summary['indication']})",
        "",
        f"- **Decisión Gate G3 (Diseño):** `{summary['g3_campaign_decision']}` · **Decisión Gate G4 (WP-04):** **`{summary['g4_campaign_decision']}`**",
        f"- **Conteo G4:** `total={summary['g4_counts']['total']}` · `pass={summary['g4_counts']['g4_pass']}` · `conditional_pass={summary['g4_counts']['g4_conditional_pass']}` · `fail={summary['g4_counts']['g4_fail']}`",
        f"- **Criterio de entrega/formulación:** `{summary['delivery_criterion']}` (sin simular WP-06)",
        f"- **Bundle WP-05 SHA-256:** `{summary['constructs_bundle_sha256']}`",
        f"- **Ledger WP-01:** `{summary['ledger']['path']}` (`verified={summary['ledger']['verified']}`, `entries={summary['ledger']['entries_checked']}`, `negatives={summary['ledger']['negative_results_preserved']}`, `gates={summary['ledger']['gate_decisions_preserved']}`, `chain={summary['ledger']['final_chain_sha256']}`)",
        "",
        "| ID | Modalidad | Control neg. | G4 | Pass/Flag/Fail/Abst | Motivo explicable WP-04 G4 |",
        "| :--- | :--- | :---: | :---: | :---: | :--- |",
    ]
    for r in rows:
        lines.append(
            f"| `{r['candidate_id']}` | `{r['modality']}` | `{r['is_negative_control']}` | **{r['g4_decision']}** | "
            f"{r['wp04_pass']}/{r['wp04_flag']}/{r['wp04_fail']}/{r['wp04_abstain']} | {r['g4_reasons']} |"
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
