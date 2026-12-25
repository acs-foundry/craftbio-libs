"""WP-12 Explainable Structural Scoring, Honest Gate G5 Evaluator & Contract v1 Emitter.

// SCOPE-GUARD:
// - Emits every WP-12 artifact natively in `craftbio-contract/1.0` (`evidence_type="predicted"`),
//   validated via `craftbio_interop.contract.validate_contract_envelope` (Python/Rust parity).
// - Gate G5 Honesty Invariants:
//   1. A structural hypothesis is ALWAYS `predicted` (NEVER `measured`); any attempt to submit
//      `measured` without verified local G7 data fails G5 immediately.
//   2. Explainable 4-criterion breakdown (`structure_3d`, `site_accessibility`, `complex_dynamics`,
//      `membrane_endosome`) with explicit thresholds & reasons — NO opaque single score.
//   3. G5 NEVER forces unconditional `pass` while 3D structure, complex proxies, co-fold stubs,
//      or membrane proxies remain `uncalibrated_pending_wp02` or OOD/borderline/abstained.
//   4. G5 NEVER promotes a `conditional_pass` or `fail` in G4, G6, G8, or G9 into `pass`.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.guardrails import MANDATORY_NON_ADVICE_DISCLAIMER
from craftbio_struct.accessibility import map_construct_site_accessibility
from craftbio_struct.complexes import model_structural_complex
from craftbio_struct.membranes import assess_candidate_membrane_proxy
from craftbio_struct.rna_3d import predict_peptide_3d_descriptor, predict_rna_3d_descriptor


def emit_wp12_contract_envelope(
    *,
    payload: dict[str, Any],
    kind: str,
    envelope_id: str,
    indications: list[str],
    human_targets: list[str],
    modalities: list[str],
    evidence_type: str = "predicted",
    calibration_status: str = "uncalibrated_pending_wp02",
    uncertainty_level: str = "high",
    uncertainty_summary: str,
    ad_status: str = "borderline",
    url_or_path: str = "structure/wp12/",
    created_at: str = "2026-12-25T20:00:00Z",
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Emit a native `craftbio-contract/1.0` envelope verified for exact Python/Rust SHA-256 parity."""
    payload_sha = canonical_sha256_hex(payload)
    env: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": kind,
        "envelope_id": envelope_id,
        "created_at": created_at,
        "source": {
            "component": "craftbio_struct",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": sorted(set(indications)),
            "human_targets": sorted(set(human_targets)),
            "modalities": sorted(set(modalities)),
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": f"native_wp12_craftbio_struct:{payload.get('schema_version', kind)}",
            "url_or_path": url_or_path,
            "version": "1.0.0",
            "sha256": payload_sha,
            "date": created_at,
            "original_schema_version": str(payload.get("schema_version") or CONTRACT_SCHEMA_VERSION),
            "original_sha256": payload_sha,
        },
        "evidence_type": evidence_type,
        "payload": payload,
        "uncertainty": {
            "level": uncertainty_level,
            "summary": uncertainty_summary,
            "applicability_domain_status": ad_status,
        },
        "calibration_status": calibration_status,
        "disclaimers": [MANDATORY_NON_ADVICE_DISCLAIMER],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": True,
    }
    env["content_sha256"] = compute_envelope_content_sha256(env)
    vrep = validate_contract_envelope(env, allowlist_path=allowlist_path)
    if not vrep["valid"]:
        raise ValueError(f"WP-12 native ContractEnvelope validation failed: {vrep['errors']}")
    return env


def assert_g5_does_not_promote_other_gates(
    g5_decision: str,
    other_gate_decision: str,
) -> str:
    """Invariant: Gate G5 NEVER upgrades a `conditional_pass`, `hold`, or `fail` in G4/G6/G8/G9 to `pass`."""
    if other_gate_decision in ("fail", "blocked_scope", "hold", "abstain", "conditional_pass"):
        return other_gate_decision
    if g5_decision != "pass" and other_gate_decision == "pass":
        return "conditional_pass"
    return other_gate_decision


def evaluate_candidate_g5(
    *,
    candidate: dict[str, Any],
    construct_metadata: dict[str, Any] | None = None,
    wp06_handoff: dict[str, Any] | None = None,
    probe_biomolcraft: bool = False,
    probe_cofold_live: bool = False,
    run_biomolcraft_anm: bool = False,
    use_biomolcraft_pep_gbsa: bool = True,
    include_pdb_text: bool = False,
    seed: int = 20261225,
    repo_root: Path | None = None,
    allowlist_path: Any = None,
    date: str = "2026-12-25T20:00:00Z",
) -> dict[str, Any]:
    """Run all 4 WP-12 structural engines and emit an explainable Gate G5 verdict in `craftbio-contract/1.0`."""
    cid = str(candidate.get("id") or "").strip()
    target = str(candidate.get("human_target") or "").strip()
    indication = str(candidate.get("indication") or "").strip()
    modality = str(candidate.get("modality") or "").strip()
    seq = str(candidate.get("sequence_or_structure") or "").strip()
    mods = candidate.get("modifications_chemistry") or {}
    mods_summary = str(mods.get("summary") or "") if isinstance(mods, dict) else str(mods)
    if isinstance(mods, dict) and isinstance(mods.get("modifications"), list):
        mods_summary = f"{mods_summary} {' '.join(str(x) for x in mods['modifications'])}"

    # // SCOPE-GUARD: Enforce WP-01 allowlist
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    meta = construct_metadata or {}

    # Prefer full sgRNA/pegRNA RNA sequence from WP-05 construct metadata if present for structural folding
    fold_seq = str(meta.get("full_sgrna_rna_5to3") or seq)
    is_peptide = modality.startswith("peptide_") or modality == "miniprotein"

    # 1. 3D Coarse-Grained RNA or Peptide Template Descriptor
    if is_peptide:
        struct_3d = predict_peptide_3d_descriptor(
            sequence_or_helm=seq,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            modifications_summary=mods_summary,
            construct_id=cid,
            use_biomolcraft_cli=use_biomolcraft_pep_gbsa,
            allowlist_path=allowlist_path,
        )
    else:
        struct_3d = predict_rna_3d_descriptor(
            sequence=fold_seq,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            modifications_summary=mods_summary,
            construct_id=cid,
            probe_biomolcraft=probe_biomolcraft,
            include_pdb_text=include_pdb_text,
            allowlist_path=allowlist_path,
        )

    # 2. Functional Site Accessibility + Turner-2004 Opening Energy + GRCh38 SNP/Splice/miRNA
    accessibility = map_construct_site_accessibility(
        construct_id=cid,
        sequence=seq,
        human_target=scope_res.target,
        indication=scope_res.indication,
        modality=modality,
        rna_3d_descriptor=struct_3d,
        construct_metadata=meta,
        repo_root=repo_root,
        allowlist_path=allowlist_path,
    )

    # 3. Protein-Nucleic Acid / Peptide-Receptor / Vector Complex + Dynamics Proxy + Co-Fold Stub
    complex_model = model_structural_complex(
        construct_id=cid,
        sequence=seq,
        human_target=scope_res.target,
        indication=scope_res.indication,
        modality=modality,
        struct_3d=struct_3d,
        accessibility=accessibility,
        construct_metadata=meta,
        wp06_handoff=wp06_handoff,
        somatic_only=bool(meta.get("somatic_only", True)),
        probe_cofold_live=probe_cofold_live,
        run_biomolcraft_anm=run_biomolcraft_anm,
        seed=seed,
        allowlist_path=allowlist_path,
    )

    # 4. Endosomal Membrane / LNP / Peptide-Membrane / Governed Vector Surface Proxy
    membrane_proxy = assess_candidate_membrane_proxy(
        construct_id=cid,
        human_target=scope_res.target,
        indication=scope_res.indication,
        modality=modality,
        struct_3d=struct_3d,
        modifications_summary=mods_summary,
        wp06_handoff=wp06_handoff,
        somatic_only=bool(meta.get("somatic_only", True)),
        allowlist_path=allowlist_path,
    )

    # 5. Explainable 4-criterion Gate G5 breakdown (NO opaque single score!)
    hard_fails: list[str] = []
    flags: list[str] = []

    # Criterion A: 3D Structure & Geometry
    cg_geom = (
        ((struct_3d.get("energy_scales_separated") or {}).get("coarse_grained_3d_descriptor") or {}).get("geometry") or {}
    )
    clashes = int(cg_geom.get("coarse_clash_count_lt_2p5a") or 0)
    if clashes > 0:
        c_struct_verdict = "fail"
        c_struct_reason = f"Severe coarse-grained 3D steric clashes detected ({clashes} pairs < 2.5 A)."
        hard_fails.append(c_struct_reason)
    elif struct_3d.get("abstain") or struct_3d.get("ad_status") == "out_of_domain":
        c_struct_verdict = "abstain_windowed"
        c_struct_reason = (
            f"Full-length 3D abstained (len={struct_3d.get('full_length_nt')} nt > 320 nt AD); "
            "evaluated bounded <=120 nt functional windows only."
        )
        flags.append(c_struct_reason)
    elif struct_3d.get("unparameterized_modifications"):
        c_struct_verdict = "flag"
        c_struct_reason = (
            f"Coarse-grained 3D built with 0 clashes, but unparameterized modifications "
            f"{struct_3d['unparameterized_modifications']} place model in borderline AD."
        )
        flags.append(c_struct_reason)
    else:
        c_struct_verdict = "conditional_ok"
        c_struct_reason = "Coarse-grained 3D geometry clean (0 clashes); uncalibrated_pending_wp02 heuristic descriptor."
        flags.append("3D structure is an uncalibrated coarse-grained predicted descriptor (not experimental structure).")

    # Criterion B: Site Accessibility & GRCh38 Overlap
    f_wins = accessibility.get("functional_windows") or []
    severe_occl = [
        w
        for w in f_wins
        if w.get("region_id") != "circrna_pie_ires_structured_domain"
        and w.get("delta_g_open_kcal_mol") is not None
        and float(w["delta_g_open_kcal_mol"]) > 14.0
    ]
    if severe_occl:
        c_acc_verdict = "fail"
        c_acc_reason = (
            f"Severe secondary-structure occlusion in {severe_occl[0]['region_id']} "
            f"(DeltaG_open={severe_occl[0]['delta_g_open_kcal_mol']} kcal/mol > 14.0 threshold)."
        )
        hard_fails.append(c_acc_reason)
    elif accessibility.get("any_window_flagged"):
        flagged_names = [w["region_id"] for w in f_wins if str(w.get("verdict", "")).startswith("flagged")]
        c_acc_verdict = "flag"
        c_acc_reason = f"Accessibility flag(s) in {flagged_names}; requires experimental cleavage/binding confirmation."
        flags.append(c_acc_reason)
    else:
        c_acc_verdict = "conditional_ok"
        c_acc_reason = f"All {len(f_wins)} functional window(s) within heuristic Turner-2004 DeltaG_open & 3D SASA thresholds."

    # Criterion C: Complex & Dynamics Proxy (+ Explicit Co-Fold Stub)
    comp_checks = {c["check"]: c for c in (complex_model.get("geometric_checks") or [])}
    cofold_is_stub = bool((complex_model.get("cofold_external_adapter") or {}).get("is_stub", False))
    # Hard structural complex failures: unfolded aptamer without G4, invalid spacer length/PAM, or extreme ASO gap failure
    if modality == "aptamer" and not (comp_checks.get("preorganized_fold_or_g4_core", {}).get("passed", True)):
        c_comp_verdict = "fail"
        c_comp_reason = "Aptamer lacks both preorganized stem-loop fold (Turner MFE <= -4 kcal/mol) and G4 core (unfolded control/failure)."
        hard_fails.append(c_comp_reason)
    elif modality in ("somatic_crispr_cas9", "somatic_base_editing", "somatic_prime_editing") and (
        not comp_checks.get("spacer_length_19_21nt", {}).get("passed", True)
        or not comp_checks.get("pam_compatibility", {}).get("passed", True)
    ):
        c_comp_verdict = "fail"
        c_comp_reason = "Invalid somatic editing spacer length or PAM geometry for Cas RNP complex."
        hard_fails.append(c_comp_reason)
    else:
        failed_soft = [k for k, v in comp_checks.items() if not v["passed"]]
        if failed_soft or cofold_is_stub:
            c_comp_verdict = "flag"
            c_comp_reason = (
                f"Heuristic complex proxy (soft_flags={failed_soft}); external Boltz-2/Chai-1 co-fold is_stub={cofold_is_stub}; "
                "GNM flexibility does NOT replace atomistic MD."
            )
            flags.append(c_comp_reason)
        else:
            c_comp_verdict = "conditional_ok"
            c_comp_reason = "Governed descriptor checks passed; uncalibrated_pending_wp02."
            flags.append("Complex descriptor uncalibrated_pending_wp02.")

    # Criterion D: Membrane / Endosome Interaction Proxy
    if membrane_proxy.get("abstain"):
        c_mem_verdict = "fail"
        c_mem_reason = f"Membrane proxy abstained due to missing required formulation parameters: {membrane_proxy.get('missing_parameters')}."
        hard_fails.append(c_mem_reason)
    elif membrane_proxy.get("verdict") == "flag":
        c_mem_verdict = "flag"
        c_mem_reason = f"Membrane/endosome proxy flagged ({membrane_proxy['membrane_class']}); uncalibrated_pending_wp02 (does not claim calibrated f_esc)."
        flags.append(c_mem_reason)
    else:
        c_mem_verdict = "conditional_ok"
        c_mem_reason = f"Membrane proxy ({membrane_proxy['membrane_class']}) within heuristic band; uncalibrated_pending_wp02."
        flags.append("Membrane/endosome interaction proxy uncalibrated_pending_wp02.")

    # Honesty invariant: G5 NEVER emits unconditional `pass` in silico!
    if hard_fails:
        g5_decision = "fail"
        g5_status = "evaluated_fail"
        rationale = f"G5 FAIL ({len(hard_fails)} blocking issue(s)): {'; '.join(hard_fails)}"
    else:
        g5_decision = "conditional_pass"
        g5_status = "evaluated_conditional_predicted_only"
        rationale = (
            f"G5 CONDITIONAL_PASS (predicted hypothesis only; NEVER measured; {len(flags)} flag/uncalibrated caveats): "
            "structural plausibility checks cleared without blocking clashes, but unconditional pass is blocked until "
            "WP-02 structural calibration and Gate G7 experimental biophysics (SPR/BLI/CD/cryo-EM/cleavage)."
        )

    criterion_breakdown = [
        {
            "criterion": "structure_3d",
            "verdict": c_struct_verdict,
            "evidence_type": "predicted",
            "ad_status": struct_3d.get("ad_status"),
            "abstain": bool(struct_3d.get("abstain", False)),
            "reason": c_struct_reason,
        },
        {
            "criterion": "site_accessibility",
            "verdict": c_acc_verdict,
            "evidence_type": "predicted",
            "ad_status": accessibility.get("ad_status"),
            "abstain": bool(accessibility.get("abstain", False)),
            "reason": c_acc_reason,
        },
        {
            "criterion": "complex_dynamics",
            "verdict": c_comp_verdict,
            "evidence_type": "predicted",
            "ad_status": struct_3d.get("ad_status"),
            "abstain": False,
            "cofold_is_stub": cofold_is_stub,
            "reason": c_comp_reason,
        },
        {
            "criterion": "membrane_endosome",
            "verdict": c_mem_verdict,
            "evidence_type": str(membrane_proxy.get("evidence_type") or "predicted"),
            "ad_status": membrane_proxy.get("ad_status"),
            "abstain": bool(membrane_proxy.get("abstain", False)),
            "reason": c_mem_reason,
        },
    ]

    # Check non-promotion against upstream G4 decision if available
    upstream_g4 = (wp06_handoff or {}).get("g4_decision_with_delivery")
    effective_g4_after_g5 = (
        assert_g5_does_not_promote_other_gates(g5_decision, str(upstream_g4))
        if upstream_g4
        else None
    )

    payload: dict[str, Any] = {
        "schema_version": "craftbio-wp12-g5-candidate-assessment/1.0",
        "candidate_id": cid,
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "modality": modality,
        "gate": "G5",
        "g5_decision": g5_decision,
        "g5_status": g5_status,
        "hypothesis_is_predicted_not_measured": True,
        "unconditional_pass_blocked": True,
        "upstream_g4_decision": upstream_g4,
        "g4_after_g5_non_promotion_check": effective_g4_after_g5,
        "hard_fail_reasons": hard_fails,
        "flags": flags,
        "criterion_breakdown": criterion_breakdown,
        "rationale": rationale,
        "structure_3d": {k: v for k, v in struct_3d.items() if k not in ("beads", "pdb_text")},
        "accessibility": {k: v for k, v in accessibility.items() if k != "per_nucleotide_sasa_sample"},
        "complex_model": complex_model,
        "membrane_proxy": membrane_proxy,
        "seed": seed,
        "evaluated_at": date,
    }
    payload["assessment_sha256"] = canonical_sha256_hex(payload)

    envelope = emit_wp12_contract_envelope(
        payload=payload,
        kind="evidence",
        envelope_id=f"ENV-WP12-G5-{cid}",
        indications=[scope_res.indication],
        human_targets=[scope_res.target],
        modalities=[modality],
        evidence_type="predicted",
        calibration_status="uncalibrated_pending_wp02",
        uncertainty_level="unquantified" if struct_3d.get("abstain") else "high",
        uncertainty_summary=rationale,
        ad_status=str(struct_3d.get("ad_status") or "borderline"),
        url_or_path=f"structure/wp12/candidate:{cid}",
        created_at=date,
        allowlist_path=allowlist_path,
    )

    return {
        "envelope": envelope,
        "payload": payload,
        "struct_3d_full": struct_3d,
        "accessibility_full": accessibility,
        "complex_full": complex_model,
        "membrane_full": membrane_proxy,
    }


def verify_g5_honesty_contract(envelope: dict[str, Any]) -> dict[str, Any]:
    """Strict auditor enforcing that a WP-12 G5 envelope is `predicted` (never `measured`) and valid Contract v1."""
    vrep = validate_contract_envelope(envelope)
    errors = list(vrep["errors"])
    if envelope.get("evidence_type") != "predicted":
        errors.append(
            f"[G5_HONESTY_VIOLATION] Structural hypothesis evidence_type='{envelope.get('evidence_type')}' MUST be 'predicted' (NEVER 'measured')."
        )
    payload = envelope.get("payload") or {}
    if payload.get("g5_decision") == "pass" and envelope.get("calibration_status") != "calibrated_wp02":
        errors.append(
            "[G5_HONESTY_VIOLATION] G5 cannot emit unconditional 'pass' while calibration_status != 'calibrated_wp02'."
        )
    unc = envelope.get("uncertainty") or {}
    if not str(unc.get("summary") or "").strip():
        errors.append("[G5_MISSING_UNCERTAINTY] Structural hypothesis missing uncertainty.summary.")
    return {"valid": len(errors) == 0, "errors": errors}
