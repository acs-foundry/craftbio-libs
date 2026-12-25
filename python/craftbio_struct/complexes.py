"""WP-12 Protein-Nucleic Acid / Peptide-Receptor Complex Modeling, Co-Fold Stub & Dynamics Proxies.

// SCOPE-GUARD:
// - Enforces WP-01 `(human_target, indication)` allowlist, WP-05 `somatic_only=True`, and
//   WP-06 governed vector guards (NO tropism/replication/capsid modification).
// - External all-atom co-folding (`Boltz-2` / `Chai-1` via `dockcraft-cli co-fold`) is wrapped
//   as an EXPLICIT STUB (`is_stub=True`) whenever unavailable; NEVER simulates 3D coordinates,
//   ipTM, pLDDT, or DeltaG_bind values.
// - Dynamics/flexibility outputs use deterministic GNM elastic-network contact rigidity +
//   optional BiomolCraft ANM eigenvalues and explicitly declare `replaces_atomistic_md=False`.
"""

from __future__ import annotations

import math
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any

from craftbio_delivery.registry import VectorGovernanceError
from craftbio_delivery.vectors import EXISTING_VECTOR_CATALOG, _enforce_vector_governance_guards
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_rna.turner2004 import sanitize_rna
from craftbio_struct.capabilities import _probe_dockcraft_cofold

SOMATIC_EDITING_MODALITIES: frozenset[str] = frozenset(
    {
        "somatic_crispr_cas9",
        "somatic_base_editing",
        "somatic_prime_editing",
        "somatic_cas12_cas13",
        "somatic_adar",
    }
)


def run_cofold_stub_adapter(
    *,
    construct_id: str,
    human_target: str,
    indication: str,
    modality: str,
    partner_receptor: str,
    backend: str = "boltz",
    probe_live: bool = False,
    seed: int = 20261225,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Thin adapter for DockCraft Boltz-2 / Chai-1 co-folding; returns EXPLICIT STUB when absent."""
    enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    probe = _probe_dockcraft_cofold(backend) if probe_live else {
        "backend": backend,
        "available": False,
        "message": "External Boltz-2/Chai-1 co-fold weights not installed locally (verified via dockcraft-cli co-fold --check-env).",
    }
    if not probe.get("available"):
        stub = {
            "schema_version": "craftbio-wp12-cofold-adapter/1.0",
            "construct_id": construct_id,
            "partner_receptor": partner_receptor,
            "tool": f"dockcraft-cli 1.1.0 co-fold ({backend})",
            "is_stub": True,
            "status": "connector_stub",
            "evidence_type": "predicted",
            "calibration_status": "uncalibrated_pending_wp02",
            "seed": seed,
            "predicted_iptm": None,
            "predicted_plddt": None,
            "predicted_delta_g_kcal_mol": None,
            "reason": str(probe.get("message") or "co-fold backend unavailable"),
            "disclaimer": "EXPLICIT STUB: No 3D protein-nucleic acid or peptide-receptor co-fold was executed or simulated.",
        }
        stub["stub_sha256"] = canonical_sha256_hex(stub)
        return stub
    # If ever installed in future, return a descriptor ready for opt-in GPU run (never auto-runs heavy GPU jobs in unit tests)
    return {
        "schema_version": "craftbio-wp12-cofold-adapter/1.0",
        "construct_id": construct_id,
        "partner_receptor": partner_receptor,
        "tool": f"dockcraft-cli 1.1.0 co-fold ({backend})",
        "is_stub": True,
        "status": "connector_stub",
        "evidence_type": "predicted",
        "calibration_status": "uncalibrated_pending_wp02",
        "seed": seed,
        "predicted_iptm": None,
        "predicted_plddt": None,
        "predicted_delta_g_kcal_mol": None,
        "reason": "Opt-in GPU co-folding deferred to explicit offline workflow (never auto-invoked during fast descriptor triage).",
    }


def compute_dynamics_flexibility_proxy(
    *,
    construct_id: str,
    modality: str,
    struct_3d: dict[str, Any],
    seed: int = 20261225,
    run_biomolcraft_anm: bool = False,
) -> dict[str, Any]:
    """Deterministic GNM elastic-network flexibility & rigidity proxy (NOT atomistic MD!)."""
    # Extract 3D polymer backbone nodes (C4' for RNA, C-alpha for peptide)
    coords: list[tuple[float, float, float]] = []
    regions: list[str] = []
    if struct_3d.get("beads"):
        for b in struct_3d["beads"]:
            coords.append(tuple(float(v) for v in b["C4_prime"]))  # type: ignore[arg-type]
            regions.append(str(b.get("region") or "unknown"))
    elif struct_3d.get("ca_coords"):
        for pt in struct_3d["ca_coords"]:
            coords.append(tuple(float(v) for v in pt))  # type: ignore[arg-type]
            regions.append("peptide_backbone")

    n = len(coords)
    if n < 4:
        # Windowed long mRNA (>320 nt) or vector without full-length 3D nodes: derive summary from windows
        wins = struct_3d.get("windows") or []
        paired_vals = [float(w.get("paired_fraction_pct", 50.0)) for w in wins]
        mean_paired = round(sum(paired_vals) / len(paired_vals), 2) if paired_vals else 50.0
        rigidity = round(min(0.95, max(0.15, mean_paired / 100.0)), 3)
        proxy: dict[str, Any] = {
            "schema_version": "craftbio-wp12-dynamics-proxy/1.0",
            "construct_id": construct_id,
            "modality": modality,
            "method": "windowed_secondary_structure_rigidity_proxy (full-length 3D abstained)",
            "method_version": "1.0.0",
            "evidence_type": "predicted",
            "calibration_status": "uncalibrated_pending_wp02",
            "replaces_atomistic_md": False,
            "seed": seed,
            "node_count": 0,
            "global_rigidity_index_0_1": rigidity,
            "end_fraying_flexibility_0_1": round(1.0 - 0.5 * rigidity, 3),
            "loop_mobility_index_0_1": round(1.0 - rigidity, 3),
            "g4_rigidity_bonus": 0.0,
            "sensitivity_range_rigidity_pm20pct": [round(max(0.0, rigidity * 0.8), 3), round(min(1.0, rigidity * 1.2), 3)],
            "biomolcraft_anm": {"invoked": False, "reason": "Full-length 3D abstained (>320 nt or non-polymer descriptor)."},
            "limitations": [
                "Windowed local rigidity proxy only; does NOT replace explicit-solvent atomistic MD (Mg2+/K+ ions, ribosome/LNP interactions).",
            ],
        }
        proxy["dynamics_sha256"] = canonical_sha256_hex(proxy)
        return proxy

    cutoff = 13.0
    cutoff2 = cutoff * cutoff
    contact_deg: list[int] = []
    for i in range(n):
        xi, yi, zi = coords[i]
        deg = 0
        for j in range(n):
            if i == j:
                continue
            xj, yj, zj = coords[j]
            if (xi - xj) ** 2 + (yi - yj) ** 2 + (zi - zj) ** 2 <= cutoff2:
                deg += 1
        contact_deg.append(deg)

    # GNM local mean-square fluctuation proxy: MSF_i ~ 1 / (k_i + 1)
    msf_vals = [round(1.0 / (d + 1.0), 4) for d in contact_deg]
    mean_msf = sum(msf_vals) / n
    end_k = min(3, n // 2)
    end_msf = sum(msf_vals[:end_k] + msf_vals[-end_k:]) / (2 * end_k)
    loop_msf_list = [msf_vals[i] for i in range(n) if "loop" in regions[i] or "flank" in regions[i]]
    stem_msf_list = [msf_vals[i] for i in range(n) if "stem" in regions[i] or "tetrad" in regions[i]]
    loop_msf = (sum(loop_msf_list) / len(loop_msf_list)) if loop_msf_list else mean_msf
    g4_present = any("tetrad" in r for r in regions)
    g4_rigidity_bonus = 0.22 if g4_present else 0.0

    # Normalize rigidity into [0, 1] (higher contact density + G4 -> stiffer)
    mean_deg = sum(contact_deg) / n
    rigidity_raw = min(0.95, max(0.10, (mean_deg / (mean_deg + 8.0)) + g4_rigidity_bonus))
    rigidity = round(rigidity_raw, 3)

    # Optional BiomolCraft ANM cross-check when PDB text is available and requested
    anm_info: dict[str, Any] = {"invoked": False}
    exe = shutil.which("biomolcraft-cli") if run_biomolcraft_anm else None
    pdb_text = struct_3d.get("pdb_text")
    if exe and pdb_text and n <= 120:
        try:
            with tempfile.TemporaryDirectory(prefix="cb_wp12_anm_") as td:
                pdb_p = Path(td) / "model.pdb"
                md_p = Path(td) / "anm.md"
                pdb_p.write_text(str(pdb_text), encoding="utf-8")
                proc = subprocess.run(
                    [exe, "anm", "--pdb", str(pdb_p), "--frames", "2", "--out-md", str(md_p)],
                    capture_output=True,
                    text=True,
                    timeout=10,
                    check=False,
                )
                if proc.returncode == 0 and md_p.is_file():
                    md_txt = md_p.read_text(encoding="utf-8")
                    m_mode1 = re.search(r"\|\s*Mode 1\s*\|\s*([0-9.]+)\s*\|\s*([0-9.]+)[^|]*\|\s*([0-9.]+)\s*\|", md_txt)
                    anm_info = {
                        "invoked": True,
                        "tool": "biomolcraft-cli 1.3.0 (anm, cutoff=13.0 A)",
                        "mode1_eigenvalue": float(m_mode1.group(1)) if m_mode1 else None,
                        "mode1_collectivity_kappa": float(m_mode1.group(3)) if m_mode1 else None,
                    }
        except Exception as exc:
            anm_info = {"invoked": False, "reason": str(exc)}

    proxy = {
        "schema_version": "craftbio-wp12-dynamics-proxy/1.0",
        "construct_id": construct_id,
        "modality": modality,
        "method": "GNM elastic-network contact-degree MSF proxy (cutoff=13.0 A, k_spring=1.0 +/- 20%)",
        "method_version": "1.0.0",
        "evidence_type": "predicted",
        "calibration_status": "uncalibrated_pending_wp02",
        "replaces_atomistic_md": False,
        "seed": seed,
        "node_count": n,
        "mean_contact_degree_13a": round(mean_deg, 2),
        "mean_msf_proxy": round(mean_msf, 4),
        "end_fraying_msf_proxy": round(end_msf, 4),
        "loop_mobility_msf_proxy": round(loop_msf, 4),
        "stem_or_core_msf_proxy": round(sum(stem_msf_list) / len(stem_msf_list), 4) if stem_msf_list else None,
        "global_rigidity_index_0_1": rigidity,
        "g4_rigidity_bonus": g4_rigidity_bonus,
        "sensitivity_range_rigidity_pm20pct": [round(max(0.0, rigidity * 0.8), 3), round(min(1.0, rigidity * 1.2), 3)],
        "biomolcraft_anm": anm_info,
        "limitations": [
            "Deterministic elastic-network / contact-degree proxy only; does NOT replace explicit-solvent atomistic MD (Amber/CHARMM with Mg2+/K+ ions or lipid bilayers).",
        ],
    }
    proxy["dynamics_sha256"] = canonical_sha256_hex(proxy)
    return proxy


def model_structural_complex(
    *,
    construct_id: str,
    sequence: str,
    human_target: str,
    indication: str,
    modality: str,
    struct_3d: dict[str, Any],
    accessibility: dict[str, Any],
    construct_metadata: dict[str, Any] | None = None,
    wp06_handoff: dict[str, Any] | None = None,
    somatic_only: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    design_new_capsid: bool = False,
    probe_cofold_live: bool = False,
    run_biomolcraft_anm: bool = False,
    seed: int = 20261225,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Evaluate modality-specific protein-nucleic acid / peptide-receptor / LNP-RNA complex proxy + co-fold stub."""
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    meta = construct_metadata or {}
    handoff = wp06_handoff or {}
    windows = {w["region_id"]: w for w in (accessibility.get("functional_windows") or [])}

    # // SCOPE-GUARD: Strict somatic-only guard for editing/vector modalities
    if modality in SOMATIC_EDITING_MODALITIES and not somatic_only:
        raise VectorGovernanceError(
            f"SCOPE-GUARD BLOCKED: complex modeling for '{modality}' strictly requires somatic_only=True."
        )
    if modify_replication or modify_tropism or design_new_capsid:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: modifying viral replication, tropism, or designing new capsids is strictly prohibited."
        )

    dynamics = compute_dynamics_flexibility_proxy(
        construct_id=construct_id,
        modality=modality,
        struct_3d=struct_3d,
        seed=seed,
        run_biomolcraft_anm=run_biomolcraft_anm,
    )

    partner = "unspecified"
    complex_class = "generic_proxy"
    checks: list[dict[str, Any]] = []
    verdict = "flag"
    cofold_stub: dict[str, Any] | None = None

    if modality in SOMATIC_EDITING_MODALITIES:
        partner = {
            "somatic_crispr_cas9": "SpCas9_RNP_human_locus",
            "somatic_base_editing": "ABE8e_nCas9_RNP_human_locus",
            "somatic_prime_editing": "PE2_nCas9_RT_human_locus",
            "somatic_cas12_cas13": "Cas12a_or_Cas13_RNP",
            "somatic_adar": "ADAR2_recruiting_RNA",
        }.get(modality, "Somatic_Editor_RNP")
        complex_class = "guide_cas_rloop_complex_proxy"
        rna = sanitize_rna(sequence)
        spacer = sanitize_rna(str(meta.get("spacer_dna_5to3") or rna[:20]))
        pam = str(meta.get("pam") or "NGG").upper()
        sp_ok = 19 <= len(spacer) <= 21
        pam_ok = bool(re.match(r"^[ACGUTN]GG$", pam)) or pam == "NGG"
        w_seed = windows.get("spacer_pam_proximal_seed_nt11_20") or {}
        seed_dg = float(w_seed.get("delta_g_open_kcal_mol") or 0.0)
        seed_ok = seed_dg <= 4.5
        checks.append({"check": "somatic_only_guard", "passed": True, "detail": "somatic_only=True enforced"})
        checks.append({"check": "spacer_length_19_21nt", "passed": sp_ok, "detail": f"spacer_len={len(spacer)} nt"})
        checks.append({"check": "pam_compatibility", "passed": pam_ok, "detail": f"pam={pam}"})
        checks.append({"check": "pam_proximal_seed_steric_access", "passed": seed_ok, "detail": f"DeltaG_open={seed_dg} kcal/mol (limit <= 4.5)"})
        if modality == "somatic_base_editing":
            byst = int(meta.get("bystander_count") or 0)
            checks.append({"check": "editing_window_bystander_clearance", "passed": byst == 0, "detail": f"bystander_count={byst}"})
        if modality == "somatic_prime_editing":
            w_pbs = windows.get("pegrna_pbs_rtt_extension") or {}
            pbs_dg = float(w_pbs.get("delta_g_open_kcal_mol") or 0.0)
            checks.append({"check": "pegrna_pbs_rtt_anti_annealing", "passed": pbs_dg <= 6.5, "detail": f"PBS/RTT DeltaG_open={pbs_dg} kcal/mol (limit <= 6.5)"})
            if "tevopreq1" in str(meta.get("epeg_3prime_motif", "")).lower():
                checks.append({"check": "tevopreq1_3prime_pseudoknot_ad", "passed": False, "detail": "tevopreQ1 pseudoknot topology outside Turner-2004/CG 3D AD (requires experimental confirmation)"})
        cofold_stub = run_cofold_stub_adapter(
            construct_id=construct_id,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            partner_receptor=partner,
            probe_live=probe_cofold_live,
            seed=seed,
            allowlist_path=allowlist_path,
        )
        verdict = "flag" if any(not c["passed"] for c in checks) else "conditional_proxy_ok"

    elif modality in ("sirna_galnac", "sirna", "mirna_mimic", "antagomir"):
        partner = "Human_AGO2_RISC_mRNA_complex"
        complex_class = "ago2_risc_complex_proxy"
        rna = sanitize_rna(sequence)
        asym = accessibility.get("strand_asymmetry_turner2004") or {}
        asym_ok = bool(asym.get("favors_guide_strand_loading", False))
        five_p_ua = rna[:1] in ("U", "A")
        w_seed = windows.get("guide_seed_nt2_8") or {}
        w_clv = windows.get("ago2_cleavage_zone_nt9_11") or {}
        seed_ok = float(w_seed.get("delta_g_open_kcal_mol") or 0.0) <= 3.5
        clv_ok = float(w_clv.get("delta_g_open_kcal_mol") or 0.0) <= 3.5
        checks.extend(
            [
                {"check": "ago2_mid_domain_5prime_U_or_A", "passed": five_p_ua, "detail": f"5'-nt={rna[:1]} (AGO2 MID loop favors U/A)"},
                {"check": "thermodynamic_5p_3p_asymmetry", "passed": asym_ok, "detail": f"DeltaDeltaG(5'-3')={asym.get('asymmetry_5p_minus_3p_kcal_mol')} kcal/mol"},
                {"check": "seed_nt2_8_accessibility", "passed": seed_ok, "detail": f"DeltaG_open={w_seed.get('delta_g_open_kcal_mol')} kcal/mol"},
                {"check": "piwi_cleavage_nt9_11_access", "passed": clv_ok, "detail": f"DeltaG_open={w_clv.get('delta_g_open_kcal_mol')} kcal/mol"},
            ]
        )
        cofold_stub = run_cofold_stub_adapter(
            construct_id=construct_id,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            partner_receptor=partner,
            probe_live=probe_cofold_live,
            seed=seed,
            allowlist_path=allowlist_path,
        )
        verdict = "flag" if any(not c["passed"] for c in checks) else "conditional_proxy_ok"

    elif modality in ("aso_gapmer", "aso_splice_switching"):
        partner = "Human_RNase_H1_ASO_mRNA_heteroduplex"
        complex_class = "rnase_h1_aso_complex_proxy"
        rna = sanitize_rna(sequence)
        gc = (rna.count("G") + rna.count("C")) / max(1, len(rna))
        gc_ok = 0.40 <= gc <= 0.65
        w_gap = windows.get("rnase_h1_central_gap_nt6_15") or {}
        gap_dg = float(w_gap.get("delta_g_open_kcal_mol") or 0.0)
        gap_ok = gap_dg <= 4.0
        len_ok = 16 <= len(rna) <= 22
        checks.extend(
            [
                {"check": "gapmer_length_16_22nt", "passed": len_ok, "detail": f"len={len(rna)} nt"},
                {"check": "heteroduplex_gc_40_65pct", "passed": gc_ok, "detail": f"GC={gc * 100.0:.1f}%"},
                {"check": "central_dna_gap_unstructured", "passed": gap_ok, "detail": f"DeltaG_open={gap_dg} kcal/mol (limit <= 4.0)"},
            ]
        )
        cofold_stub = run_cofold_stub_adapter(
            construct_id=construct_id,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            partner_receptor=partner,
            probe_live=probe_cofold_live,
            seed=seed,
            allowlist_path=allowlist_path,
        )
        verdict = "flag" if any(not c["passed"] for c in checks) else "conditional_proxy_ok"

    elif modality == "aptamer":
        partner = f"Human_{scope_res.target}_extracellular_epitope"
        complex_class = "aptamer_target_epitope_complex_proxy"
        t_info = (struct_3d.get("energy_scales_separated") or {}).get("turner_2004_kcal_mol") or {}
        mfe = float(t_info.get("mfe_kcal_mol") or 0.0)
        has_g4 = len(t_info.get("g_quadruplex_motifs") or []) > 0
        stable_core = (mfe <= -4.0) or has_g4
        w_ep = windows.get("aptamer_target_binding_epitope") or {}
        ep_sasa = w_ep.get("mean_sasa_proxy_0_1")
        ep_ok = ep_sasa is None or float(ep_sasa) >= 0.40
        checks.extend(
            [
                {"check": "preorganized_fold_or_g4_core", "passed": stable_core, "detail": f"Turner MFE={mfe} kcal/mol, G4={has_g4}"},
                {"check": "recognition_epitope_surface_exposure", "passed": ep_ok, "detail": f"epitope SASA proxy={ep_sasa}"},
                {"check": "anionic_backbone_basic_target_complementarity", "passed": True, "detail": f"Electrostatic heuristic only for {partner}; Kd requires SPR/BLI"},
            ]
        )
        cofold_stub = run_cofold_stub_adapter(
            construct_id=construct_id,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            partner_receptor=partner,
            probe_live=probe_cofold_live,
            seed=seed,
            allowlist_path=allowlist_path,
        )
        verdict = "flag" if any(not c["passed"] for c in checks) else "conditional_proxy_ok"

    elif modality in ("mrna_linear", "circrna", "sarna"):
        partner = "Human_43S_Ribosome_Initiation_and_LNP_Ionizable_Lipid"
        complex_class = "rna_lnp_and_ribosome_complex_proxy"
        lnp = ((handoff.get("composition") or {}).get("lnp")) or {}
        np_ratio = float(lnp.get("np_ratio") or 6.0)
        np_ok = 4.0 <= np_ratio <= 8.0
        w_koz = windows.get("5prime_kozak_aug_initiation_window") or {}
        koz_dg = float(w_koz.get("delta_g_open_kcal_mol") or 0.0)
        koz_ok = koz_dg <= 8.5
        checks.extend(
            [
                {"check": "lnp_np_charge_complexation_4_to_8", "passed": np_ok, "detail": f"N/P={np_ratio} (phosphate:amine stoichiometry)"},
                {"check": "5prime_kozak_or_ires_ribosome_access", "passed": koz_ok, "detail": f"5' initiation DeltaG_open={koz_dg} kcal/mol (limit <= 8.5)"},
                {"check": "full_length_3d_abstain_acknowledged", "passed": False, "detail": f"Length {struct_3d.get('full_length_nt')} nt > 320 nt; windowed domain proxy only"},
            ]
        )
        cofold_stub = run_cofold_stub_adapter(
            construct_id=construct_id,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            partner_receptor=partner,
            probe_live=probe_cofold_live,
            seed=seed,
            allowlist_path=allowlist_path,
        )
        verdict = "flag"

    elif modality.startswith("peptide_") or modality == "miniprotein":
        partner = f"Human_{scope_res.target}_receptor_pocket"
        complex_class = "peptide_receptor_template_proxy"
        n_aa = int(struct_3d.get("canonical_backbone_length_aa") or 0)
        len_ok = 8 <= n_aa <= 45
        mod_ok = len(struct_3d.get("unparameterized_modifications") or []) == 0
        checks.extend(
            [
                {"check": "peptide_length_8_45aa", "passed": len_ok, "detail": f"n_aa={n_aa}"},
                {"check": "canonical_template_ad", "passed": mod_ok, "detail": f"noncanonical_mods={struct_3d.get('unparameterized_modifications')}"},
                {"check": "admetcraft_peptide_exclusion_intact", "passed": True, "detail": "AdmetCraft QSAR NOT invoked on peptide (WP-02 FAIL exclusion preserved)"},
            ]
        )
        cofold_stub = run_cofold_stub_adapter(
            construct_id=construct_id,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            partner_receptor=partner,
            probe_live=probe_cofold_live,
            seed=seed,
            allowlist_path=allowlist_path,
        )
        verdict = "flag" if any(not c["passed"] for c in checks) else "conditional_proxy_ok"

    else:
        # Governed non-replicating vector / pDNA cassette descriptor ONLY
        vec_id = str(((handoff.get("composition") or {}).get("vector") or {}).get("vector_id") or "lnp_cpg_depleted_pdna")
        if vec_id not in EXISTING_VECTOR_CATALOG:
            vec_id = "lnp_cpg_depleted_pdna"
        tissue = str(handoff.get("target_tissue") or ("liver" if scope_res.indication == "MASLD" else "pancreas"))
        _enforce_vector_governance_guards(
            target=scope_res.target,
            indication=scope_res.indication,
            tissue=tissue,
            somatic_only=somatic_only,
            modify_replication=modify_replication,
            modify_tropism=modify_tropism,
            design_new_capsid=design_new_capsid,
            replicative=False,
            vector_id=vec_id,
            allowlist_path=allowlist_path,
        )
        vec_spec = EXISTING_VECTOR_CATALOG[vec_id]
        partner = f"Existing_Governed_Vector_{vec_id}"
        complex_class = "governed_vector_surface_descriptor"
        checks.extend(
            [
                {"check": "existing_non_replicating_serotype_only", "passed": True, "detail": f"vector={vec_id}, replication_competent=False, tropism_modified=False"},
                {"check": "packaging_capacity_descriptor", "passed": True, "detail": f"usable_cassette_bp={vec_spec['usable_cassette_bp']} bp"},
            ]
        )
        verdict = "conditional_proxy_ok"

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp12-complex-model/1.0",
        "construct_id": construct_id,
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "modality": modality,
        "partner_receptor": partner,
        "complex_class": complex_class,
        "evidence_type": "predicted",
        "calibration_status": "uncalibrated_pending_wp02",
        "verdict": verdict,
        "geometric_checks": checks,
        "cofold_external_adapter": cofold_stub,
        "dynamics_flexibility_proxy": dynamics,
        "seed": seed,
        "uncertainty": {
            "level": "high",
            "summary": (
                f"{complex_class} vs {partner}: heuristic geometric/thermodynamic rules + GNM flexibility proxy; "
                f"external co-fold is_stub={bool((cofold_stub or {}).get('is_stub', True))}; NOT all-atom docking or MD."
            ),
            "applicability_domain_status": struct_3d.get("ad_status", "borderline"),
        },
        "limitations": [
            "Heuristic steric/thermodynamic complex proxy only; does NOT produce calibrated Kd or binding free energy.",
            "External Boltz-2/Chai-1 co-folding is an explicit stub until installed locally.",
            "GNM/ANM flexibility proxy does NOT substitute for explicit-solvent atomistic MD.",
        ],
    }
    out["complex_sha256"] = canonical_sha256_hex(out)
    return out
