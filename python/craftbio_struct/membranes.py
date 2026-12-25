"""WP-12 Endosomal Membrane, LNP Ionization & Peptide-Membrane Interaction Proxies with AD.

// SCOPE-GUARD:
// - Enforces WP-01 `(human_target, indication)` allowlist and WP-06 governed vector guards
//   (existing non-replicating AAV serotypes ONLY; zero tropism/replication/capsid engineering).
// - Separates exact physical calculations (`Henderson-Hasselbalch protonation`, `Eisenberg muH`,
//   `evidence_type="computed"`) from uncalibrated biological membrane disruption proxies
//   (`evidence_type="predicted"`, `calibration_status="uncalibrated_pending_wp02"`).
// - NEVER claims calibrated cytosolic endosomal escape fraction `f_esc` or atomistic bilayer MD.
// - Abstains explicitly (`abstain=True`, `ad_status="unknown"`) whenever required LNP parameters
//   (`apparent_pka`, `np_ratio`, or molar ratios) are absent.
"""

from __future__ import annotations

import math
from typing import Any

from craftbio_delivery.lnp import (
    HELPER_LIPID_CATALOG,
    IONIZABLE_LIPID_CATALOG,
    PEG_LIPID_CATALOG,
    STEROL_CATALOG,
)
from craftbio_delivery.vectors import EXISTING_VECTOR_CATALOG, _enforce_vector_governance_guards
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex

# Eisenberg et al. (1982, Nature 299:371-374) normalized consensus hydrophobicity scale
EISENBERG_SCALE: dict[str, float] = {
    "I": 1.38, "F": 1.19, "V": 1.08, "L": 1.06, "W": 0.81,
    "M": 0.64, "A": 0.62, "G": 0.48, "C": 0.29, "Y": 0.26,
    "P": 0.12, "T": -0.05, "S": -0.18, "H": -0.40, "E": -0.74,
    "N": -0.78, "Q": -0.85, "D": -0.90, "K": -1.50, "R": -2.53,
}

# Approximate side-chain net charge at physiological pH 7.4
_AA_CHARGE_PH74: dict[str, float] = {
    "K": 1.0, "R": 1.0, "H": 0.1, "D": -1.0, "E": -1.0,
}


def henderson_hasselbalch_protonated_fraction(ph: float, apparent_pka: float) -> float:
    """Exact fraction of tertiary-amine ionizable lipid protonated (cationic) at given pH."""
    return 1.0 / (1.0 + 10.0 ** (ph - apparent_pka))


def assess_lnp_endosomal_membrane(
    *,
    construct_id: str,
    human_target: str,
    indication: str,
    modality: str,
    lnp_composition: dict[str, Any] | None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Evaluate LNP ionization switch (pH 7.4 -> 5.5) and H_II endosomal membrane disruption proxy."""
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    comp = lnp_composition or {}

    ion_name = str(comp.get("ionizable_lipid") or "")
    helper_name = str(comp.get("helper_lipid") or "DSPC")
    sterol_name = str(comp.get("sterol") or "cholesterol")
    peg_name = str(comp.get("peg_lipid") or "DMG-PEG2000")
    ratios = comp.get("molar_ratios_mol_pct") or {}
    np_ratio = comp.get("np_ratio")

    ion_meta = IONIZABLE_LIPID_CATALOG.get(ion_name)
    apparent_pka = comp.get("apparent_pka")
    if apparent_pka is None and ion_meta:
        apparent_pka = ion_meta["apparent_pka"]

    missing_params: list[str] = []
    if apparent_pka is None:
        missing_params.append("apparent_pka")
    if np_ratio is None:
        missing_params.append("np_ratio")
    if not ratios or ratios.get("ionizable") is None:
        missing_params.append("molar_ratios_mol_pct.ionizable")

    if missing_params:
        abstained: dict[str, Any] = {
            "schema_version": "craftbio-wp12-membrane-proxy/1.0",
            "construct_id": construct_id,
            "human_target": scope_res.target,
            "indication": scope_res.indication,
            "modality": modality,
            "membrane_class": "lnp_endosomal_membrane",
            "evidence_type": "assumption",
            "calibration_status": "uncalibrated_pending_wp02",
            "ad_status": "unknown",
            "abstain": True,
            "verdict": "abstain",
            "missing_parameters": missing_params,
            "reason": f"Abstained: required LNP membrane parameters missing ({', '.join(missing_params)}).",
            "uncertainty": {
                "level": "unquantified",
                "summary": f"Cannot compute endosomal protonation switch without {missing_params}.",
                "applicability_domain_status": "unknown",
            },
            "limitations": ["Missing LNP composition/pKa/N:P parameters triggered mandatory abstention."],
        }
        abstained["membrane_sha256"] = canonical_sha256_hex(abstained)
        return abstained

    pka = float(apparent_pka)
    npr = float(np_ratio)
    ion_pct = float(ratios.get("ionizable", 50.0))
    peg_pct = float(ratios.get("peg", 1.5))

    # 1. Exact Henderson-Hasselbalch protonation fractions (evidence_type="computed")
    f_74 = round(henderson_hasselbalch_protonated_fraction(7.4, pka), 4)
    f_60 = round(henderson_hasselbalch_protonated_fraction(6.0, pka), 4)
    f_55 = round(henderson_hasselbalch_protonated_fraction(5.5, pka), 4)
    delta_f = round(f_55 - f_74, 4)

    # 2. Uncalibrated biophysical H_II Membrane Disruption Index (MDI, 0-1)
    helper_meta = HELPER_LIPID_CATALOG.get(helper_name, {"fusogenicity_bonus": 0.0, "phase_geometry": "unknown"})
    sterol_meta = STEROL_CATALOG.get(sterol_name, {"escape_bonus": 0.0})
    peg_meta = PEG_LIPID_CATALOG.get(peg_name, {"escape_penalty": 0.05, "shedding_rate": "unknown"})

    # Ion-pair electrostatic driving term: peaks in optimal hepatic pKa window 6.0-6.8 and N/P 4-8
    np_factor = min(1.0, max(0.35, npr / 6.0))
    ion_density = min(1.0, ion_pct / 50.0)
    peg_barrier = float(peg_meta.get("escape_penalty", 0.05)) + max(0.0, (peg_pct - 1.5) * 0.04)
    raw_mdi = (
        0.55 * delta_f
        + 0.20 * ion_density * np_factor
        + float(helper_meta.get("fusogenicity_bonus", 0.0))
        + float(sterol_meta.get("escape_bonus", 0.0))
        - peg_barrier
    )
    mdi = round(min(0.95, max(0.05, raw_mdi)), 3)

    # Surface charge toxicity risk at physiological pH 7.4 if f_prot(7.4) > 0.25 (cationic hemolysis/complement)
    phys_cationic_flag = f_74 > 0.25
    optimal_pka_window = 6.0 <= pka <= 6.85
    ad_status = "in_domain" if (optimal_pka_window and 3.0 <= npr <= 12.0) else "borderline"
    verdict = "flag" if (phys_cationic_flag or mdi < 0.45 or not optimal_pka_window) else "conditional_proxy_ok"

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp12-membrane-proxy/1.0",
        "construct_id": construct_id,
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "modality": modality,
        "membrane_class": "lnp_endosomal_membrane",
        "evidence_type": "predicted",
        "calibration_status": "uncalibrated_pending_wp02",
        "ad_status": ad_status,
        "abstain": False,
        "verdict": verdict,
        "composition_inputs": {
            "ionizable_lipid": ion_name,
            "apparent_pka": pka,
            "helper_lipid": helper_name,
            "sterol": sterol_name,
            "peg_lipid": peg_name,
            "np_ratio": npr,
            "ionizable_mol_pct": ion_pct,
            "peg_mol_pct": peg_pct,
        },
        "computed_henderson_hasselbalch": {
            "evidence_type": "computed",
            "f_protonated_pH_7_4": f_74,
            "f_protonated_pH_6_0_early_endosome": f_60,
            "f_protonated_pH_5_5_late_endosome": f_55,
            "delta_f_protonation_switch_7p4_to_5p5": delta_f,
        },
        "predicted_endosomal_disruption_proxy": {
            "evidence_type": "predicted",
            "calibration_status": "uncalibrated_pending_wp02",
            "membrane_disruption_index_0_1": mdi,
            "helper_phase_geometry": helper_meta.get("phase_geometry"),
            "peg_shedding_profile": peg_meta.get("shedding_rate"),
            "physiological_pH74_cationic_risk_flag": phys_cationic_flag,
            "claims_calibrated_f_esc": False,
            "literature_escape_context": "Typical experimental LNP cytosolic RNA escape fraction f_esc is <1-5% and cannot be inferred quantitatively without G7 cellular assays.",
        },
        "uncertainty": {
            "level": "high",
            "summary": (
                f"Henderson-Hasselbalch delta_f_prot={delta_f} (computed) -> H_II Membrane Disruption Index={mdi} "
                "(predicted, uncalibrated_pending_wp02; does NOT claim calibrated f_esc or bilayer MD)."
            ),
            "applicability_domain_status": ad_status,
        },
        "limitations": [
            "Heuristic H_II phase-disruption proxy only; NOT Martini coarse-grained or all-atom lipid-bilayer MD.",
            "Does NOT predict calibrated cytosolic endosomal escape fraction f_esc or anti-PEG/CARPA reactogenicity.",
        ],
    }
    out["membrane_sha256"] = canonical_sha256_hex(out)
    return out


def assess_peptide_membrane(
    *,
    construct_id: str,
    canonical_aa: str,
    human_target: str,
    indication: str,
    modality: str,
    modifications_summary: str = "",
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Compute Eisenberg alpha-helical amphipathicity (muH), mean hydrophobicity, charge & insertion proxy."""
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    seq = "".join(ch for ch in canonical_aa.upper() if ch in EISENBERG_SCALE)
    if len(seq) < 4:
        abstained: dict[str, Any] = {
            "schema_version": "craftbio-wp12-membrane-proxy/1.0",
            "construct_id": construct_id,
            "human_target": scope_res.target,
            "indication": scope_res.indication,
            "modality": modality,
            "membrane_class": "peptide_membrane_interaction",
            "evidence_type": "assumption",
            "calibration_status": "uncalibrated_pending_wp02",
            "ad_status": "unknown",
            "abstain": True,
            "verdict": "abstain",
            "reason": "Abstained: < 4 canonical amino acids available for Eisenberg amphipathicity calculation.",
            "uncertainty": {"level": "unquantified", "summary": "Insufficient peptide sequence.", "applicability_domain_status": "unknown"},
        }
        abstained["membrane_sha256"] = canonical_sha256_hex(abstained)
        return abstained

    n = len(seq)
    h_vals = [EISENBERG_SCALE[ch] for ch in seq]
    mean_h = round(sum(h_vals) / n, 4)
    # Alpha-helical hydrophobic moment muH (100 degrees per residue)
    delta = math.radians(100.0)
    sx = sum(h_vals[i] * math.sin(i * delta) for i in range(n))
    cx = sum(h_vals[i] * math.cos(i * delta) for i in range(n))
    mu_h = round(math.hypot(sx, cx) / n, 4)
    net_q = round(sum(_AA_CHARGE_PH74.get(ch, 0.0) for ch in seq), 2)

    low_m = f"{modality} {modifications_summary}".lower()
    is_lipidated = ("lipopeptide" in low_m) or ("c16" in low_m) or ("c18" in low_m) or ("palmit" in low_m)
    is_stapled = "staple" in low_m
    is_cyclic = "cycl" in low_m

    # Heuristic membrane insertion / lytic index (0-1); elevated for cationic amphipathic helices or lipidated tails
    insertion_proxy = round(
        min(
            0.95,
            max(
                0.05,
                0.30 * max(0.0, mu_h)
                + 0.25 * max(0.0, mean_h + 0.3)
                + (0.28 if is_lipidated else 0.0)
                + (0.12 if is_stapled else 0.0)
                + (0.08 if net_q >= 3.0 else 0.0),
            ),
        ),
        3,
    )
    hemolytic_amphipathic_flag = (mu_h >= 0.45 and net_q >= 3.0) or (insertion_proxy >= 0.72)
    ad_status = "borderline" if (is_lipidated or is_stapled or is_cyclic) else "in_domain"
    verdict = "flag" if hemolytic_amphipathic_flag else "conditional_proxy_ok"

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp12-membrane-proxy/1.0",
        "construct_id": construct_id,
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "modality": modality,
        "membrane_class": "peptide_membrane_interaction",
        "evidence_type": "predicted",
        "calibration_status": "uncalibrated_pending_wp02",
        "ad_status": ad_status,
        "abstain": False,
        "verdict": verdict,
        "computed_eisenberg_metrics": {
            "evidence_type": "computed",
            "canonical_length_aa": n,
            "mean_hydrophobicity_H": mean_h,
            "alpha_helical_hydrophobic_moment_muH": mu_h,
            "net_charge_pH_7_4": net_q,
            "lipidated_tail_present": is_lipidated,
            "stapled_or_cyclic": is_stapled or is_cyclic,
        },
        "predicted_membrane_interaction": {
            "evidence_type": "predicted",
            "calibration_status": "uncalibrated_pending_wp02",
            "membrane_insertion_proxy_0_1": insertion_proxy,
            "amphipathic_hemolysis_watch_flag": hemolytic_amphipathic_flag,
            "wp04_coherence_note": "Coherent with WP-04 pep_hemolysis_safety / pep_permeability; does NOT override WP-04 thresholds or invoke excluded AdmetCraft/SeqCraft.",
        },
        "uncertainty": {
            "level": "high" if ad_status == "borderline" else "moderate",
            "summary": (
                f"Eisenberg <H>={mean_h}, muH={mu_h}, net_q={net_q} (computed) -> insertion_proxy={insertion_proxy} "
                "(predicted, uncalibrated_pending_wp02; not bilayer MD or PAMPA/RBC measurement)."
            ),
            "applicability_domain_status": ad_status,
        },
        "limitations": [
            "Ideal 100-deg alpha-helix Eisenberg projection; does not model explicit lipid acyl-chain bilayer insertion or RBC lysis kinetics.",
        ],
    }
    out["membrane_sha256"] = canonical_sha256_hex(out)
    return out


def assess_candidate_membrane_proxy(
    *,
    construct_id: str,
    human_target: str,
    indication: str,
    modality: str,
    struct_3d: dict[str, Any],
    modifications_summary: str = "",
    wp06_handoff: dict[str, Any] | None = None,
    somatic_only: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    design_new_capsid: bool = False,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Route candidate to the appropriate WP-12 membrane/endosome/capsid surface descriptor."""
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)
    handoff = wp06_handoff or {}
    route = str(handoff.get("delivery_route_class") or "")
    comp = handoff.get("composition") or {}

    if route == "lnp_formulation" or "lnp" in comp or modality in ("mrna_linear", "circrna", "sarna", "somatic_crispr_cas9", "somatic_base_editing", "somatic_prime_editing"):
        return assess_lnp_endosomal_membrane(
            construct_id=construct_id,
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            lnp_composition=comp.get("lnp"),
            allowlist_path=allowlist_path,
        )

    if modality.startswith("peptide_") or modality == "miniprotein":
        return assess_peptide_membrane(
            construct_id=construct_id,
            canonical_aa=str(struct_3d.get("canonical_aa_proxy") or ""),
            human_target=scope_res.target,
            indication=scope_res.indication,
            modality=modality,
            modifications_summary=modifications_summary,
            allowlist_path=allowlist_path,
        )

    if modality in ("plasmid_dna_vector", "viral_vector_aav") or route == "governed_vector":
        vec_id = str(((comp.get("vector") or {}).get("vector_id")) or "lnp_cpg_depleted_pdna")
        if vec_id not in EXISTING_VECTOR_CATALOG:
            vec_id = "lnp_cpg_depleted_pdna"
        tissue = str(handoff.get("target_tissue") or ("liver" if scope_res.indication == "MASLD" else "pancreas"))
        # // SCOPE-GUARD: Strict WP-06 vector governance — NEVER modifies tropism or replication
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
        vspec = EXISTING_VECTOR_CATALOG[vec_id]
        out_vec: dict[str, Any] = {
            "schema_version": "craftbio-wp12-membrane-proxy/1.0",
            "construct_id": construct_id,
            "human_target": scope_res.target,
            "indication": scope_res.indication,
            "modality": modality,
            "membrane_class": "governed_vector_capsid_surface_descriptor",
            "evidence_type": "literature",
            "calibration_status": "uncalibrated_pending_wp02",
            "ad_status": "in_domain",
            "abstain": False,
            "verdict": "conditional_proxy_ok",
            "vector_id": vec_id,
            "replication_competent": False,
            "tropism_modified": False,
            "public_surface_and_entry_notes": {
                "target_tissue": tissue,
                "public_tropism": (vspec["public_tropism_by_tissue"]).get(tissue),
                "immunogenicity_profile": vspec["immunogenicity_profile"],
                "source": vspec["source"],
            },
            "uncertainty": {
                "level": "high",
                "summary": f"Existing non-replicating {vec_id} literature surface/entry descriptor only; zero capsid/tropism engineering performed.",
                "applicability_domain_status": "in_domain",
            },
            "limitations": [
                "Literature capsid/vector descriptor only; human NAb neutralization and nuclear entry require G7 experimental assays.",
            ],
        }
        out_vec["membrane_sha256"] = canonical_sha256_hex(out_vec)
        return out_vec

    if modality == "aptamer":
        out_apt: dict[str, Any] = {
            "schema_version": "craftbio-wp12-membrane-proxy/1.0",
            "construct_id": construct_id,
            "human_target": scope_res.target,
            "indication": scope_res.indication,
            "modality": modality,
            "membrane_class": "extracellular_peg_aptamer_no_escape_required",
            "evidence_type": "assumption",
            "calibration_status": "not_applicable",
            "ad_status": "in_domain",
            "abstain": False,
            "verdict": "conditional_proxy_ok",
            "note": f"Extracellular {scope_res.target} target; membrane permeation and endosomal escape are NOT required for mechanism of action.",
            "uncertainty": {
                "level": "low",
                "summary": "Extracellular receptor blockade assumption; anti-PEG local tolerability remains subject to G7.",
                "applicability_domain_status": "in_domain",
            },
            "limitations": ["Does not evaluate PEG40k local tissue viscosity or anti-PEG hypersensitivity."],
        }
        out_apt["membrane_sha256"] = canonical_sha256_hex(out_apt)
        return out_apt

    # GalNAc-siRNA or ASO gapmer conjugate endosomal trafficking proxy
    is_galnac = modality == "sirna_galnac" or "galnac" in route.lower()
    out_oligo: dict[str, Any] = {
        "schema_version": "craftbio-wp12-membrane-proxy/1.0",
        "construct_id": construct_id,
        "human_target": scope_res.target,
        "indication": scope_res.indication,
        "modality": modality,
        "membrane_class": "galnac_asgpr_endocytosis_proxy" if is_galnac else "aso_ps_membrane_adsorption_proxy",
        "evidence_type": "assumption",
        "calibration_status": "uncalibrated_pending_wp02",
        "ad_status": "borderline",
        "abstain": False,
        "verdict": "flag",
        "trafficking_model": {
            "uptake_mechanism": "Trivalent GalNAc -> hepatocyte ASGPR clathrin-mediated endocytosis" if is_galnac else "Phosphorothioate (PS) amphipathic plasma/cell-surface protein adsorption & productive endocytic uptake",
            "endosomal_escape_bottleneck": "Uncalibrated rate-limiting step (<1-2% literature range for naked/GalNAc oligos); sustained depot release requires G7 cellular IC50.",
            "claims_calibrated_f_esc": False,
        },
        "uncertainty": {
            "level": "high",
            "summary": "Literature trafficking assumption only; endosomal escape fraction f_esc is uncalibrated_pending_wp02.",
            "applicability_domain_status": "borderline",
        },
        "limitations": [
            "No atomistic membrane translocation or lysosomal degradation kinetics modeled; requires primary human hepatocyte G7 potency assay.",
        ],
    }
    out_oligo["membrane_sha256"] = canonical_sha256_hex(out_oligo)
    return out_oligo
