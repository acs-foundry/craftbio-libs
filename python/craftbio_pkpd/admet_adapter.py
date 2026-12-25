"""WP-07 Scoped AdmetCraft Adapter for Small-Molecule Lipid/Linker Components ONLY.

Invariants:
- // SCOPE-GUARD: HARD-BLOCKS invoking AdmetCraft on peptides (`ExcludedModelError` via WP-04
  `guard_against_excluded_model('admetcraft_qsar_peptide', ...)`), because WP-02 proved AdmetCraft
  small-molecule QSAR fails on peptides (half_life_obach MAE=1.029 log10(h), rho=-0.143, 50% CI90).
- Permitted ONLY for small-molecule lipid/linker/excipient components (`MW <= 900 Da`) with live
  applicability-domain inspection (abstains on `OutOfDomain`).
"""

from __future__ import annotations

import json
import shutil
import subprocess
from typing import Any

from craftbio_develop.registry import ExcludedModelError, guard_against_excluded_model
from craftbio_pnt.canonical import canonical_sha256_hex

ALLOWED_COMPONENT_ROLES: frozenset[str] = frozenset(
    {"ionizable_lipid", "linker", "lipid_tail", "excipient"}
)

# Public benign chemical SMILES for common lipid/linker components in WP-06/WP-07
CURATED_COMPONENT_SMILES: dict[str, dict[str, str]] = {
    "C16_palmitoyl_acid": {
        "smiles": "CCCCCCCCCCCCCCCC(=O)O",
        "role": "lipid_tail",
        "source": "PubChem CID 985 (palmitic acid; C16 acylation moiety)",
    },
    "C18_octadecanedioic_acid": {
        "smiles": "O=C(O)CCCCCCCCCCCCCCCCC(=O)O",
        "role": "lipid_tail",
        "source": "PubChem CID 70095 (octadecanedioic acid; C18 diacid lipopeptide moiety)",
    },
    "C6_aminohexyl_linker": {
        "smiles": "NCCCCCCO",
        "role": "linker",
        "source": "PubChem CID 11735 (6-aminohexan-1-ol; standard C6 oligo linker building block)",
    },
    "SM102_biodegradable_ester_head": {
        "smiles": "CCCCCCCCCCC(=O)OCCCCCN(CCO)CCCCCC(=O)OC",
        "role": "ionizable_lipid",
        "source": "Simplified biodegradable tertiary-amine ester core descriptor (SM-102 class)",
    },
    "OEG_mini_peg_spacer": {
        "smiles": "NCCOCCOCC(=O)O",
        "role": "linker",
        "source": "PubChem CID 10186961 (8-amino-3,6-dioxaoctanoic acid / OEG peptide spacer)",
    },
}


def evaluate_small_mol_component_admet(
    *,
    component_name: str,
    smiles: str,
    component_role: str,
    parent_modality: str,
) -> dict[str, Any]:
    """Run AdmetCraft on a small-molecule lipid/linker component ONLY; hard-blocks peptide PK."""
    # // SCOPE-GUARD: Refuse ANY attempt to invoke AdmetCraft for peptide PK/QSAR!
    if component_role.lower().strip() in ("peptide", "peptide_pk", "whole_peptide", "cargo_peptide"):
        guard_against_excluded_model("admetcraft_qsar_peptide", "peptide_linear")
        raise ExcludedModelError("BLOCKED: AdmetCraft is hard-excluded on peptide PK (WP-02 FAIL).")

    if component_role not in ALLOWED_COMPONENT_ROLES:
        if parent_modality.startswith("peptide_") or parent_modality == "peptide":
            guard_against_excluded_model("admetcraft_qsar_peptide", parent_modality)
        raise ValueError(
            f"unsupported component_role '{component_role}'; AdmetCraft is permitted ONLY for {sorted(ALLOWED_COMPONENT_ROLES)}"
        )

    exe = shutil.which("admetcraft-cli")
    if not exe:
        return {
            "evaluated": False,
            "abstain": True,
            "ad_status": "unknown",
            "reason": "admetcraft-cli not installed on PATH",
            "component_name": component_name,
            "component_role": component_role,
        }

    proc = subprocess.run(
        [exe, "eval", "--name", component_name, smiles],
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    if proc.returncode != 0:
        return {
            "evaluated": False,
            "abstain": True,
            "ad_status": "out_of_domain",
            "reason": f"admetcraft-cli returned exit code {proc.returncode}",
            "component_name": component_name,
            "component_role": component_role,
        }

    data = json.loads(proc.stdout)
    pc = data.get("physicochemical") or {}
    mw = float(pc.get("molecular_weight") or 0.0)
    lip = data.get("lipophilicity") or {}
    mg = data.get("metabolite_guard") or {}
    t21 = data.get("tox21_summary") or {}

    # Extract native QSAR applicability domain across evaluated endpoints if present
    qsar_list = data.get("qsar_predictions") or []
    ad_counts: dict[str, int] = {}
    for item in qsar_list:
        ad_lbl = str(item.get("applicability_domain") or item.get("ad_status") or "Undeclared")
        ad_counts[ad_lbl] = ad_counts.get(ad_lbl, 0) + 1

    # Small-molecule domain guard: MW > 900 Da or majority OutOfDomain -> abstain
    n_ood = ad_counts.get("OutOfDomain", 0)
    n_tot = sum(ad_counts.values())
    if mw > 900.0 or (n_tot > 0 and n_ood / n_tot > 0.5):
        ad_status = "out_of_domain"
        abstain = True
        note = f"Small-molecule component MW={mw:.1f} Da or >50% QSAR endpoints OutOfDomain -> abstain."
    elif mw > 600.0 or (n_tot > 0 and n_ood > 0):
        ad_status = "borderline"
        abstain = False
        note = f"Borderline small-molecule component (MW={mw:.1f} Da, ad_counts={ad_counts}); interpret with caution."
    else:
        ad_status = "in_domain"
        abstain = False
        note = f"Small-molecule {component_role} within AdmetCraft domain (MW={mw:.1f} Da); NOT applied to parent macromolecule PK."

    out: dict[str, Any] = {
        "evaluated": True,
        "tool": "admetcraft-cli",
        "tool_version": "admetcraft-cli 1.4.0 (admetcraft_tdc_v1.json 1.1.0)",
        "component_name": component_name,
        "component_role": component_role,
        "parent_modality": parent_modality,
        "smiles": smiles,
        "molecular_weight_da": round(mw, 2),
        "consensus_logp": lip.get("consensus_log_p"),
        "tpsa_a2": pc.get("tpsa"),
        "metabolite_bioactivation_alerts": int(mg.get("bioactivation_alerts") or 0),
        "tox21_max_probability": t21.get("max_probability"),
        "qsar_ad_counts": ad_counts,
        "ad_status": ad_status,
        "abstain": abstain,
        "note": note,
        "peptide_pk_exclusion_enforced": True,
    }
    out["provenance_sha256"] = canonical_sha256_hex(out)
    return out
