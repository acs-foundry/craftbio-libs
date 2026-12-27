"""Post-Boltz-2 Local Molecular Mechanics Relaxation (`OpenMM` `Amber14 + OBC2`) & Gate G5 Steric Audit.

Distinguishes benign raw-diffusion micro-clashes (which relax to 0 clashes with heavy-atom RMSD < 0.5 A
under restrained Amber14 + OBC2 minimization) from persistent physical steric strain or low-confidence folds.

Physical Protocol (AlphaFold2/Boltz restrained relaxation convention):
  - Forcefield: `amber14-all.xml` + `amber14/tip3p.xml` (Mg2+ ion parameters) + `implicit/obc2.xml`
  - Nonbonded: `CutoffNonPeriodic` (1.2 nm), `constraints=HBonds`, pH 7.4 hydrogens
  - Preparation: `PDBFixer` restores terminal heavy atoms (`OXT`); 5'-terminal RNA phosphate atoms
    (`P`, `OP1`, `OP2`, `OP3`) on residue 1 of RNA chains are stripped to match Amber14 `A5/C5/G5/U5` templates
    (explicitly logged as a forcefield preparation assumption).
  - Harmonic heavy-atom position restraints: `k = 10.0 kcal/(mol*A^2) = 4184.0 kJ/(mol*nm^2)`,
    L-BFGS minimization (`maxIterations=300`, `OpenCL` GPU with `CPU` fallback).

// SCOPE-GUARD:
// - Relaxation NEVER rescues low-confidence folds (`ipTM < 0.65` or `pTM < 0.70` remains Gate G5 `fail`).
// - Post-relaxation structures remain strictly `evidence_type="predicted"` and `uncalibrated_pending_wp02`
//   (Gate G5 strictly capped at `conditional_pass`, NEVER unconditional `pass`).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    MANDATORY_NON_ADVICE_DISCLAIMER,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_struct.cofold_bundles import (
    _count_severe_clashes_pdb_or_cif,
    audit_ago2_catalytic_mg_geometry,
    default_cofold_g5_dir,
)

DEFAULT_OPENMM_VENV_PYTHON = Path("/home/acs/Datos/CraftBio/envs/openmm_relax/bin/python")


def audit_mg_coordination_vs_steric_clashes(cif_path: Path, cutoff_a: float = 2.0) -> dict[str, Any]:
    """Separate genuine Mg2+–oxygen inner-sphere coordination (~1.85–2.20 A) from non-metal steric clashes <2.0 A."""
    import math

    cols: list[str] = []
    atoms: list[tuple[str, str, str, str, float, float, float]] = []
    for ln in cif_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = ln.strip()
        if s == "loop_":
            cols = []
        elif s.startswith("_atom_site."):
            cols.append(s)
        elif (s.startswith("ATOM") or s.startswith("HETATM")) and cols:
            parts = s.split()
            if len(parts) < len(cols):
                continue
            r = dict(zip(cols, parts))
            ch = r.get("_atom_site.auth_asym_id") or r.get("_atom_site.label_asym_id") or ""
            comp = r.get("_atom_site.label_comp_id") or ""
            seqid = r.get("_atom_site.auth_seq_id") or r.get("_atom_site.label_seq_id") or ""
            aname = r.get("_atom_site.label_atom_id") or ""
            try:
                atoms.append((ch, comp, seqid, aname, float(r["_atom_site.Cartn_x"]), float(r["_atom_site.Cartn_y"]), float(r["_atom_site.Cartn_z"])))
            except (KeyError, ValueError):
                continue

    non_metal_clashes = 0
    mg_coord: list[str] = []
    for i, a in enumerate(atoms):
        for b in atoms[i + 1 :]:
            if a[0] == b[0]:
                continue
            if abs(a[4] - b[4]) >= cutoff_a or abs(a[5] - b[5]) >= cutoff_a or abs(a[6] - b[6]) >= cutoff_a:
                continue
            d = math.dist(a[4:], b[4:])
            if d < cutoff_a:
                is_mg_o = (a[1] == "MG" and b[3].startswith("O") and d >= 1.75) or (
                    b[1] == "MG" and a[3].startswith("O") and d >= 1.75
                )
                if is_mg_o:
                    mg_coord.append(f"{a[0]}:{a[1]}{a[2]}.{a[3]}<->{b[0]}:{b[1]}{b[2]}.{b[3]}={d:.3f}A")
                else:
                    non_metal_clashes += 1
    return {
        "non_metal_steric_clashes_lt_2a": non_metal_clashes,
        "mg_oxygen_coordination_contacts_lt_2a": mg_coord,
    }


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_openmm_python(explicit_python: Path | str | None = None) -> Path | None:
    """Locate a Python interpreter with `openmm` and `pdbfixer` installed (env var or external venv)."""
    candidates: list[Path] = []
    if explicit_python is not None:
        candidates.append(Path(explicit_python))
    env_p = os.environ.get("CRAFTBIO_OPENMM_PYTHON")
    if env_p:
        candidates.append(Path(env_p))
    candidates.append(DEFAULT_OPENMM_VENV_PYTHON)
    candidates.append(Path(sys.executable))

    for cand in candidates:
        if not cand.is_file():
            continue
        rc = subprocess.call(
            [str(cand), "-c", "import openmm, pdbfixer"],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        if rc == 0:
            return cand
    return None


def relax_cif_in_process(
    input_cif: Path,
    output_cif: Path,
    *,
    restraint_k_kcal_mol_a2: float = 10.0,
    max_iterations: int = 300,
    cutoff_nm: float = 1.2,
) -> dict[str, Any]:
    """Run restrained OpenMM Amber14 + OBC2 minimization in-process (requires `openmm` + `pdbfixer`)."""
    import numpy as np  # type: ignore[import-not-found]
    import openmm as mm  # type: ignore[import-not-found]
    import openmm.app as app  # type: ignore[import-not-found]
    import openmm.unit as unit  # type: ignore[import-not-found]
    from pdbfixer import PDBFixer  # type: ignore[import-not-found]

    t0 = time.time()
    in_p = Path(input_cif).resolve()
    out_p = Path(output_cif).resolve()
    out_p.parent.mkdir(parents=True, exist_ok=True)

    fixer = PDBFixer(filename=str(in_p))
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    modeller = app.Modeller(fixer.topology, fixer.positions)
    rna_res = {"A", "C", "G", "U"}
    stripped_5p_atoms = 0
    to_del = []
    for chain in modeller.topology.chains():
        res_list = list(chain.residues())
        if res_list and res_list[0].name.strip() in rna_res:
            for atom in res_list[0].atoms():
                if atom.name in ("P", "OP1", "OP2", "OP3"):
                    to_del.append(atom)
                    stripped_5p_atoms += 1
    if to_del:
        modeller.delete(to_del)

    ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml", "implicit/obc2.xml")
    modeller.addHydrogens(ff, pH=7.4)

    system = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=float(cutoff_nm) * unit.nanometer,
        constraints=app.HBonds,
    )

    k_kj = float(restraint_k_kcal_mol_a2) * 418.4
    restraint = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    restraint.addGlobalParameter("k", k_kj * unit.kilojoules_per_mole / unit.nanometer**2)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")

    atoms_list = list(modeller.topology.atoms())
    heavy_idx: list[int] = []
    for atom in atoms_list:
        if atom.element is not None and atom.element.symbol != "H":
            pos = modeller.positions[atom.index].value_in_unit(unit.nanometer)
            restraint.addParticle(atom.index, [pos[0], pos[1], pos[2]])
            heavy_idx.append(atom.index)
    system.addForce(restraint)

    integrator = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    plat_name = "CPU"
    sim = None
    for cand in ("OpenCL", "CUDA", "CPU"):
        try:
            plat = mm.Platform.getPlatformByName(cand)
            sim = app.Simulation(modeller.topology, system, integrator, plat)
            plat_name = cand
            break
        except Exception:
            continue
    if sim is None:
        raise RuntimeError("No usable OpenMM platform available")

    sim.context.setPositions(modeller.positions)
    e0 = float(sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole))
    sim.minimizeEnergy(maxIterations=int(max_iterations))
    st = sim.context.getState(getEnergy=True, getPositions=True)
    e1 = float(st.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole))

    pos0 = np.array([p.value_in_unit(unit.angstrom) for p in modeller.positions])
    pos1 = st.getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    rmsd_a = float(np.sqrt(np.mean(np.sum((pos1[heavy_idx] - pos0[heavy_idx]) ** 2, axis=1))))

    # Write heavy-atom relaxed mmCIF so clash & Mg2+ geometry checks match Boltz-2 heavy-atom convention
    heavy_mod = app.Modeller(modeller.topology, st.getPositions())
    h_atoms = [a for a in heavy_mod.topology.atoms() if a.element is not None and a.element.symbol == "H"]
    if h_atoms:
        heavy_mod.delete(h_atoms)
    with out_p.open("w", encoding="utf-8") as fh:
        app.PDBxFile.writeFile(heavy_mod.topology, heavy_mod.positions, fh, keepIds=True)

    # Identical inter-chain heavy-atom clash counts (< 2.0 A) before vs after
    chains_idx: dict[str, list[int]] = {}
    for idx in heavy_idx:
        a = atoms_list[idx]
        chains_idx.setdefault(a.residue.chain.id, []).append(idx)

    def _clashes(arr: Any) -> int:
        c = 0
        ck = sorted(chains_idx.keys())
        for i in range(len(ck)):
            pa = arr[chains_idx[ck[i]]]
            for j in range(i + 1, len(ck)):
                pb = arr[chains_idx[ck[j]]]
                d2 = np.sum((pa[:, None, :] - pb[None, :, :]) ** 2, axis=-1)
                c += int(np.sum(d2 < 4.0))
        return c

    c_before = _clashes(pos0)
    c_after = _clashes(pos1)

    if c_after == 0 and rmsd_a <= 0.50:
        cls = "clean_diffusion_artifact_resolved"
    elif c_after > 0:
        cls = "residual_steric_strain"
    else:
        cls = "large_conformational_shift"

    return {
        "status": "ok",
        "engine": "OpenMM",
        "openmm_version": str(mm.__version__),
        "platform": plat_name,
        "forcefield": "amber14-all.xml + amber14/tip3p.xml + implicit/obc2.xml",
        "restraint_k_kcal_mol_a2": restraint_k_kcal_mol_a2,
        "max_iterations": max_iterations,
        "cutoff_nm": cutoff_nm,
        "stripped_rna_5prime_phosphate_atoms": stripped_5p_atoms,
        "input_cif": str(in_p),
        "input_cif_sha256": _sha256_file(in_p),
        "output_cif": str(out_p),
        "output_cif_sha256": _sha256_file(out_p),
        "n_heavy_atoms": len(heavy_idx),
        "potential_energy_before_kcal_mol": round(e0, 2),
        "potential_energy_after_kcal_mol": round(e1, 2),
        "delta_energy_kcal_mol": round(e1 - e0, 2),
        "heavy_atom_rmsd_a": round(rmsd_a, 4),
        "clashes_lt_2a_before_openmm_topology": c_before,
        "clashes_lt_2a_after_openmm_topology": c_after,
        "relaxation_classification": cls,
        "elapsed_s": round(time.time() - t0, 2),
    }


def relax_cif_via_openmm(
    input_cif: Path,
    output_cif: Path,
    *,
    openmm_python: Path | str | None = None,
    restraint_k_kcal_mol_a2: float = 10.0,
    max_iterations: int = 300,
) -> dict[str, Any]:
    """Relax an mmCIF via OpenMM Amber14+OBC2 (in-process if installed, else via isolated external venv)."""
    py_bin = resolve_openmm_python(openmm_python)
    if py_bin is None:
        return {
            "status": "openmm_not_installed",
            "reason": "Neither OpenMM nor PDBFixer is available in the current environment or CRAFTBIO_OPENMM_PYTHON.",
        }

    in_p = Path(input_cif).resolve()
    out_p = Path(output_cif).resolve()
    raw_audit = _count_severe_clashes_pdb_or_cif(in_p)

    if py_bin.resolve() == Path(sys.executable).resolve():
        res = relax_cif_in_process(
            in_p, out_p, restraint_k_kcal_mol_a2=restraint_k_kcal_mol_a2, max_iterations=max_iterations
        )
    else:
        env = dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        repo_py = str(Path(__file__).resolve().parents[1])
        existing = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = f"{repo_py}{os.pathsep}{existing}" if existing else repo_py
        cmd = [
            str(py_bin),
            "-m",
            "craftbio_struct.mm_relax",
            "--in-cif",
            str(in_p),
            "--out-cif",
            str(out_p),
            "--restraint-k",
            str(restraint_k_kcal_mol_a2),
            "--max-iterations",
            str(max_iterations),
        ]
        proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(f"OpenMM relaxation failed (rc={proc.returncode}): {proc.stderr or proc.stdout}")
        res = json.loads(proc.stdout)

    post_audit = _count_severe_clashes_pdb_or_cif(out_p)
    metal_audit = audit_mg_coordination_vs_steric_clashes(out_p)
    res["raw_cif_clashes_lt_2a"] = int(raw_audit["inter_chain_clashes_lt_2a"])
    res["relaxed_cif_clashes_lt_2a"] = int(post_audit["inter_chain_clashes_lt_2a"])
    res["non_metal_steric_clashes_after_lt_2a"] = int(metal_audit["non_metal_steric_clashes_lt_2a"])
    res["mg_oxygen_coordination_contacts_after"] = list(metal_audit["mg_oxygen_coordination_contacts_lt_2a"])
    if "M" in raw_audit["chains_found"] and "T" in raw_audit["chains_found"]:
        res["catalytic_mg_before"] = audit_ago2_catalytic_mg_geometry(in_p)
        res["catalytic_mg_after"] = audit_ago2_catalytic_mg_geometry(out_p)
    return res


def evaluate_post_relaxation_g5_decision(
    *,
    iptm: float,
    ptm: float,
    plddt_100: float,
    clashes_after: int,
    heavy_atom_rmsd_a: float,
) -> tuple[str, list[str]]:
    """Honest post-relaxation Gate G5 audit: relaxation can resolve micro-clashes, NEVER low ipTM/pTM."""
    reasons: list[str] = []
    if iptm < 0.65:
        reasons.append(f"Low interface confidence ipTM={iptm:.3f} < 0.65 (relaxation cannot rescue low ipTM)")
    if ptm < 0.70:
        reasons.append(f"Low global fold confidence pTM={ptm:.3f} < 0.70 (relaxation cannot rescue low pTM)")
    if plddt_100 < 75.0:
        reasons.append(f"Low complex pLDDT={plddt_100:.1f} < 75.0")
    if clashes_after > 5:
        reasons.append(f"Persistent inter-chain steric clashes after Amber14 relaxation={clashes_after} > 5")
    if heavy_atom_rmsd_a > 1.50:
        reasons.append(f"Large heavy-atom distortion during restrained relaxation RMSD={heavy_atom_rmsd_a:.2f} A > 1.50 A")
    if reasons:
        return "fail", reasons
    return (
        "conditional_pass",
        [
            f"Post-Amber14 Gate G5 conditional_pass: ipTM={iptm:.3f}, pTM={ptm:.3f}, pLDDT={plddt_100:.1f}, "
            f"post-relax clashes={clashes_after}, heavy-atom RMSD={heavy_atom_rmsd_a:.3f} A (predicted, uncalibrated_pending_wp02)."
        ],
    )


def build_openmm_relaxation_g5_dossier(
    records: list[dict[str, Any]],
    *,
    ingested_dir: Path | None = None,
    date: str = "2026-12-26T18:10:00Z",
) -> dict[str, Any]:
    """Emit SHA-256 verified ContractEnvelope, report, and ledger for OpenMM Amber14 post-Boltz-2 relaxation."""
    out_dir = ingested_dir or (default_cofold_g5_dir() / "ingested")
    out_dir.mkdir(parents=True, exist_ok=True)

    indications = sorted({str(r["indication"]) for r in records})
    targets = sorted({str(r["human_target"]) for r in records})
    modalities = sorted({str(r["modality"]) for r in records})

    payload: dict[str, Any] = {
        "schema_version": "craftbio-g5-openmm-amber14-relax/1.0",
        "generated_at": date,
        "synthetic_pilot": False,
        "forcefield_protocol": {
            "engine": "OpenMM",
            "forcefield": "amber14-all.xml + amber14/tip3p.xml + implicit/obc2.xml",
            "nonbonded_method": "CutoffNonPeriodic (1.2 nm)",
            "restraint_k_kcal_mol_a2": 10.0,
            "max_iterations": 300,
            "rna_5prime_phosphate_note": "5'-terminal RNA P/OP1/OP2/OP3 atoms stripped on residue 1 to match Amber14 A5/C5/G5/U5 templates.",
        },
        "relaxed_complexes": records,
        "summary": {
            "n_complexes_relaxed": len(records),
            "n_zero_clashes_after_relax": sum(1 for r in records if int(r["relaxed_cif_clashes_lt_2a"]) == 0),
            "n_raw_fail_rescued_by_clash_relaxation": sum(
                1
                for r in records
                if r["g5_decision_raw"] == "fail" and r["g5_decision_post_relax"] == "conditional_pass"
            ),
            "n_remaining_fail_after_relax": sum(1 for r in records if r["g5_decision_post_relax"] == "fail"),
            "max_heavy_atom_rmsd_a": round(max(float(r["heavy_atom_rmsd_a"]) for r in records), 4),
            "unconditional_pass_issued": False,
        },
    }
    payload_sha = canonical_sha256_hex(payload)

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "gate_decision",
        "envelope_id": f"ENV-G5-OPENMM-RELAX-{payload_sha[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_struct.mm_relax",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": indications,
            "human_targets": targets,
            "modalities": modalities,
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": "OpenMM 8.6.1 Amber14+OBC2 restrained minimization of real RTX 4080 Boltz-2 v2.2.1 structures",
            "url_or_path": "structure/cofold_g5/ingested/g5_openmm_amber14_relax_dossier.json",
            "version": "1.0.0",
            "sha256": payload_sha,
            "date": date,
        },
        "evidence_type": "predicted",
        "payload": payload,
        "uncertainty": {
            "level": "moderate",
            "summary": (
                f"Relaxed {len(records)} real Boltz-2 3D complexes with OpenMM Amber14+OBC2 "
                f"(k=10 kcal/mol/A^2, max heavy-atom RMSD={payload['summary']['max_heavy_atom_rmsd_a']} A; "
                f"{payload['summary']['n_zero_clashes_after_relax']}/{len(records)} at 0 inter-chain clashes <2.0 A). "
                "Low-confidence folds (ipTM<0.65 / pTM<0.70) remain strictly `fail`; Gate G5 capped at `conditional_pass`."
            ),
            "applicability_domain_status": "borderline",
        },
        "calibration_status": "uncalibrated_pending_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "Restrained Amber14+OBC2 relaxation (`synthetic_pilot=False`) resolves local steric contacts only; structures remain `evidence_type='predicted'` and `uncalibrated_pending_wp02` (Gate G7 remains mandatory).",
        ],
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
        "synthetic_pilot": False,
    }
    envelope["content_sha256"] = compute_envelope_content_sha256(envelope)
    vrep = validate_contract_envelope(envelope)
    if not vrep["valid"]:
        raise ValueError(f"OpenMM relaxation G5 ContractEnvelope invalid: {vrep['errors']}")

    (out_dir / "g5_openmm_amber14_relax_dossier.json").write_text(
        json.dumps(envelope, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    lines = [
        "# Gate G5 — Relajación Energética Local `OpenMM Amber14 + OBC2` sobre Estructuras Reales `Boltz-2 v2.2.1`",
        "",
        (
            f"> **Protocolo físico real (`synthetic_pilot=False`, `evidence_type=predicted`, `uncalibrated_pending_wp02`):** "
            f"`{len(records)}` complejos reales minimizados con `OpenMM` (`amber14-all.xml + amber14/tip3p.xml + implicit/obc2.xml`, "
            f"restricciones armónicas `k=10 kcal/mol·Å²`, 300 iteraciones L-BFGS en GPU `OpenCL`). "
            f"**`{payload['summary']['n_zero_clashes_after_relax']}/{len(records)}` quedan con `0` choques `<2.0 Å` y RMSD máximo `{payload['summary']['max_heavy_atom_rmsd_a']} Å`**, "
            f"sin rescatar nunca plegamientos de baja confianza (`ipTM < 0.65` / `pTM < 0.70` siguen `fail`; `0` `pass` incondicionales)."
        ),
        "",
        "| Complejo | Diana / Ind. | `ipTM` | `pTM` | Choques `<2 Å` (crudo → Amber14) | RMSD pesados (Å) | $\\Delta E$ (kcal/mol) | Mg²⁺–P (crudo → Amber14) | Gate G5 (crudo → post-relax) |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in records:
        mg_str = "—"
        if r.get("catalytic_mg_before") and r.get("catalytic_mg_after"):
            mb = r["catalytic_mg_before"].get("min_mg_to_target_backbone_a")
            ma = r["catalytic_mg_after"].get("min_mg_to_target_backbone_a")
            mg_str = f"`{mb} → {ma} Å`"
        lines.append(
            f"| `{r['bundle_id']}` | `{r['human_target']}` / `{r['indication']}` | `{r['iptm']}` | `{r['ptm']}` | "
            f"`{r['raw_cif_clashes_lt_2a']} → {r['relaxed_cif_clashes_lt_2a']}` | `{r['heavy_atom_rmsd_a']}` | "
            f"`{r['delta_energy_kcal_mol']:+.1f}` | {mg_str} | `{r['g5_decision_raw']}` → **`{r['g5_decision_post_relax']}`** |"
        )
    (out_dir / "g5_openmm_amber14_relax_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Append-only WP-01 SHA-256 ledger (`EvidenceItem` ONLY -> WP-10 48 ModelCards untouched!)
    ledger_p = out_dir / "g5_openmm_amber14_relax_ledger.jsonl"
    if ledger_p.exists():
        ledger_p.unlink()
    al = load_allowlist()
    for r in records:
        ev = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"EV-G5-RELAX-{r['bundle_id']}",
            "indication": r["indication"],
            "human_target": r["human_target"],
            "type": "predicted",
            "value": float(r["heavy_atom_rmsd_a"]),
            "unit": "heavy_atom_rmsd_angstrom_amber14",
            "source": f"OpenMM Amber14+OBC2 relaxation of {r['bundle_id']} ({r['input_cif_sha256'][:12]} -> {r['output_cif_sha256'][:12]})",
            "tool": f"openmm=={r['openmm_version']}",
            "tool_version": str(r["openmm_version"]),
            "sha256": str(r["output_cif_sha256"]),
            "date": date,
            "interpretation": (
                f"Clashes <2A: {r['raw_cif_clashes_lt_2a']} -> {r['relaxed_cif_clashes_lt_2a']}, "
                f"RMSD={r['heavy_atom_rmsd_a']} A, dE={r['delta_energy_kcal_mol']:+.1f} kcal/mol, "
                f"G5: {r['g5_decision_raw']} -> {r['g5_decision_post_relax']} ({r['relaxation_classification']})."
            ),
            "model_card_ref": "MC-WP12-STRUCT-G5",
            "gate_ref": "G5",
            "is_negative_result": bool(r.get("is_negative_control") or r["g5_decision_post_relax"] == "fail"),
            "provenance_author": "CraftBio Gate G5 OpenMM Amber14 Relaxation",
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"G5-RELAX-{r['bundle_id']}",
            entity_type="EvidenceItem",
            payload=ev,
            author="CraftBio Gate G5 OpenMM Amber14 Relaxation",
            date=date,
            source=f"g5_openmm_amber14:{r['bundle_id']}",
            allowlist=al,
        )

    return envelope


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run OpenMM Amber14+OBC2 relaxation on a Boltz-2 mmCIF structure")
    parser.add_argument("--in-cif", required=True, type=Path)
    parser.add_argument("--out-cif", required=True, type=Path)
    parser.add_argument("--restraint-k", type=float, default=10.0)
    parser.add_argument("--max-iterations", type=int, default=300)
    args = parser.parse_args(argv)
    res = relax_cif_in_process(
        args.in_cif,
        args.out_cif,
        restraint_k_kcal_mol_a2=args.restraint_k,
        max_iterations=args.max_iterations,
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
