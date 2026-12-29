"""300 K GPU `OpenMM` Active-Site Molecular Dynamics & Multi-Frame Physical `ΔΔG_MM/GBSA` Engine.

Clean-room open physical counterpart (`AGENTS.md` line 52) to commercial ensemble MM-GBSA / end-point free
energy workflows for evaluating single-nucleotide allele selectivity (`Mutant` vs `Healthy WT` target mRNA)
inside human `AGO2` MID–PIWI + guide siRNA + `2× Mg2+` complexes where static `Boltz-2` `ipTM` saturates.

Physical Protocol:
  1. Forcefield: `amber14-all.xml` + `amber14/tip3p.xml` (`Mg2+`) + `implicit/obc2.xml` (`CutoffNonPeriodic` 1.2 nm,
     `constraints=HBonds`, pH 7.4).
  2. Active-Site Flexible Shell (`300 K` Langevin MD, deterministic `seed=42`):
     - Every RNA atom (guide `R` + target `T`), both catalytic `Mg2+` ions (`M`, `N`), and all `AGO2` atoms within
       `12.0 A` of RNA/`Mg2+` move **100% unrestrained** at `300 K`.
     - Outer `AGO2` `Cα` atoms (`> 12.0 A` from RNA/`Mg2+`) carry a light boundary restraint (`k = 2.0 kcal/mol*A^2`,
       assigned to Force Group 1 so it is **excluded** from physical energy evaluation!).
  3. Exact Single-Trajectory Multi-Frame Decomposition across `N` 300 K MD snapshots (Force Group 0 only):
     `ΔG_bind(t_k) = E_phys(AGO2+guide+2Mg+target) - E_phys(AGO2+guide+2Mg) - E_phys(target)`
     and paired allele-selectivity margin:
     `ΔΔG_MM/GBSA(WT - Mut) = <ΔG_bind,WT> - <ΔG_bind,Mut> ± SEM` (`> 0` favors mutant cleavage complex).

// SCOPE-GUARD:
// - End-point implicit-solvent MM/GBSA omits explicit water entropy and conformational entropy (-TΔS),
//   yielding larger theoretical uncertainty (~2-4 kcal/mol) than explicit-solvent alchemical FEP (~1 kcal/mol).
// - Strictly `evidence_type="predicted"` and `calibration_status="uncalibrated_pending_wp02"`
//   (Gate G5 capped at `conditional_pass`; Gate G7 cellular IC50 assays remain mandatory).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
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
from craftbio_struct.cofold_bundles import default_cofold_g5_dir
from craftbio_struct.mm_relax import resolve_openmm_python


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _apply_aib2_to_openmm_system(
    topology: Any,
    system: Any,
    positions_nm: Any,
    *,
    chain_id: str = "B",
    pos_1based: int = 2,
) -> tuple[int, float]:
    """Apply exact charge-conserving Aib2 Cα-dimethyl surgery to an OpenMM System (complex or isolated peptide)."""
    import openmm as mm  # type: ignore[import-not-found]
    import openmm.unit as unit  # type: ignore[import-not-found]

    nb_force = None
    bond_force = None
    gb_force = None
    for fi in range(system.getNumForces()):
        f = system.getForce(fi)
        if isinstance(f, mm.NonbondedForce):
            nb_force = f
        elif isinstance(f, mm.HarmonicBondForce):
            bond_force = f
        elif isinstance(f, (mm.GBSAOBCForce, mm.CustomGBForce)):
            gb_force = f
    assert nb_force is not None and bond_force is not None

    q_before = sum(nb_force.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(nb_force.getNumParticles()))
    applied = 0
    for ch in topology.chains():
        if ch.id != chain_id:
            continue
        res_list = list(ch.residues())
        idx0 = int(pos_1based) - 1
        if 0 <= idx0 < len(res_list):
            by_name = {a.name: a for a in res_list[idx0].atoms()}
            if "CA" in by_name and "HA" in by_name:
                ca, ha = by_name["CA"].index, by_name["HA"].index
                q_ca, ca_sig, ca_eps = nb_force.getParticleParameters(ca)
                q_ha, _, _ = nb_force.getParticleParameters(ha)
                q_ca_f = q_ca.value_in_unit(unit.elementary_charge)
                q_ha_f = q_ha.value_in_unit(unit.elementary_charge)
                q_cb2 = 0.0400
                q_ca_new = (q_ca_f + q_ha_f) - q_cb2
                nb_force.setParticleParameters(ca, q_ca_new * unit.elementary_charge, ca_sig, ca_eps)
                nb_force.setParticleParameters(ha, q_cb2 * unit.elementary_charge, 0.3750 * unit.nanometer, 0.6800 * unit.kilojoules_per_mole)
                if gb_force is not None:
                    if gb_force.__class__.__name__ == "GBSAOBCForce":
                        _, r_ca, s_ca = gb_force.getParticleParameters(ca)
                        gb_force.setParticleParameters(ca, q_ca_new * unit.elementary_charge, r_ca, s_ca)
                        gb_force.setParticleParameters(ha, q_cb2 * unit.elementary_charge, 0.190 * unit.nanometer, 0.85)
                    elif gb_force.__class__.__name__ == "CustomGBForce":
                        p_ca = list(gb_force.getParticleParameters(ca))
                        p_ca[0] = q_ca_new
                        gb_force.setParticleParameters(ca, p_ca)
                        p_ha = list(gb_force.getParticleParameters(ha))
                        p_ha[0] = q_cb2
                        if len(p_ha) >= 2:
                            p_ha[1] = 0.190
                        gb_force.setParticleParameters(ha, p_ha)
                # Remove any HBonds constraint on (ca, ha) so CA-CB2 methyl moves freely at 1.526 A
                for ci in reversed(range(system.getNumConstraints())):
                    p1, p2, _ = system.getConstraintParameters(ci)
                    if (p1 == ca and p2 == ha) or (p1 == ha and p2 == ca):
                        system.removeConstraint(ci)
                # Update mass of HA -> united methyl CH3 (15.035 Da) & bond CA-CB2 = 0.1526 nm
                system.setParticleMass(ha, 15.035 * unit.dalton)
                for bi in range(bond_force.getNumBonds()):
                    p1, p2, _, _ = bond_force.getBondParameters(bi)
                    if (p1 == ca and p2 == ha) or (p1 == ha and p2 == ca):
                        bond_force.setBondParameters(bi, p1, p2, 0.1526 * unit.nanometer, 259408.0 * unit.kilojoules_per_mole / unit.nanometer**2)
                        break
                v = positions_nm[ha] - positions_nm[ca]
                nrm = float((v[0] ** 2 + v[1] ** 2 + v[2] ** 2) ** 0.5)
                if nrm > 1e-6:
                    positions_nm[ha] = positions_nm[ca] + v * (0.1526 / nrm)
                applied += 1
    q_after = sum(nb_force.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(nb_force.getNumParticles()))
    return applied, abs(q_after - q_before)


def run_ago2_md_mmgbsa_in_process(
    input_cif: Path,
    *,
    target_chain_id: str = "T",
    equil_steps: int = 750,
    prod_frames: int = 12,
    steps_per_frame: int = 200,
    active_shell_a: float = 12.0,
    seed: int = 42,
    aib_pos2_on_ligand: bool = False,
) -> dict[str, Any]:
    """Run seeded 300 K active-site Langevin MD and multi-frame single-trajectory MM/GBSA in OpenMM."""
    import numpy as np  # type: ignore[import-not-found]
    import openmm as mm  # type: ignore[import-not-found]
    import openmm.app as app  # type: ignore[import-not-found]
    import openmm.unit as unit  # type: ignore[import-not-found]
    from pdbfixer import PDBFixer  # type: ignore[import-not-found]

    t0 = time.time()
    in_p = Path(input_cif).resolve()

    fixer = PDBFixer(filename=str(in_p))
    fixer.findMissingResidues()
    fixer.findNonstandardResidues()
    existing_ns = {res for res, _ in fixer.nonstandardResidues}
    for res in fixer.topology.residues():
        if res.name.strip().upper() == "AIB" and res not in existing_ns:
            fixer.nonstandardResidues.append((res, "ALA"))
    if fixer.nonstandardResidues:
        fixer.replaceNonstandardResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    modeller = app.Modeller(fixer.topology, fixer.positions)
    rna_res = {"A", "C", "G", "U"}
    to_del = []
    for chain in modeller.topology.chains():
        res_list = list(chain.residues())
        if res_list and res_list[0].name.strip() in rna_res:
            for atom in res_list[0].atoms():
                if atom.name in ("P", "OP1", "OP2", "OP3"):
                    to_del.append(atom)
    if to_del:
        modeller.delete(to_del)

    ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml", "implicit/obc2.xml")
    modeller.addHydrogens(ff, pH=7.4)

    # Keep HBonds constraints on all unmodified hydrogens; _apply_aib2_to_openmm_system removes only CA-CB2 constraint!
    sys_constraints = app.HBonds
    dt_ps = 0.0015 if aib_pos2_on_ligand else 0.002

    # Build Complex System (all physical forces in Force Group 0)
    sys_cplx = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=sys_constraints,
    )
    atoms_all = list(modeller.topology.atoms())
    pos0_nm = np.array([p.value_in_unit(unit.nanometer) for p in modeller.positions], dtype=float)

    aib_applied_cplx = 0
    aib_q_drift = 0.0
    if aib_pos2_on_ligand:
        aib_applied_cplx, aib_q_drift = _apply_aib2_to_openmm_system(
            modeller.topology, sys_cplx, pos0_nm, chain_id=target_chain_id, pos_1based=2
        )
        if aib_q_drift > 1e-4:
            raise RuntimeError(f"Aib2 charge drift violation in complex: {aib_q_drift} e")

    for fi in range(sys_cplx.getNumForces()):
        sys_cplx.getForce(fi).setForceGroup(0)

    # Partition indices into Receptor vs Ligand (target mRNA chain T or peptide chain B)
    rec_indices: list[int] = []
    lig_indices: list[int] = []
    rna_mg_indices: list[int] = []
    mg_indices: list[int] = []
    target_p_indices: list[int] = []
    his1_heavy_indices: list[int] = []
    tmd_core_heavy_indices: list[int] = []

    rec_res_order: dict[int, int] = {}
    for ch in modeller.topology.chains():
        if ch.id == "A":
            for r_ord, r_obj in enumerate(ch.residues(), start=1):
                rec_res_order[r_obj.index] = r_ord

    for a in atoms_all:
        cid = a.residue.chain.id
        is_heavy = a.element is not None and a.element.symbol != "H"
        if cid == target_chain_id:
            lig_indices.append(a.index)
            if a.name == "P":
                target_p_indices.append(a.index)
            if target_chain_id == "B" and is_heavy:
                # 1st residue of peptide chain B = His1
                b_res0 = next(c for c in modeller.topology.chains() if c.id == "B").residues()
                if a.residue.index == next(iter(b_res0)).index:
                    his1_heavy_indices.append(a.index)
        else:
            rec_indices.append(a.index)
            if cid == "A" and is_heavy and rec_res_order.get(a.residue.index, 0) >= 120:
                tmd_core_heavy_indices.append(a.index)
        if cid != "A":
            rna_mg_indices.append(a.index)
        if a.residue.name.strip() == "MG":
            mg_indices.append(a.index)

    if not lig_indices or not rec_indices:
        raise ValueError(f"Invalid receptor/target split for target_chain_id={target_chain_id!r}")

    # Outer boundary Cα restraint (> active_shell_a from ligand/RNA/Mg2+) in Force Group 1 (excluded from ΔG_bind!)
    rna_mg_pos_a = pos0_nm[rna_mg_indices] * 10.0
    shell2 = float(active_shell_a) ** 2
    restraint = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    restraint.addGlobalParameter("k", (2.0 * 418.4) * unit.kilojoules_per_mole / unit.nanometer**2)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    restraint.setForceGroup(1)

    n_outer_restrained = 0
    for a in atoms_all:
        if a.residue.chain.id == "A" and a.name == "CA":
            pa = pos0_nm[a.index] * 10.0
            min_d2 = float(np.min(np.sum((rna_mg_pos_a - pa) ** 2, axis=1)))
            if min_d2 > shell2:
                p_nm = pos0_nm[a.index]
                restraint.addParticle(a.index, [float(p_nm[0]), float(p_nm[1]), float(p_nm[2])])
                n_outer_restrained += 1
    sys_cplx.addForce(restraint)

    # Build isolated Receptor (delete target chain) & isolated Ligand (delete non-target chains) Systems
    mod_rec = app.Modeller(modeller.topology, modeller.positions)
    mod_rec.delete([c for c in mod_rec.topology.chains() if c.id == target_chain_id])
    sys_rec = ff.createSystem(
        mod_rec.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=sys_constraints,
    )

    mod_lig = app.Modeller(modeller.topology, modeller.positions)
    mod_lig.delete([c for c in mod_lig.topology.chains() if c.id != target_chain_id])
    sys_lig = ff.createSystem(
        mod_lig.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=sys_constraints,
    )
    if aib_pos2_on_ligand:
        lig_pos_tmp = pos0_nm[lig_indices].copy()
        _apply_aib2_to_openmm_system(mod_lig.topology, sys_lig, lig_pos_tmp, chain_id=target_chain_id, pos_1based=2)

    assert sys_rec.getNumParticles() == len(rec_indices)
    assert sys_lig.getNumParticles() == len(lig_indices)

    plat_name = "CPU"
    plat = mm.Platform.getPlatformByName("CPU")
    for cand in ("OpenCL", "CUDA", "CPU"):
        try:
            p_try = mm.Platform.getPlatformByName(cand)
            _test_int = mm.VerletIntegrator(0.001 * unit.picoseconds)
            _test_ctx = mm.Context(sys_lig, _test_int, p_try)
            del _test_ctx, _test_int
            plat = p_try
            plat_name = cand
            break
        except Exception:
            continue

    integrator = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 5.0 / unit.picosecond, dt_ps * unit.picoseconds)
    integrator.setRandomNumberSeed(int(seed))
    sim = app.Simulation(modeller.topology, sys_cplx, integrator, plat)
    sim.context.setPositions(pos0_nm * unit.nanometer)
    sim.minimizeEnergy(maxIterations=600)

    int_rec = mm.VerletIntegrator(0.001 * unit.picoseconds)
    ctx_rec = mm.Context(sys_rec, int_rec, plat)
    int_lig = mm.VerletIntegrator(0.001 * unit.picoseconds)
    ctx_lig = mm.Context(sys_lig, int_lig, plat)

    def _eval_dg_and_geom(pos_arr_nm: Any) -> tuple[float, float | None, float | None]:
        # Force Group 0 ONLY -> pure physical Amber14 + OBC2 potential without outer restraint energy!
        e_c = sim.context.getState(getEnergy=True, groups={0}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        ctx_rec.setPositions(pos_arr_nm[rec_indices] * unit.nanometer)
        e_r = ctx_rec.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        ctx_lig.setPositions(pos_arr_nm[lig_indices] * unit.nanometer)
        e_l = ctx_lig.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        dg = float(e_c - e_r - e_l)

        min_mg_a: float | None = None
        if mg_indices and target_p_indices:
            mg_pts = pos_arr_nm[mg_indices] * 10.0
            tp_pts = pos_arr_nm[target_p_indices] * 10.0
            dmat = np.sqrt(np.sum((mg_pts[:, None, :] - tp_pts[None, :, :]) ** 2, axis=-1))
            min_mg_a = float(np.min(dmat))

        his1_tmd_a: float | None = None
        if his1_heavy_indices and tmd_core_heavy_indices:
            h1_pts = pos_arr_nm[his1_heavy_indices] * 10.0
            tmd_pts = pos_arr_nm[tmd_core_heavy_indices] * 10.0
            dmat2 = np.sqrt(np.sum((h1_pts[:, None, :] - tmd_pts[None, :, :]) ** 2, axis=-1))
            his1_tmd_a = float(np.min(dmat2))
        return dg, min_mg_a, his1_tmd_a

    # Post-minimization (0 K) single-point MM/GBSA
    st_min = sim.context.getState(getPositions=True)
    pos_min_nm = st_min.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    dg_min_0k, mg_min_0k, his1_min_0k = _eval_dg_and_geom(pos_min_nm)

    # 300 K thermal equilibration + multi-frame MD sampling
    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, int(seed))
    sim.step(int(equil_steps))

    dg_frames: list[float] = []
    mg_frames: list[float] = []
    his1_frames: list[float] = []
    lig_heavy_local = [i for i in lig_indices if atoms_all[i].element is not None and atoms_all[i].element.symbol != "H"]
    lig_traj: list[Any] = []

    for _ in range(int(prod_frames)):
        sim.step(int(steps_per_frame))
        st_f = sim.context.getState(getPositions=True)
        p_nm = st_f.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        dg_f, mg_f, h1_f = _eval_dg_and_geom(p_nm)
        dg_frames.append(dg_f)
        if mg_f is not None:
            mg_frames.append(mg_f)
        if h1_f is not None:
            his1_frames.append(h1_f)
        lig_traj.append(p_nm[lig_heavy_local] * 10.0)

    del ctx_rec, ctx_lig, int_rec, int_lig

    dg_mean = float(np.mean(dg_frames))
    dg_std = float(np.std(dg_frames, ddof=1)) if len(dg_frames) > 1 else 0.0
    dg_sem = dg_std / math.sqrt(len(dg_frames)) if len(dg_frames) > 1 else 0.0

    lig_stack = np.stack(lig_traj, axis=0)  # (F, N_lig_heavy, 3)
    lig_mean_pos = np.mean(lig_stack, axis=0, keepdims=True)
    target_rmsf_a = float(np.sqrt(np.mean(np.sum((lig_stack - lig_mean_pos) ** 2, axis=-1))))

    out_dict: dict[str, Any] = {
        "status": "ok",
        "engine": "OpenMM_300K_MD_MMGBSA",
        "openmm_version": str(mm.__version__),
        "platform": plat_name,
        "forcefield": "amber14-all.xml + amber14/tip3p.xml + implicit/obc2.xml",
        "temperature_k": 300.0,
        "seed": seed,
        "equil_ps": round(equil_steps * dt_ps, 2),
        "prod_ps": round(prod_frames * steps_per_frame * dt_ps, 2),
        "n_frames_sampled": len(dg_frames),
        "active_shell_unrestrained_a": active_shell_a,
        "n_outer_ca_restrained": n_outer_restrained,
        "input_cif_sha256": _sha256_file(in_p),
        "dg_bind_minimized_0k_kcal_mol": round(dg_min_0k, 2),
        "dg_bind_300k_mean_kcal_mol": round(dg_mean, 2),
        "dg_bind_300k_std_kcal_mol": round(dg_std, 2),
        "dg_bind_300k_sem_kcal_mol": round(dg_sem, 2),
        "min_mg_target_p_0k_a": round(mg_min_0k, 2) if mg_min_0k is not None else None,
        "min_mg_target_p_300k_mean_a": round(float(np.mean(mg_frames)), 2) if mg_frames else None,
        "target_mrna_rmsf_300k_a": round(target_rmsf_a, 3),
        "elapsed_s": round(time.time() - t0, 2),
    }
    if aib_pos2_on_ligand:
        out_dict["aib2_sites_applied"] = aib_applied_cplx
        out_dict["aib2_charge_drift_e"] = round(aib_q_drift, 8)
    if his1_min_0k is not None:
        out_dict["his1_to_tmd_0k_a"] = round(his1_min_0k, 3)
        out_dict["his1_to_tmd_300k_mean_a"] = round(float(np.mean(his1_frames)), 3)
        out_dict["peptide_heavy_rmsf_300k_a"] = round(target_rmsf_a, 3)
    return out_dict


def run_ago2_md_mmgbsa_via_openmm(
    input_cif: Path,
    *,
    openmm_python: Path | str | None = None,
    target_chain_id: str = "T",
    equil_steps: int = 750,
    prod_frames: int = 12,
    steps_per_frame: int = 200,
    seed: int = 42,
    aib_pos2_on_ligand: bool = False,
) -> dict[str, Any]:
    """Execute seeded 300 K active-site MD + multi-frame MM/GBSA (in-process or via external OpenMM venv)."""
    py_bin = resolve_openmm_python(openmm_python)
    if py_bin is None:
        return {"status": "openmm_not_installed"}
    in_p = Path(input_cif).resolve()

    if py_bin.resolve() == Path(sys.executable).resolve():
        return run_ago2_md_mmgbsa_in_process(
            in_p,
            target_chain_id=target_chain_id,
            equil_steps=equil_steps,
            prod_frames=prod_frames,
            steps_per_frame=steps_per_frame,
            seed=seed,
            aib_pos2_on_ligand=aib_pos2_on_ligand,
        )

    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    repo_py = str(Path(__file__).resolve().parents[1])
    env["PYTHONPATH"] = f"{repo_py}{os.pathsep}{env.get('PYTHONPATH', '')}".rstrip(os.pathsep)
    cmd = [
        str(py_bin),
        "-m",
        "craftbio_struct.md_mmgbsa_ddg",
        "--in-cif",
        str(in_p),
        "--target-chain",
        str(target_chain_id),
        "--equil-steps",
        str(equil_steps),
        "--prod-frames",
        str(prod_frames),
        "--steps-per-frame",
        str(steps_per_frame),
        "--seed",
        str(seed),
    ]
    if aib_pos2_on_ligand:
        cmd.append("--aib2")
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"OpenMM 300K MD MM/GBSA failed: {proc.stderr or proc.stdout}")
    return json.loads(proc.stdout)


def build_md_mmgbsa_allele_selectivity_dossier(
    pairs: list[dict[str, Any]],
    *,
    ingested_dir: Path | None = None,
    date: str = "2026-12-27T12:20:00Z",
) -> dict[str, Any]:
    """Emit SHA-256 verified ContractEnvelope, report, and ledger for 300 K MD multi-frame ΔΔG_MM/GBSA pairs."""
    out_dir = ingested_dir or (default_cofold_g5_dir() / "ingested")
    out_dir.mkdir(parents=True, exist_ok=True)

    payload: dict[str, Any] = {
        "schema_version": "craftbio-g5-md-mmgbsa-allele-ddg/1.0",
        "generated_at": date,
        "synthetic_pilot": False,
        "methodological_disclosure": (
            "End-point single-trajectory multi-frame Amber14 + OBC2 MM/GBSA sampled across 300 K Langevin MD "
            "(100% unrestrained active-site RNA + 2x Mg2+ + 12 A AGO2 shell; outer boundary restraint excluded via Force Group 1). "
            "Provides physical kcal/mol ranking where static Boltz-2 ipTM saturates, but omits explicit-water reorganization "
            "and conformational entropy (-TΔS) captured by explicit-solvent alchemical FEP (~2-4 kcal/mol vs ~1 kcal/mol RMSE)."
        ),
        "allele_pairs": pairs,
        "summary": {
            "n_allele_pairs_evaluated": len(pairs),
            "n_md_trajectories_run": len(pairs) * 2,
            "n_pairs_favoring_mutant_300k": sum(1 for p in pairs if float(p["ddg_wt_minus_mut_300k_kcal_mol"]) > 0.0),
            "unconditional_pass_issued": False,
        },
    }
    payload_sha = canonical_sha256_hex(payload)

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "gate_decision",
        "envelope_id": f"ENV-G5-MD-MMGBSA-{payload_sha[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_struct.md_mmgbsa_ddg",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": sorted({str(p["indication"]) for p in pairs}),
            "human_targets": sorted({str(p["human_target"]) for p in pairs}),
            "modalities": sorted({str(p["modality"]) for p in pairs}),
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": "300 K OpenMM Amber14+OBC2 active-site MD & multi-frame MM/GBSA on paired mutant vs WT AGO2 complexes",
            "url_or_path": "structure/cofold_g5/ingested/g5_md_mmgbsa_allele_selectivity_dossier.json",
            "version": "1.0.0",
            "sha256": payload_sha,
            "date": date,
        },
        "evidence_type": "predicted",
        "payload": payload,
        "uncertainty": {
            "level": "moderate",
            "summary": payload["methodological_disclosure"],
            "applicability_domain_status": "borderline",
        },
        "calibration_status": "uncalibrated_pending_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "300 K implicit-solvent MD MM/GBSA free-energy ranking (`synthetic_pilot=False`): strictly `predicted` (`uncalibrated_pending_wp02`), never replaces explicit-water alchemical FEP or Gate G7 cellular IC50 selectivity assays.",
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
        raise ValueError(f"MD MM/GBSA ContractEnvelope invalid: {vrep['errors']}")

    (out_dir / "g5_md_mmgbsa_allele_selectivity_dossier.json").write_text(
        json.dumps(envelope, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    lines = [
        "# Gate G5 — Dinámica Molecular a 300 K (`OpenMM` GPU) y $\\Delta\\Delta G_{\\text{MM/GBSA}}$ Multi-Frame de Selectividad Alélica",
        "",
        (
            f"> **Física 300 K *clean-room* (`synthetic_pilot=False`, `seed=42`, `Amber14 + OBC2`):** "
            f"`{len(pairs) * 2}` trayectorias MD en sitio activo flexible (`12 Å` sin restricciones alrededor de ARN + `2× Mg²⁺`), "
            f"midiendo $\\Delta\\Delta G_{{\\text{{MM/GBSA}}}}(\\text{{WT}} - \\text{{Mut}})$ en `kcal/mol` donde `ipTM` estático se satura. **0 `pass` incondicionales.**"
        ),
        "",
        "| Par terapéutico (Mutante vs WT sano) | Diana / Ind. | $\\Delta G_{\\text{Mut}}$ 300 K (kcal/mol) | $\\Delta G_{\\text{WT}}$ 300 K (kcal/mol) | **$\\Delta\\Delta G$ (WT−Mut)** | `<Mg²⁺–P>` 300 K (Mut vs WT) | RMSF ARNm (Mut vs WT) |",
        "|---|---|---:|---:|---:|---|---|",
    ]
    for p in pairs:
        m, w = p["mutant_md"], p["wt_control_md"]
        lines.append(
            f"| `{p['pair_id']}` ({p['mismatch_description']}) | `{p['human_target']}` / `{p['indication']}` | "
            f"`{m['dg_bind_300k_mean_kcal_mol']:.2f} ± {m['dg_bind_300k_sem_kcal_mol']:.2f}` | "
            f"`{w['dg_bind_300k_mean_kcal_mol']:.2f} ± {w['dg_bind_300k_sem_kcal_mol']:.2f}` | "
            f"**`{p['ddg_wt_minus_mut_300k_kcal_mol']:+.2f} ± {p['ddg_sem_kcal_mol']:.2f}`** | "
            f"`{m['min_mg_target_p_300k_mean_a']} vs {w['min_mg_target_p_300k_mean_a']} Å` | "
            f"`{m['target_mrna_rmsf_300k_a']} vs {w['target_mrna_rmsf_300k_a']} Å` |"
        )
    (out_dir / "g5_md_mmgbsa_allele_selectivity_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")

    ledger_p = out_dir / "g5_md_mmgbsa_allele_selectivity_ledger.jsonl"
    if ledger_p.exists():
        ledger_p.unlink()
    al = load_allowlist()
    for p in pairs:
        ddg = float(p["ddg_wt_minus_mut_300k_kcal_mol"])
        ev = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"EV-G5-MD-DDG-{p['pair_id']}",
            "indication": p["indication"],
            "human_target": p["human_target"],
            "type": "predicted",
            "value": round(ddg, 3),
            "unit": "ddg_mmgbsa_wt_minus_mut_kcal_mol",
            "source": f"300 K OpenMM Amber14+OBC2 active-site MD MM/GBSA ({p['pair_id']})",
            "tool": f"openmm=={p['mutant_md']['openmm_version']}",
            "tool_version": str(p["mutant_md"]["openmm_version"]),
            "sha256": payload_sha,
            "date": date,
            "interpretation": (
                f"300 K multi-frame MM/GBSA ΔΔG(WT-Mut)={ddg:+.2f} ± {p['ddg_sem_kcal_mol']:.2f} kcal/mol "
                f"(Mut ΔG={p['mutant_md']['dg_bind_300k_mean_kcal_mol']:.2f}, WT ΔG={p['wt_control_md']['dg_bind_300k_mean_kcal_mol']:.2f}; "
                f"<Mg-P> 300K: {p['mutant_md']['min_mg_target_p_300k_mean_a']} vs {p['wt_control_md']['min_mg_target_p_300k_mean_a']} A)."
            ),
            "model_card_ref": "MC-WP12-STRUCT-G5",
            "gate_ref": "G5",
            "is_negative_result": ddg <= 0.0,
            "provenance_author": "CraftBio 300K OpenMM MD MM/GBSA",
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"G5-MD-DDG-{p['pair_id']}",
            entity_type="EvidenceItem",
            payload=ev,
            author="CraftBio 300K OpenMM MD MM/GBSA",
            date=date,
            source=f"g5_md_mmgbsa:{p['pair_id']}",
            allowlist=al,
        )
    return envelope


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run 300 K OpenMM active-site MD & multi-frame MM/GBSA")
    parser.add_argument("--in-cif", required=True, type=Path)
    parser.add_argument("--target-chain", default="T", type=str)
    parser.add_argument("--equil-steps", type=int, default=750)
    parser.add_argument("--prod-frames", type=int, default=12)
    parser.add_argument("--steps-per-frame", type=int, default=200)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--aib2", action="store_true")
    args = parser.parse_args(argv)
    res = run_ago2_md_mmgbsa_in_process(
        args.in_cif,
        target_chain_id=args.target_chain,
        equil_steps=args.equil_steps,
        prod_frames=args.prod_frames,
        steps_per_frame=args.steps_per_frame,
        seed=args.seed,
        aib_pos2_on_ligand=bool(args.aib2),
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
