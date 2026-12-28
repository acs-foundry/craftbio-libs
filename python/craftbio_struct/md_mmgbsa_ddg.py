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


def run_ago2_md_mmgbsa_in_process(
    input_cif: Path,
    *,
    target_chain_id: str = "T",
    equil_steps: int = 750,
    prod_frames: int = 12,
    steps_per_frame: int = 200,
    active_shell_a: float = 12.0,
    seed: int = 42,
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

    # Build Complex System (all physical forces in Force Group 0)
    sys_cplx = ff.createSystem(
        modeller.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=app.HBonds,
    )
    for fi in range(sys_cplx.getNumForces()):
        sys_cplx.getForce(fi).setForceGroup(0)

    atoms_all = list(modeller.topology.atoms())
    pos0_nm = np.array([p.value_in_unit(unit.nanometer) for p in modeller.positions], dtype=float)

    # Partition indices into Receptor (AGO2 + Guide + Mg2+) vs Ligand (Target mRNA chain T)
    rec_indices: list[int] = []
    lig_indices: list[int] = []
    rna_mg_indices: list[int] = []
    mg_indices: list[int] = []
    target_p_indices: list[int] = []

    for a in atoms_all:
        cid = a.residue.chain.id
        if cid == target_chain_id:
            lig_indices.append(a.index)
            if a.name == "P":
                target_p_indices.append(a.index)
        else:
            rec_indices.append(a.index)
        if cid != "A":
            rna_mg_indices.append(a.index)
        if a.residue.name.strip() == "MG":
            mg_indices.append(a.index)

    if not lig_indices or not rec_indices:
        raise ValueError(f"Invalid receptor/target split for target_chain_id={target_chain_id!r}")

    # Outer boundary Cα restraint (> active_shell_a from RNA/Mg2+) in Force Group 1 (excluded from ΔG_bind!)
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

    # Build isolated Receptor (delete target chain) & isolated Target (delete non-target chains) Systems
    mod_rec = app.Modeller(modeller.topology, modeller.positions)
    mod_rec.delete([c for c in mod_rec.topology.chains() if c.id == target_chain_id])
    sys_rec = ff.createSystem(
        mod_rec.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=app.HBonds,
    )

    mod_lig = app.Modeller(modeller.topology, modeller.positions)
    mod_lig.delete([c for c in mod_lig.topology.chains() if c.id != target_chain_id])
    sys_lig = ff.createSystem(
        mod_lig.topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=app.HBonds,
    )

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

    integrator = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 2.0 / unit.picosecond, 0.002 * unit.picoseconds)
    integrator.setRandomNumberSeed(int(seed))
    sim = app.Simulation(modeller.topology, sys_cplx, integrator, plat)
    sim.context.setPositions(modeller.positions)
    sim.minimizeEnergy(maxIterations=250)

    int_rec = mm.VerletIntegrator(0.001 * unit.picoseconds)
    ctx_rec = mm.Context(sys_rec, int_rec, plat)
    int_lig = mm.VerletIntegrator(0.001 * unit.picoseconds)
    ctx_lig = mm.Context(sys_lig, int_lig, plat)

    def _eval_dg_and_mg(pos_arr_nm: Any) -> tuple[float, float | None]:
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
        return dg, min_mg_a

    # Post-minimization (0 K) single-point MM/GBSA
    st_min = sim.context.getState(getPositions=True)
    pos_min_nm = st_min.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
    dg_min_0k, mg_min_0k = _eval_dg_and_mg(pos_min_nm)

    # 300 K thermal equilibration + multi-frame MD sampling
    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, int(seed))
    sim.step(int(equil_steps))

    dg_frames: list[float] = []
    mg_frames: list[float] = []
    lig_heavy_local = [i for i in lig_indices if atoms_all[i].element is not None and atoms_all[i].element.symbol != "H"]
    lig_traj: list[Any] = []

    for _ in range(int(prod_frames)):
        sim.step(int(steps_per_frame))
        st_f = sim.context.getState(getPositions=True)
        p_nm = st_f.getPositions(asNumpy=True).value_in_unit(unit.nanometer)
        dg_f, mg_f = _eval_dg_and_mg(p_nm)
        dg_frames.append(dg_f)
        if mg_f is not None:
            mg_frames.append(mg_f)
        lig_traj.append(p_nm[lig_heavy_local] * 10.0)

    del ctx_rec, ctx_lig, int_rec, int_lig

    dg_mean = float(np.mean(dg_frames))
    dg_std = float(np.std(dg_frames, ddof=1)) if len(dg_frames) > 1 else 0.0
    dg_sem = dg_std / math.sqrt(len(dg_frames)) if len(dg_frames) > 1 else 0.0

    lig_stack = np.stack(lig_traj, axis=0)  # (F, N_lig_heavy, 3)
    lig_mean_pos = np.mean(lig_stack, axis=0, keepdims=True)
    target_rmsf_a = float(np.sqrt(np.mean(np.sum((lig_stack - lig_mean_pos) ** 2, axis=-1))))

    return {
        "status": "ok",
        "engine": "OpenMM_300K_MD_MMGBSA",
        "openmm_version": str(mm.__version__),
        "platform": plat_name,
        "forcefield": "amber14-all.xml + amber14/tip3p.xml + implicit/obc2.xml",
        "temperature_k": 300.0,
        "seed": seed,
        "equil_ps": round(equil_steps * 0.002, 2),
        "prod_ps": round(prod_frames * steps_per_frame * 0.002, 2),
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


def run_ago2_md_mmgbsa_via_openmm(
    input_cif: Path,
    *,
    openmm_python: Path | str | None = None,
    equil_steps: int = 750,
    prod_frames: int = 12,
    steps_per_frame: int = 200,
    seed: int = 42,
) -> dict[str, Any]:
    """Execute seeded 300 K active-site MD + multi-frame MM/GBSA (in-process or via external OpenMM venv)."""
    py_bin = resolve_openmm_python(openmm_python)
    if py_bin is None:
        return {"status": "openmm_not_installed"}
    in_p = Path(input_cif).resolve()

    if py_bin.resolve() == Path(sys.executable).resolve():
        return run_ago2_md_mmgbsa_in_process(
            in_p, equil_steps=equil_steps, prod_frames=prod_frames, steps_per_frame=steps_per_frame, seed=seed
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
        "--equil-steps",
        str(equil_steps),
        "--prod-frames",
        str(prod_frames),
        "--steps-per-frame",
        str(steps_per_frame),
        "--seed",
        str(seed),
    ]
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
    parser.add_argument("--equil-steps", type=int, default=750)
    parser.add_argument("--prod-frames", type=int, default=12)
    parser.add_argument("--steps-per-frame", type=int, default=200)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args(argv)
    res = run_ago2_md_mmgbsa_in_process(
        args.in_cif,
        equil_steps=args.equil_steps,
        prod_frames=args.prod_frames,
        steps_per_frame=args.steps_per_frame,
        seed=args.seed,
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
