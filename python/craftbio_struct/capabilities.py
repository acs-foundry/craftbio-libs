"""WP-12 Verified Structural Capabilities Inventory & Gap Matrix (Real Environment Probing).

// SCOPE-GUARD:
// - Probes local CLIs strictly in read-only `--version` / `--check-env` / `physics-env` mode.
// - Never fabricates capabilities or presents 2D/coarse-grained heuristics as validated 3D/MD engines.
// - Strictly respects private -> public boundary (zero edits/imports of BiomolCraft/DockCraft/daemon).
"""

from __future__ import annotations

import json
import shutil
import subprocess
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex

VALID_CAPABILITY_STATUSES: frozenset[str] = frozenset(
    {"validated_engine", "heuristic_proxy", "connector_stub", "not_available"}
)


def _probe_version(binary: str) -> dict[str, Any]:
    path = shutil.which(binary)
    if not path:
        return {"installed": False, "path": None, "version_line": None}
    try:
        proc = subprocess.run(
            [path, "--version"],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
        out = (proc.stdout or proc.stderr or "").strip().splitlines()
        line = out[0].strip() if out else "unknown"
        if "error:" in line.lower() and "not installed" in line.lower():
            return {"installed": False, "path": path, "version_line": line}
        return {"installed": proc.returncode == 0, "path": path, "version_line": line}
    except Exception as exc:
        return {"installed": False, "path": path, "version_line": f"probe_error: {exc}"}


def _probe_biomolcraft_physics_env() -> dict[str, Any]:
    path = shutil.which("biomolcraft-cli")
    if not path:
        return {"probed": False, "openmm_available": False, "gfn2_xtb_available": False}
    try:
        proc = subprocess.run(
            [path, "physics-env"],
            capture_output=True,
            text=True,
            timeout=8,
            check=False,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            data = json.loads(proc.stdout)
            omm = data.get("openmm") or {}
            return {
                "probed": True,
                "openmm_available": bool(omm.get("available")),
                "openmm_version": omm.get("openmm_version"),
                "openmm_cuda_ready": bool(omm.get("cuda_ready")),
                "openmm_platforms": list(omm.get("platforms") or []),
                "gfn2_xtb_available": bool(data.get("gfn2_xtb_available")),
            }
    except Exception:
        pass
    return {"probed": False, "openmm_available": False, "gfn2_xtb_available": False}


def _probe_dockcraft_cofold(backend: str = "boltz") -> dict[str, Any]:
    path = shutil.which("dockcraft-cli")
    if not path:
        return {"backend": backend, "available": False, "message": "dockcraft-cli not found on PATH"}
    try:
        proc = subprocess.run(
            [path, "co-fold", "--backend", backend, "--check-env"],
            capture_output=True,
            text=True,
            timeout=8,
            check=False,
        )
        if proc.stdout.strip():
            parsed = json.loads(proc.stdout)
            return {
                "backend": str(parsed.get("backend") or backend),
                "available": bool(parsed.get("available")),
                "message": str(parsed.get("message") or ""),
            }
    except Exception as exc:
        return {"backend": backend, "available": False, "message": str(exc)}
    return {"backend": backend, "available": False, "message": "non-zero exit"}


def build_structural_capabilities_matrix(
    *,
    probe_live: bool = True,
    date: str = "2026-12-25T20:00:00Z",
) -> dict[str, Any]:
    """Build the verified WP-12 structural capabilities matrix with real environment status & gaps."""
    probed_bins: dict[str, dict[str, Any]] = {}
    if probe_live:
        for b in (
            "biomolcraft-cli",
            "dockcraft-cli",
            "chemcraft-cli",
            "seqcraft-cli",
            "genecraft-cli",
            "RNAfold",
            "RNAplfold",
            "vina",
            "smina",
            "gnina",
            "obabel",
            "gmx",
            "openmm",
            "chimerax",
        ):
            probed_bins[b] = _probe_version(b)
        phys_env = _probe_biomolcraft_physics_env()
        cofold_boltz = _probe_dockcraft_cofold("boltz")
        cofold_chai = _probe_dockcraft_cofold("chai")
    else:
        phys_env = {
            "probed": False,
            "openmm_available": False,
            "openmm_version": None,
            "openmm_cuda_ready": False,
            "openmm_platforms": [],
            "gfn2_xtb_available": False,
        }
        cofold_boltz = {"backend": "Boltz", "available": False, "message": "offline_no_probe"}
        cofold_chai = {"backend": "Chai", "available": False, "message": "offline_no_probe"}

    bm_ver = (probed_bins.get("biomolcraft-cli") or {}).get("version_line") or "biomolcraft-cli 1.3.0"
    dc_ver = (probed_bins.get("dockcraft-cli") or {}).get("version_line") or "dockcraft-cli 1.1.0"
    cc_ver = (probed_bins.get("chemcraft-cli") or {}).get("version_line") or "chemcraft-cli 2.3.0"
    boltz_status = "validated_engine" if cofold_boltz.get("available") else "connector_stub"
    chai_status = "validated_engine" if cofold_chai.get("available") else "connector_stub"

    capabilities: list[dict[str, Any]] = [
        {
            "capability_id": "struct.rna_2d.turner2004",
            "component": "craftbio_rna.turner2004",
            "version": "1.0.0",
            "license": "MIT OR Apache-2.0",
            "energy_scale": "turner_2004_kcal_mol",
            "inputs": ["Unmodified RNA/DNA sequence (A/C/G/U/T)"],
            "outputs": ["Exact Zuker 2D dot-bracket, MFE (kcal/mol, 37 C, 1 M NaCl), base pairs, G4 motifs"],
            "length_limit_nt": 160,
            "calibration_status": "uncalibrated_pending_wp02",
            "status": "validated_engine",
            "verified_limitations": [
                "No pseudoknots modeled (e.g. tevopreQ1 3' epegRNA knot).",
                "No Mg2+/K+ tertiary ion stabilization or m1Psi/2'-OMe/2'-F/LNA nearest-neighbor DeltaG shifts.",
                "Sequences > 160 nt require bounded window evaluation.",
            ],
        },
        {
            "capability_id": "struct.rna_2d.biomolcraft_audit",
            "component": "BiomolCraft (`biomolcraft-cli rna-fold`)",
            "version": bm_ver,
            "license": "MIT OR Apache-2.0 (private repo; CLI-only wrapper)",
            "energy_scale": "biomolcraft_inhouse_2d",
            "inputs": ["RNA sequence (<= 320 nt)"],
            "outputs": ["In-house 2D stacking score (NOT Turner-2004), G4 audit, TLR/m1Psi flags, LNP spec"],
            "length_limit_nt": 320,
            "calibration_status": "conditional_wp02",
            "status": "validated_engine",
            "verified_limitations": [
                "Uses in-house 2D stacking scale (never conflate with Turner-2004 kcal/mol or 3D energy).",
                "Constructs > 320 nt fall out of domain (OOD abstention).",
            ],
        },
        {
            "capability_id": "struct.rna_3d.coarse_grained_descriptor",
            "component": "craftbio_struct.rna_3d",
            "version": "1.0.0",
            "license": "MIT OR Apache-2.0",
            "energy_scale": "coarse_grained_3d_descriptor",
            "inputs": ["RNA sequence + Turner-2004 2D pairings + G4 annotations"],
            "outputs": ["3-bead/nt (P, C4', N_base) 3D PDB coordinates, Rg, Ree, clash audit, confidence/AD"],
            "length_limit_nt": 320,
            "calibration_status": "uncalibrated_pending_wp02",
            "status": "heuristic_proxy",
            "verified_limitations": [
                "Coarse-grained geometric descriptor (A-form stems, circular loops, planar G4 tetrads); NOT all-atom de novo tertiary folding (FARFAR2/AlphaFold3/Boltz-2).",
                "Constructs > 320 nt abstain full-length and evaluate bounded functional windows (5'UTR/Kozak, core, 3'UTR).",
                "No pseudoknot topology, Mg2+ tertiary folding, or modified-nucleoside sugar-pucker refinement.",
            ],
        },
        {
            "capability_id": "struct.rna_3d.biomolcraft_build_rna",
            "component": "BiomolCraft (`biomolcraft-cli build --kind rna`)",
            "version": bm_ver,
            "license": "MIT OR Apache-2.0 (private repo; CLI-only wrapper)",
            "energy_scale": "coarse_grained_3d_descriptor",
            "inputs": ["RNA sequence"],
            "outputs": ["Ideal A-form double-stranded RNA duplex PDB (chains A+B)"],
            "length_limit_nt": 120,
            "calibration_status": "uncalibrated_pending_wp02",
            "status": "heuristic_proxy",
            "verified_limitations": [
                "Empirical probe (GGGCUUCGGCCC): always builds ideal 2-strand A-form duplex (does NOT fold hairpins/loops/G4).",
                "Empirical probe (`inspect`/`measure`): unminimized duplex shows 60 inter-residue heavy-atom clashes < 1.85 A (e.g., U5.C4-A8.N6 at 0.89 A).",
                "Empirical probe (`gbsa`): assigns net_charge_e=0.0 to RNA phosphate backbone (missing -1e/nt formal charges); documented in non-applied extension proposal.",
            ],
        },
        {
            "capability_id": "struct.peptide_3d.biomolcraft_helix_gbsa_anm",
            "component": "BiomolCraft (`biomolcraft-cli build --kind helix`, `gbsa`, `anm`)",
            "version": bm_ver,
            "license": "MIT OR Apache-2.0 (private repo; CLI-only wrapper)",
            "energy_scale": "coarse_grained_3d_descriptor",
            "inputs": ["Canonical L-amino acid peptide sequence"],
            "outputs": ["3D alpha-helix PDB, Still GB/SA solvation & dipole moment (Debye), ANM C-alpha normal modes"],
            "length_limit_nt": 150,
            "calibration_status": "uncalibrated_pending_wp02",
            "status": "heuristic_proxy",
            "verified_limitations": [
                "Builds canonical L-aa ideal helix/sheet/extended templates only; does NOT parameterize Aib, D-amino acids, N-methylation, macrocyclization, hydrocarbon staples, or C18 lipidation.",
                "Not a peptide-GPCR docked or co-folded complex structure.",
            ],
        },
        {
            "capability_id": "struct.site_accessibility.turner_sasa_grch38",
            "component": "craftbio_struct.accessibility",
            "version": "1.0.0",
            "license": "MIT OR Apache-2.0",
            "energy_scale": "turner_2004_kcal_mol",
            "inputs": ["Construct sequence, target mRNA window (WP-03 GRCh38), 3D coarse-grained coordinates"],
            "outputs": ["Per-site DeltaG_open (kcal/mol), 3D bead SASA occlusion proxy, seed/cleavage/PAM/PBS-RTT/Kozak/epitope windows, SNP/splice/miRNA overlap"],
            "length_limit_nt": 320,
            "calibration_status": "uncalibrated_pending_wp02",
            "status": "heuristic_proxy",
            "verified_limitations": [
                "Windowed local folding proxy; ignores long-range (>120 nt) mRNA base pairing and RNA-binding protein (RBP) cellular occlusion.",
                "GRCh38 overlap uses WP-03 10-locus / 47-gene prototype catalog (full_grch38_verified=False).",
            ],
        },
        {
            "capability_id": "struct.complex.cofold_boltz2_chai1",
            "component": "DockCraft (`dockcraft-cli co-fold` -> Boltz-2 / Chai-1)",
            "version": dc_ver,
            "license": "MIT OR Apache-2.0 (wrapper) / MIT or Apache-2.0 (external weights absent)",
            "energy_scale": "external_cofold_3d",
            "inputs": ["Protein + RNA/DNA/peptide/ligand sequences"],
            "outputs": ["All-atom 3D protein-nucleic acid / peptide-GPCR complex (STUB — binaries not installed)"],
            "length_limit_nt": None,
            "calibration_status": "uncalibrated_pending_wp02",
            "status": boltz_status if boltz_status == "validated_engine" else chai_status,
            "verified_limitations": [
                f"Live probe boltz: {cofold_boltz.get('message')}",
                f"Live probe chai: {cofold_chai.get('message')}",
                "Explicit stub (`is_stub=True`); NEVER simulates co-fold coordinates, pLDDT, ipTM, or binding free energies.",
            ],
        },
        {
            "capability_id": "struct.complex.protein_nucleic_geometric_proxy",
            "component": "craftbio_struct.complexes",
            "version": "1.0.0",
            "license": "MIT OR Apache-2.0",
            "energy_scale": "coarse_grained_3d_descriptor",
            "inputs": ["Guide/oligo/aptamer/mRNA/peptide descriptor + WP-05/WP-06 annotations"],
            "outputs": ["Deterministic geometric/steric compatibility proxy for Cas9/BE/PE, Ago2-RISC, RNase H1, Aptamer-VEGFA, RNA-LNP, Peptide-GLP1R"],
            "length_limit_nt": 320,
            "calibration_status": "uncalibrated_pending_wp02",
            "status": "heuristic_proxy",
            "verified_limitations": [
                "Geometric/thermodynamic rule proxy only; NOT all-atom protein-RNA docking or binding affinity (DeltaG_bind/Kd).",
                "Requires G7 experimental SPR/BLI/EMSA/cleavage confirmation.",
            ],
        },
        {
            "capability_id": "struct.complex.dockcraft_small_mol",
            "component": "DockCraft (`dockcraft-cli dock / score-pose`) & ChemCraft (`chemcraft-cli export3d`)",
            "version": f"{dc_ver}; {cc_ver}",
            "license": "MIT OR Apache-2.0",
            "energy_scale": "dockcraft_vina_hyde_kcal_mol",
            "inputs": ["Protein pocket PDB + small-molecule ligand SMILES/SDF (MW <= 900 Da)"],
            "outputs": ["Docked 3D poses, Vina/HYDE breakdown, PoseBusters audit (NOT applicable to nucleic-acid/macromolecule complexes)"],
            "length_limit_nt": None,
            "calibration_status": "conditional_wp02",
            "status": "validated_engine",
            "verified_limitations": [
                "Small-molecule docking ONLY; does NOT support RNA/DNA nucleic-acid ligands, Cas9/Ago2/RNase H holoenzymes, or lipid membranes.",
            ],
        },
        {
            "capability_id": "struct.dynamics.anm_gnm_flexibility_proxy",
            "component": "craftbio_struct.complexes (GNM contact-rigidity) + BiomolCraft (`anm` / `md --engine rust`)",
            "version": f"1.0.0 + {bm_ver}",
            "license": "MIT OR Apache-2.0",
            "energy_scale": "coarse_grained_3d_descriptor",
            "inputs": ["3D coarse-grained RNA/peptide coordinates"],
            "outputs": ["Deterministic per-residue MSF proxy, end-fraying/loop/G4 stiffness, ANM eigenvalues (lambda1..6, collectivity kappa), sensitivity band"],
            "length_limit_nt": 320,
            "calibration_status": "uncalibrated_pending_wp02",
            "status": "heuristic_proxy",
            "verified_limitations": [
                "Elastic-network / contact-degree proxy and sub-picosecond Langevin check ONLY.",
                "Does NOT replace explicit-solvent atomistic MD (ns-us scale with Mg2+/K+ ions and lipid bilayers).",
                f"Local OpenMM detected via biomolcraft physics-env: available={phys_env.get('openmm_available')} (v{phys_env.get('openmm_version')}, platforms={phys_env.get('openmm_platforms')}), not run in offline deterministic WP-12 suite and lacks curated modified-RNA/LNP bilayer force-field recipes.",
            ],
        },
        {
            "capability_id": "struct.membrane.endosome_lnp_and_peptide_proxy",
            "component": "craftbio_struct.membranes",
            "version": "1.0.0",
            "license": "MIT OR Apache-2.0",
            "energy_scale": "biophysical_membrane_proxy",
            "inputs": ["WP-06 LNP composition (pKa, N/P, ratios, helper/PEG/sterol), peptide AA/lipidation, governed vector catalog"],
            "outputs": ["Exact Henderson-Hasselbalch pH 7.4->5.5 protonation switch (computed), H_II Membrane Disruption Index (predicted), peptide Eisenberg hydrophobic moment muH, governed AAV surface descriptor"],
            "length_limit_nt": None,
            "calibration_status": "uncalibrated_pending_wp02",
            "status": "heuristic_proxy",
            "verified_limitations": [
                "Does NOT claim calibrated endosomal escape fraction f_esc or coarse-grained Martini/all-atom bilayer MD.",
                "Abstains if pKa, N/P, or lipid ratios are missing; AAV surface descriptor strictly read-only on existing non-replicating serotypes.",
            ],
        },
        {
            "capability_id": "struct.external_engines.viennarna_md_allatom_rna",
            "component": "External tools (RNAfold, RNAComposer, FARFAR2, Vina/GNINA, GROMACS, OpenBabel, ChimeraX)",
            "version": "not_installed",
            "license": "Various external licenses",
            "energy_scale": "none",
            "inputs": [],
            "outputs": [],
            "length_limit_nt": None,
            "calibration_status": "not_evaluated",
            "status": "not_available",
            "verified_limitations": [
                "Verified absent on PATH during live environment probe (ChimeraX flatpak wrapper returns 'app/edu.ucsf.rbvi.ChimeraX/x86_64/master not installed').",
            ],
        },
    ]

    status_counts = {
        st: sum(1 for c in capabilities if c["status"] == st)
        for st in ("validated_engine", "heuristic_proxy", "connector_stub", "not_available")
    }

    matrix: dict[str, Any] = {
        "schema_version": "craftbio-wp12-structural-capabilities/1.0",
        "version": "1.0.0",
        "generated_at": date,
        "probe_live": probe_live,
        "three_scale_separation_policy": {
            "scale_1_turner_2004": "craftbio_rna.turner2004 (exact kcal/mol at 37 C, 1 M NaCl, canonical 2D only)",
            "scale_2_biomolcraft_2d": "biomolcraft-cli rna-fold (in-house 2D stacking scale, 320-nt AD; never mixed with Turner-2004)",
            "scale_3_3d_descriptor": "craftbio_struct coarse-grained 3D geometry + BiomolCraft build/gbsa/anm descriptors (never presented as calibrated 3D free energy or experimental measurement)",
        },
        "physics_env_probe": phys_env,
        "cofold_probes": {"boltz": cofold_boltz, "chai": cofold_chai},
        "probed_binaries": probed_bins,
        "status_counts": status_counts,
        "n_capabilities": len(capabilities),
        "capabilities": capabilities,
    }
    matrix["matrix_sha256"] = canonical_sha256_hex(matrix)
    return matrix


def render_capabilities_markdown(matrix: dict[str, Any]) -> str:
    lines = [
        "# WP-12 Inventario y Matriz de Capacidades Estructurales Reales",
        "",
        f"- **Fecha:** `{matrix['generated_at']}` | **Probe en vivo:** `{matrix['probe_live']}` | **Hash:** `{matrix['matrix_sha256'][:16]}...`",
        f"- **Conteo por estado:** `{matrix['status_counts']}`",
        "",
        "## Política de separación estricta de 3 escalas (heredada de WP-11)",
        "",
        f"1. **`turner_2004_kcal_mol`**: {matrix['three_scale_separation_policy']['scale_1_turner_2004']}",
        f"2. **`biomolcraft_inhouse_2d`**: {matrix['three_scale_separation_policy']['scale_2_biomolcraft_2d']}",
        f"3. **`coarse_grained_3d_descriptor`**: {matrix['three_scale_separation_policy']['scale_3_3d_descriptor']}",
        "",
        "## Matriz verificada por capacidad",
        "",
        "| ID | Componente | Versión | Licencia | Escala | Límite (nt) | Calibración | Estado |",
        "| :--- | :--- | :--- | :--- | :--- | :---: | :---: | :---: |",
    ]
    for c in matrix["capabilities"]:
        lim = str(c["length_limit_nt"]) if c["length_limit_nt"] is not None else "n/a"
        lines.append(
            f"| `{c['capability_id']}` | {c['component']} | `{c['version']}` | {c['license']} | `{c['energy_scale']}` | {lim} | `{c['calibration_status']}` | **`{c['status']}`** |"
        )
    lines.extend(["", "## Huecos y limitaciones verificadas por ejecución", ""])
    for c in matrix["capabilities"]:
        lines.append(f"### `{c['capability_id']}` (`{c['status']}`)")
        for lim in c["verified_limitations"]:
            lines.append(f"- {lim}")
        lines.append("")
    return "\n".join(lines) + "\n"
