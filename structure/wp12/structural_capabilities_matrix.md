# WP-12 Inventario y Matriz de Capacidades Estructurales Reales

- **Fecha:** `2026-12-25T20:00:00Z` | **Probe en vivo:** `True` | **Hash:** `e04d394c795939ad...`
- **Conteo por estado:** `{'validated_engine': 3, 'heuristic_proxy': 7, 'connector_stub': 1, 'not_available': 1}`

## Política de separación estricta de 3 escalas (heredada de WP-11)

1. **`turner_2004_kcal_mol`**: craftbio_rna.turner2004 (exact kcal/mol at 37 C, 1 M NaCl, canonical 2D only)
2. **`biomolcraft_inhouse_2d`**: biomolcraft-cli rna-fold (in-house 2D stacking scale, 320-nt AD; never mixed with Turner-2004)
3. **`coarse_grained_3d_descriptor`**: craftbio_struct coarse-grained 3D geometry + BiomolCraft build/gbsa/anm descriptors (never presented as calibrated 3D free energy or experimental measurement)

## Matriz verificada por capacidad

| ID | Componente | Versión | Licencia | Escala | Límite (nt) | Calibración | Estado |
| :--- | :--- | :--- | :--- | :--- | :---: | :---: | :---: |
| `struct.rna_2d.turner2004` | craftbio_rna.turner2004 | `1.0.0` | MIT OR Apache-2.0 | `turner_2004_kcal_mol` | 160 | `uncalibrated_pending_wp02` | **`validated_engine`** |
| `struct.rna_2d.biomolcraft_audit` | BiomolCraft (`biomolcraft-cli rna-fold`) | `biomolcraft-cli 1.3.0` | MIT OR Apache-2.0 (private repo; CLI-only wrapper) | `biomolcraft_inhouse_2d` | 320 | `conditional_wp02` | **`validated_engine`** |
| `struct.rna_3d.coarse_grained_descriptor` | craftbio_struct.rna_3d | `1.0.0` | MIT OR Apache-2.0 | `coarse_grained_3d_descriptor` | 320 | `uncalibrated_pending_wp02` | **`heuristic_proxy`** |
| `struct.rna_3d.biomolcraft_build_rna` | BiomolCraft (`biomolcraft-cli build --kind rna`) | `biomolcraft-cli 1.3.0` | MIT OR Apache-2.0 (private repo; CLI-only wrapper) | `coarse_grained_3d_descriptor` | 120 | `uncalibrated_pending_wp02` | **`heuristic_proxy`** |
| `struct.peptide_3d.biomolcraft_helix_gbsa_anm` | BiomolCraft (`biomolcraft-cli build --kind helix`, `gbsa`, `anm`) | `biomolcraft-cli 1.3.0` | MIT OR Apache-2.0 (private repo; CLI-only wrapper) | `coarse_grained_3d_descriptor` | 150 | `uncalibrated_pending_wp02` | **`heuristic_proxy`** |
| `struct.site_accessibility.turner_sasa_grch38` | craftbio_struct.accessibility | `1.0.0` | MIT OR Apache-2.0 | `turner_2004_kcal_mol` | 320 | `uncalibrated_pending_wp02` | **`heuristic_proxy`** |
| `struct.complex.cofold_boltz2_chai1` | DockCraft (`dockcraft-cli co-fold` -> Boltz-2 / Chai-1) | `dockcraft-cli 1.1.0` | MIT OR Apache-2.0 (wrapper) / MIT or Apache-2.0 (external weights absent) | `external_cofold_3d` | n/a | `uncalibrated_pending_wp02` | **`connector_stub`** |
| `struct.complex.protein_nucleic_geometric_proxy` | craftbio_struct.complexes | `1.0.0` | MIT OR Apache-2.0 | `coarse_grained_3d_descriptor` | 320 | `uncalibrated_pending_wp02` | **`heuristic_proxy`** |
| `struct.complex.dockcraft_small_mol` | DockCraft (`dockcraft-cli dock / score-pose`) & ChemCraft (`chemcraft-cli export3d`) | `dockcraft-cli 1.1.0; chemcraft-cli 2.3.0` | MIT OR Apache-2.0 | `dockcraft_vina_hyde_kcal_mol` | n/a | `conditional_wp02` | **`validated_engine`** |
| `struct.dynamics.anm_gnm_flexibility_proxy` | craftbio_struct.complexes (GNM contact-rigidity) + BiomolCraft (`anm` / `md --engine rust`) | `1.0.0 + biomolcraft-cli 1.3.0` | MIT OR Apache-2.0 | `coarse_grained_3d_descriptor` | 320 | `uncalibrated_pending_wp02` | **`heuristic_proxy`** |
| `struct.membrane.endosome_lnp_and_peptide_proxy` | craftbio_struct.membranes | `1.0.0` | MIT OR Apache-2.0 | `biophysical_membrane_proxy` | n/a | `uncalibrated_pending_wp02` | **`heuristic_proxy`** |
| `struct.external_engines.viennarna_md_allatom_rna` | External tools (RNAfold, RNAComposer, FARFAR2, Vina/GNINA, GROMACS, OpenBabel, ChimeraX) | `not_installed` | Various external licenses | `none` | n/a | `not_evaluated` | **`not_available`** |

## Huecos y limitaciones verificadas por ejecución

### `struct.rna_2d.turner2004` (`validated_engine`)
- No pseudoknots modeled (e.g. tevopreQ1 3' epegRNA knot).
- No Mg2+/K+ tertiary ion stabilization or m1Psi/2'-OMe/2'-F/LNA nearest-neighbor DeltaG shifts.
- Sequences > 160 nt require bounded window evaluation.

### `struct.rna_2d.biomolcraft_audit` (`validated_engine`)
- Uses in-house 2D stacking scale (never conflate with Turner-2004 kcal/mol or 3D energy).
- Constructs > 320 nt fall out of domain (OOD abstention).

### `struct.rna_3d.coarse_grained_descriptor` (`heuristic_proxy`)
- Coarse-grained geometric descriptor (A-form stems, circular loops, planar G4 tetrads); NOT all-atom de novo tertiary folding (FARFAR2/AlphaFold3/Boltz-2).
- Constructs > 320 nt abstain full-length and evaluate bounded functional windows (5'UTR/Kozak, core, 3'UTR).
- No pseudoknot topology, Mg2+ tertiary folding, or modified-nucleoside sugar-pucker refinement.

### `struct.rna_3d.biomolcraft_build_rna` (`heuristic_proxy`)
- Empirical probe (GGGCUUCGGCCC): always builds ideal 2-strand A-form duplex (does NOT fold hairpins/loops/G4).
- Empirical probe (`inspect`/`measure`): unminimized duplex shows 60 inter-residue heavy-atom clashes < 1.85 A (e.g., U5.C4-A8.N6 at 0.89 A).
- Empirical probe (`gbsa`): assigns net_charge_e=0.0 to RNA phosphate backbone (missing -1e/nt formal charges); documented in non-applied extension proposal.

### `struct.peptide_3d.biomolcraft_helix_gbsa_anm` (`heuristic_proxy`)
- Builds canonical L-aa ideal helix/sheet/extended templates only; does NOT parameterize Aib, D-amino acids, N-methylation, macrocyclization, hydrocarbon staples, or C18 lipidation.
- Not a peptide-GPCR docked or co-folded complex structure.

### `struct.site_accessibility.turner_sasa_grch38` (`heuristic_proxy`)
- Windowed local folding proxy; ignores long-range (>120 nt) mRNA base pairing and RNA-binding protein (RBP) cellular occlusion.
- GRCh38 overlap uses WP-03 10-locus / 47-gene prototype catalog (full_grch38_verified=False).

### `struct.complex.cofold_boltz2_chai1` (`connector_stub`)
- Live probe boltz: Opt-in boltz engine not installed (expected at CRAFT_DATA_DIR/envs/cofold/bin/boltz).
- Live probe chai: Opt-in chai engine not installed (expected at CRAFT_DATA_DIR/envs/cofold/bin/chai-lab).
- Explicit stub (`is_stub=True`); NEVER simulates co-fold coordinates, pLDDT, ipTM, or binding free energies.

### `struct.complex.protein_nucleic_geometric_proxy` (`heuristic_proxy`)
- Geometric/thermodynamic rule proxy only; NOT all-atom protein-RNA docking or binding affinity (DeltaG_bind/Kd).
- Requires G7 experimental SPR/BLI/EMSA/cleavage confirmation.

### `struct.complex.dockcraft_small_mol` (`validated_engine`)
- Small-molecule docking ONLY; does NOT support RNA/DNA nucleic-acid ligands, Cas9/Ago2/RNase H holoenzymes, or lipid membranes.

### `struct.dynamics.anm_gnm_flexibility_proxy` (`heuristic_proxy`)
- Elastic-network / contact-degree proxy and sub-picosecond Langevin check ONLY.
- Does NOT replace explicit-solvent atomistic MD (ns-us scale with Mg2+/K+ ions and lipid bilayers).
- Local OpenMM detected via biomolcraft physics-env: available=True (v8.6.1, platforms=['Reference', 'CPU', 'CUDA', 'OpenCL']), not run in offline deterministic WP-12 suite and lacks curated modified-RNA/LNP bilayer force-field recipes.

### `struct.membrane.endosome_lnp_and_peptide_proxy` (`heuristic_proxy`)
- Does NOT claim calibrated endosomal escape fraction f_esc or coarse-grained Martini/all-atom bilayer MD.
- Abstains if pKa, N/P, or lipid ratios are missing; AAV surface descriptor strictly read-only on existing non-replicating serotypes.

### `struct.external_engines.viennarna_md_allatom_rna` (`not_available`)
- Verified absent on PATH during live environment probe (ChimeraX flatpak wrapper returns 'app/edu.ucsf.rbvi.ChimeraX/x86_64/master not installed').

