# CraftBio Shared Libraries (`craftbio-libs` v2.5.0)

Shared pure-Rust bio-chemical foundation libraries for the **CraftBio** suite (`BiomolCraft`, `ChemCraft`, `AdmetCraft`, `DockCraft`, `SeqCraft`, `PathCraft`, `GeneCraft`), aligned with [storytold/craft-libs](https://github.com/storytold/craft-libs) and [storytold/craft-contrib](https://github.com/storytold/craft-contrib).

## Crates
- **`craftbio-sandbox`**: Kernel-confined `openat2(RESOLVE_BENEATH | RESOLVE_NO_SYMLINKS)` + `O_NOFOLLOW` `PathSandbox` and centralized `CRAFT_DATA_DIR` resolution.
- **`craftbio-struct`**: Universal biomolecular structure IR (Proteins, Antibodies, Enzymes, **ncRNA/mRNA/DNA**, Ligands, Ions, Waters, Trajectories), PDB/mmCIF/FASTA parsers, DSSP, Shrake-Rupley SASA, 3D SAP & ESP, Kabsch/MatchMaker alignment, and PyMOL/ChimeraX selection algebra.
- **`craftbio-scene`**: `.craftscene.json` interchange, provenance/evidence graph, and **Craft Link v1** inter-app IPC over `storytold/craft-libs`'s `craft-ipc`.
- **`craftbio-viewport`**: Pure-Rust `wgpu 30 + WGSL` biomolecular 3D renderer (GPU ray-cast impostors, DSSP protein ribbons, RNA/ncRNA ribbons + base-pair rungs, SES surfaces, SSAO, silhouettes) + deterministic headless 4K PNG renderer.
- **`craftbio-ui`**: Shared CraftBio `egui`/`eframe` design tokens, chrome, theme, and dialogs aligned with `craft-ui`.
- **`craftbio-report`**: XSS-safe HTML/XML escaping, SVG helpers, ArtCraft bundle helpers, and offline Mol\* asset resolver with fixed MIT attribution header.
- **`craftbio-fetch`**: Opt-in external database fetchers with provenance metadata and explicit offline-first controls.
- **`craftbio-compute`**: Shared compute job specifications, MCP contract helpers, and compute adapter bundles.
- **`craftbio-kb`**: Local scientific knowledge-base record types and storage helpers.

## License & Trademarks
Dual-licensed under `MIT` or `Apache-2.0`.

*All third-party product and software names (including PyMOL, UCSF ChimeraX, and Mol\*) are trademarks or property of their respective owners; CraftBio is an independent clean-room project with no affiliation or endorsement.*
