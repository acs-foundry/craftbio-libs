"""WP-12 In Silico RNA 3D Structure, Complexes, Site Accessibility, Membrane Proxies & Gate G5.

// SCOPE-GUARD:
// - Strictly in silico descriptor/PNT layer for WP-01 allowlisted human targets in diabetes,
//   MASLD, and cancer; zero purchasing, ordering, synthesis, shipping, or wet execution.
// - Strict private -> public dependency rule: NEVER imports or modifies private repos.
// - Strict three-scale separation: `turner_2004_kcal_mol` vs `biomolcraft_inhouse_2d` vs
//   `coarse_grained_3d_descriptor`.
// - Gate G5 honesty invariant: every structural hypothesis is `predicted` (never `measured`)
//   and NEVER forces unconditional `pass` or unlocks G4/G6/G8/G9.
"""

from __future__ import annotations

__version__ = "1.0.0"

__all__ = ["__version__"]
