"""WP-06 Delivery & Formulation Modeling Package (LNP, Conjugates, Governed Vectors & WP-07/08 Handoff).

Invariants:
- // SCOPE-GUARD: Enforces WP-01 human target allowlist `(human_target, indication)` on every call.
- Strictly in silico descriptor/PNT only: zero purchasing, wet-lab recipes, shipping, or execution.
- Viral vectors are strictly governed selection of existing non-replicating therapeutic serotypes
  for authorized human tissues (`liver`, `pancreas`, `tumor`); modifying replication, engineering
  tropism, designing de novo capsids, or non-somatic use are HARD-BLOCKED.
- Exact mass/charge stoichiometry is separated from uncalibrated biophysical proxies
  (`uncalibrated_pending_wp02`); never forces unconditional Gate G4 `pass`.
"""

from craftbio_delivery.conjugates import (
    CONJUGATE_CLASSES,
    assess_conjugate_delivery,
)
from craftbio_delivery.lnp import (
    BUFFER_CATALOG,
    HELPER_LIPID_CATALOG,
    IONIZABLE_LIPID_CATALOG,
    PEG_LIPID_CATALOG,
    SORT_MODIFIER_CATALOG,
    STEROL_CATALOG,
    assess_lnp_formulation,
    optimize_lnp_formulation,
)
from craftbio_delivery.registry import (
    DELIVERY_ENDPOINT_REGISTRY,
    VectorGovernanceError,
    list_delivery_endpoints,
)
from craftbio_delivery.vectors import (
    EXISTING_VECTOR_CATALOG,
    evaluate_vector_compatibility,
    select_governed_vector,
)

__all__ = [
    "BUFFER_CATALOG",
    "CONJUGATE_CLASSES",
    "DELIVERY_ENDPOINT_REGISTRY",
    "EXISTING_VECTOR_CATALOG",
    "HELPER_LIPID_CATALOG",
    "IONIZABLE_LIPID_CATALOG",
    "PEG_LIPID_CATALOG",
    "SORT_MODIFIER_CATALOG",
    "STEROL_CATALOG",
    "VectorGovernanceError",
    "assess_conjugate_delivery",
    "assess_lnp_formulation",
    "evaluate_vector_compatibility",
    "list_delivery_endpoints",
    "optimize_lnp_formulation",
    "select_governed_vector",
]
