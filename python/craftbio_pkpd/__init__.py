"""WP-07 Mechanistic PBPK/PD, TMDD, Interspecies Scaling & Gate G6 Translation Package.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 human target allowlist `(human_target, indication)` and authorized
  human tissues (`liver`, `pancreas`, `tumor`) on every call.
- Strictly in silico descriptor/PNT only: zero purchasing, wet-lab recipes, shipping, or execution.
- Hard exclusion of AdmetCraft QSAR/PK on peptides (WP-02 confirmed failure); AdmetCraft is
  permitted ONLY for small-molecule lipid/linker components inside its native applicability domain.
- Strict privacy gate for local `omics-analyst` ingestion: blocks restricted/private directory paths
  and rejects any PII columns; only anonymized local aggregated tables or public/synthetic fixtures.
- Strictly separates `computed`, `predicted`, `measured`, `literature`, and `assumption` evidence;
  uncalibrated delivery/PD proxies (`uncalibrated_pending_wp02`) NEVER allow unconditional Gate G6 `pass`.
"""

from craftbio_pkpd.admet_adapter import (
    CURATED_COMPONENT_SMILES,
    evaluate_small_mol_component_admet,
)
from craftbio_pkpd.omics_bridge import (
    PrivacyViolationError,
    ingest_local_dose_response_table,
    ingest_local_pk_nca_table,
)
from craftbio_pkpd.pbpk import (
    HUMAN_70KG_PHYSIOLOGY,
    evaluate_exposure_response,
    simulate_modality_pbpk_pd,
)
from craftbio_pkpd.registry import (
    PKPD_ENDPOINT_REGISTRY,
    list_pkpd_endpoints,
)
from craftbio_pkpd.scaling_sensitivity import (
    SPECIES_PHYSIOLOGY,
    run_sensitivity_and_uncertainty,
    scale_interspecies_pk,
)

__all__ = [
    "CURATED_COMPONENT_SMILES",
    "HUMAN_70KG_PHYSIOLOGY",
    "PKPD_ENDPOINT_REGISTRY",
    "SPECIES_PHYSIOLOGY",
    "PrivacyViolationError",
    "evaluate_exposure_response",
    "evaluate_small_mol_component_admet",
    "ingest_local_dose_response_table",
    "ingest_local_pk_nca_table",
    "list_pkpd_endpoints",
    "run_sensitivity_and_uncertainty",
    "scale_interspecies_pk",
    "simulate_modality_pbpk_pd",
]
