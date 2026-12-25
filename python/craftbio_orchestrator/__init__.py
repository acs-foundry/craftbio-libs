"""CraftBio WP-10 — DBTL Campaign Orchestrator, Centralized ModelRegistry, Drift Monitor & Active Learning.

All outputs are in silico descriptors/PNTs; zero purchasing, shipping, wet-lab execution,
or regulatory submissions. Preserves WP-01 allowlist, WP-05 somatic-only, WP-06 vector governance,
WP-08 non-transactional guards, WP-09 non-advice disclaimers, and local privacy invariants.
"""

from craftbio_orchestrator.state_machine import (
    CampaignOrchestrator,
    IllegalTransitionError,
)

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "CampaignOrchestrator",
    "IllegalTransitionError",
]
