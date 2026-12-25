"""CraftBio WP-09 — Regulatory, Preliminary IP/FTO, Competitive TPP & Portfolio Support (Descriptor-Only).

All outputs are in silico program decision-support descriptors citing verified public sources;
NEVER binding legal, regulatory, or investment advice, and NEVER commercial purchasing, shipping,
wet-lab execution, or regulatory submission.
"""

from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    ProhibitedActionError,
    RegulatoryDisclaimerViolationError,
    PrivacyGuardViolationError,
)

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "MANDATORY_NON_ADVICE_DISCLAIMER",
    "ProhibitedActionError",
    "RegulatoryDisclaimerViolationError",
    "PrivacyGuardViolationError",
]
