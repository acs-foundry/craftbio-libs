"""CraftBio WP-11 — Interoperability, Responsibility Matrix, Unified Contract v1 & Cross-App Adapters.

Strict dependency direction invariant (`// SCOPE-GUARD:`): `craftbio-libs` is public and NEVER
imports or modifies private repositories (`craftbio-daemon`, `GeneCraft`, `BiomolCraft`).
"""

from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    migrate_to_contract_envelope,
    unwrap_original_payload,
    validate_contract_envelope,
)
from craftbio_interop.matrix import (
    audit_overlaps,
    build_responsibility_matrix,
)

__version__ = "1.0.0"

__all__ = [
    "__version__",
    "CONTRACT_SCHEMA_VERSION",
    "validate_contract_envelope",
    "migrate_to_contract_envelope",
    "unwrap_original_payload",
    "build_responsibility_matrix",
    "audit_overlaps",
]
