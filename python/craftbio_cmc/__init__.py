"""WP-08 In Silico CMC, Production Route Comparison, QC/CoA, Tech Transfer & Gate G8 Package.

Invariants:
- // SCOPE-GUARD: Enforces WP-01 `(human_target, indication)` allowlist, somatic/vector guards,
  GeneCraft-aligned `ComplianceGate` + sequence screening, and privacy/PII blocks on every call.
- Strictly descriptor/PNT only: `purchasing_enabled=False`, `shipping_enabled=False`,
  `wet_execution_enabled=False` are non-negotiable invariants; any attempt to place orders,
  purchase, pay, ship, or initiate wet synthesis raises `ProhibitedTransactionError`.
- Separates exact stoichiometric/mass-balance math (`computed`) from labeled `assumption`,
  `literature`, `uncalibrated_pending_wp02`, and `pending_wp09` CMC specifications.
"""

from craftbio_cmc.guardrails import (
    ComplianceBlockedError,
    ProhibitedTransactionError,
    assert_non_transactional_descriptor,
    execute_purchase,
    initiate_wet_synthesis,
    place_order,
    probe_genecraft_lab_advisor,
    run_compliance_and_sequence_screen,
    schedule_shipment,
)
from craftbio_cmc.qc_coa import build_qc_specification, generate_coa_template
from craftbio_cmc.routes import compare_production_routes
from craftbio_cmc.stability_tech_transfer import (
    build_stability_plan,
    build_tech_transfer_package,
)
from craftbio_cmc.suppliers_budget import (
    SUPPLIER_CATEGORY_CATALOG,
    estimate_campaign_budget,
    list_supplier_categories,
)

__all__ = [
    "SUPPLIER_CATEGORY_CATALOG",
    "ComplianceBlockedError",
    "ProhibitedTransactionError",
    "assert_non_transactional_descriptor",
    "build_qc_specification",
    "build_stability_plan",
    "build_tech_transfer_package",
    "compare_production_routes",
    "estimate_campaign_budget",
    "execute_purchase",
    "generate_coa_template",
    "initiate_wet_synthesis",
    "list_supplier_categories",
    "place_order",
    "probe_genecraft_lab_advisor",
    "run_compliance_and_sequence_screen",
    "schedule_shipment",
]
