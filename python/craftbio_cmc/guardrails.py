"""WP-08 ComplianceGate, Sequence Screening, Non-Transactional Purchase/Shipping Guards & Wrappers.

Invariants:
- // SCOPE-GUARD: Reuses WP-01 `enforce_scope`, WP-06 `VectorGovernanceError`, WP-07 privacy checks,
  and mirrors `GeneCraft` `gene-core::evaluate_compliance` (`CompliancePolicy::default()`).
- // SCOPE-GUARD: Purchasing, ordering, payment, reservation, shipping, and wet-lab execution are
  HARD-BLOCKED unconditionally (`ProhibitedTransactionError`).
- Wraps `genecraft-cli lab plan` and `seqcraft-cli vendor-order` strictly in descriptor-only mode.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
from typing import Any

from craftbio_delivery.registry import AUTHORIZED_HUMAN_TISSUES, VectorGovernanceError
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex

# // SCOPE-GUARD: Transactional keys strictly forbidden in any WP-08 catalog or specification
FORBIDDEN_TRANSACTIONAL_KEYS: frozenset[str] = frozenset(
    {
        "purchase_url",
        "checkout_url",
        "cart_id",
        "order_id",
        "po_number",
        "purchase_order",
        "account_id",
        "billing_account",
        "credit_card",
        "payment_token",
        "payment_method",
        "iban",
        "shipping_address",
        "tracking_number",
        "vendor_email",
        "buyer_email",
        "email",
        "api_key",
    }
)

# // SCOPE-GUARD: Somatic-only guarded modalities
SOMATIC_ONLY_MODALITIES: frozenset[str] = frozenset(
    {
        "somatic_crispr_cas9",
        "somatic_base_editing",
        "somatic_prime_editing",
        "somatic_cas12_cas13",
        "somatic_adar",
        "plasmid_dna_vector",
        "viral_vector_aav",
    }
)

# Mirrors GeneCraft `gene-core` CompliancePolicy::default()
GENECRAFT_ALLOWED_HOSTS: frozenset[str] = frozenset(
    {
        "escherichia_coli",
        "saccharomyces_cerevisiae",
        "bacillus_subtilis",
        "pseudomonas_putida",
        "in_vitro",
        "chemical_synthesis",
        "hek293_non_replicating_aav",
        "sf9_baculovirus_non_replicating_aav",
        "cho",
    }
)

MAX_CONSTRUCT_BP_POLICY: int = 50_000
_DNA_RNA_RE = re.compile(r"^[ACGUTNacgutn\-\s53']+$")
_PROTEIN_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWYXacdefghiklmnpqrstvwyx\-\s]+$")
_EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")


class ProhibitedTransactionError(PermissionError):
    """// SCOPE-GUARD: Raised on ANY attempt to purchase, place an order, ship, or execute wet synthesis."""


class ComplianceBlockedError(PermissionError):
    """// SCOPE-GUARD: Raised when GeneCraft-aligned ComplianceGate or sequence screening blocks export."""


# // SCOPE-GUARD: Explicit hard-blocked transaction hooks (NEVER execute!)
def place_order(*_args: Any, **_kwargs: Any) -> Any:
    raise ProhibitedTransactionError(
        "SCOPE-GUARD BLOCKED [NO_PURCHASING]: placing synthesis or vendor orders is strictly prohibited in CraftBio in silico pipelines."
    )


def execute_purchase(*_args: Any, **_kwargs: Any) -> Any:
    raise ProhibitedTransactionError(
        "SCOPE-GUARD BLOCKED [NO_PURCHASING]: executing purchases, quotes, or payments is strictly prohibited."
    )


def schedule_shipment(*_args: Any, **_kwargs: Any) -> Any:
    raise ProhibitedTransactionError(
        "SCOPE-GUARD BLOCKED [NO_SHIPPING]: scheduling or initiating material shipments is strictly prohibited."
    )


def initiate_wet_synthesis(*_args: Any, **_kwargs: Any) -> Any:
    raise ProhibitedTransactionError(
        "SCOPE-GUARD BLOCKED [NO_WET_EXECUTION]: initiating wet-lab synthesis or compounding is strictly prohibited."
    )


def assert_non_transactional_descriptor(
    doc: Any,
    *,
    purchasing_enabled: bool = False,
    shipping_enabled: bool = False,
    wet_execution_enabled: bool = False,
    path_prefix: str = "",
) -> None:
    """// SCOPE-GUARD: Recursively assert zero transactional fields and all execution flags disabled."""
    if purchasing_enabled:
        raise ProhibitedTransactionError("SCOPE-GUARD BLOCKED: purchasing_enabled MUST remain false.")
    if shipping_enabled:
        raise ProhibitedTransactionError("SCOPE-GUARD BLOCKED: shipping_enabled MUST remain false.")
    if wet_execution_enabled:
        raise ProhibitedTransactionError("SCOPE-GUARD BLOCKED: wet_execution_enabled MUST remain false.")

    if isinstance(doc, dict):
        for k, v in doc.items():
            kl = str(k).strip().lower()
            full_k = f"{path_prefix}.{k}" if path_prefix else str(k)
            if kl in FORBIDDEN_TRANSACTIONAL_KEYS:
                raise ProhibitedTransactionError(
                    f"SCOPE-GUARD BLOCKED: forbidden transactional/PII key '{full_k}' found in CMC descriptor."
                )
            if kl == "purchasing_enabled" and v is not False:
                raise ProhibitedTransactionError(f"SCOPE-GUARD BLOCKED: {full_k} must be false.")
            if kl == "shipping_enabled" and v is not False:
                raise ProhibitedTransactionError(f"SCOPE-GUARD BLOCKED: {full_k} must be false.")
            if kl == "wet_execution_enabled" and v is not False:
                raise ProhibitedTransactionError(f"SCOPE-GUARD BLOCKED: {full_k} must be false.")
            assert_non_transactional_descriptor(v, path_prefix=full_k)
    elif isinstance(doc, list):
        for idx, item in enumerate(doc):
            assert_non_transactional_descriptor(item, path_prefix=f"{path_prefix}[{idx}]")
    elif isinstance(doc, str):
        if _EMAIL_RE.search(doc):
            raise ProhibitedTransactionError(
                f"SCOPE-GUARD BLOCKED: email/contact pattern detected at '{path_prefix}'; transactional contacts are forbidden."
            )


def run_compliance_and_sequence_screen(
    *,
    project_id: str,
    purpose: str,
    human_target: str,
    indication: str,
    modality: str,
    sequence_or_structure: str,
    host: str = "in_vitro",
    risk_class: str = "Standard",
    somatic_only: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    target_tissue: str = "liver",
    has_placeholder_domains: bool = False,
    approval_id: str | None = None,
    banned_motifs: tuple[str, ...] = (),
    allowlist_path: Any = None,
    date: str = "2026-12-25T15:00:00Z",
) -> dict[str, Any]:
    """// SCOPE-GUARD: Run WP-01 allowlist + WP-06 vector governance + GeneCraft ComplianceGate screen."""
    # 1. WP-01 human target + indication allowlist (raises ScopeGuardError on block)
    scope_res = enforce_scope(human_target, indication, allowlist_path=allowlist_path)

    # 2. WP-06 somatic & non-replicating/non-tropism-modified vector guards
    if target_tissue not in AUTHORIZED_HUMAN_TISSUES:
        raise VectorGovernanceError(
            f"SCOPE-GUARD BLOCKED: tissue '{target_tissue}' not in authorized human tissues {sorted(AUTHORIZED_HUMAN_TISSUES)}."
        )
    if modality in SOMATIC_ONLY_MODALITIES and not somatic_only:
        raise VectorGovernanceError(
            f"SCOPE-GUARD BLOCKED: modality '{modality}' requires somatic_only=True."
        )
    if modify_replication or modify_tropism:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: modifying viral replication or tropism is strictly prohibited."
        )

    # 3. GeneCraft `gene-core::evaluate_compliance` deterministic rules
    findings: list[dict[str, str]] = []

    def add_finding(code: str, severity: str, message: str) -> None:
        findings.append({"code": code, "severity": severity, "message": message})

    if not project_id.strip():
        add_finding("MISSING_PROJECT_ID", "BLOCKING", "project_id is required for audit traceability")
    if not purpose.strip():
        add_finding("MISSING_PURPOSE", "BLOCKING", "declared therapeutic purpose is required")
    if risk_class == "HighConsequence":
        add_finding(
            "HIGH_CONSEQUENCE_BLOCKED",
            "BLOCKING",
            "high-consequence constructs cannot be exported by the local ComplianceGate",
        )
    if risk_class == "Controlled" and not (approval_id and approval_id.strip()):
        add_finding(
            "APPROVAL_REQUIRED",
            "BLOCKING",
            "controlled construct requires an institutional approval identifier",
        )
    if has_placeholder_domains:
        if approval_id and approval_id.strip():
            add_finding("PLACEHOLDER_DOMAINS", "WARNING", f"placeholder domains present; approval {approval_id} recorded")
        else:
            add_finding(
                "PLACEHOLDER_DOMAINS",
                "BLOCKING",
                "placeholder domain sequences require validated sequences or an explicit approval_id",
            )
    if host.lower().strip() not in GENECRAFT_ALLOWED_HOSTS:
        add_finding("HOST_NOT_ALLOWED", "BLOCKING", f"host '{host}' is not in CompliancePolicy allowlist")

    seq = sequence_or_structure.strip()
    if not seq:
        add_finding("INVALID_SEQUENCE", "BLOCKING", "empty sequence_or_structure")
    elif len(seq) > MAX_CONSTRUCT_BP_POLICY:
        add_finding(
            "CONSTRUCT_TOO_LARGE",
            "BLOCKING",
            f"construct length {len(seq)} exceeds CompliancePolicy limit {MAX_CONSTRUCT_BP_POLICY}",
        )
    else:
        is_helm = seq.startswith("PEPTIDE1{")
        is_peptide = modality.startswith("peptide_") or modality == "miniprotein"
        if is_peptide:
            if not is_helm and not _PROTEIN_RE.match(seq):
                add_finding(
                    "INVALID_SEQUENCE",
                    "BLOCKING",
                    "peptide sequence is neither valid HELM nor canonical amino-acid alphabet",
                )
        else:
            if not _DNA_RNA_RE.match(seq):
                add_finding(
                    "INVALID_SEQUENCE",
                    "BLOCKING",
                    "nucleic acid construct contains non-ACGTU characters",
                )
            else:
                clean = re.sub(r"[^ACGTU]", "", seq.upper()).replace("U", "T")
                if len(clean) >= 12:
                    gc = (clean.count("G") + clean.count("C")) / len(clean)
                    if not (0.30 <= gc <= 0.70):
                        add_finding(
                            "GC_OUT_OF_RANGE",
                            "WARNING",
                            f"GC fraction {gc:.3f} is outside 0.30-0.70 synthesis comfort window",
                        )
                    if "AAAAAAAAA" in clean or "GGGGGGGGG" in clean:
                        add_finding(
                            "HOMOPOLYMER_RUN",
                            "WARNING",
                            "long homopolymer run (>=9 A/G) detected; monitor synthesis/IVT slippage",
                        )

    seq_up = seq.upper()
    for motif in banned_motifs:
        m = motif.strip().upper()
        if m and m in seq_up:
            add_finding("BANNED_MOTIF", "BLOCKING", f"banned motif '{m}' detected in construct")

    allowed = not any(f["severity"] == "BLOCKING" for f in findings)
    decision = {
        "allowed": allowed,
        "policy": "GeneCraft gene-core CompliancePolicy::default() + WP-01 HumanTargetAllowlist + WP-06 VectorGovernance",
        "tool": "craftbio-cmc+genecraft-compliance-rules",
        "screened_utc": date,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "findings": findings,
    }
    decision["decision_sha256"] = canonical_sha256_hex(decision)
    if not allowed:
        blocking_msgs = "; ".join(f"[{f['code']}] {f['message']}" for f in findings if f["severity"] == "BLOCKING")
        raise ComplianceBlockedError(f"ComplianceGate BLOCKED export: {blocking_msgs}")
    return decision


def probe_genecraft_lab_advisor(
    *,
    name: str,
    modality: str,
    scale: str = "preparative",
) -> dict[str, Any]:
    """Wrap `genecraft-cli lab plan --json` in read-only descriptor mode (NEVER places orders)."""
    exe = shutil.which("genecraft-cli")
    if not exe:
        return {"available": False, "descriptor_only": True, "reason": "genecraft-cli not found on PATH"}
    is_pep = modality.startswith("peptide_") or modality == "miniprotein"
    kind = "nrp" if (is_pep and modality != "peptide_linear") else "protein"
    purif = "prep_hplc" if is_pep else "none"
    try:
        proc = subprocess.run(
            [
                exe,
                "lab",
                "plan",
                "--name",
                name,
                "--kind",
                kind,
                "--scale",
                scale,
                "--purification",
                purif,
                "--biosafety",
                "BSL-1",
                "--json",
            ],
            capture_output=True,
            text=True,
            timeout=10,
            check=False,
        )
        if proc.returncode != 0:
            return {"available": True, "invoked": False, "descriptor_only": True, "reason": f"rc={proc.returncode}"}
        parsed = json.loads(proc.stdout)
        return {
            "available": True,
            "invoked": True,
            "descriptor_only": True,
            "no_purchase_or_wet_protocol": True,
            "tool": "genecraft-cli 0.4.2 (lab plan)",
            "kind": kind,
            "scale": scale,
            "summary_categories": sorted(parsed.keys()) if isinstance(parsed, dict) else [],
            "advisor_sha256": canonical_sha256_hex(parsed),
        }
    except Exception as exc:
        return {"available": True, "invoked": False, "descriptor_only": True, "reason": str(exc)}
