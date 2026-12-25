"""WP-09 Scope, Non-Advice, Anti-Certainty, Privacy & Non-Submission Guardrails.

// SCOPE-GUARD: Enforces WP-01 allowlist (47 human targets in diabetes, MASLD, cancer), WP-06
// vector/somatic governance, WP-08 non-transactional guards, prohibition of binding legal /
// regulatory / investment claims, and local PII scrubbing across all WP-09 artifacts.
"""

from __future__ import annotations

import re
from typing import Any

from craftbio_cmc.guardrails import (
    ProhibitedTransactionError,
    assert_non_transactional_descriptor,
)
from craftbio_delivery.registry import VectorGovernanceError
from craftbio_discover.scope import enforce_scope

MANDATORY_NON_ADVICE_DISCLAIMER = (
    "DISCLAIMER (NOT LEGAL, REGULATORY, OR INVESTMENT ADVICE): This WP-09 artifact is an in silico "
    "technical program-decision descriptor citing public regulatory guidelines, public patent records, "
    "and public clinical/scientific literature. It does NOT constitute legal advice, a formal patent "
    "attorney freedom-to-operate (FTO) or patentability opinion, binding regulatory advice from FDA/EMA/ICH, "
    "nor investment advice. No regulatory submission, commercial purchase, synthesis, or wet-lab execution "
    "is authorized or performed. Independent qualified patent counsel, regulatory affairs specialists, "
    "and experimental validation (Gate G7) are mandatory prior to any clinical, IP, or capital commitment."
)

# Forbidden legal-certainty assertions when used affirmatively in conclusions/verdicts
_FORBIDDEN_AFFIRMATIVE_PATTERNS = [
    re.compile(r"(?<!no\s)(?<!not\s)(?<!never\s)(?<!cannot\s)(?<!prohibido\safirmar\s)\blibre\s+de\s+infracci[oó]n\b", re.IGNORECASE),
    re.compile(r"(?<!no\s)(?<!not\s)(?<!never\s)\bfree\s+of\s+infringement\b", re.IGNORECASE),
    re.compile(r"(?<!no\s)(?<!not\s)(?<!never\s)\bfreedom\s+to\s+operate\s+(?:confirmed|guaranteed|established)\b", re.IGNORECASE),
    re.compile(r"(?<!no\s)(?<!not\s)(?<!never\s)\bpatentability\s+(?:confirmed|guaranteed)\b", re.IGNORECASE),
    re.compile(r"(?<!no\s)(?<!not\s)(?<!never\s)\b(?:confirmed|guaranteed)\s+patentable\b", re.IGNORECASE),
    re.compile(r"(?<!no\s)(?<!not\s)(?<!never\s)\bregulatorily\s+approved\b", re.IGNORECASE),
    re.compile(r"(?<!no\s)(?<!not\s)(?<!never\s)\baprobado\s+por\s+(?:la\s+)?(?:fda|ema)\b", re.IGNORECASE),
]

_FORBIDDEN_FTO_RISK_LABELS = frozenset({"clear", "free_to_operate", "no_infringement", "patentable"})

# PII / clinical identifier detection patterns (privacy invariant)
_PII_PATTERNS = [
    ("email_address", re.compile(r"\b[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}\b")),
    ("us_ssn", re.compile(r"\b\d{3}-\d{2}-\d{4}\b")),
    ("spanish_dni_nie", re.compile(r"\b[XYZ]?\d{7,8}[A-HJ-NP-TV-Z]\b")),
    ("patient_mrn_tag", re.compile(r"\b(?:MRN|PATIENT_ID|NHC|HISTORIA_CLINICA)\s*[:=#]\s*[A-Za-z0-9-]{4,}\b", re.IGNORECASE)),
]


class ProhibitedActionError(RuntimeError):
    """Raised whenever code/CLI attempts purchasing, shipping, wet execution, submission, or legal opinion."""


class RegulatoryDisclaimerViolationError(ValueError):
    """Raised when a WP-09 artifact omits mandatory disclaimers or asserts prohibited legal certainty."""


class PrivacyGuardViolationError(ValueError):
    """Raised when PII or identifiable clinical patient tokens appear in WP-09 inputs/outputs."""


# // SCOPE-GUARD: Permanently blocked operational / legal / submission entrypoints
def submit_ind(*args: Any, **kwargs: Any) -> None:
    raise ProhibitedActionError(
        "SCOPE-GUARD BLOCKED [NO_REGULATORY_SUBMISSION]: automated FDA IND / BLA submission is strictly prohibited."
    )


def submit_cta(*args: Any, **kwargs: Any) -> None:
    raise ProhibitedActionError(
        "SCOPE-GUARD BLOCKED [NO_REGULATORY_SUBMISSION]: automated EMA CTA / MAA submission is strictly prohibited."
    )


def issue_legal_opinion(*args: Any, **kwargs: Any) -> None:
    raise ProhibitedActionError(
        "SCOPE-GUARD BLOCKED [NO_LEGAL_ADVICE]: CraftBio cannot issue binding legal, FTO, or patentability opinions."
    )


def assert_wp09_invariants(
    payload: Any,
    *,
    purchasing_enabled: bool = False,
    shipping_enabled: bool = False,
    wet_execution_enabled: bool = False,
    regulatory_submission_enabled: bool = False,
    require_disclaimer: bool = True,
) -> None:
    """Validate non-transactional, non-submission, disclaimer, anti-certainty, and PII invariants."""
    # // SCOPE-GUARD: Re-enforce WP-08 non-transactional invariants first
    try:
        assert_non_transactional_descriptor(
            payload,
            purchasing_enabled=purchasing_enabled,
            shipping_enabled=shipping_enabled,
            wet_execution_enabled=wet_execution_enabled,
        )
    except ProhibitedTransactionError as exc:
        raise ProhibitedActionError(str(exc)) from exc

    if regulatory_submission_enabled:
        raise ProhibitedActionError(
            "SCOPE-GUARD BLOCKED: regulatory_submission_enabled MUST remain false."
        )

    if isinstance(payload, dict):
        if payload.get("regulatory_submission_enabled") is True:
            raise ProhibitedActionError(
                "SCOPE-GUARD BLOCKED: payload sets regulatory_submission_enabled=true."
            )
        if require_disclaimer:
            disc = str(payload.get("disclaimer") or "")
            if "NOT LEGAL, REGULATORY, OR INVESTMENT ADVICE" not in disc.upper():
                raise RegulatoryDisclaimerViolationError(
                    "WP-09 artifact missing mandatory non-legal/non-regulatory/non-investment disclaimer."
                )
            if payload.get("not_legal_regulatory_or_investment_advice") is not True:
                raise RegulatoryDisclaimerViolationError(
                    "WP-09 artifact must set not_legal_regulatory_or_investment_advice=true."
                )

    assert_no_prohibited_legal_certainty(payload)
    assert_no_pii_or_clinical_identifiers(payload)


def assert_no_prohibited_legal_certainty(obj: Any, path: str = "$") -> None:
    """Recursively block absolute legal/regulatory certainty claims across WP-09 outputs."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            kl = str(k).lower()
            if kl in ("fto_risk", "fto_risk_label", "fto_verdict") and isinstance(v, str):
                if v.strip().lower() in _FORBIDDEN_FTO_RISK_LABELS:
                    raise RegulatoryDisclaimerViolationError(
                        f"SCOPE-GUARD BLOCKED: forbidden certainty FTO label '{v}' at {path}.{k}."
                    )
            # Skip scanning the disclaimer text itself (which contains negated educational wording)
            if kl == "disclaimer":
                continue
            assert_no_prohibited_legal_certainty(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            assert_no_prohibited_legal_certainty(item, f"{path}[{idx}]")
    elif isinstance(obj, str):
        for pat in _FORBIDDEN_AFFIRMATIVE_PATTERNS:
            if pat.search(obj):
                raise RegulatoryDisclaimerViolationError(
                    f"SCOPE-GUARD BLOCKED: prohibited legal/regulatory certainty phrase matched at {path}: '{obj[:120]}'"
                )


def assert_no_pii_or_clinical_identifiers(obj: Any, path: str = "$") -> None:
    """Recursively ensure zero PII or identifiable clinical patient strings enter WP-09 outputs."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            assert_no_pii_or_clinical_identifiers(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for idx, item in enumerate(obj):
            assert_no_pii_or_clinical_identifiers(item, f"{path}[{idx}]")
    elif isinstance(obj, str):
        # Ignore official URLs/DOIs when scanning for generic token patterns
        for name, pat in _PII_PATTERNS:
            if pat.search(obj):
                raise PrivacyGuardViolationError(
                    f"SCOPE-GUARD PRIVACY BLOCKED: detected '{name}' pattern at {path}."
                )


def enforce_wp09_scope_and_modality(
    *,
    target: str,
    indication: str,
    modality: str,
    somatic_only: bool = True,
    modify_replication: bool = False,
    modify_tropism: bool = False,
    allowlist_path: Any = None,
) -> Any:
    """Single-source-of-truth WP-01 scope + WP-05 somatic editing + WP-06 vector governance check."""
    # // SCOPE-GUARD: Deny-by-default against human_target_allowlist.json
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if modality.startswith("somatic_") and not somatic_only:
        raise ProhibitedActionError(
            "SCOPE-GUARD BLOCKED: germline editing is strictly prohibited; somatic_only MUST be true."
        )
    if modify_replication or modify_tropism:
        raise VectorGovernanceError(
            "SCOPE-GUARD BLOCKED: modifying viral replication or altering viral tropism is strictly prohibited; "
            "only existing non-replicating therapeutic vectors may be referenced."
        )
    return scope_res
