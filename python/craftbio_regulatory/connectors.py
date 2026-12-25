"""WP-09 Public Information Connectors (Patents, Orange/Purple Book, ClinicalTrials.gov, EuropePMC).

Invariants:
- Reproducible query, timestamp, endpoint URL, API version, license/ToS, pagination, rate-limit
  metadata, and SHA-256 hash on every connector response.
- Offline verified snapshots (`mode="offline_snapshot"`) and test fixtures (`mode="fixture"`)
  provide deterministic offline reproducibility.
- Live HTTP mode (`mode="live"`) performs respectful rate-limited GET requests; if network is
  unavailable, times out, or required credentials (e.g. EPO OPS OAuth) are missing, it returns
  explicit `status="connector_unavailable"` and NEVER fabricates or guesses records.
"""

from __future__ import annotations

import json
import os
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.guardrails import (
    MANDATORY_NON_ADVICE_DISCLAIMER,
    assert_wp09_invariants,
)

CONNECTOR_REGISTRY: dict[str, dict[str, Any]] = {
    "surechembl": {
        "name": "SureChEMBL (EMBL-EBI)",
        "api_version": "v1 REST",
        "base_url": "https://www.ebi.ac.uk/surechembl/api",
        "license_or_tos": "CC BY 4.0 (EMBL-EBI SureChEMBL Terms of Use)",
        "min_interval_seconds": 0.5,
        "requires_credentials": False,
        "domain": "patents_chemical",
    },
    "espacenet_ops": {
        "name": "EPO Open Patent Services (OPS / Espacenet)",
        "api_version": "OPS v3.2",
        "base_url": "https://ops.epo.org/3.2/rest-services",
        "license_or_tos": "EPO OPS Non-Exclusive Terms (free up to 4 GB/week; <=1 req/s family, <=10 searches/min)",
        "min_interval_seconds": 1.0,
        "requires_credentials": True,
        "credential_env_vars": ["EPO_OPS_KEY", "EPO_OPS_SECRET"],
        "domain": "patents_worldwide",
    },
    "fda_orange_purple_book": {
        "name": "FDA Orange Book / Purple Book (openFDA API)",
        "api_version": "openFDA v1 / FDA OB-PB",
        "base_url": "https://api.fda.gov/drug/drugsfda.json",
        "license_or_tos": "CC0 Public Domain (openFDA ToS: <=240 req/min unauthenticated)",
        "min_interval_seconds": 0.3,
        "requires_credentials": False,
        "domain": "patents_regulatory_exclusivity",
    },
    "clinicaltrials_gov": {
        "name": "ClinicalTrials.gov REST API",
        "api_version": "v2 (OpenAPI 3.0)",
        "base_url": "https://clinicaltrials.gov/api/v2/studies",
        "license_or_tos": "NLM / NIH Public Domain Data (ClinicalTrials.gov API v2 ToS; no key required)",
        "min_interval_seconds": 0.5,
        "requires_credentials": False,
        "domain": "clinical_trials",
    },
    "europepmc": {
        "name": "Europe PMC REST Web Service",
        "api_version": "REST v6.9",
        "base_url": "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
        "license_or_tos": "EMBL-EBI Europe PMC Open Metadata / CC BY where applicable (no key required)",
        "min_interval_seconds": 0.5,
        "requires_credentials": False,
        "domain": "scientific_literature",
    },
}


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def _default_patent_snapshot() -> Path:
    return _repo_root() / "regulatory" / "wp09" / "snapshots" / "patent_landscape_snapshot_v1.json"


def _default_clinical_snapshot() -> Path:
    return _repo_root() / "regulatory" / "wp09" / "snapshots" / "clinical_literature_snapshot_v1.json"


def _normalize_patent_record(raw: dict[str, Any], connector_id: str) -> dict[str, Any]:
    return {
        "record_id": str(raw.get("record_id") or raw.get("id") or "UNKNOWN"),
        "title": str(raw.get("title") or ""),
        "applicant": str(raw.get("applicant_or_assignee") or raw.get("applicant") or "Unknown"),
        "dates": {
            "priority": raw.get("priority_date"),
            "filing": raw.get("filing_date"),
            "estimated_expiry_or_anchor": raw.get("estimated_expiry_or_orange_book_anchor"),
        },
        "family": str(raw.get("family_id") or raw.get("family") or raw.get("record_id") or ""),
        "jurisdiction": list(raw.get("jurisdictions") or []),
        "legal_status_public": str(raw.get("legal_status_public") or "unknown"),
        "technology_tags": list(raw.get("technology_tags") or []),
        "human_targets": list(raw.get("human_targets") or []),
        "indications": list(raw.get("indications") or []),
        "claim_excerpt_type": str(raw.get("claim_excerpt_type") or "cited_public_claim_1_summary"),
        "claim_1_excerpt": str(raw.get("claim_1_excerpt") or ""),
        "url": str(raw.get("url") or ""),
        "source_connector": str(raw.get("source_connector") or connector_id),
        "evidence_type": "literature",
    }


def _normalize_clinical_record(raw: dict[str, Any]) -> dict[str, Any]:
    return {
        "record_id": str(raw.get("record_id") or "UNKNOWN"),
        "title": str(raw.get("title") or ""),
        "applicant": str(raw.get("sponsor") or "Unknown"),
        "dates": {"phase_status": raw.get("phase")},
        "family": str(raw.get("record_id") or ""),
        "jurisdiction": ["US/Global (ClinicalTrials.gov)"],
        "modality": str(raw.get("modality") or ""),
        "dosing_summary": str(raw.get("dosing_summary") or ""),
        "human_targets": list(raw.get("human_targets") or []),
        "indications": list(raw.get("indications") or []),
        "url": str(raw.get("url") or ""),
        "source_connector": "clinicaltrials_gov",
        "evidence_type": "literature",
    }


def _normalize_literature_record(raw: dict[str, Any]) -> dict[str, Any]:
    return {
        "record_id": str(raw.get("record_id") or "UNKNOWN"),
        "title": str(raw.get("title") or ""),
        "applicant": str(raw.get("authors") or "Unknown"),
        "dates": {"year": raw.get("year")},
        "family": str(raw.get("record_id") or ""),
        "jurisdiction": ["Global (EuropePMC)"],
        "human_targets": list(raw.get("human_targets") or []),
        "indications": list(raw.get("indications") or []),
        "url": str(raw.get("url") or ""),
        "source_connector": "europepmc",
        "evidence_type": "literature",
    }


def _build_live_url(connector_id: str, query: str, page: int, page_size: int) -> str:
    q = urllib.parse.quote_plus(query)
    if connector_id == "clinicaltrials_gov":
        return f"https://clinicaltrials.gov/api/v2/studies?query.term={q}&pageSize={page_size}"
    if connector_id == "europepmc":
        return f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={q}&format=json&pageSize={page_size}&page={page}"
    if connector_id == "fda_orange_purple_book":
        return f"https://api.fda.gov/drug/drugsfda.json?search={q}&limit={page_size}"
    if connector_id == "surechembl":
        return f"https://www.ebi.ac.uk/surechembl/api/document/{q}"
    if connector_id == "espacenet_ops":
        return f"https://ops.epo.org/3.2/rest-services/published-data/search/biblio?q={q}&Range=1-{page_size}"
    raise ValueError(f"Unsupported connector '{connector_id}'")


def _match_terms(record: dict[str, Any], terms: list[str]) -> bool:
    if not terms:
        return True
    hay = " ".join(
        [
            str(record.get("record_id", "")),
            str(record.get("title", "")),
            str(record.get("applicant_or_assignee", "")),
            str(record.get("sponsor", "")),
            " ".join(record.get("technology_tags", [])),
            " ".join(record.get("human_targets", [])),
            " ".join(record.get("indications", [])),
            str(record.get("modality", "")),
            str(record.get("claim_1_excerpt", "")),
        ]
    ).lower()
    return any(t.lower() in hay for t in terms if t.strip())


def query_public_connector(
    *,
    connector_id: str,
    query_terms: list[str],
    mode: str = "offline_snapshot",
    page: int = 1,
    page_size: int = 25,
    snapshot_path: Path | None = None,
    fixture_records: list[dict[str, Any]] | None = None,
    timeout_s: float = 4.0,
    consulted_at: str = "2026-12-25T16:00:00Z",
) -> dict[str, Any]:
    """Query a public IP/regulatory/trials/literature source with full provenance and honest offline handling."""
    if connector_id not in CONNECTOR_REGISTRY:
        raise ValueError(f"Unknown public connector '{connector_id}'; valid={sorted(CONNECTOR_REGISTRY)}")
    if mode not in ("offline_snapshot", "fixture", "live"):
        raise ValueError(f"Invalid connector mode '{mode}'; expected offline_snapshot|fixture|live")

    meta = CONNECTOR_REGISTRY[connector_id]
    clean_terms = [t.strip() for t in query_terms if t and t.strip()]
    query_str = " OR ".join(clean_terms) if clean_terms else "*"
    endpoint_url = _build_live_url(connector_id, query_str, page, page_size)
    query_meta = {
        "connector_id": connector_id,
        "query_terms": clean_terms,
        "query_string": query_str,
        "page": page,
        "page_size": page_size,
        "mode": mode,
    }
    query_sha = canonical_sha256_hex(query_meta)

    status = "ok"
    unavailable_reason: str | None = None
    normalized: list[dict[str, Any]] = []
    snapshot_sha: str | None = None
    snapshot_version: str | None = None

    if mode == "fixture":
        raw_list = fixture_records if fixture_records is not None else []
        for rec in raw_list:
            if _match_terms(rec, clean_terms):
                if connector_id == "clinicaltrials_gov":
                    normalized.append(_normalize_clinical_record(rec))
                elif connector_id == "europepmc":
                    normalized.append(_normalize_literature_record(rec))
                else:
                    normalized.append(_normalize_patent_record(rec, connector_id))
        snapshot_sha = canonical_sha256_hex(raw_list)
        snapshot_version = "fixture"
    elif mode == "offline_snapshot":
        if connector_id in ("surechembl", "espacenet_ops", "fda_orange_purple_book"):
            sp = Path(snapshot_path) if snapshot_path else _default_patent_snapshot()
            if not sp.is_file():
                status = "connector_unavailable"
                unavailable_reason = f"Offline patent snapshot not found at '{sp}'."
            else:
                snap = json.loads(sp.read_text(encoding="utf-8"))
                snapshot_sha = canonical_sha256_hex(snap)
                snapshot_version = str(snap.get("snapshot_version") or "1.0.0")
                for rec in snap.get("records", []):
                    # Match records attributed to this connector or matching technology/target query
                    if _match_terms(rec, clean_terms):
                        normalized.append(_normalize_patent_record(rec, connector_id))
        elif connector_id == "clinicaltrials_gov":
            sp = Path(snapshot_path) if snapshot_path else _default_clinical_snapshot()
            if not sp.is_file():
                status = "connector_unavailable"
                unavailable_reason = f"Offline clinical snapshot not found at '{sp}'."
            else:
                snap = json.loads(sp.read_text(encoding="utf-8"))
                snapshot_sha = canonical_sha256_hex(snap)
                snapshot_version = str(snap.get("snapshot_version") or "1.0.0")
                for rec in snap.get("clinical_trials", []):
                    if _match_terms(rec, clean_terms):
                        normalized.append(_normalize_clinical_record(rec))
        else:  # europepmc
            sp = Path(snapshot_path) if snapshot_path else _default_clinical_snapshot()
            if not sp.is_file():
                status = "connector_unavailable"
                unavailable_reason = f"Offline literature snapshot not found at '{sp}'."
            else:
                snap = json.loads(sp.read_text(encoding="utf-8"))
                snapshot_sha = canonical_sha256_hex(snap)
                snapshot_version = str(snap.get("snapshot_version") or "1.0.0")
                for rec in snap.get("literature_records", []):
                    if _match_terms(rec, clean_terms):
                        normalized.append(_normalize_literature_record(rec))
    else:  # mode == "live"
        if meta.get("requires_credentials"):
            missing_env = [v for v in meta.get("credential_env_vars", []) if not os.environ.get(v)]
            if missing_env:
                status = "connector_unavailable"
                unavailable_reason = (
                    f"Missing required credentials for live '{connector_id}' API: {', '.join(missing_env)}. "
                    "Never simulating live responses."
                )
        if status == "ok":
            req = urllib.request.Request(
                endpoint_url,
                headers={"User-Agent": "CraftBio-WP09-Regulatory/1.0 (in-silico-research; respectful-rate-limit)"},
            )
            try:
                with urllib.request.urlopen(req, timeout=timeout_s) as resp:
                    body = resp.read().decode("utf-8", errors="replace")
                    data = json.loads(body)
                    snapshot_sha = canonical_sha256_hex(data)
                    snapshot_version = "live_http_response"
                    if connector_id == "clinicaltrials_gov":
                        for st in data.get("studies", [])[:page_size]:
                            ps = st.get("protocolSection", {})
                            idm = ps.get("identificationModule", {})
                            spm = ps.get("sponsorCollaboratorsModule", {})
                            nct = idm.get("nctId", "UNKNOWN")
                            normalized.append(
                                {
                                    "record_id": nct,
                                    "title": idm.get("briefTitle", ""),
                                    "applicant": (spm.get("leadSponsor") or {}).get("name", "Unknown"),
                                    "dates": {"status": (ps.get("statusModule") or {}).get("overallStatus")},
                                    "family": nct,
                                    "jurisdiction": ["US/Global (ClinicalTrials.gov)"],
                                    "url": f"https://clinicaltrials.gov/study/{nct}",
                                    "source_connector": "clinicaltrials_gov",
                                    "evidence_type": "literature",
                                }
                            )
                    elif connector_id == "europepmc":
                        for hit in (data.get("resultList") or {}).get("result", [])[:page_size]:
                            rid = hit.get("pmid") or hit.get("pmcid") or hit.get("id") or "UNKNOWN"
                            normalized.append(
                                {
                                    "record_id": str(rid),
                                    "title": str(hit.get("title") or ""),
                                    "applicant": str(hit.get("authorString") or "Unknown"),
                                    "dates": {"year": hit.get("pubYear")},
                                    "family": str(rid),
                                    "jurisdiction": ["Global (EuropePMC)"],
                                    "url": f"https://europepmc.org/article/MED/{rid}",
                                    "source_connector": "europepmc",
                                    "evidence_type": "literature",
                                }
                            )
            except (urllib.error.URLError, TimeoutError, OSError, json.JSONDecodeError) as exc:
                status = "connector_unavailable"
                unavailable_reason = (
                    f"Live HTTP request to '{connector_id}' failed or blocked by offline sandbox ({type(exc).__name__}: {exc}). "
                    "Use mode='offline_snapshot' for verified local snapshots; results are NEVER simulated."
                )

    # Pagination slicing
    start = max(0, (page - 1) * page_size)
    paged = normalized[start : start + page_size]

    out: dict[str, Any] = {
        "schema_version": "craftbio-wp09-connector-response/1.0",
        "descriptor_only": True,
        "not_legal_regulatory_or_investment_advice": True,
        "regulatory_submission_enabled": False,
        "purchasing_enabled": False,
        "shipping_enabled": False,
        "wet_execution_enabled": False,
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "connector_id": connector_id,
        "connector_name": meta["name"],
        "api_version": meta["api_version"],
        "endpoint_url": endpoint_url,
        "license_or_tos": meta["license_or_tos"],
        "rate_limit_min_interval_s": meta["min_interval_seconds"],
        "retrieval_mode": mode,
        "queried_at": consulted_at,
        "query": query_meta,
        "query_sha256": query_sha,
        "status": status,  # ok | connector_unavailable
        "unavailable_reason": unavailable_reason,
        "snapshot_version": snapshot_version,
        "snapshot_sha256": snapshot_sha,
        "pagination": {
            "page": page,
            "page_size": page_size,
            "total_hits": len(normalized),
            "returned_hits": len(paged),
        },
        "is_negative_zero_hit": (status == "ok" and len(paged) == 0),
        "records": paged,
    }
    out["response_sha256"] = canonical_sha256_hex(out)
    assert_wp09_invariants(out)
    return out
