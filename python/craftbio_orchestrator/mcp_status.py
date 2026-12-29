"""WP-10 Strictly Read-Only Local Campaign Status API, JSON-RPC 2.0 STDIO MCP Server & `craftbiod` Manifest.

// SCOPE-GUARD:
// - Strictly READ-ONLY: zero filesystem writes, zero network calls, zero purchasing/execution hooks.
// - Enforces `assert_privacy_safe_path` and `assert_no_pii_or_clinical_identifiers` on every response
//   so neither restricted private folders nor identifiable clinical data can ever leak.
// - Emits a drop-in `craftbio-daemon` (`registry.d/*.json`) compatible `ToolManifest` while preserving
//   `craftbio-daemon`'s strict `private -> public` dependency direction.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

from craftbio_pkpd.omics_bridge import assert_privacy_safe_path
from craftbio_regulatory.guardrails import assert_no_pii_or_clinical_identifiers


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_campaign_dir() -> Path:
    return _repo_root() / "orchestration" / "wp10"


def _read_safe_json(path: Path) -> dict[str, Any]:
    # // SCOPE-GUARD: Block restricted local-private paths and verify zero PII before returning
    assert_privacy_safe_path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Campaign artifact not found: {path.name}")
    data = json.loads(path.read_text(encoding="utf-8"))
    assert_no_pii_or_clinical_identifiers(data)
    return data


def read_campaign_status(campaign_dir: Path | None = None) -> dict[str, Any]:
    """Read-only campaign overview (no raw paths leaked, PII-checked)."""
    cdir = Path(campaign_dir) if campaign_dir else default_campaign_dir()
    st = _read_safe_json(cdir / "campaign_state.json")
    return {
        "read_only": True,
        "campaign_id": st["campaign_id"],
        "title": st["title"],
        "lifecycle_state": st["lifecycle_state"],
        "round_number": st["round_number"],
        "indications": st["indications"],
        "human_targets": st["human_targets"],
        "n_pilots": len(st["pilots"]),
        "stale_gates": st["stale_gates"],
        "n_drift_alerts": len(st["drift_alerts"]),
        "ledger_final_chain_sha256": st.get("ledger_final_chain_sha256"),
        "guardrails": st["guardrails"],
        "disclaimer": st.get("disclaimer"),
    }


def read_campaign_gates(campaign_dir: Path | None = None) -> dict[str, Any]:
    cdir = Path(campaign_dir) if campaign_dir else default_campaign_dir()
    st = _read_safe_json(cdir / "campaign_state.json")
    return {
        "read_only": True,
        "campaign_id": st["campaign_id"],
        "lifecycle_state": st["lifecycle_state"],
        "stale_gates": st["stale_gates"],
        "gate_states": st["gate_states"],
        "pilots_gate_matrix": [
            {
                "pilot_slug": p["pilot_slug"],
                "human_target": p["human_target"],
                "indication": p["indication"],
                "lead_candidate_id": p["lead_candidate_id"],
                "gate_verdicts": p["gate_verdicts"],
            }
            for p in st["pilots"]
        ],
    }


def read_model_registry(campaign_dir: Path | None = None) -> dict[str, Any]:
    cdir = Path(campaign_dir) if campaign_dir else default_campaign_dir()
    reg = _read_safe_json(cdir / "model_registry.json")
    return {
        "read_only": True,
        "registry_version": reg["registry_version"],
        "n_models": reg["n_models"],
        "status_counts": reg["status_counts"],
        "registry_sha256": reg["registry_sha256"],
        "models": reg["models"],
    }


def read_drift_alerts(campaign_dir: Path | None = None) -> dict[str, Any]:
    cdir = Path(campaign_dir) if campaign_dir else default_campaign_dir()
    return {"read_only": True, **_read_safe_json(cdir / "drift_report.json")}


def read_next_round_proposal(campaign_dir: Path | None = None) -> dict[str, Any]:
    cdir = Path(campaign_dir) if campaign_dir else default_campaign_dir()
    return {"read_only": True, **_read_safe_json(cdir / "next_round_proposal.json")}


def read_executive_portfolio(portfolio_dir: Path | None = None) -> dict[str, Any]:
    """Read-only summary of CraftBio's real Executive Pre-G7 Therapeutic Portfolio (PNPLA3 + KRAS + GLP1R/GCGR)."""
    pdir = Path(portfolio_dir) if portfolio_dir else (_repo_root() / "programs" / "executive_pre_g7_portfolio")
    env = _read_safe_json(pdir / "executive_pre_g7_portfolio_dossier.json")
    pl = env["payload"]
    return {
        "read_only": True,
        "synthetic_pilot": bool(env.get("synthetic_pilot", False)),
        "envelope_id": env["envelope_id"],
        "content_sha256": env["content_sha256"],
        "guardrails": env["guardrails"],
        "portfolio_summary": pl["portfolio_summary"],
        "ranked_pre_g7_leads": [
            {
                "portfolio_rank": r["portfolio_rank"],
                "program_id": r["program_id"],
                "candidate_id": r["candidate_id"],
                "indication": r["indication"],
                "human_target": r["human_target"],
                "modality": r["modality"],
                "net_voi_utility": r["voi_scoring"]["net_voi_utility"],
                "g7_tier12_estimated_cost_usd": r["g7_tier12_estimated_cost_usd"],
                "gate_statuses": r["gate_statuses"],
                "unconditional_pass_issued": r["unconditional_pass_issued"],
            }
            for r in pl["ranked_pre_g7_leads"]
        ],
        "budget_allocation_scenarios": pl["budget_allocation_scenarios"],
        "n_preserved_dbtl_negatives": len(pl["preserved_dbtl_negative_results"]),
        "disclaimers": env.get("disclaimers", []),
    }


def build_craftbiod_tool_manifest(*, campaign_dir: Path | None = None) -> dict[str, Any]:
    """Emit a `craftbio-daemon` (`crates/daemon-core/src/registry.rs::ToolManifest`) compatible drop-in manifest."""
    # NOTE: Relative/symbolic binary reference avoids leaking private filesystem roots
    return {
        "tool_id": "craftbio-campaign",
        "display_name": "CraftBio WP-10 DBTL Campaign & ModelRegistry Status (Read-Only)",
        "binary_path": "craftbio-campaign",
        "version_hint": "1.0.0",
        "is_private": False,
        "allows_external_network": False,
        "capabilities": [
            {
                "id": "campaign.status",
                "description": "Read-only summary of WP-10 CampaignState v1.2.0 lifecycle, guardrails, and ledger hash.",
                "cli_subcommand": ["status"],
                "allows_external_network": False,
            },
            {
                "id": "campaign.gates",
                "description": "Read-only G0-G10 gate states, stale flags, and per-pilot gate verdict matrix.",
                "cli_subcommand": ["gates"],
                "allows_external_network": False,
            },
            {
                "id": "campaign.models",
                "description": "Read-only centralized ModelRegistry with real WP-02/04/07 calibration metrics and AD limits.",
                "cli_subcommand": ["models"],
                "allows_external_network": False,
            },
            {
                "id": "campaign.drift",
                "description": "Read-only ModelRegistry drift alerts blocking unconditional gate promotion.",
                "cli_subcommand": ["drift"],
                "allows_external_network": False,
            },
            {
                "id": "campaign.next_round",
                "description": "Read-only explainable VOI Gate G7 next-round assay proposal (descriptor-only).",
                "cli_subcommand": ["next-round"],
                "allows_external_network": False,
            },
            {
                "id": "campaign.portfolio",
                "description": "Read-only Executive Pre-G7 Therapeutic Portfolio summary across PNPLA3 (MASLD), KRAS (cancer), and GLP1R/GCGR (diabetes/MASLD).",
                "cli_subcommand": ["portfolio"],
                "allows_external_network": False,
            },
        ],
    }


MCP_TOOLS: list[dict[str, Any]] = [
    {
        "name": "campaign_status",
        "description": "Read-only WP-10 DBTL campaign status, lifecycle state, guardrails, and SHA-256 ledger chain.",
        "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False},
    },
    {
        "name": "campaign_gates",
        "description": "Read-only G0-G10 gate decisions, stale flags, and 5-pilot gate matrix.",
        "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False},
    },
    {
        "name": "model_registry",
        "description": "Read-only centralized ModelRegistry (WP-02..WP-09) with calibration metrics and AD limits.",
        "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False},
    },
    {
        "name": "drift_alerts",
        "description": "Read-only drift alerts across datasets, versions, metrics, AD boundaries, and novel chemistries.",
        "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False},
    },
    {
        "name": "next_round_proposal",
        "description": "Read-only explainable VOI Gate G7 experimental validation proposal (descriptor-only, zero execution).",
        "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False},
    },
    {
        "name": "executive_portfolio",
        "description": "Read-only Executive Pre-G7 Therapeutic Portfolio (PNPLA3 MASLD + KRAS Cancer + GLP1R/GCGR Diabetes/MASLD) with VOI ranking & CRO budget scenarios.",
        "inputSchema": {"type": "object", "properties": {}, "additionalProperties": False},
    },
]

MCP_RESOURCES: list[dict[str, str]] = [
    {"uri": "craftbio://campaign/state", "name": "Campaign State", "mimeType": "application/json"},
    {"uri": "craftbio://campaign/gates", "name": "Campaign Gates G0-G10", "mimeType": "application/json"},
    {"uri": "craftbio://campaign/models", "name": "Model Registry", "mimeType": "application/json"},
    {"uri": "craftbio://campaign/drift", "name": "Drift Alerts", "mimeType": "application/json"},
    {"uri": "craftbio://campaign/next-round", "name": "Next-Round G7 Proposal", "mimeType": "application/json"},
    {"uri": "craftbio://campaign/portfolio", "name": "Executive Pre-G7 Portfolio", "mimeType": "application/json"},
]


def handle_mcp_request(
    req: dict[str, Any], *, campaign_dir: Path | None = None
) -> dict[str, Any]:
    """Handle one local JSON-RPC 2.0 MCP request strictly in read-only mode (no network, no writes)."""
    req_id = req.get("id")
    method = str(req.get("method") or "")
    params = req.get("params") or {}

    try:
        if method == "initialize":
            result = {
                "protocolVersion": "2024-11-05",
                "serverInfo": {"name": "craftbio-campaign-readonly-mcp", "version": "1.0.0"},
                "capabilities": {"tools": {}, "resources": {}},
            }
        elif method == "tools/list":
            result = {"tools": MCP_TOOLS}
        elif method == "tools/call":
            tname = str(params.get("name") or "")
            dispatch = {
                "campaign_status": read_campaign_status,
                "campaign_gates": read_campaign_gates,
                "model_registry": read_model_registry,
                "drift_alerts": read_drift_alerts,
                "next_round_proposal": read_next_round_proposal,
                "executive_portfolio": lambda _cdir: read_executive_portfolio(),
            }
            if tname not in dispatch:
                return {
                    "jsonrpc": "2.0",
                    "id": req_id,
                    "error": {"code": -32601, "message": f"Unknown or non-read-only MCP tool '{tname}'"},
                }
            payload = dispatch[tname](campaign_dir)
            result = {"content": [{"type": "text", "text": json.dumps(payload, indent=2, ensure_ascii=False)}]}
        elif method == "resources/list":
            result = {"resources": MCP_RESOURCES}
        elif method == "resources/read":
            uri = str(params.get("uri") or "")
            uri_map = {
                "craftbio://campaign/state": read_campaign_status,
                "craftbio://campaign/gates": read_campaign_gates,
                "craftbio://campaign/models": read_model_registry,
                "craftbio://campaign/drift": read_drift_alerts,
                "craftbio://campaign/next-round": read_next_round_proposal,
                "craftbio://campaign/portfolio": lambda _cdir: read_executive_portfolio(),
            }
            if uri not in uri_map:
                return {
                    "jsonrpc": "2.0",
                    "id": req_id,
                    "error": {"code": -32602, "message": f"Unknown MCP resource URI '{uri}'"},
                }
            payload = uri_map[uri](campaign_dir)
            result = {
                "contents": [
                    {"uri": uri, "mimeType": "application/json", "text": json.dumps(payload, indent=2, ensure_ascii=False)}
                ]
            }
        else:
            return {
                "jsonrpc": "2.0",
                "id": req_id,
                "error": {"code": -32601, "message": f"Unsupported MCP method '{method}' (read-only server)"},
            }
        return {"jsonrpc": "2.0", "id": req_id, "result": result}
    except Exception as exc:
        return {
            "jsonrpc": "2.0",
            "id": req_id,
            "error": {"code": -32000, "message": str(exc)},
        }


def serve_mcp_stdio(*, campaign_dir: Path | None = None) -> int:
    """Run local JSON-RPC 2.0 STDIO read-only MCP loop (newline-delimited JSON)."""
    for line in sys.stdin:
        s = line.strip()
        if not s:
            continue
        req = json.loads(s)
        resp = handle_mcp_request(req, campaign_dir=campaign_dir)
        sys.stdout.write(json.dumps(resp, ensure_ascii=False) + "\n")
        sys.stdout.flush()
    return 0
