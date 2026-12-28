"""Governed Read-Only Commercial CADD Ingestion Adapter (`craftbio-contract/1.0`).

Allows external collaborators running commercial modeling platforms (e.g., Schrödinger `FEP+`, `Glide`,
`BioLuminate AggScore`; CCG `MOE`; OpenEye `Orion`; Certara `Simcyp`) to import exported CSV/JSON
prediction tables into CraftBio's SHA-256 auditable Campaign/Gate pipeline WITHOUT coupling proprietary
libraries or violating CraftBio's epistemic & clean-room rules (`AGENTS.md` line 52).

// SCOPE-GUARD:
// - Read-only tabular/JSON import ONLY; zero proprietary file parsers, zero proprietary code/assets.
// - Enforces WP-01 `human_target_allowlist.json` (`(human_target, indication)`) on every imported row.
// - Blocks epistemic inflation: commercial in silico calculations (`FEP+`, `Glide`, `AggScore`, `Simcyp`)
//   are ALWAYS stamped `evidence_type="predicted"` and `calibration_status="uncalibrated_pending_wp02"`
//   (any row claiming `evidence_type="measured"` or `unconditional_pass=True` is rejected with ValueError!).
// - Appends `EvidenceItem` ONLY to ledgers (zero `ModelCard` -> WP-10 frozen 48 ModelCards preserved).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    MANDATORY_NON_ADVICE_DISCLAIMER,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist

SUPPORTED_COMMERCIAL_ENGINES: dict[str, dict[str, str]] = {
    "schrodinger_fep_plus": {
        "display_name": "External Collaborator Export: FEP+ / Protein-RNA FEP+ Alchemical RBFE",
        "default_unit": "kcal_mol_ddg_bind",
        "gate_ref": "G5",
        "model_card_ref": "MC-WP12-STRUCT-G5",
    },
    "schrodinger_glide": {
        "display_name": "External Collaborator Export: Glide SP/XP / Glide-RNA Docking Score",
        "default_unit": "kcal_mol_docking_score",
        "gate_ref": "G5",
        "model_card_ref": "MC-WP12-STRUCT-G5",
    },
    "schrodinger_bioluminate_aggscore": {
        "display_name": "External Collaborator Export: BioLuminate 3D AggScore / Residue Scan",
        "default_unit": "aggscore_dimensionless",
        "gate_ref": "G4",
        "model_card_ref": "MC-WP04-PEP-AGGREGATION",
    },
    "ccg_moe": {
        "display_name": "External Collaborator Export: CCG MOE Amber10:EHT / Patch Analyzer",
        "default_unit": "kcal_mol_gbvi_wsa",
        "gate_ref": "G5",
        "model_card_ref": "MC-WP12-STRUCT-G5",
    },
    "openeye_orion_fep": {
        "display_name": "External Collaborator Export: OpenEye Orion Alchemical RBFE / FRED",
        "default_unit": "kcal_mol_ddg_bind",
        "gate_ref": "G5",
        "model_card_ref": "MC-WP12-STRUCT-G5",
    },
    "certara_simcyp": {
        "display_name": "External Collaborator Export: Certara Simcyp Whole-Body PBPK Simulation",
        "default_unit": "hours_t_half_systemic",
        "gate_ref": "G6",
        "model_card_ref": "MC-WP07-PBPK-THALF",
    },
}


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def parse_commercial_export_table(export_path: Path) -> tuple[list[dict[str, Any]], str]:
    """Read a collaborator CSV or JSON prediction table and return `(rows, raw_sha256)`."""
    p = Path(export_path).resolve()
    if not p.is_file():
        raise FileNotFoundError(f"Commercial export file not found: {p}")
    raw = p.read_bytes()
    if len(raw) > 16 * 1024 * 1024:
        raise ValueError(f"Commercial export exceeds 16 MiB safety bound: {len(raw)} bytes")
    sha = _sha256_bytes(raw)
    txt = raw.decode("utf-8")

    if p.suffix.lower() == ".json":
        doc = json.loads(txt)
        rows = list(doc["records"]) if isinstance(doc, dict) and "records" in doc else list(doc)
    else:
        reader = csv.DictReader(txt.splitlines())
        rows = [dict(r) for r in reader]

    if not rows:
        raise ValueError(f"Commercial export contains zero prediction records: {p}")
    return rows, sha


def ingest_commercial_cadd_export(
    export_path: Path,
    *,
    engine_key: str,
    tool_version: str,
    out_envelope_path: Path | None = None,
    out_ledger_path: Path | None = None,
    date: str = "2026-12-27T12:30:00Z",
) -> dict[str, Any]:
    """Validate, scope-check, and wrap an external commercial CADD prediction table in `craftbio-contract/1.0`."""
    if engine_key not in SUPPORTED_COMMERCIAL_ENGINES:
        raise ValueError(
            f"Unsupported commercial engine_key={engine_key!r}; valid={sorted(SUPPORTED_COMMERCIAL_ENGINES)}"
        )
    meta = SUPPORTED_COMMERCIAL_ENGINES[engine_key]
    if not str(tool_version).strip():
        raise ValueError("Explicit tool_version is required for provenance")

    rows, raw_sha = parse_commercial_export_table(export_path)
    al = load_allowlist()

    normalized: list[dict[str, Any]] = []
    indications: set[str] = set()
    targets: set[str] = set()
    modalities: set[str] = set()

    for idx, row in enumerate(rows, start=1):
        cid = str(row.get("candidate_id") or "").strip()
        tgt = str(row.get("human_target") or "").strip()
        ind = str(row.get("indication") or "").strip()
        mod = str(row.get("modality") or "").strip()
        if not cid or not tgt or not ind or not mod:
            raise ValueError(f"Row {idx} missing mandatory candidate_id/human_target/indication/modality: {row}")

        # // SCOPE-GUARD: Enforce WP-01 human target & indication allowlist
        enforce_scope(tgt, ind)

        # // SCOPE-GUARD: Block epistemic overclaiming (in silico commercial tools != wet-lab measurements!)
        claimed_ev = str(row.get("evidence_type") or "predicted").strip().lower()
        if claimed_ev == "measured":
            raise ValueError(
                f"EPISTEMIC_GUARD_VIOLATION on row {idx} ({cid}): commercial CADD export ({engine_key}) "
                "cannot be ingested as evidence_type='measured'; wet-lab assays belong exclusively to Gate G7."
            )
        claimed_gate = str(row.get("gate_decision") or "").strip().lower()
        if claimed_gate == "pass" or str(row.get("unconditional_pass") or "").strip().lower() == "true":
            raise ValueError(
                f"EPISTEMIC_GUARD_VIOLATION on row {idx} ({cid}): commercial CADD prediction cannot grant "
                "unconditional Gate 'pass' without Gate G7 experimental validation."
            )

        try:
            val = float(row["value"])
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"Row {idx} ({cid}) missing numeric 'value'") from exc

        unc_raw = row.get("uncertainty")
        unc = round(float(unc_raw), 4) if unc_raw not in (None, "") else None
        unit = str(row.get("unit") or meta["default_unit"]).strip()
        is_neg = str(row.get("is_negative_result") or "").strip().lower() in ("true", "1", "yes")
        notes = str(row.get("notes") or "").strip()

        normalized.append(
            {
                "candidate_id": cid,
                "human_target": tgt,
                "indication": ind,
                "modality": mod,
                "value": round(val, 4),
                "uncertainty": unc,
                "unit": unit,
                "evidence_type": "predicted",
                "calibration_status": "uncalibrated_pending_wp02",
                "max_allowed_gate_contribution": "conditional_pass",
                "is_negative_result": is_neg,
                "notes": notes,
            }
        )
        indications.add(ind)
        targets.add(tgt)
        modalities.add(mod)

    payload: dict[str, Any] = {
        "schema_version": "craftbio-commercial-cadd-ingest/1.0",
        "ingested_at": date,
        "engine_key": engine_key,
        "engine_display_name": meta["display_name"],
        "tool_version": str(tool_version).strip(),
        "raw_export_filename": Path(export_path).name,
        "raw_export_sha256": raw_sha,
        "n_records_ingested": len(normalized),
        "n_negative_records_preserved": sum(1 for r in normalized if r["is_negative_result"]),
        "unconditional_pass_issued": False,
        "records": normalized,
    }
    payload_sha = canonical_sha256_hex(payload)

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "evidence_bundle",
        "envelope_id": f"ENV-COMM-INGEST-{payload_sha[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_interop.commercial_ingest",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": sorted(indications),
            "human_targets": sorted(targets),
            "modalities": sorted(modalities),
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": f"{meta['display_name']} ({Path(export_path).name})",
            "url_or_path": Path(export_path).name,
            "version": str(tool_version).strip(),
            "sha256": raw_sha,
            "date": date,
        },
        "evidence_type": "predicted",
        "payload": payload,
        "uncertainty": {
            "level": "moderate",
            "summary": (
                f"Ingested {len(normalized)} external {engine_key} ({tool_version}) predictions verified by SHA-256 "
                f"({raw_sha[:12]}...). Strictly governed as `evidence_type='predicted'` and `uncalibrated_pending_wp02` "
                "until benchmarked in craftbio-bench WP-02 and confirmed in Gate G7."
            ),
            "applicability_domain_status": "borderline",
        },
        "calibration_status": "uncalibrated_pending_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "Clean-room read-only ingestion of external collaborator CADD predictions: trademarks belong to their respective owners (no affiliation); predictions remain `uncalibrated_pending_wp02`.",
        ],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": False,
    }
    envelope["content_sha256"] = compute_envelope_content_sha256(envelope)
    vrep = validate_contract_envelope(envelope)
    if not vrep["valid"]:
        raise ValueError(f"Commercial CADD ingestion ContractEnvelope invalid: {vrep['errors']}")

    if out_envelope_path is not None:
        out_envelope_path.parent.mkdir(parents=True, exist_ok=True)
        out_envelope_path.write_text(json.dumps(envelope, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    if out_ledger_path is not None:
        out_ledger_path.parent.mkdir(parents=True, exist_ok=True)
        if out_ledger_path.exists():
            out_ledger_path.unlink()
        for idx, rec in enumerate(normalized, start=1):
            ev = {
                "schema_version": PNT_SCHEMA_VERSION,
                "id": f"EV-COMM-{engine_key.upper()}-{idx:03d}",
                "indication": rec["indication"],
                "human_target": rec["human_target"],
                "type": "predicted",
                "value": rec["value"],
                "unit": rec["unit"],
                "source": f"{meta['display_name']} ({Path(export_path).name})",
                "tool": engine_key,
                "tool_version": str(tool_version).strip(),
                "sha256": raw_sha,
                "date": date,
                "interpretation": (
                    f"Candidate {rec['candidate_id']} ({rec['modality']}): {engine_key}={rec['value']} {rec['unit']} "
                    f"(uncertainty={rec['uncertainty']}; notes={rec['notes'] or 'n/a'}). Governed as predicted / uncalibrated_pending_wp02."
                ),
                "model_card_ref": meta["model_card_ref"],
                "gate_ref": meta["gate_ref"],
                "is_negative_result": rec["is_negative_result"],
                "provenance_author": "CraftBio Commercial CADD Read-Only Ingestor",
                "synthetic_pilot": False,
            }
            append_ledger_entry(
                out_ledger_path,
                entry_id=f"COMM-{engine_key.upper()}-{idx:03d}-{rec['candidate_id']}",
                entity_type="EvidenceItem",
                payload=ev,
                author="CraftBio Commercial CADD Read-Only Ingestor",
                date=date,
                source=f"commercial_cadd:{engine_key}:{Path(export_path).name}",
                allowlist=al,
            )

    return envelope


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Ingest an external collaborator commercial CADD table into CraftBio")
    parser.add_argument("export_path", type=Path)
    parser.add_argument("--engine", required=True, choices=sorted(SUPPORTED_COMMERCIAL_ENGINES))
    parser.add_argument("--tool-version", required=True)
    parser.add_argument("--out-envelope", type=Path, default=None)
    parser.add_argument("--out-ledger", type=Path, default=None)
    args = parser.parse_args(argv)
    env = ingest_commercial_cadd_export(
        args.export_path,
        engine_key=args.engine,
        tool_version=args.tool_version,
        out_envelope_path=args.out_envelope,
        out_ledger_path=args.out_ledger,
    )
    print(json.dumps({"envelope_id": env["envelope_id"], "content_sha256": env["content_sha256"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
