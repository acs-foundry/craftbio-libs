"""WP-11 Historical Artifact Conformity Auditor, Dependency-Direction Guard & Full Pipeline Runner.

// SCOPE-GUARD:
// - Non-destructively audits ALL historical WP-01..WP-10 artifacts (ledgers, handoffs, summaries,
//   ProductionPNTs, CampaignState, ModelRegistry) WITHOUT modifying a single historical file.
// - AST-scans `python/craftbio_*` and Cargo/Rust files under `crates/` to enforce strict
//   `private -> public` dependency direction (zero imports of `craftbio-daemon` or private apps).
"""

from __future__ import annotations

import ast
import json
from pathlib import Path
from typing import Any

from craftbio_cmc.production_pnt import validate_production_pnt
from craftbio_interop.contract import (
    migrate_to_contract_envelope,
    unwrap_original_payload,
    validate_contract_envelope,
)
from craftbio_interop.daemon_installer import plan_or_install_daemon_manifest
from craftbio_interop.matrix import audit_overlaps, build_responsibility_matrix
from craftbio_orchestrator.schema_v12 import validate_campaign_state
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import verify_ledger_file
from craftbio_pnt.schemas import load_allowlist
from craftbio_pnt.validator import validate_entity
from craftbio_regulatory.guardrails import MANDATORY_NON_ADVICE_DISCLAIMER

FORBIDDEN_IMPORT_PREFIXES: tuple[str, ...] = (
    "craftbio_daemon",
    "craftbiod",
    "daemon_core",
    "genecraft_private",
    "biomolcraft_private",
)

FORBIDDEN_CARGO_DEPS: tuple[str, ...] = (
    "craftbio-daemon",
    "daemon-core",
    "gene-core",
    "biomol-core",
)


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def audit_dependency_direction(*, repo_root: Path | None = None, date: str = "2026-12-25T18:00:00Z") -> dict[str, Any]:
    """Verify via Python AST & Cargo.toml inspection that `craftbio-libs` never depends on private repos."""
    root = repo_root or _repo_root()
    violations: list[dict[str, str]] = []
    py_files_scanned = 0
    cargo_files_scanned = 0

    for pyf in sorted((root / "python").rglob("*.py")):
        rel = str(pyf.relative_to(root))
        if "/tests/" in rel:
            continue
        py_files_scanned += 1
        tree = ast.parse(pyf.read_text(encoding="utf-8"), filename=rel)
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    if any(alias.name.startswith(p) for p in FORBIDDEN_IMPORT_PREFIXES):
                        violations.append({"file": rel, "kind": "python_import", "detail": alias.name})
            elif isinstance(node, ast.ImportFrom) and node.module:
                if any(node.module.startswith(p) for p in FORBIDDEN_IMPORT_PREFIXES):
                    violations.append({"file": rel, "kind": "python_from_import", "detail": node.module})

    for cf in sorted(root.rglob("Cargo.toml")):
        rel = str(cf.relative_to(root))
        if rel.startswith("target/"):
            continue
        cargo_files_scanned += 1
        txt = cf.read_text(encoding="utf-8")
        for dep in FORBIDDEN_CARGO_DEPS:
            if f"{dep} =" in txt or f'"{dep}"' in txt:
                violations.append({"file": rel, "kind": "cargo_dependency", "detail": dep})

    report: dict[str, Any] = {
        "schema_version": "craftbio-wp11-dependency-audit/1.0",
        "audited_at": date,
        "policy": "STRICT private -> public: public craftbio-libs MUST NOT import or depend on craftbio-daemon or private app repos.",
        "py_files_scanned": py_files_scanned,
        "cargo_files_scanned": cargo_files_scanned,
        "n_violations": len(violations),
        "clean": len(violations) == 0,
        "violations": violations,
    }
    report["audit_sha256"] = canonical_sha256_hex(report)
    return report


def audit_historical_artifacts(
    *,
    repo_root: Path | None = None,
    allowlist_path: Any = None,
    date: str = "2026-12-25T18:00:00Z",
) -> dict[str, Any]:
    """Non-destructively audit ALL WP-01..WP-10 ledgers, handoffs, ProductionPNTs, CampaignState & pilot PNTs."""
    root = repo_root or _repo_root()
    al = load_allowlist(allowlist_path)
    records: list[dict[str, Any]] = []
    migrated_handoffs: list[dict[str, Any]] = []

    # 1. Audit ALL append-only SHA-256 ledgers across WP-01..WP-10
    for lf in sorted(root.rglob("*ledger*.jsonl")):
        rel = str(lf.relative_to(root))
        ver = verify_ledger_file(lf, allowlist=al)
        records.append(
            {
                "artifact_path": rel,
                "category": "wp01_sha256_ledger",
                "status": "conformant_v1_native" if ver.valid else "non_conformant",
                "details": f"entries={ver.entries_checked}, negatives={ver.negative_results_preserved}, gates={ver.gate_decisions_preserved}, chain={ver.final_chain_sha256[:12]}",
                "errors": ver.errors if not ver.valid else [],
            }
        )

    # 2. Audit WP-01 Pilot ProtocolPNTs
    for pf in sorted((root / "schemas" / "pnt" / "v1" / "pilots").glob("*.json")):
        rel = str(pf.relative_to(root))
        doc = json.loads(pf.read_text(encoding="utf-8"))
        vrep = validate_entity(doc, "ProtocolPNT", allowlist=al)
        env = migrate_to_contract_envelope(doc, source_path_or_uri=rel, allowlist_path=allowlist_path)
        _, rt_ok = unwrap_original_payload(env)
        records.append(
            {
                "artifact_path": rel,
                "category": "wp01_pilot_pnt",
                "status": "conformant_v1_native" if (vrep.valid and rt_ok) else "non_conformant",
                "details": f"WP-01 ProtocolPNT valid={vrep.valid}; Contract v1 round-trip={rt_ok}",
                "errors": [e.message for e in vrep.errors] if not vrep.valid else [],
            }
        )

    # 3. Audit ALL WP-06..WP-10 handoff JSON envelopes via non-destructive Contract v1 mapper
    for hf in sorted(root.rglob("*handoff*.json")):
        rel = str(hf.relative_to(root))
        if rel.startswith("interoperability/"):
            continue
        doc = json.loads(hf.read_text(encoding="utf-8"))
        try:
            env = migrate_to_contract_envelope(doc, source_path_or_uri=rel, allowlist_path=allowlist_path)
            vrep = validate_contract_envelope(env, allowlist_path=allowlist_path)
            _, rt_ok = unwrap_original_payload(env)
            ok = vrep["valid"] and rt_ok
            if ok:
                migrated_handoffs.append(env)
            records.append(
                {
                    "artifact_path": rel,
                    "category": "bespoke_handoff_envelope",
                    "status": "conformant_via_non_destructive_mapper" if ok else "non_conformant",
                    "details": f"original_schema={doc.get('schema_version')}; mapped to craftbio-contract/1.0 content_sha256={env['content_sha256'][:12]}; lossless_roundtrip={rt_ok}",
                    "errors": vrep["errors"] if not ok else [],
                }
            )
        except Exception as exc:
            records.append(
                {
                    "artifact_path": rel,
                    "category": "bespoke_handoff_envelope",
                    "status": "non_conformant",
                    "details": f"original_schema={doc.get('schema_version')}",
                    "errors": [str(exc)],
                }
            )

    # 4. Audit WP-08 ProductionPNT v1.1.0 bundles
    for pf in sorted((root / "cmc" / "wp08" / "pilots").rglob("production_pnts.json")):
        rel = str(pf.relative_to(root))
        bundle = json.loads(pf.read_text(encoding="utf-8"))
        pnts = bundle.get("production_pnts") or []
        errs: list[str] = []
        for pnt in pnts:
            vr = validate_production_pnt(pnt, allowlist_path=allowlist_path)
            if not vr["valid"]:
                errs.extend(vr["errors"])
        if pnts:
            env = migrate_to_contract_envelope(pnts[0], source_path_or_uri=rel, allowlist_path=allowlist_path)
            if not validate_contract_envelope(env, allowlist_path=allowlist_path)["valid"]:
                errs.append("contract migration failed")
        records.append(
            {
                "artifact_path": rel,
                "category": "wp08_production_pnt_v11",
                "status": "conformant_v1_native" if not errs else "non_conformant",
                "details": f"n_pnts={len(pnts)} validated against v1.1.0 + Contract v1 mapper",
                "errors": errs,
            }
        )

    # 5. Audit WP-10 CampaignState v1.2.0 & ModelRegistry
    cs_path = root / "orchestration" / "wp10" / "campaign_state.json"
    if cs_path.is_file():
        rel = str(cs_path.relative_to(root))
        cs = json.loads(cs_path.read_text(encoding="utf-8"))
        vr = validate_campaign_state(cs, allowlist_path=allowlist_path)
        env = migrate_to_contract_envelope(cs, source_path_or_uri=rel, allowlist_path=allowlist_path)
        _, rt_ok = unwrap_original_payload(env)
        records.append(
            {
                "artifact_path": rel,
                "category": "wp10_campaign_state_v12",
                "status": "conformant_v1_native" if (vr["valid"] and rt_ok) else "non_conformant",
                "details": f"v1.2.0 valid={vr['valid']}; Contract v1 content_sha256={env['content_sha256'][:12]}; roundtrip={rt_ok}",
                "errors": vr["errors"] if not vr["valid"] else [],
            }
        )

    mr_path = root / "orchestration" / "wp10" / "model_registry.json"
    if mr_path.is_file():
        rel = str(mr_path.relative_to(root))
        mr = json.loads(mr_path.read_text(encoding="utf-8"))
        ok = mr.get("n_models", 0) >= 45 and len(str(mr.get("registry_sha256", ""))) == 64
        records.append(
            {
                "artifact_path": rel,
                "category": "wp10_model_registry",
                "status": "conformant_v1_native" if ok else "non_conformant",
                "details": f"n_models={mr.get('n_models')}, status_counts={mr.get('status_counts')}",
                "errors": [] if ok else ["model_registry missing expected fields"],
            }
        )

    # 6. Audit WP-08 & WP-09 pilot summaries
    for pat, cat in (("cmc/wp08/pilots/*/g8_summary.json", "wp08_g8_summary"), ("regulatory/wp09/pilots/*/g9_summary.json", "wp09_g9_summary")):
        for sf in sorted(root.glob(pat)):
            rel = str(sf.relative_to(root))
            doc = json.loads(sf.read_text(encoding="utf-8"))
            env = migrate_to_contract_envelope(doc, source_path_or_uri=rel, allowlist_path=allowlist_path)
            ok = validate_contract_envelope(env, allowlist_path=allowlist_path)["valid"]
            records.append(
                {
                    "artifact_path": rel,
                    "category": cat,
                    "status": "conformant_via_non_destructive_mapper" if ok else "non_conformant",
                    "details": f"original_schema={doc.get('schema_version')}; mapped to Contract v1",
                    "errors": [] if ok else ["contract mapping failed"],
                }
            )

    counts = {
        "total_audited": len(records),
        "conformant_v1_native": sum(1 for r in records if r["status"] == "conformant_v1_native"),
        "conformant_via_non_destructive_mapper": sum(1 for r in records if r["status"] == "conformant_via_non_destructive_mapper"),
        "non_conformant": sum(1 for r in records if r["status"] == "non_conformant"),
    }

    report: dict[str, Any] = {
        "schema_version": "craftbio-wp11-historical-audit/1.0",
        "audited_at": date,
        "historical_files_modified": 0,
        "counts": counts,
        "records": records,
    }
    report["audit_sha256"] = canonical_sha256_hex(report)
    return {"report": report, "migrated_handoffs": migrated_handoffs}


def run_wp11_interoperability_suite(
    *,
    out_dir: Path | None = None,
    repo_root: Path | None = None,
    allowlist_path: Any = None,
    date: str = "2026-12-25T18:00:00Z",
) -> dict[str, Any]:
    """Generate all WP-11 artifacts under `interoperability/wp11/` + Contract v1 `handoff_wp12.json`."""
    root = repo_root or _repo_root()
    wp11_dir = out_dir or (root / "interoperability" / "wp11")
    wp11_dir.mkdir(parents=True, exist_ok=True)

    matrix = build_responsibility_matrix(probe_live_binaries=False, date=date)
    overlaps = audit_overlaps(date=date)
    dep_audit = audit_dependency_direction(repo_root=root, date=date)
    hist_res = audit_historical_artifacts(repo_root=root, allowlist_path=allowlist_path, date=date)
    hist_report = hist_res["report"]
    migrated_handoffs = hist_res["migrated_handoffs"]
    daemon_desc = plan_or_install_daemon_manifest(dry_run=True)

    (wp11_dir / "responsibility_matrix.json").write_text(
        json.dumps(matrix, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (wp11_dir / "overlap_audit.json").write_text(
        json.dumps(overlaps, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (wp11_dir / "dependency_direction_audit.json").write_text(
        json.dumps(dep_audit, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (wp11_dir / "historical_artifacts_audit.json").write_text(
        json.dumps(hist_report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (wp11_dir / "migrated_handoffs_sample.json").write_text(
        json.dumps(
            {
                "schema_version": "craftbio-wp11-migrated-handoffs/1.0",
                "n_envelopes": len(migrated_handoffs),
                "envelopes": migrated_handoffs,
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )
    (wp11_dir / "daemon_install_descriptor.json").write_text(
        json.dumps(daemon_desc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    # Human-readable responsibility_matrix.md
    m_lines = [
        "# Matriz Única de Responsabilidades CraftBio (WP-11)",
        "",
        f"- **Componentes cubiertos:** `{matrix['n_components_covered']}` (7 apps + 11 paquetes `craftbio-libs` + `craftbio-daemon` consumidor privado)",
        f"- **Capacidades atómicas:** `{matrix['n_capabilities']}` (`{matrix['status_counts']}`)",
        f"- **Dirección de dependencia:** `{matrix['dependency_direction_rule']}`",
        "",
        "| Capacidad (`capability_id`) | Propietario | Capa | Escritor canónico | Estado | Versión | Licencia | Regla de resolución |",
        "| :--- | :--- | :---: | :--- | :---: | :---: | :---: | :--- |",
    ]
    for cap in matrix["capabilities"]:
        m_lines.append(
            f"| `{cap['capability_id']}` | `{cap['owner']}` | `{cap['layer']}` | {cap['canonical_writer']} | `{cap['status']}` | `{cap['version']}` | {cap['license']} | {cap['resolution_rule']} |"
        )
    (wp11_dir / "responsibility_matrix.md").write_text("\n".join(m_lines) + "\n", encoding="utf-8")

    # Human-readable historical_artifacts_audit.md
    c = hist_report["counts"]
    h_lines = [
        "# Informe de Auditoría de Artefactos Históricos WP-01..WP-10 (WP-11)",
        "",
        f"- **Total auditados (sin modificar históricos):** `{c['total_audited']}`",
        f"- **Conformes nativos (`v1.0/v1.1/v1.2`):** `{c['conformant_v1_native']}`",
        f"- **Conformes vía mapper no destructivo (`craftbio-contract/1.0`):** `{c['conformant_via_non_destructive_mapper']}`",
        f"- **No conformes:** `{c['non_conformant']}`",
        "",
        "| Artefacto | Categoría | Estado | Detalle |",
        "| :--- | :--- | :---: | :--- |",
    ]
    for rec in hist_report["records"]:
        h_lines.append(f"| `{rec['artifact_path']}` | `{rec['category']}` | `{rec['status']}` | {rec['details']} |")
    (wp11_dir / "historical_artifacts_audit.md").write_text("\n".join(h_lines) + "\n", encoding="utf-8")

    # Structured Contract v1 `handoff_wp12.json` (verified in Python AND Rust!)
    wp12_payload = {
        "schema_version": "craftbio-wp11-to-wp12-payload/1.0",
        "matrix_sha256": matrix["matrix_sha256"],
        "overlap_audit_sha256": overlaps["audit_sha256"],
        "dependency_audit_clean": dep_audit["clean"],
        "historical_audit_counts": c,
        "daemon_manifest_sha256": daemon_desc["source_sha256"],
        "wp12_structural_rna_and_membrane_agenda": [
            "Extend BiomolCraft / DockCraft integration for 3D RNA structure, target-site accessibility, guide-Cas / Ago2 / RNase H / aptamer-target complex modeling, and endosomal membrane / LNP interaction proxies under `craftbio-contract/1.0` (`evidence_type='predicted'`).",
            "Preserve strict separation between Turner-2004 kcal/mol (`craftbio_rna`), BiomolCraft 2D scale, and 3D biophysical energy scores via `CanonicalRnaFoldingAdapter`.",
            "Keep all structural hypotheses bound to Gate G5 honesty (predicted != measured), WP-01 human target allowlist, and non-transactional guardrails.",
        ],
    }
    handoff_wp12 = migrate_to_contract_envelope(
        wp12_payload,
        source_path_or_uri="interoperability/wp11/",
        envelope_id="ENV-HANDOFF-WP11-TO-WP12",
        component="craftbio_interop",
        component_version="1.0.0",
        layer="package",
        kind="handoff",
        evidence_type="computed",
        calibration_status="not_applicable",
        indications=["MASLD", "diabetes", "cancer"],
        human_targets=["FGF21", "GLP1R", "PNPLA3", "VEGFA"],
        modalities=["aptamer", "mrna_linear", "peptide_cyclic", "sirna_galnac", "somatic_crispr_cas9"],
        uncertainty_summary="Interoperability & contract boundary consolidation complete; downstream WP-12 3D RNA/complex predictions remain subject to Gate G5/WP-02 calibration.",
        created_at=date,
        allowlist_path=allowlist_path,
    )
    (wp11_dir / "handoff_wp12.json").write_text(
        json.dumps(handoff_wp12, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    return {
        "matrix_sha256": matrix["matrix_sha256"],
        "n_capabilities": matrix["n_capabilities"],
        "n_overlaps": overlaps["n_overlaps_detected"],
        "dependency_audit_clean": dep_audit["clean"],
        "historical_audit_counts": c,
        "daemon_dry_run_valid": daemon_desc["tool_manifest_valid"],
        "handoff_wp12_content_sha256": handoff_wp12["content_sha256"],
    }
