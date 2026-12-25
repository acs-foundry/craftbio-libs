"""WP-03 Discovery / Mining module for peptides and GRCh38 human nucleic acid loci.

Invariants:
- Single source of truth for scope: WP-01 `human_target_allowlist.json` (`// SCOPE-GUARD:`).
- Verifies SHA-256 hashes of offline discovery catalogs against `manifest.json`.
- Reuses live installed CraftBio CLIs (`genecraft-cli`, `biomolcraft-cli`) for biochemical/NRPS
  and RNA 2D accessibility proxy annotation without duplicating predictors.
- PathCraft KG context is queried read-only when present and explicitly tagged
  `uncalibrated_pending_wp02` (never claimed as WP-02 calibrated).
"""

from __future__ import annotations

import hashlib
import json
import os
import sqlite3
import subprocess
from pathlib import Path
from typing import Any

from craftbio_bench.adapters import detect_cli_binary
from craftbio_discover.scope import (
    ScopeGuardError,
    check_scope,
    enforce_scope,
    load_allowlist_with_metadata,
)
from craftbio_pnt.canonical import canonical_sha256_hex


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_catalog_manifest() -> Path:
    return repo_root() / "discovery" / "wp03" / "catalogs" / "manifest.json"


def default_pathcraft_kg_path() -> Path:
    base = os.environ.get("CRAFT_DATA_DIR") or str(Path.home() / "Datos" / "CraftBio")
    return Path(base) / "knowledge" / "pathcraft_kg_v1.sqlite"


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _run_json_cli(cmd: list[str], *, timeout_s: int = 30) -> Any:
    proc = subprocess.run(
        cmd,
        check=False,
        capture_output=True,
        text=True,
        timeout=timeout_s,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"CLI command failed (rc={proc.returncode}): {' '.join(cmd)} | stderr={proc.stderr.strip()}"
        )
    return json.loads(proc.stdout)


def verify_catalog_manifest(
    manifest_path: Path | None = None,
    *,
    allowlist_path: Path | None = None,
) -> dict[str, Any]:
    """Verify SHA-256 integrity and WP-01 scope compliance of all WP-03 discovery catalogs."""
    mpath = manifest_path or default_catalog_manifest()
    if not mpath.is_file():
        return {"valid": False, "catalogs": [], "errors": [f"manifest not found: '{mpath}'"]}

    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    errors: list[str] = []
    checked: list[dict[str, Any]] = []
    # Validate allowlist up front (default-deny if missing)
    try:
        load_allowlist_with_metadata(allowlist_path)
    except ScopeGuardError as exc:
        return {"valid": False, "catalogs": [], "errors": [str(exc)]}

    for entry in manifest.get("catalogs") or []:
        cid = str(entry["catalog_id"])
        cpath = mpath.parent / entry["file"]
        if not cpath.is_file():
            errors.append(f"missing catalog file '{cpath}'")
            continue
        actual_sha = _sha256_file(cpath)
        if actual_sha != entry["sha256"]:
            errors.append(
                f"catalog '{cid}' SHA-256 mismatch: manifest={entry['sha256']} actual={actual_sha}"
            )
        rows = [
            json.loads(line)
            for line in cpath.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        if len(rows) != int(entry["n_records"]):
            errors.append(
                f"catalog '{cid}' record count mismatch: manifest={entry['n_records']} actual={len(rows)}"
            )
        for row in rows:
            # // SCOPE-GUARD: Every catalog record must pass WP-01 target+indication allowlist.
            sc = check_scope(
                row.get("human_target"),
                row.get("indication"),
                allowlist_path=allowlist_path,
            )
            if not sc.allowed:
                rid = row.get("seed_id") or row.get("locus_id") or "<unknown>"
                errors.append(f"catalog '{cid}' record '{rid}': {sc.reason}")

        checked.append(
            {
                "catalog_id": cid,
                "version": entry["version"],
                "n_records": len(rows),
                "sha256": actual_sha,
            }
        )

    return {
        "valid": len(errors) == 0,
        "manifest_sha256": _sha256_file(mpath),
        "catalogs": checked,
        "errors": errors,
    }


def query_pathcraft_kg_context(
    target_symbol: str,
    *,
    kg_path: Path | None = None,
) -> dict[str, Any]:
    """Read-only lookup of human target context in PathCraft KG, tagged `uncalibrated_pending_wp02`."""
    path = kg_path or default_pathcraft_kg_path()
    if not path.is_file():
        return {
            "available": False,
            "calibration_status": "uncalibrated_pending_wp02",
            "note": f"PathCraft KG not found at '{path}'; discovery proceeds without KG enrichment.",
        }

    try:
        con = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        cur = con.cursor()
        kb_row = cur.execute("SELECT key, value FROM kb_manifest").fetchall()
        kb_meta = {str(k): str(v) for k, v in kb_row}
        row = cur.execute(
            """
            SELECT symbol, display_name, entity_kind, compartment, has_ectodomain,
                   has_druggable_pocket, is_essential_hub, max_clinical_phase,
                   clinical_modalities, genetic_evidence_score, safety_liabilities,
                   human_genetic_diseases
            FROM entities
            WHERE symbol = ?
            LIMIT 1
            """,
            (target_symbol,),
        ).fetchone()
        con.close()
    except Exception as exc:
        return {
            "available": False,
            "calibration_status": "uncalibrated_pending_wp02",
            "note": f"PathCraft KG read failed: {exc}",
        }

    if not row:
        return {
            "available": True,
            "found": False,
            "kb_version": kb_meta.get("schema_version") or kb_meta.get("version") or "pathcraft-kg",
            "calibration_status": "uncalibrated_pending_wp02",
            "note": f"Target '{target_symbol}' not present in local PathCraft KG snapshot.",
        }

    return {
        "available": True,
        "found": True,
        "kb_version": kb_meta.get("schema_version") or kb_meta.get("version") or "pathcraft-human-kg/2.2",
        "kb_path": str(path),
        "calibration_status": "uncalibrated_pending_wp02",
        "calibration_warning": (
            "PathCraft target-modality prioritization has NOT been benchmarked/calibrated in WP-02 "
            "(status='pendiente' in CAPABILITY_MATRIX.md); contextual metadata only."
        ),
        "entity": {
            "symbol": row[0],
            "display_name": row[1],
            "entity_kind": row[2],
            "compartment": row[3],
            "has_ectodomain": bool(row[4]),
            "has_druggable_pocket": bool(row[5]),
            "is_essential_hub": bool(row[6]),
            "max_clinical_phase": row[7],
            "clinical_modalities": [m for m in str(row[8] or "").split(";") if m],
            "genetic_evidence_score": row[9],
            "safety_liabilities": row[10] or "",
            "human_genetic_diseases": row[11] or "",
        },
    }


def _load_verified_catalog_rows(
    catalog_id: str,
    manifest_path: Path | None = None,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    mpath = manifest_path or default_catalog_manifest()
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    entry = next(
        (c for c in manifest.get("catalogs") or [] if c["catalog_id"] == catalog_id),
        None,
    )
    if entry is None:
        raise ValueError(f"catalog '{catalog_id}' not found in manifest '{mpath}'")
    cpath = mpath.parent / entry["file"]
    actual_sha = _sha256_file(cpath)
    if actual_sha != entry["sha256"]:
        raise ValueError(
            f"catalog '{catalog_id}' SHA-256 mismatch: expected {entry['sha256']}, got {actual_sha}"
        )
    rows = [
        json.loads(line)
        for line in cpath.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    return rows, {**entry, "manifest_path": str(mpath), "catalog_sha256": actual_sha}


def mine_peptides(
    *,
    indication: str,
    target: str | None = None,
    source_filter: str | None = None,
    manifest_path: Path | None = None,
    allowlist_path: Path | None = None,
    enrich_live: bool = True,
    kg_path: Path | None = None,
) -> dict[str, Any]:
    """Mine peptide discovery seeds filtered strictly to WP-01 human targets and indication."""
    # // SCOPE-GUARD: Mandatory indication; when target is supplied, enforce exact (target, indication).
    if target is not None:
        scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
        allowlist_ver = scope_res.allowlist_version
        allowlist_sha = scope_res.allowlist_sha256
    else:
        al, _, allowlist_sha, _ = load_allowlist_with_metadata(allowlist_path)
        if not indication or indication not in al.allowed_indications:
            raise ScopeGuardError(
                "INDICATION_OUT_OF_SCOPE",
                f"SCOPE-GUARD default-deny: indication '{indication}' invalid or missing.",
            )
        allowlist_ver = al.version

    rows, cat_meta = _load_verified_catalog_rows("peptide_mining_catalog_v1", manifest_path)
    gc_bin, gc_ver = detect_cli_binary("genecraft-cli")

    mined: list[dict[str, Any]] = []
    for row in rows:
        if row["indication"] != indication:
            continue
        if target is not None and row["human_target"] != target:
            continue
        if source_filter and source_filter.lower() not in str(row["source_db"]).lower():
            continue
        # // SCOPE-GUARD: Double-check every emitted record against WP-01 allowlist
        sc = enforce_scope(row["human_target"], row["indication"], allowlist_path=allowlist_path)

        enriched = dict(row)
        enriched["target_metadata"] = sc.target_metadata
        enriched["pathcraft_context"] = query_pathcraft_kg_context(row["human_target"], kg_path=kg_path)

        if enrich_live and gc_bin is not None:
            build_out = _run_json_cli([str(gc_bin), "nrp", "build", str(row["genecraft_spec"]), "--json"])
            dev = build_out["developability"]
            enriched["genecraft_annotation"] = {
                "tool": "genecraft-cli",
                "tool_version": gc_ver,
                "calibration_status": "wp02_baseline_conditional_pass_no_native_ad",
                "helm": dev.get("helm"),
                "canonical_smiles": dev.get("canonical_smiles"),
                "average_mw": dev.get("average_mw"),
                "bro5_oral_score": dev.get("bro5_oral_score"),
                "bro5_verdict": dev.get("bro5_verdict"),
                "active_protease_sites": dev.get("active_protease_sites"),
                "shielded_protease_sites": dev.get("shielded_protease_sites"),
                "is_cyclic": dev.get("is_cyclic"),
            }
            if row.get("stachelhaus_code"):
                bgc_out = _run_json_cli(
                    [str(gc_bin), "nrp", "bgc", "--stachelhaus", str(row["stachelhaus_code"]), "--json"]
                )
                enriched["nrps_stachelhaus_audit"] = {
                    "tool": "genecraft-cli",
                    "tool_version": gc_ver,
                    "stachelhaus_code": row["stachelhaus_code"],
                    "calibration_status": "uncalibrated_pending_wp02",
                    "top_predictions": (bgc_out.get("predictions") or bgc_out.get("candidates") or [])[:3],
                }
        else:
            enriched["genecraft_annotation"] = None

        enriched["record_sha256"] = canonical_sha256_hex(enriched)
        mined.append(enriched)

    return {
        "schema_version": "craftbio-wp03-peptide-mining/1.0",
        "indication": indication,
        "target_filter": target,
        "allowlist_version": allowlist_ver,
        "allowlist_sha256": allowlist_sha,
        "catalog_id": cat_meta["catalog_id"],
        "catalog_version": cat_meta["version"],
        "catalog_sha256": cat_meta["catalog_sha256"],
        "n_seeds": len(mined),
        "seeds": mined,
    }


def mine_nucleic_loci(
    *,
    indication: str,
    target: str | None = None,
    modality_filter: str | None = None,
    manifest_path: Path | None = None,
    allowlist_path: Path | None = None,
    enrich_live: bool = True,
    kg_path: Path | None = None,
) -> dict[str, Any]:
    """Mine GRCh38 human target loci with coordinates, isoforms, SNPs, splice/miRNA sites, and accessibility proxy."""
    # // SCOPE-GUARD: Mandatory indication; enforce exact (target, indication) when target supplied.
    if target is not None:
        scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
        allowlist_ver = scope_res.allowlist_version
        allowlist_sha = scope_res.allowlist_sha256
    else:
        al, _, allowlist_sha, _ = load_allowlist_with_metadata(allowlist_path)
        if not indication or indication not in al.allowed_indications:
            raise ScopeGuardError(
                "INDICATION_OUT_OF_SCOPE",
                f"SCOPE-GUARD default-deny: indication '{indication}' invalid or missing.",
            )
        allowlist_ver = al.version

    rows, cat_meta = _load_verified_catalog_rows("nucleic_grch38_catalog_v1", manifest_path)
    bm_bin, bm_ver = detect_cli_binary("biomolcraft-cli")

    loci: list[dict[str, Any]] = []
    for row in rows:
        if row["indication"] != indication:
            continue
        if target is not None and row["human_target"] != target:
            continue
        if modality_filter and modality_filter not in (row.get("supported_modalities") or []):
            continue
        # // SCOPE-GUARD: Double-check every emitted locus against WP-01 allowlist
        sc = enforce_scope(row["human_target"], row["indication"], allowlist_path=allowlist_path)

        enriched = dict(row)
        enriched["target_metadata"] = sc.target_metadata
        enriched["pathcraft_context"] = query_pathcraft_kg_context(row["human_target"], kg_path=kg_path)

        if enrich_live and bm_bin is not None:
            fold_out = _run_json_cli(
                [str(bm_bin), "rna-fold", "--seq", str(row["mrna_window_5to3"]), "--json"]
            )
            fold = fold_out["fold"]
            enriched["accessibility_proxy"] = {
                "tool": "biomolcraft-cli",
                "tool_version": bm_ver,
                "scale_warning": "in_house_2d_stacking_scale_not_turner_2004",
                "calibration_status": "wp02_baseline_conditional_pass_len_le_320nt",
                "mfe_kcal_mol": fold["mfe_kcal_mol"],
                "first_30nt_mfe_kcal_mol": fold_out["first_30nt_mfe_kcal_mol"],
                "gc_percent": fold["gc_percent"],
                "uridine_percent": fold["uridine_percent"],
                "has_kozak_aug": fold_out["has_kozak_aug"],
                "tlr7_8_motifs_count": fold_out["tlr7_8_motifs_count"],
                "g_quadruplex_count": len(fold_out.get("g_quadruplex_motifs") or []),
                "au_rich_elements_count": fold_out["au_rich_elements_count"],
            }
        else:
            enriched["accessibility_proxy"] = None

        enriched["record_sha256"] = canonical_sha256_hex(enriched)
        loci.append(enriched)

    return {
        "schema_version": "craftbio-wp03-nucleic-mining/1.0",
        "assembly": cat_meta.get("assembly", "GRCh38.p14"),
        "indication": indication,
        "target_filter": target,
        "modality_filter": modality_filter,
        "allowlist_version": allowlist_ver,
        "allowlist_sha256": allowlist_sha,
        "catalog_id": cat_meta["catalog_id"],
        "catalog_version": cat_meta["version"],
        "catalog_sha256": cat_meta["catalog_sha256"],
        "n_loci": len(loci),
        "loci": loci,
    }
