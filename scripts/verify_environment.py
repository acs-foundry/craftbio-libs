#!/usr/bin/env python3
"""Capture or verify the CraftBio WP-01..WP-13 reproducible environment & toolchain manifest.

// SCOPE-GUARD: Read-only environment version probe + SHA-256 check of frozen contract schemas
// and `Cargo.lock`. Never modifies external apps or accesses restricted private paths.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[1]
MANIFEST_PATH = REPO_ROOT / "environment_manifest.json"
CHECKSUMS_PATH = REPO_ROOT / "schemas" / "contract" / "v1" / "CHECKSUMS.sha256"

BINARIES = (
    "pathcraft-cli",
    "genecraft-cli",
    "seqcraft-cli",
    "biomolcraft-cli",
    "dockcraft-cli",
    "chemcraft-cli",
    "admetcraft-cli",
    "craftbiod",
)


def _cmd_line(cmd: list[str]) -> str | None:
    exe = shutil.which(cmd[0])
    if not exe:
        return None
    try:
        p = subprocess.run([exe, *cmd[1:]], capture_output=True, text=True, timeout=6, check=False)
        out = (p.stdout or p.stderr or "").strip().splitlines()
        return out[0].strip() if out else None
    except Exception:
        return None


def _pkg_version(name: str) -> str | None:
    try:
        from importlib import metadata

        return metadata.version(name)
    except Exception:
        return None


def _sha256_file(path: Path) -> str | None:
    if not path.is_file():
        return None
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_frozen_checksums(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    """Verify every sealed file in `schemas/contract/v1/CHECKSUMS.sha256`."""
    cs_path = repo_root / "schemas" / "contract" / "v1" / "CHECKSUMS.sha256"
    if not cs_path.is_file():
        return {"valid": False, "errors": [f"Missing {cs_path}"], "checked": 0}
    errors: list[str] = []
    checked = 0
    for raw in cs_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            errors.append(f"Malformed checksum line: {line}")
            continue
        expected_sha, rel_path = parts[0], parts[-1]
        actual_sha = _sha256_file(repo_root / rel_path)
        checked += 1
        if actual_sha != expected_sha:
            errors.append(f"SHA256 mismatch for {rel_path}: expected={expected_sha} actual={actual_sha}")
    return {"valid": len(errors) == 0, "errors": errors, "checked": checked}


def capture_environment(repo_root: Path = REPO_ROOT) -> dict[str, Any]:
    """Collect deterministic toolchain, lockfile, contract-freeze, and live CLI binary versions."""
    freeze = verify_frozen_checksums(repo_root)
    cargo_lock_sha = _sha256_file(repo_root / "Cargo.lock")
    bins = {b: _cmd_line([b, "--version"]) for b in BINARIES}

    doc: dict[str, Any] = {
        "schema_version": "craftbio-environment-manifest/1.0",
        "purpose": "Reproducibility pin for CraftBio WP-01..WP-13 hashes, toolchains, frozen schemas & companion CLI binaries",
        "platform": {
            "system": platform.system(),
            "machine": platform.machine(),
            "python_version": platform.python_version(),
        },
        "rust_toolchain": {
            "rustc": _cmd_line(["rustc", "--version"]),
            "cargo": _cmd_line(["cargo", "--version"]),
            "cargo_lock_sha256": cargo_lock_sha,
        },
        "python_packages": {
            "pytest": _pkg_version("pytest"),
            "jsonschema": _pkg_version("jsonschema"),
        },
        "frozen_contract_v1": {
            "checksums_file": "schemas/contract/v1/CHECKSUMS.sha256",
            "verified": freeze["valid"],
            "files_checked": freeze["checked"],
            "contract_envelope_schema_sha256": _sha256_file(
                repo_root / "schemas" / "contract" / "v1" / "contract_envelope.schema.json"
            ),
            "human_target_allowlist_sha256": _sha256_file(
                repo_root / "schemas" / "pnt" / "v1" / "human_target_allowlist.json"
            ),
        },
        "companion_cli_binaries": bins,
        "daemon_manifest_status": "dry_run_only_not_installed_in_registry_d",
    }
    return doc


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Capture or verify CraftBio environment_manifest.json")
    ap.add_argument("--write", action="store_true", help="Write updated environment_manifest.json")
    ap.add_argument("--check", action="store_true", help="Verify frozen checksums & Cargo.lock match manifest")
    args = ap.parse_args(argv)

    if args.write:
        doc = capture_environment()
        if not doc["frozen_contract_v1"]["verified"]:
            print("ERROR: frozen contract checksums failed!", file=sys.stderr)
            return 1
        MANIFEST_PATH.write_text(json.dumps(doc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"Wrote {MANIFEST_PATH} (Cargo.lock={doc['rust_toolchain']['cargo_lock_sha256'][:16]}...)")
        return 0

    freeze = verify_frozen_checksums()
    if not freeze["valid"]:
        print(json.dumps({"valid": False, "freeze_errors": freeze["errors"]}, indent=2), file=sys.stderr)
        return 1

    if args.check:
        if not MANIFEST_PATH.is_file():
            print(f"ERROR: missing {MANIFEST_PATH}; run with --write first", file=sys.stderr)
            return 1
        recorded = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        cur = capture_environment()
        mismatches: list[str] = []
        if recorded["rust_toolchain"]["cargo_lock_sha256"] != cur["rust_toolchain"]["cargo_lock_sha256"]:
            mismatches.append("Cargo.lock SHA-256 drifted from environment_manifest.json")
        if (
            recorded["frozen_contract_v1"]["contract_envelope_schema_sha256"]
            != cur["frozen_contract_v1"]["contract_envelope_schema_sha256"]
        ):
            mismatches.append("contract_envelope.schema.json SHA-256 drifted")
        if (
            recorded["frozen_contract_v1"]["human_target_allowlist_sha256"]
            != cur["frozen_contract_v1"]["human_target_allowlist_sha256"]
        ):
            mismatches.append("human_target_allowlist.json SHA-256 drifted")
        if mismatches:
            print(json.dumps({"valid": False, "mismatches": mismatches}, indent=2), file=sys.stderr)
            return 1
        print(
            json.dumps(
                {
                    "valid": True,
                    "frozen_files_checked": freeze["checked"],
                    "cargo_lock_sha256": cur["rust_toolchain"]["cargo_lock_sha256"],
                },
                indent=2,
            )
        )
        return 0

    print(json.dumps(capture_environment(), indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
