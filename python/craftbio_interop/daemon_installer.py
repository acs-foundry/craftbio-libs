"""WP-11 Governed `craftbio-daemon` Registry Manifest Installer (`--dry-run` by Default).

// SCOPE-GUARD:
// - Respects `craftbio-daemon` strict `private -> public` dependency invariant: NEVER imports
//   `craftbio-daemon` and NEVER modifies the private `craftbio-daemon` repository.
// - Validates `orchestration/wp10/craftbiod_registry_manifest.json` against `ToolManifest` schema
//   (`is_private=false`, `allows_external_network=false`), checks target path safety (blocks
//   symlinks, path traversal, and restricted local-private zones), and verifies SHA-256 checksum.
// - Defaults strictly to `dry_run=True` (ZERO filesystem writes); writing requires explicit
//   `dry_run=False` AND `confirm_install=True`.
"""

from __future__ import annotations

import getpass
import hashlib
import json
import os
from pathlib import Path
from typing import Any

from craftbio_pkpd.omics_bridge import assert_privacy_safe_path
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_regulatory.guardrails import assert_no_pii_or_clinical_identifiers

REQUIRED_TOOL_MANIFEST_KEYS = {
    "tool_id",
    "display_name",
    "binary_path",
    "version_hint",
    "is_private",
    "allows_external_network",
    "capabilities",
}


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_manifest_source() -> Path:
    return _repo_root() / "orchestration" / "wp10" / "craftbiod_registry_manifest.json"


def validate_tool_manifest_for_daemon(manifest: dict[str, Any]) -> list[str]:
    """Verify exact conformance to `craftbio-daemon/crates/daemon-core/src/registry.rs::ToolManifest`."""
    errors: list[str] = []
    if not isinstance(manifest, dict):
        return ["ToolManifest must be a JSON object"]
    missing = sorted(REQUIRED_TOOL_MANIFEST_KEYS - set(manifest.keys()))
    if missing:
        errors.append(f"ToolManifest missing required keys: {missing}")
    if manifest.get("is_private") is not False:
        errors.append("craftbio-libs tool manifest MUST declare is_private=false (public repo invariant)")
    if manifest.get("allows_external_network") is not False:
        errors.append("read-only campaign status manifest MUST declare allows_external_network=false")
    caps = manifest.get("capabilities")
    if not isinstance(caps, list) or not caps:
        errors.append("ToolManifest.capabilities must be a non-empty array")
    else:
        for cap in caps:
            if not isinstance(cap, dict):
                errors.append("capability entry must be an object")
                continue
            for ck in ("id", "description", "cli_subcommand", "allows_external_network"):
                if ck not in cap:
                    errors.append(f"capability '{cap.get('id')}' missing '{ck}'")
            if cap.get("allows_external_network") is not False:
                errors.append(f"capability '{cap.get('id')}' must set allows_external_network=false")
    assert_no_pii_or_clinical_identifiers(manifest)
    return errors


def plan_or_install_daemon_manifest(
    *,
    manifest_path: Path | None = None,
    target_registry_dir: Path | None = None,
    dry_run: bool = True,
    confirm_install: bool = False,
) -> dict[str, Any]:
    """Build governed installation descriptor (default `--dry-run` performs ZERO writes)."""
    src = Path(manifest_path) if manifest_path else default_manifest_source()
    assert_privacy_safe_path(src)
    if not src.is_file():
        raise FileNotFoundError(f"Source ToolManifest not found: {src}")

    raw_bytes = src.read_bytes()
    src_sha256 = hashlib.sha256(raw_bytes).hexdigest()
    manifest = json.loads(raw_bytes.decode("utf-8"))
    val_errors = validate_tool_manifest_for_daemon(manifest)
    if val_errors:
        raise ValueError(f"Invalid ToolManifest: {val_errors}")

    # Resolve target `$CRAFT_DATA_DIR/registry.d` safely without touching private repo source code
    if target_registry_dir is not None:
        reg_dir = Path(target_registry_dir)
    else:
        craft_data = os.environ.get("CRAFT_DATA_DIR")
        reg_dir = (Path(craft_data) / "registry.d") if craft_data else Path("$CRAFT_DATA_DIR/registry.d")

    dest_file = reg_dir / f"{manifest['tool_id']}.json"

    # // SCOPE-GUARD: Block restricted privacy zones, traversal, symlinks, and modifying private craftbio-daemon repo
    assert_privacy_safe_path(dest_file)
    dest_str = str(dest_file).replace("\\", "/")
    if ".." in dest_file.parts:
        raise PermissionError(f"SCOPE-GUARD BLOCKED: path traversal in target '{dest_file}'")
    if "craftbio-daemon" in dest_str and "registry.d" not in dest_str:
        raise PermissionError("SCOPE-GUARD BLOCKED: refusing to write inside private craftbio-daemon repository")
    if dest_file.exists() and dest_file.is_symlink():
        raise PermissionError(f"SCOPE-GUARD BLOCKED: refusing symlink destination '{dest_file}'")

    action_taken = "dry_run_no_writes"
    written_sha256: str | None = None

    if not dry_run:
        if not confirm_install:
            raise PermissionError(
                "SCOPE-GUARD BLOCKED: installing manifest outside dry-run requires explicit confirm_install=True (--confirm-install)."
            )
        if str(reg_dir).startswith("$CRAFT_DATA_DIR"):
            raise ValueError("Cannot apply install without concrete --target-dir or CRAFT_DATA_DIR environment variable.")
        reg_dir.mkdir(parents=True, exist_ok=True)
        dest_file.write_bytes(raw_bytes)
        os.chmod(dest_file, 0o644)
        written_sha256 = hashlib.sha256(dest_file.read_bytes()).hexdigest()
        if written_sha256 != src_sha256:
            raise RuntimeError("Post-install SHA-256 checksum mismatch!")
        action_taken = "installed_verified_0644"

    descriptor: dict[str, Any] = {
        "schema_version": "craftbio-wp11-daemon-install-descriptor/1.0",
        "descriptor_only": dry_run,
        "dry_run": dry_run,
        "confirm_install": confirm_install,
        "action_taken": action_taken,
        "private_repo_untouched": True,
        "dependency_direction": "private -> public (runtime discovery via registry.d; zero compile/import dependency)",
        "tool_id": manifest["tool_id"],
        "source_manifest": src.name,
        "source_sha256": src_sha256,
        "target_registry_dir": str(reg_dir),
        "target_manifest_filename": dest_file.name,
        "required_file_mode": "0644",
        "current_user": getpass.getuser(),
        "written_sha256": written_sha256,
        "tool_manifest_valid": True,
        "capabilities_exposed_readonly": [c["id"] for c in manifest["capabilities"]],
        "mcp_consumption_contract": {
            "local_stdio_server_cmd": "craftbio-campaign mcp",
            "read_only": True,
            "allows_external_network": False,
            "zero_pii_enforced": True,
            "tools": ["campaign_status", "campaign_gates", "model_registry", "drift_alerts", "next_round_proposal"],
            "resources": [
                "craftbio://campaign/state",
                "craftbio://campaign/gates",
                "craftbio://campaign/models",
                "craftbio://campaign/drift",
                "craftbio://campaign/next-round",
            ],
        },
    }
    descriptor["descriptor_sha256"] = canonical_sha256_hex(descriptor)
    return descriptor
