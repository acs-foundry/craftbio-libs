"""Governed CLI/API wrapper for submitting Gate G5 co-folding bundles to Google Colab via ``fw compute``.

Encapsulates the verified operational fixes discovered during live Colab T4 execution so operators do not
need manual environment variables:
  1. Sets ``REQUEST_TIMEOUT=60`` (overriding ``jupyter_kernel_client``'s 10 s default that times out
     during ~12.7 s cold Colab T4 WebSocket startup).
  2. Prepends ``python/craftbio_struct/_ipv4_bootstrap`` to ``PYTHONPATH`` so Python prefers IPv4
     (``AF_INET``) against ``*.prod.r.colab.dev`` and HuggingFace endpoints on IPv4-only networks.
  3. Defaults to ``--target colab-t4 --gpu T4`` (compatible with standard Colab T4 15.64 GB accounts)
     while allowing explicit ``--target colab-l4 --gpu L4`` when L4 quota is available.
  4. Keeps ``dry_run=True`` by default (NEVER auto-submits billable/remote GPU jobs without ``--approve``).

// SCOPE-GUARD:
// - Strictly public_only Gate G5 descriptor bundles (`craft-compute/1.0`); zero private/patient data.
// - Never modifies `fw` or host networking; invokes `fw compute submit` as an external CLI subprocess.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any


def ipv4_bootstrap_dir() -> Path:
    """Return path to the bundled client-side IPv4 ``sitecustomize.py`` directory."""
    return Path(__file__).resolve().parent / "_ipv4_bootstrap"


def build_colab_submit_env(
    base_env: dict[str, str] | None = None,
    *,
    request_timeout_s: int = 60,
    prefer_ipv4: bool = True,
) -> dict[str, str]:
    """Construct subprocess environment with ``REQUEST_TIMEOUT`` and IPv4 ``PYTHONPATH`` bootstrap."""
    env = dict(os.environ if base_env is None else base_env)
    env["REQUEST_TIMEOUT"] = str(int(request_timeout_s))
    env.setdefault("PYTHONDONTWRITEBYTECODE", "1")
    if prefer_ipv4:
        boot = str(ipv4_bootstrap_dir())
        existing = env.get("PYTHONPATH", "")
        parts = [p for p in existing.split(os.pathsep) if p] if existing else []
        if boot not in parts:
            parts.insert(0, boot)
        env["PYTHONPATH"] = os.pathsep.join(parts)
    return env


def build_colab_submit_command(
    bundle_dir: Path | str,
    *,
    fw_bin: str | None = None,
    project_ref: str = "craftbio/gate-g5-cofold",
    target: str = "colab-t4",
    gpu: str = "T4",
    approve: bool = False,
) -> list[str]:
    """Build exact ``fw compute submit`` argument vector (safe ``--dry-run`` unless ``approve=True``)."""
    resolved_fw = fw_bin or shutil.which("fw") or "/home/acs/.local/bin/fw"
    bdir = Path(bundle_dir).resolve()
    spec_p = bdir / "job_spec.json"
    if not spec_p.is_file():
        raise FileNotFoundError(f"Not a valid craft-compute/1.0 bundle (missing job_spec.json): {bdir}")
    spec = json.loads(spec_p.read_text(encoding="utf-8"))
    if spec.get("data_tier") != "public_only":
        raise ValueError(f"Refusing non-public bundle for Colab submission: data_tier={spec.get('data_tier')!r}")

    cmd = [resolved_fw, "compute", "submit", "--target", target]
    if gpu:
        cmd += ["--gpu", gpu]
    cmd.append("--approve" if approve else "--dry-run")
    cmd += [project_ref, str(bdir)]
    return cmd


def submit_gate_g5_bundle_to_colab(
    bundle_dir: Path | str,
    *,
    fw_bin: str | None = None,
    project_ref: str = "craftbio/gate-g5-cofold",
    target: str = "colab-t4",
    gpu: str = "T4",
    approve: bool = False,
    request_timeout_s: int = 60,
    prefer_ipv4: bool = True,
) -> dict[str, Any]:
    """Execute ``fw compute submit`` with ``REQUEST_TIMEOUT`` and IPv4 bootstrap applied."""
    cmd = build_colab_submit_command(
        bundle_dir,
        fw_bin=fw_bin,
        project_ref=project_ref,
        target=target,
        gpu=gpu,
        approve=approve,
    )
    env = build_colab_submit_env(request_timeout_s=request_timeout_s, prefer_ipv4=prefer_ipv4)
    proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
    parsed: Any = None
    try:
        parsed = json.loads(proc.stdout)
    except Exception:
        parsed = None
    return {
        "returncode": proc.returncode,
        "cmd": cmd,
        "request_timeout_s": request_timeout_s,
        "ipv4_bootstrap_applied": prefer_ipv4,
        "approved": approve,
        "stdout": proc.stdout,
        "stderr": proc.stderr,
        "parsed_json": parsed,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Submit a CraftBio Gate G5 co-fold bundle to Google Colab via fw compute (IPv4 + REQUEST_TIMEOUT=60)."
    )
    parser.add_argument("bundle_dir", type=Path, help="Path to craft-compute/1.0 bundle directory")
    parser.add_argument("--project-ref", default="craftbio/gate-g5-cofold")
    parser.add_argument("--target", default="colab-t4", help="fw compute target (default: colab-t4)")
    parser.add_argument("--gpu", default="T4", help="Colab GPU accelerator (default: T4; or L4 if entitled)")
    parser.add_argument("--timeout", type=int, default=60, help="Colab WebSocket REQUEST_TIMEOUT seconds (default: 60)")
    parser.add_argument("--no-ipv4-bootstrap", action="store_true", help="Disable AF_INET IPv4 preference")
    parser.add_argument("--approve", action="store_true", help="Actually submit to Google Colab (default: --dry-run)")
    parser.add_argument("--fw-bin", default=None, help="Explicit path to fw binary")
    args = parser.parse_args(argv)

    res = submit_gate_g5_bundle_to_colab(
        args.bundle_dir,
        fw_bin=args.fw_bin,
        project_ref=args.project_ref,
        target=args.target,
        gpu=args.gpu,
        approve=args.approve,
        request_timeout_s=args.timeout,
        prefer_ipv4=not args.no_ipv4_bootstrap,
    )
    if res["stdout"]:
        sys.stdout.write(res["stdout"])
    if res["stderr"]:
        sys.stderr.write(res["stderr"])
    return int(res["returncode"])


if __name__ == "__main__":
    raise SystemExit(main())
