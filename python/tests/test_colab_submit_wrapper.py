"""Tests for the governed Google Colab `fw compute` submission wrapper (`REQUEST_TIMEOUT=60` + IPv4)."""

from __future__ import annotations

import json
import os
import shutil
from pathlib import Path

import pytest

from craftbio_struct.colab_submit import (
    build_colab_submit_command,
    build_colab_submit_env,
    ipv4_bootstrap_dir,
    submit_gate_g5_bundle_to_colab,
)
from craftbio_struct.cofold_bundles import default_cofold_g5_dir, main as cofold_main


def test_colab_submit_env_and_command_guardrails(tmp_path: Path) -> None:
    bdir = default_cofold_g5_dir() / "bundles" / "G5-PNPLA3-POS12-I148M-MIDPIWI-BOLTZ2"
    boot = ipv4_bootstrap_dir()
    assert (boot / "sitecustomize.py").is_file()
    compile((boot / "sitecustomize.py").read_text(encoding="utf-8"), str(boot / "sitecustomize.py"), "exec")

    env = build_colab_submit_env({"PYTHONPATH": "/tmp/custom"}, request_timeout_s=75, prefer_ipv4=True)
    assert env["REQUEST_TIMEOUT"] == "75"
    assert env["PYTHONDONTWRITEBYTECODE"] == "1"
    parts = env["PYTHONPATH"].split(os.pathsep)
    assert parts[0] == str(boot)
    assert "/tmp/custom" in parts

    # Idempotent: calling again must not duplicate bootstrap path
    env2 = build_colab_submit_env(env, request_timeout_s=60, prefer_ipv4=True)
    assert env2["PYTHONPATH"].split(os.pathsep).count(str(boot)) == 1
    assert env2["REQUEST_TIMEOUT"] == "60"

    # Dry-run by default; --approve only when explicitly enabled
    cmd_dry = build_colab_submit_command(bdir, fw_bin="/usr/bin/fw")
    assert "--dry-run" in cmd_dry
    assert "--approve" not in cmd_dry
    assert "--target" in cmd_dry and "colab-t4" in cmd_dry
    assert "--gpu" in cmd_dry and "T4" in cmd_dry

    cmd_ok = build_colab_submit_command(bdir, fw_bin="/usr/bin/fw", target="colab-l4", gpu="L4", approve=True)
    assert "--approve" in cmd_ok
    assert "--dry-run" not in cmd_ok
    assert "colab-l4" in cmd_ok and "L4" in cmd_ok

    # Non-public bundle MUST be rejected before invoking fw
    priv_bundle = tmp_path / "private_bundle"
    priv_bundle.mkdir()
    (priv_bundle / "job_spec.json").write_text(json.dumps({"data_tier": "confidential"}), encoding="utf-8")
    with pytest.raises(ValueError, match="Refusing non-public bundle"):
        build_colab_submit_command(priv_bundle, fw_bin="/usr/bin/fw")


def test_colab_submit_live_dry_run_if_fw_installed() -> None:
    fw_bin = shutil.which("fw") or "/home/acs/.local/bin/fw"
    if not Path(fw_bin).is_file():
        pytest.skip("fw binary not installed")
    bdir = default_cofold_g5_dir() / "bundles" / "G5-KRAS-G12V-P16-MUT-MIDPIWI-BOLTZ2"
    res = submit_gate_g5_bundle_to_colab(bdir, fw_bin=fw_bin, approve=False)
    assert res["returncode"] == 0, res["stderr"]
    assert res["request_timeout_s"] == 60
    assert res["ipv4_bootstrap_applied"] is True
    assert res["approved"] is False
    assert res["parsed_json"]["ok"] is True
    assert res["parsed_json"]["dry_run"] is True
    assert res["parsed_json"]["guard"]["allowed"] is True
    assert res["parsed_json"]["spec"]["resources"]["gpu"] == "T4"

    # Verify CLI delegation through `craftbio_struct.cofold_bundles submit-colab`
    rc = cofold_main(["submit-colab", str(bdir)])
    assert rc == 0
