"""WP-03 tests: single-source-of-truth SCOPE-GUARD over WP-01 human_target_allowlist.json."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from craftbio_discover.cli import main as discover_cli_main
from craftbio_discover.scope import (
    ScopeGuardError,
    check_scope,
    default_allowlist_path,
    enforce_scope,
)


def test_all_47_wp01_allowlist_targets_accepted_in_declared_indications() -> None:
    al_path = default_allowlist_path()
    raw = json.loads(al_path.read_text(encoding="utf-8"))
    targets = raw["targets"]
    assert len(targets) == 47

    checked_pairs = 0
    for item in targets:
        sym = item["symbol"]
        for ind in item["indications"]:
            res = check_scope(sym, ind)
            assert res.allowed is True, f"expected allowed for ({sym}, {ind}): {res.reason}"
            assert res.code == "SCOPE_ALLOWED"
            assert res.allowlist_version == raw["version"]
            assert res.allowlist_sha256 is not None and len(res.allowlist_sha256) == 64
            assert res.target_metadata is not None
            assert res.target_metadata["hgnc_id"] == item["hgnc_id"]
            checked_pairs += 1

    assert checked_pairs >= 47


def test_scope_guard_rejects_out_of_scope_target_indication_and_mismatch() -> None:
    # Out-of-scope non-human / unauthorized target
    r_tgt = check_scope("SARS2_SPIKE", "diabetes")
    assert r_tgt.allowed is False
    assert r_tgt.code == "TARGET_OUT_OF_SCOPE"

    # Out-of-scope indication
    r_ind = check_scope("GLP1R", "infectious_disease")
    assert r_ind.allowed is False
    assert r_ind.code == "INDICATION_OUT_OF_SCOPE"

    # Missing indication
    r_no_ind = check_scope("GLP1R", "")
    assert r_no_ind.allowed is False
    assert r_no_ind.code == "INDICATION_REQUIRED"

    # Missing target
    r_no_tgt = check_scope("", "diabetes")
    assert r_no_tgt.allowed is False
    assert r_no_tgt.code == "TARGET_REQUIRED"

    # Target exists in allowlist, but NOT for requested indication (PNPLA3 is MASLD/cancer, not diabetes)
    r_mis = check_scope("PNPLA3", "diabetes")
    assert r_mis.allowed is False
    assert r_mis.code == "TARGET_INDICATION_MISMATCH"

    with pytest.raises(ScopeGuardError) as exc_info:
        enforce_scope("KRAS", "MASLD")
    assert exc_info.value.code == "TARGET_INDICATION_MISMATCH"


def test_missing_or_corrupt_allowlist_defaults_to_deny(tmp_path: Path) -> None:
    missing = tmp_path / "does_not_exist.json"
    res = check_scope("GLP1R", "diabetes", allowlist_path=missing)
    assert res.allowed is False
    assert res.code == "ALLOWLIST_MISSING"

    corrupt = tmp_path / "corrupt_allowlist.json"
    corrupt.write_text("{not-valid-json", encoding="utf-8")
    res_bad = check_scope("GLP1R", "diabetes", allowlist_path=corrupt)
    assert res_bad.allowed is False
    assert res_bad.code == "ALLOWLIST_INVALID"


def test_cli_scope_check_exit_codes(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    rc_ok = discover_cli_main(["scope", "check", "--target", "GLP1R", "--indication", "diabetes"])
    assert rc_ok == 0
    ok_payload = json.loads(capsys.readouterr().out)
    assert ok_payload["allowed"] is True

    rc_bad = discover_cli_main(["scope", "check", "--target", "NOT_A_HUMAN_TARGET", "--indication", "diabetes"])
    assert rc_bad == 2
    bad_payload = json.loads(capsys.readouterr().out)
    assert bad_payload["allowed"] is False
    assert bad_payload["code"] == "TARGET_OUT_OF_SCOPE"

    rc_no_ind = discover_cli_main(["scope", "check", "--target", "GLP1R"])
    assert rc_no_ind == 2
    no_ind_payload = json.loads(capsys.readouterr().out)
    assert no_ind_payload["code"] == "INDICATION_REQUIRED"

    rc_missing = discover_cli_main(
        ["scope", "check", "--target", "GLP1R", "--indication", "diabetes", "--allowlist", str(tmp_path / "none.json")]
    )
    assert rc_missing == 2
    assert json.loads(capsys.readouterr().out)["code"] == "ALLOWLIST_MISSING"
