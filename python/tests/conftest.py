"""Shared benign/synthetic WP-01 pytest fixtures (diabetes, MASLD, cancer human targets only)."""

from __future__ import annotations

import copy
import json
import shutil
import sys
from pathlib import Path
from typing import Any

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
PYTHON_DIR = REPO_ROOT / "python"
SCHEMAS_DIR = REPO_ROOT / "schemas" / "pnt" / "v1"
EXAMPLES_DIR = SCHEMAS_DIR / "examples"
PILOTS_DIR = SCHEMAS_DIR / "pilots"
RUST_BIN = REPO_ROOT / "target" / "debug" / "craftbio-pnt"

if str(PYTHON_DIR) not in sys.path:
    sys.path.insert(0, str(PYTHON_DIR))


def pytest_configure(config: pytest.Config) -> None:
    config.addinivalue_line(
        "markers",
        "needs_cli(*names): needs these companion CraftBio CLIs on PATH; skipped with a reason where they are absent "
        "(the public CI has none of them), so run the suite with all of them installed before every release.",
    )


def pytest_runtest_setup(item: pytest.Item) -> None:
    for mark in item.iter_markers("needs_cli"):
        missing = [name for name in mark.args if shutil.which(name) is None]
        if missing:
            pytest.skip(f"{', '.join(missing)} not installed in minimal CI")


def _load_example(filename: str) -> dict[str, Any]:
    return json.loads((EXAMPLES_DIR / filename).read_text(encoding="utf-8"))


@pytest.fixture
def schemas_dir() -> Path:
    return SCHEMAS_DIR


@pytest.fixture
def examples_dir() -> Path:
    return EXAMPLES_DIR


@pytest.fixture
def pilots_dir() -> Path:
    return PILOTS_DIR


@pytest.fixture
def rust_cli_bin() -> Path:
    return RUST_BIN


@pytest.fixture
def valid_protocol_pnt() -> dict[str, Any]:
    return copy.deepcopy(
        json.loads((PILOTS_DIR / "pnt_peptide_incretin_glp1r_diabetes.json").read_text(encoding="utf-8"))
    )


@pytest.fixture
def valid_nucleic_pnt() -> dict[str, Any]:
    return copy.deepcopy(
        json.loads(
            (PILOTS_DIR / "pnt_nucleic_acid_galnac_sirna_pnpla3_masld.json").read_text(
                encoding="utf-8"
            )
        )
    )


@pytest.fixture
def valid_candidate() -> dict[str, Any]:
    return copy.deepcopy(_load_example("therapeutic_candidate.example.json"))


@pytest.fixture
def valid_campaign() -> dict[str, Any]:
    return copy.deepcopy(_load_example("campaign.example.json"))


@pytest.fixture
def valid_assay_result() -> dict[str, Any]:
    return copy.deepcopy(_load_example("assay_result.example.json"))


@pytest.fixture
def valid_evidence_item() -> dict[str, Any]:
    return copy.deepcopy(_load_example("evidence_item.example.json"))


@pytest.fixture
def valid_model_card() -> dict[str, Any]:
    return copy.deepcopy(_load_example("model_card.example.json"))


@pytest.fixture
def valid_gate_decision() -> dict[str, Any]:
    return copy.deepcopy(_load_example("gate_decision.example.json"))
