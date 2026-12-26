#!/usr/bin/env python3
"""Convenience launcher for submitting CraftBio Gate G5 bundles to Google Colab (IPv4 + REQUEST_TIMEOUT=60)."""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))

from craftbio_struct.colab_submit import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
