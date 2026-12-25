"""Entrypoint for `python3 -m craftbio_modalities`."""

from __future__ import annotations

import sys

from craftbio_modalities.cli import main

if __name__ == "__main__":
    sys.exit(main())
