"""Entrypoint for `python3 -m craftbio_struct`."""

from __future__ import annotations

import sys

from craftbio_struct.cli import main

if __name__ == "__main__":
    sys.exit(main())
