"""Allow `python -m craftbio_interop ...` execution."""

from craftbio_interop.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
