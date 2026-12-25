"""Allow `python -m craftbio_regulatory ...` execution."""

from craftbio_regulatory.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
