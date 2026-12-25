"""Allow `python -m craftbio_orchestrator ...` execution."""

from craftbio_orchestrator.cli import main

if __name__ == "__main__":
    raise SystemExit(main())
