# Contract Freeze Notice — `craftbio-contract/1.0` (`v1.0.0`)

- **Status:** **FROZEN** (`2026-12-25`)
- **Tag:** `craftbio-contract-v1.0.0`
- **Seal:** [`CHECKSUMS.sha256`](CHECKSUMS.sha256) (verified in CI via `sha256sum -c` and in `python/tests/test_live_app_binary_parity.py`)

## Freeze Policy
1. `schemas/contract/v1/contract_envelope.schema.json` (`e1261b22ab5e3936...`) is **immutable** for `craftbio-contract/1.0`.
2. Any non-breaking additive extension MUST be published as `craftbio-contract/1.1` in a sibling directory (`schemas/contract/v1.1/`) without mutating `v1/`.
3. Any breaking schema change MUST bump the major version (`craftbio-contract/2.0`), announce **CAMBIO DE CONTRATO** in `COORDINACION.md`, and pass Python/Rust `craftbio-pnt` parity tests before merge.
4. `schemas/pnt/v1/human_target_allowlist.json` (`046cd260488eb869...`, 47 human targets in diabetes/MASLD/cancer) is sealed at `v1.0.0`; target additions follow the governed allowlist bump process documented in WP-03 (`discovery/wp03/README.md`) and update `CHECKSUMS.sha256` explicitly.
