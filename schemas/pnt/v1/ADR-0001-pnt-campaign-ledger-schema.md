# ADR-0001: WP-01 Machine-Readable PNT, Campaign, and Evidence Ledger Schema

- **Status:** Proposed (WP-01 P0 delivery, working tree pending review/merge)
- **Date:** 2026-12-25
- **Repository:** `craftbio-libs` (`schemas/pnt/v1/`, `crates/kb/src/pnt.rs`, `python/craftbio_pnt/`)
- **Scope:** In silico human therapeutic development in `diabetes`, `MASLD`, and `cancer` (peptides & nucleic acids; descriptor/PNT only)

---

## Context

The CraftBio suite already provides strong foundation contracts in `craftbio-libs`:
- `craftbio-kb::campaign::CraftCampaignSpec` (`craftbio-campaign/1.0`) for multi-modality execution DAGs.
- `craftbio-kb::store` (`kb-overlay-store/1.0`) for content-addressed overlay promotion with an append-only `overlays_history.jsonl`.
- `craftbio-sandbox::PathSandbox` (`openat2(RESOLVE_BENEATH | RESOLVE_NO_SYMLINKS)`) and `craftbio-compute::sha256` (pure-Rust RFC 6234 SHA-256).
- `craftbio-report::McpErrorDetail` for uniform structured errors.

However, standard operating procedures (PNT/SOP) lived solely as Markdown in `ResearchOS/300 PROTOCOLOS/`, and there was no unified, versioned JSON Schema contract connecting `ProtocolPNT`, `TherapeuticCandidate`, `Campaign`, `AssayResult`, `EvidenceItem`, `ModelCard`, `GateDecision`, and an append-only cryptographically chained evidence ledger. Without WP-01, downstream benchmarks (WP-02) and discovery/developability modules (WP-03+) cannot be audited, calibrated, or gated reliably.

## Decisions

1. **Publish self-contained JSON Schema Draft 2020-12 files under `schemas/pnt/v1/`:**
   - Every schema declares `$schema`, `$id` (`https://craftbio.acs-foundry.org/schemas/pnt/v1/<name>.schema.json`), `version: "1.0.0"`, `title`, and `additionalProperties: false` to reject unknown fields.
   - Schemas are self-contained (local `$defs`, zero remote `$ref` fetches) to preserve strict offline-first operation.
   - Instance payloads carry `schema_version: "craftbio-pnt/1.0"` (and `"craftbio-pnt-ledger/1.0"` for ledger lines), aligned with existing `craftbio-kb/3.0`, `craftbio-campaign/1.0`, and `craft-compute/1.0` conventions.

2. **Versioning policy (SemVer + major path segment):**
   - Non-breaking additive changes (new optional fields, allowlist additions of in-scope human genes) bump `version` MINOR (`1.1.0`) while keeping `craftbio-pnt/1.0` and `schemas/pnt/v1/`.
   - Breaking changes (removing/renaming required fields, changing canonical hash formulas, or altering types) require a new major directory `schemas/pnt/v2/` and `schema_version: "craftbio-pnt/2.0"`. Old ledgers remain permanently verifiable under v1.

3. **Extend `craftbio-kb` cleanly without breaking existing APIs:**
   - Added additive module `crates/kb/src/pnt.rs` and CLI binary `craftbio-pnt` with zero modifications to `CraftCampaignSpec`, `KbPack`, `store.rs`, or `Cargo.lock` dependencies.
   - Linked WP-01 `Campaign` to existing execution DAGs via optional `craftcampaign_spec_ref`.
   - Reused `craftbio_compute::sha256::sha256_hex`, `craftbio_sandbox::PathSandbox`, `craftbio_kb::store::utc_now_iso8601`, and `craftbio_report::McpErrorDetail`.

4. **Dual Rust + Python validators backed by a single canonical hash specification and shared allowlist:**
   - `schemas/pnt/v1/human_target_allowlist.json` is embedded into Rust via `include_str!` and loaded directly by Python, preventing target-list drift.
   - Both Rust (`craftbio_kb::pnt::canonical_json_bytes`) and Python (`craftbio_pnt.canonical.canonical_json_bytes`) implement the identical canonical JSON serializer (lexicographic UTF-8 key ordering, RFC 8785 integer-float normalization, deterministic `.12e` scientific normalization for non-integer floats). Cross-language parity tests assert bit-for-bit identical SHA-256 digests and mixed-writer JSONL ledger verification.
   - Python validates directly against `schemas/pnt/v1/*.schema.json` using `jsonschema.Draft202012Validator` (with a stdlib Draft 2020-12 subset fallback when `jsonschema` is absent).

5. **Scope, privacy, honesty, and ComplianceGate invariants (`// SCOPE-GUARD:`):**
   - `indication` is restricted to `diabetes | MASLD | cancer`; `human_target` is checked against the `Homo sapiens` allowlist bound to the declared indication.
   - `scope_flags` structurally mandates `in_silico_only: true`, `descriptor_only: true`, and `human_approval_required: true`, rejects `compliance_gate_status: "blocked"`, and enforces `somatic_only: true` for editing/vector modalities.
   - Direct PII keys/patterns and `clinical_identifiable` tiers are unconditionally rejected.
   - `EvidenceItem` requires non-null `model_card_ref` whenever `type == "predicted"`.

6. **Append-only JSONL hash-chained ledger with negative-result preservation:**
   - Every line stores `seq` (strictly monotonic `1..N`), unique `entry_id`, `author`, `date`, `version`, `provenance`, `payload`, `payload_sha256`, `prev_chain_sha256` (genesis = 64 zeros), `entry_sha256`, and `chain_sha256 = sha256("craftbio-pnt-ledger/1.0|<prev>|<seq>|<entry_sha256>")`.
   - Retroactive edits, line deletions, reordering, duplicate `entry_id` overwrites, and concealing negative results (`payload.is_negative_result=true` with `entry.is_negative_result=false`) fail `ledger verify` with non-zero exit code.
   - Revisions use `event_type: "supersede"` + `supersedes_entry_id` pointing to an earlier `entry_id`, preserving complete history.

## Alternatives Considered

- **External JSON Schema crate in Rust (`jsonschema-rs`):** Rejected because `craftbio-libs` is strictly offline-first with a curated `Cargo.lock` and `deny.toml` license policy; strongly typed `#[serde(deny_unknown_fields)]` Rust structs + parity tests against Python `Draft202012Validator` achieve full coverage with zero new crate dependencies.
- **SQLite-only ledger:** Rejected for WP-01 because append-only JSONL is line-diffable, human-auditable, trivial to `O_APPEND + fsync`, consistent with `overlays_history.jsonl` in `craftbio-kb::store`, and trivially verifiable by any language; SQLite indexes can be projected from JSONL in WP-10 without replacing the immutable log.
- **Placing WP-01 in private `craftbio-curator`:** Rejected because WP-01 defines public structural contracts shared across all 7 CraftBio apps and `craftbio-daemon`; only benign public/synthetic fixtures live in `craftbio-libs` (`DEC-16052e1a`).

## Consequences

- **Positive:** Single public source of truth for schemas, allowlist, and ledger hash chaining; zero breaking changes to v2.5.0 consumers; 100% deterministic Rust/Python interoperability.
- **Trade-offs:** Any schema change in `schemas/pnt/v1/*.schema.json` must be mirrored in `crates/kb/src/pnt.rs` structs; `python/tests/test_rust_parity.py` enforces this invariant automatically in CI/local verification.
