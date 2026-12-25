# Changelog — CraftBio Unified Evidence & Handoff Contract (`schemas/contract/`)

All notable changes to the CraftBio interoperability contract follow Semantic Versioning (SemVer 2.0.0).

## [1.0.0] — 2026-12-25 (`craftbio-contract/1.0`)
- Added `schemas/contract/v1/contract_envelope.schema.json` unifying `schema_version`, `kind`, `created_at`, `source`, `scope`, `provenance`, `evidence_type`, `payload`, `uncertainty`, `calibration_status`, `disclaimers`, `guardrails`, and canonical `content_sha256`.
- Added bit-for-bit identical Python (`craftbio_interop.contract`) and Rust (`craftbio_kb::pnt::PntEntityKind::ContractEnvelope`) validators with `content_sha256` integrity verification.
- Added non-destructive loss-free mappers for WP-01 entities (`v1.0.0`), WP-08 `ProductionPNT` (`v1.1.0`), WP-10 `CampaignState` (`v1.2.0`), and WP-06..WP-10 bespoke handoff envelopes without modifying any historical artifact or breaking prior schemas.
