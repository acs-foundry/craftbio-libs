# CraftBio WP-01 — Machine-Readable PNT, Campaign & Evidence Ledger (`craftbio-pnt/1.0`)

Versioned JSON Schemas (Draft 2020-12), canonical Rust (`craftbio-pnt`) and Python (`craftbio_pnt`) validators, and an append-only SHA-256 hash-chained JSONL evidence ledger for in silico therapeutic discovery.

## Therapeutic Scope & Invariants

- **Indications:** `diabetes`, `MASLD`, and `cancer` only.
- **Targets:** Human (`Homo sapiens`) genes/proteins explicitly authorized in [`human_target_allowlist.json`](./human_target_allowlist.json) and bound to the declared indication.
- **Modalities:** Therapeutic peptides and nucleic acids (ASO, siRNA, mRNA/circRNA/saRNA, aptamers, decoys, somatic editing and therapeutic delivery vectors).
- **Descriptor-only invariant:** Every `ProtocolPNT`, `TherapeuticCandidate`, and `Campaign` must declare `scope_flags.in_silico_only = true`, `scope_flags.descriptor_only = true`, and `scope_flags.human_approval_required = true`. No purchasing, synthesis ordering, shipping, or experimental execution exists.
- **Somatic-only guard (`// SCOPE-GUARD:`):** Editing and viral/plasmid vector modalities require `scope_flags.somatic_only = true`.
- **ComplianceGate & Privacy:** `compliance_gate_status = "blocked"` always fails validation; `clinical_identifiable` data tiers and direct PII keys/patterns are unconditionally rejected.
- **Scientific honesty:** `EvidenceItem` separates `predicted | measured | literature | assumption`; every `predicted` item must reference a `ModelCard`; negative results and failed gate verdicts are preserved permanently in the append-only ledger.
- **Sandbox confinement:** File reads/writes support `--sandbox-root` (or `CRAFTBIO_PNT_SANDBOX_ROOT` / `CRAFTBIO_PNT_READ_ROOT` / `CRAFTBIO_PNT_WRITE_ROOT`), using `craftbio-sandbox`'s `PathSandbox` in Rust and symlink/traversal/16 MiB checks in Python.

---

## Published Schemas (`v1.0.0`)

| Entity | Schema File | `$id` Suffix | Example |
| :--- | :--- | :--- | :--- |
| `ProtocolPNT` | [`protocol_pnt.schema.json`](./protocol_pnt.schema.json) | `protocol_pnt.schema.json` | [`protocol_pnt.example.json`](./examples/protocol_pnt.example.json) |
| `TherapeuticCandidate` | [`therapeutic_candidate.schema.json`](./therapeutic_candidate.schema.json) | `therapeutic_candidate.schema.json` | [`therapeutic_candidate.example.json`](./examples/therapeutic_candidate.example.json) |
| `Campaign` | [`campaign.schema.json`](./campaign.schema.json) | `campaign.schema.json` | [`campaign.example.json`](./examples/campaign.example.json) |
| `AssayResult` | [`assay_result.schema.json`](./assay_result.schema.json) | `assay_result.schema.json` | [`assay_result.example.json`](./examples/assay_result.example.json) |
| `EvidenceItem` | [`evidence_item.schema.json`](./evidence_item.schema.json) | `evidence_item.schema.json` | [`evidence_item.example.json`](./examples/evidence_item.example.json) |
| `ModelCard` | [`model_card.schema.json`](./model_card.schema.json) | `model_card.schema.json` | [`model_card.example.json`](./examples/model_card.example.json) |
| `GateDecision` | [`gate_decision.schema.json`](./gate_decision.schema.json) | `gate_decision.schema.json` | [`gate_decision.example.json`](./examples/gate_decision.example.json) |
| `LedgerEntry` | [`ledger_entry.schema.json`](./ledger_entry.schema.json) | `ledger_entry.schema.json` | [`evidence_ledger.example.jsonl`](./examples/evidence_ledger.example.jsonl) |

Supporting files:
- Curated target allowlist: [`human_target_allowlist.json`](./human_target_allowlist.json) (47 human genes across `diabetes`, `MASLD`, and `cancer`).
- Architecture decision record: [`ADR-0001-pnt-campaign-ledger-schema.md`](./ADR-0001-pnt-campaign-ledger-schema.md).

---

## Pilot PNTs

Audit of `~/Projects/research/ResearchOS/300 PROTOCOLOS/` confirmed that the two active laboratory draft SOPs (`SOP-VAL-PROT-001` DuoSet-iPCR plasma cytokines and `SOP-VIT-ACEL-001` modified albumin/uremic toxins) are analytical/CKD protocols rather than therapeutic peptide or nucleic acid PNTs in diabetes/MASLD/cancer. Accordingly, two benign **synthetic pilot PNTs** explicitly tagged `"synthetic_pilot": true` were authored following ResearchOS SOP conventions:

1. **Peptide pilot (`diabetes` / `GLP1R`):** [`pilots/pnt_peptide_incretin_glp1r_diabetes.json`](./pilots/pnt_peptide_incretin_glp1r_diabetes.json) (`SOP-SYN-PEP-001`, `peptide_lipopeptide`, descriptor-only SPPS + cellular cAMP validation specification).
2. **Nucleic acid pilot (`MASLD` / `PNPLA3`):** [`pilots/pnt_nucleic_acid_galnac_sirna_pnpla3_masld.json`](./pilots/pnt_nucleic_acid_galnac_sirna_pnpla3_masld.json) (`SOP-SYN-NUC-001`, `sirna_galnac`, descriptor-only off-target/innate-immunity triage + hepatocyte RT-qPCR knockdown specification).

---

## CLI Usage

Both the native Rust CLI (`craftbio-pnt`) and the Python CLI (`python -m craftbio_pnt`) share identical canonical SHA-256 hashing and ledger verification semantics.

### 1. Validate a JSON document

```bash
# Rust CLI (build once with: cargo build -p craftbio-kb --bin craftbio-pnt --offline)
./target/debug/craftbio-pnt validate \
  schemas/pnt/v1/pilots/pnt_peptide_incretin_glp1r_diabetes.json \
  --schema ProtocolPNT

# Python CLI (works with system python3 or any venv with jsonschema)
PYTHONPATH=python python3 -m craftbio_pnt validate \
  schemas/pnt/v1/pilots/pnt_nucleic_acid_galnac_sirna_pnpla3_masld.json \
  --schema ProtocolPNT --json

# With explicit sandbox confinement
./target/debug/craftbio-pnt validate \
  pilots/pnt_peptide_incretin_glp1r_diabetes.json \
  --schema ProtocolPNT \
  --sandbox-root schemas/pnt/v1
```

Validation rejects with exit code `!= 0` and structured error codes for:
- Missing/invalid provenance (`MISSING_PROVENANCE`)
- Missing/out-of-scope indication (`MISSING_INDICATION`, `INVALID_INDICATION`)
- Target outside allowlist or mismatched with indication (`TARGET_OUT_OF_SCOPE`)
- Missing/invalid gate or unsupported `gates_passed` (`MISSING_GATE`, `INVALID_GATE`, `UNSUPPORTED_GATE_PASS`)
- Invalid SHA-256 digest (`INVALID_SHA256`)
- Unknown fields or wrong types (`UNKNOWN_FIELD`, `TYPE_MISMATCH`, `SCHEMA_VALIDATION_ERROR`)
- Prediction without `ModelCard` (`PREDICTION_MISSING_MODEL_CARD`)
- Blocked `ComplianceGate`, non-descriptor/execution flags, or editing without `somatic_only=true` (`COMPLIANCE_GATE_BLOCKED`, `OUT_OF_SCOPE_NON_DESCRIPTOR`, `OUT_OF_SCOPE_EXECUTION`, `SOMATIC_ONLY_REQUIRED`)
- Direct PII or `clinical_identifiable` data (`PII_DETECTED`, `PRIVACY_IDENTIFIABLE_BLOCKED`)
- Symlink or sandbox escape (`SANDBOX_ERROR`)

### 2. Verify and append to the append-only JSONL ledger

```bash
# Verify SHA-256 chain, sequence continuity, embedded schemas, and negative-result retention
./target/debug/craftbio-pnt ledger verify schemas/pnt/v1/examples/evidence_ledger.example.jsonl
PYTHONPATH=python python3 -m craftbio_pnt ledger verify schemas/pnt/v1/examples/evidence_ledger.example.jsonl --json

# Append a validated entity (validates payload + existing chain before O_APPEND + fsync)
./target/debug/craftbio-pnt ledger append /tmp/my_campaign_ledger.jsonl \
  --entity-file schemas/pnt/v1/examples/assay_result.example.json \
  --schema AssayResult \
  --entry-id LED-001 \
  --author "Reviewer" \
  --source "synthetic_pilot:pnpla3" \
  --negative
```

### 3. List schemas

```bash
./target/debug/craftbio-pnt schemas
PYTHONPATH=python python3 -m craftbio_pnt schemas
```

---

## Running Tests

```bash
# Rust unit, integration, regression & CLI tests (offline)
cargo test -p craftbio-kb --offline
cargo clippy -p craftbio-kb --all-targets --offline -- -D warnings

# Python pytest suite (schemas, validator, ledger, pilots/examples, Rust/Python parity)
PYTHONDONTWRITEBYTECODE=1 pytest -v python/tests
```

---

## Limitations

1. **Pilot PNTs are synthetic (`synthetic_pilot: true`):** Real laboratory peptide and nucleic acid PNTs do not yet exist in `ResearchOS/300 PROTOCOLOS/`; once real PNTs are drafted and approved by SM, they should be migrated as `synthetic_pilot: false` entries with `supersede` ledger records.
2. **Allowlist maintenance is manual:** `human_target_allowlist.json` currently curates 47 high-priority human targets across `diabetes`, `MASLD`, and `cancer`. Adding a new human gene requires an explicit allowlist update (or `--allowlist <file>`) after human review, never silent bypass.
3. **Cross-file reference resolution is local to each document/ledger:** Individual `validate <file>` calls check format and intra-document consistency (`gates_passed` vs `decisions`, `TPP.target_indication` vs `indication`, `predicted` vs `model_card_ref != null`), while cross-file lookup (verifying that `model_card_ref` or `protocol_sha256` resolves to a specific registry entry) is deferred to the campaign/benchmark registry layer (WP-02 / WP-10).
4. **Declarative `compliance_gate_status`:** Like `craftbio-kb-promote --approved-by`, this schema layer validates and enforces that `compliance_gate_status != "blocked"`, while the authoritative sequence/construct `ComplianceGate` evaluation remains inside `GeneCraft` (`crates/gene-core`) and must not be bypassed.
5. **No MCP daemon route yet:** CLI and library contracts are ready in `craftbio-kb` (using `McpErrorDetail` and `PathSandbox`); wiring MCP tool endpoints into `craftbio-daemon` (`craftbiod`) belongs to the campaign orchestration work packages (WP-02 / WP-10).

---

## Next Step: Prerequisites for WP-02 (Benchmark by Modality + Prospective Validation)

To start **WP-02** cleanly on top of WP-01:

1. **Pin/consume WP-01 schemas & `craftbio-pnt`** from the WP-02 benchmark harness so every benchmark dataset manifest, predictor `ModelCard`, predicted `EvidenceItem`, measured `AssayResult`, and gate verdict is validated and logged into an append-only JSONL ledger before scoring.
2. **Curate benign public/synthetic benchmark splits** (anti-leakage sequence/scaffold cluster splits) per modality (`diabetes` incretin peptides, `MASLD` GalNAc-siRNA/ASO, `cancer` peptides/oligos, plus mRNA stability/translation and somatic editing specificity where applicable).
3. **Implement calibration/coverage/abstention metrics** populating `ModelCard.calibration_coverage` (`coverage_pct`, `ece`, `abstention_rate`, `benchmark_ref`) rather than AUC alone.
4. **Pre-register a blind prospective pilot** (1 peptide + 1 nucleic acid in `diabetes`/`MASLD`) using `ProtocolPNT` + `GateDecision` (`G7`) hashed in the WP-01 ledger prior to evaluation.
5. **Migrate real laboratory PNTs** as soon as they are authored in `ResearchOS/300 PROTOCOLOS/` to replace `synthetic_pilot: true` placeholders where applicable.
