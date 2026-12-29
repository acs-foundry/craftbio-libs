#!/usr/bin/env bash
# Single-command offline reproducible CI gate for CraftBio WP-01..WP-13.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO_ROOT"

export PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$REPO_ROOT/python"

PY_BIN="${CRAFTBIO_PY_BIN:-/home/acs/Projects/dev/data/omics-analyst/repo/.venv/bin/python}"
if [ ! -x "$PY_BIN" ]; then
  PY_BIN="$(command -v python3)"
fi
PYTEST_BIN="${CRAFTBIO_PYTEST_BIN:-/home/acs/Projects/dev/data/omics-analyst/repo/.venv/bin/pytest}"
if [ ! -x "$PYTEST_BIN" ]; then
  PYTEST_BIN="$(command -v pytest)"
fi

echo "[1/8] Verifying frozen craftbio-contract/1.0 SHA-256 seal..."
sha256sum -c schemas/contract/v1/CHECKSUMS.sha256
"$PY_BIN" scripts/verify_environment.py --check

echo "[2/8] Verifying Rust 2024 formatting on WP-01..WP-13 + craftbio-compute Rust files..."
rustfmt --edition 2024 --check crates/kb/src/pnt.rs crates/kb/src/bin/craftbio_pnt.rs crates/kb/tests/pnt_ledger.rs crates/compute/src/adapters.rs crates/compute/src/lib.rs

echo "[3/8] Running Rust tests & clippy (-D warnings)..."
cargo test -p craftbio-kb -p craftbio-compute --offline
cargo clippy -p craftbio-kb -p craftbio-compute --all-targets --offline -- -D warnings
cargo build -p craftbio-kb --bin craftbio-pnt --offline
cargo build -p craftbio-compute --bin craft-compute-cli --offline

echo "[4/8] Running full WP-01..WP-13 + live binary parity pytest suite..."
"$PYTEST_BIN" -q -o cache_dir=/tmp/pytest_cache_ci python/tests

echo "[5/8] Running craftbio-interop docs-check & dependency-direction AST/Cargo audit..."
"$PY_BIN" -m craftbio_interop docs-check

echo "[6/8] Verifying ALL repository SHA-256 ledgers in Rust craftbio-pnt..."
LEDGER_COUNT=0
while IFS= read -r lf; do
  ./target/debug/craftbio-pnt ledger verify "$lf" >/dev/null
  LEDGER_COUNT=$((LEDGER_COUNT + 1))
done < <(find . -name "*ledger*.jsonl" ! -path "./schemas/*" ! -path "./target/*" | sort)
echo "OK: Rust craftbio-pnt verified $LEDGER_COUNT / $LEDGER_COUNT ledgers."

echo "[7/8] Verifying Rust ContractEnvelope parity on WP-04 real-evidence, WP-11, WP-12 & WP-13 envelopes..."
for envf in \
  developability/wp04/references/grch38_full_transcriptome_mount_audit.json \
  developability/wp04/calibration/iedb_mhci_benchmark_results.json \
  developability/wp04/grch38_redesign/grch38_redesign_dossier.json \
  benchmarks/option_b/option_b_calibration_results.json \
  benchmarks/option_c/option_c_clinical_blind_results.json \
  benchmarks/option_c/option_c_v2_post_fix_results.json \
  benchmarks/track2_calibration/track2_calibration_results.json \
  benchmarks/chameleonic_b1/chameleonic_b1_results.json \
  benchmarks/chameleonic_b1/dual_dielectric_3d_b1_results.json \
  structure/option_d/option_d_hardening_dossier.json \
  structure/cofold_g5/cofold_g5_staging_dossier.json \
  structure/cofold_g5/ingested/g5_pnpla3_i148m_vs_wt_ingestion_dossier.json \
  structure/cofold_g5/ingested/g5_clinical_and_kras_ingestion_dossier.json \
  structure/cofold_g5/ingested/g5_openmm_amber14_relax_dossier.json \
  structure/cofold_g5/ingested/g5_modified_chemistry_openmm_dossier.json \
  structure/cofold_g5/ingested/g5_md_mmgbsa_allele_selectivity_dossier.json \
  programs/pnpla3_i148m_masld/pnpla3_i148m_pre_g7_dossier.json \
  programs/kras_g12dv_cancer/kras_g12dv_pre_g7_dossier.json \
  programs/kras_g12dv_cancer/kras_central_slicer_redesign_dossier.json \
  programs/glp1r_gcgr_diabetes_masld/glp1r_gcgr_pre_g7_dossier.json \
  programs/glp1r_gcgr_diabetes_masld/glp1r_gcgr_dual_receptor_g5_dossier.json \
  programs/glp1r_gcgr_diabetes_masld/glp1r_gcgr_md_mmgbsa_dossier.json \
  programs/executive_pre_g7_portfolio/executive_pre_g7_portfolio_dossier.json \
  interoperability/wp11/handoff_wp12.json \
  structure/wp12/pilots_wp12_index.json \
  structure/wp12/handoff_wp13.json \
  modalities/wp13/scope_and_safety_review.json \
  modalities/wp13/capability_matrix_wp13.json \
  modalities/wp13/pilots_wp13_index.json \
  modalities/wp13/handoff_cierre.json \
  modalities/wp13/benchmarks/wp13_benchmark_results.json \
  modalities/wp13/design_sheets/*.json; do
  ./target/debug/craftbio-pnt validate "$envf" --schema ContractEnvelope >/dev/null
done
for bdir in structure/cofold_g5/bundles/*; do
  ./target/debug/craft-compute-cli verify-bundle "$bdir" >/dev/null
done
echo "OK: All frozen ContractEnvelopes & Gate G5 co-fold bundles verified in Rust."

echo "[8/8] Verifying zero Python cache artifacts inside repository..."
CACHES="$(find . -maxdepth 6 \( -name "__pycache__" -o -name ".pytest_cache" -o -name "*.pyc" \) ! -path "./target/*")"
if [ -n "$CACHES" ]; then
  echo "ERROR: Python caches found:"
  echo "$CACHES"
  exit 1
fi
echo "ALL 8 CI STAGES PASSED!"
