"""Thin, auditable external SOTA model connectors + honest stubs + Activity ML eligibility gate.

Invariants:
- // SCOPE-GUARD: Every connector invocation enforces `(target, indication)` against WP-01 allowlist.
- Never reimplements external SOTA predictors and NEVER fabricates predictions when a backend is
  absent: unavailable connectors return explicit `status='stub_unavailable'` (`is_stub=True`) or
  raise `ConnectorUnavailableError` when `strict=True`.
- Records tool, version, parameters, seed, input_sha256, output_sha256, and provenance on every call.
- Supervised activity ML is strictly blocked when no verified labeled dataset is supplied.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from craftbio_bench.adapters import detect_cli_binary
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex


class ConnectorUnavailableError(RuntimeError):
    """Raised in strict mode when a requested external connector is not installed locally."""


@dataclass(frozen=True)
class ConnectorSpec:
    name: str
    category: str
    modalities: tuple[str, ...]
    description: str
    backend_hint: str


CONNECTOR_REGISTRY: dict[str, ConnectorSpec] = {
    "proteinmpnn": ConnectorSpec(
        name="proteinmpnn",
        category="inverse_folding",
        modalities=("peptide_linear", "peptide_cyclic", "miniprotein"),
        description="ProteinMPNN / LigandMPNN inverse folding via biomolcraft-cli design-seq (or job bundle)",
        backend_hint="biomolcraft-cli + $CRAFT_DATA_DIR/models/proteinmpnn + $CRAFT_DATA_DIR/envs/proteindesign",
    ),
    "boltz2": ConnectorSpec(
        name="boltz2",
        category="cofolding",
        modalities=("peptide_linear", "peptide_cyclic", "peptide_stapled", "miniprotein"),
        description="Boltz-2 / Chai-1 protein-peptide co-folding via dockcraft-cli co-fold (or dry-run/job bundle)",
        backend_hint="dockcraft-cli co-fold + $CRAFT_DATA_DIR/envs/cofold/bin/boltz",
    ),
    "rfdiffusion": ConnectorSpec(
        name="rfdiffusion",
        category="structure_generation",
        modalities=("miniprotein", "peptide_cyclic", "peptide_stapled"),
        description="RFdiffusion de novo binder backbone generation (external GPU hook)",
        backend_hint="$CRAFT_DATA_DIR/envs/rfdiffusion",
    ),
    "bindcraft": ConnectorSpec(
        name="bindcraft",
        category="structure_generation",
        modalities=("miniprotein", "peptide_linear"),
        description="BindCraft hallucination + MPNN + AF2 binder design pipeline (external GPU hook)",
        backend_hint="$CRAFT_DATA_DIR/envs/bindcraft",
    ),
    "sota_sirna_aso": ConnectorSpec(
        name="sota_sirna_aso",
        category="nucleic_sota",
        modalities=("sirna", "sirna_galnac", "aso_gapmer", "aso_splice_switching"),
        description="External SOTA siRNA/ASO knockdown potency predictor (e.g. OligoFormer / DeepASO)",
        backend_hint="$CRAFT_DATA_DIR/envs/sota_oligo",
    ),
    "sota_editing": ConnectorSpec(
        name="sota_editing",
        category="nucleic_sota",
        modalities=("somatic_crispr_cas9", "somatic_base_editing", "somatic_prime_editing"),
        description="External SOTA somatic editing efficiency/bystander predictor (e.g. DeepSpCas9 / PRIDICT2 / BE-Hive)",
        backend_hint="$CRAFT_DATA_DIR/envs/sota_editing",
    ),
    "sota_mrna": ConnectorSpec(
        name="sota_mrna",
        category="nucleic_sota",
        modalities=("mrna_linear", "circrna", "sarna"),
        description="External SOTA mRNA translation/stability/Turner-2004 folder (e.g. ViennaRNA / LinearDesign)",
        backend_hint="$CRAFT_DATA_DIR/envs/sota_mrna or RNAfold binary",
    ),
}


def _craft_data_dir() -> Path:
    return Path(os.environ.get("CRAFT_DATA_DIR") or (Path.home() / "Datos" / "CraftBio"))


def probe_connector(name: str) -> dict[str, Any]:
    """Inspect real local availability of an external SOTA connector without fabricating anything."""
    if name not in CONNECTOR_REGISTRY:
        raise ValueError(f"unknown connector '{name}'; available: {sorted(CONNECTOR_REGISTRY)}")
    spec = CONNECTOR_REGISTRY[name]
    data_dir = _craft_data_dir()

    if name == "proteinmpnn":
        bm_bin, bm_ver = detect_cli_binary("biomolcraft-cli")
        model_dir = data_dir / "models" / "proteinmpnn"
        env_dir = data_dir / "envs" / "proteindesign"
        has_weights = (model_dir / "vanilla_model_weights").is_dir()
        available = bm_bin is not None and has_weights and env_dir.is_dir()
        return {
            "name": name,
            "category": spec.category,
            "modalities": list(spec.modalities),
            "available_local": available,
            "supports_job_bundle": bm_bin is not None,
            "tool": "biomolcraft-cli design-seq (ProteinMPNN)",
            "tool_version": bm_ver,
            "model_weights_present": has_weights,
            "env_present": env_dir.is_dir(),
            "status": "available_local" if available else "stub_unavailable",
            "calibration_status": "uncalibrated_pending_wp02",
        }

    if name == "boltz2":
        dc_bin, dc_ver = detect_cli_binary("dockcraft-cli")
        available = False
        probe_msg = "dockcraft-cli not installed"
        if dc_bin is not None:
            proc = subprocess.run(
                [str(dc_bin), "co-fold", "--backend", "boltz", "--check-env"],
                check=False,
                capture_output=True,
                text=True,
                timeout=15,
            )
            try:
                chk = json.loads(proc.stdout)
                available = bool(chk.get("available"))
                probe_msg = str(chk.get("message") or "")
            except Exception:
                probe_msg = (proc.stdout or proc.stderr).strip()
        return {
            "name": name,
            "category": spec.category,
            "modalities": list(spec.modalities),
            "available_local": available,
            "supports_job_bundle": dc_bin is not None,
            "tool": "dockcraft-cli co-fold (Boltz-2)",
            "tool_version": dc_ver,
            "probe_message": probe_msg,
            "status": "available_local" if available else "stub_unavailable",
            "calibration_status": "uncalibrated_pending_wp02",
        }

    # Other external SOTA tools: verify PATH and CRAFT_DATA_DIR/envs/<tool>
    env_map = {
        "rfdiffusion": (data_dir / "envs" / "rfdiffusion", "run_inference.py"),
        "bindcraft": (data_dir / "envs" / "bindcraft", "bindcraft"),
        "sota_sirna_aso": (data_dir / "envs" / "sota_oligo", "oligoformer"),
        "sota_editing": (data_dir / "envs" / "sota_editing", "pridict2"),
        "sota_mrna": (data_dir / "envs" / "sota_mrna", "RNAfold"),
    }
    env_path, exe_name = env_map[name]
    found_bin = shutil.which(exe_name)
    available = env_path.is_dir() or (found_bin is not None)
    return {
        "name": name,
        "category": spec.category,
        "modalities": list(spec.modalities),
        "available_local": available,
        "supports_job_bundle": False,
        "tool": spec.description,
        "tool_version": "installed" if available else "not_installed_stub",
        "backend_hint": spec.backend_hint,
        "status": "available_local" if available else "stub_unavailable",
        "calibration_status": "uncalibrated_pending_wp02",
    }


def list_connectors() -> list[dict[str, Any]]:
    return [probe_connector(name) for name in CONNECTOR_REGISTRY]


def run_connector(
    name: str,
    *,
    target: str,
    indication: str,
    parameters: dict[str, Any] | None = None,
    seed: int = 20261225,
    strict: bool = False,
    emit_dir: Path | None = None,
    allowlist_path: Path | None = None,
    author: str = "CraftBio WP-03 Connector Adapter",
    date: str = "2026-12-25T12:00:00Z",
) -> dict[str, Any]:
    """Run an external connector or emit an honest provenance-stamped stub / job bundle."""
    # // SCOPE-GUARD: Every external connector call must pass WP-01 allowlist first.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    probe = probe_connector(name)
    params = dict(parameters or {})
    input_payload = {
        "connector": name,
        "target": target,
        "indication": indication,
        "parameters": params,
        "seed": seed,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    input_sha = canonical_sha256_hex(input_payload)

    # Real dry-run / job-bundle paths when supported and requested
    if name == "boltz2" and emit_dir is not None and params.get("sequence"):
        dc_bin, dc_ver = detect_cli_binary("dockcraft-cli")
        if dc_bin is not None:
            emit_dir.mkdir(parents=True, exist_ok=True)
            cmd = [
                str(dc_bin),
                "co-fold",
                "--backend",
                "boltz",
                "--name",
                f"{target}_{indication}_cofold",
                "--sequence",
                str(params["sequence"]),
                "--dry-run",
                "--out-dir",
                str(emit_dir),
            ]
            if params.get("partner_sequence"):
                cmd.extend(["--partner-sequence", str(params["partner_sequence"])])
            proc = subprocess.run(cmd, check=False, capture_output=True, text=True, timeout=30)
            if proc.returncode == 0:
                emitted_files = sorted(str(p.name) for p in emit_dir.iterdir())
                out_payload = {
                    "emitted_dir": str(emit_dir),
                    "emitted_files": emitted_files,
                    "dry_run_only": True,
                    "predictions": [],
                }
                return {
                    "connector": name,
                    "status": "job_bundle_emitted",
                    "is_stub": False,
                    "predictions_executed": False,
                    "indication": indication,
                    "human_target": target,
                    "tool": "dockcraft-cli co-fold (Boltz-2 dry-run manifest)",
                    "tool_version": dc_ver,
                    "parameters": params,
                    "seed": seed,
                    "input_sha256": input_sha,
                    "output_sha256": canonical_sha256_hex(out_payload),
                    "calibration_status": "uncalibrated_pending_wp02",
                    "provenance": {
                        "author": author,
                        "date": date,
                        "allowlist_version": scope_res.allowlist_version,
                        "allowlist_sha256": scope_res.allowlist_sha256,
                    },
                    "warnings": [
                        "Boltz-2 GPU weights are not installed locally; emitted dry-run YAML descriptor only.",
                        "Zero affinity/structure predictions were fabricated.",
                    ],
                    "output": out_payload,
                }

    if name == "proteinmpnn" and emit_dir is not None and params.get("pdb_path"):
        bm_bin, bm_ver = detect_cli_binary("biomolcraft-cli")
        pdb_p = Path(str(params["pdb_path"]))
        if bm_bin is not None and pdb_p.is_file():
            emit_dir.mkdir(parents=True, exist_ok=True)
            cmd = [
                str(bm_bin),
                "design-seq",
                "--pdb",
                str(pdb_p),
                "--chains",
                str(params.get("chains", "A")),
                "--num-seqs",
                str(params.get("num_seqs", 4)),
                "--seed",
                str(seed),
                "--emit-job-bundle",
                str(emit_dir),
                "--json",
            ]
            proc = subprocess.run(cmd, check=False, capture_output=True, text=True, timeout=30)
            if proc.returncode == 0:
                emitted_files = sorted(str(p.name) for p in emit_dir.iterdir())
                out_payload = {
                    "emitted_dir": str(emit_dir),
                    "emitted_files": emitted_files,
                    "job_bundle_only": True,
                    "predictions": [],
                }
                return {
                    "connector": name,
                    "status": "job_bundle_emitted",
                    "is_stub": False,
                    "predictions_executed": False,
                    "indication": indication,
                    "human_target": target,
                    "tool": "biomolcraft-cli design-seq (ProteinMPNN bundle)",
                    "tool_version": bm_ver,
                    "parameters": params,
                    "seed": seed,
                    "input_sha256": input_sha,
                    "output_sha256": canonical_sha256_hex(out_payload),
                    "calibration_status": "uncalibrated_pending_wp02",
                    "provenance": {
                        "author": author,
                        "date": date,
                        "allowlist_version": scope_res.allowlist_version,
                        "allowlist_sha256": scope_res.allowlist_sha256,
                    },
                    "warnings": [
                        "Portable ProteinMPNN job bundle emitted; run via local GPU or fw compute submit.",
                    ],
                    "output": out_payload,
                }

    # Explicit stub or strict error when backend is not installed (or no PDB/input provided for local execution)
    if strict and not probe["available_local"]:
        raise ConnectorUnavailableError(
            f"Connector '{name}' is not installed locally ({probe.get('backend_hint') or probe.get('probe_message')}). "
            "Refusing to fabricate predictions."
        )

    stub_reason = (
        "Local ProteinMPNN weights detected, but no receptor PDB was supplied for inverse folding; returning descriptor stub."
        if (name == "proteinmpnn" and probe["available_local"])
        else f"External connector '{name}' is not installed in offline environment; explicit stub returned with zero simulated predictions."
    )
    stub_output = {
        "stub": True,
        "predictions": [],
        "reason": stub_reason,
        "backend_probe": probe,
    }
    return {
        "connector": name,
        "status": "stub_unavailable" if not probe["available_local"] else "stub_missing_input_pdb",
        "is_stub": True,
        "predictions_executed": False,
        "indication": indication,
        "human_target": target,
        "tool": probe["tool"],
        "tool_version": probe["tool_version"],
        "parameters": params,
        "seed": seed,
        "input_sha256": input_sha,
        "output_sha256": canonical_sha256_hex(stub_output),
        "calibration_status": "uncalibrated_pending_wp02",
        "provenance": {
            "author": author,
            "date": date,
            "allowlist_version": scope_res.allowlist_version,
            "allowlist_sha256": scope_res.allowlist_sha256,
        },
        "warnings": [
            stub_reason,
            "NEVER treat stub output as validated or real model predictions.",
        ],
        "output": stub_output,
    }


def evaluate_activity_ml_eligibility(
    *,
    target: str,
    indication: str,
    modality: str,
    labeled_dataset_path: Path | None = None,
    min_labeled_samples: int = 20,
    allowlist_path: Path | None = None,
) -> dict[str, Any]:
    """Enforce WP-03 ML gate: refuse training without verified labeled activity data."""
    enforce_scope(target, indication, allowlist_path=allowlist_path)
    if labeled_dataset_path is None or not labeled_dataset_path.is_file():
        return {
            "training_allowed": False,
            "status": "skipped_no_labeled_data",
            "target": target,
            "indication": indication,
            "modality": modality,
            "calibration_status": "uncalibrated_pending_wp02",
            "reason": (
                "No verified labeled target-activity dataset supplied; supervised activity ML "
                "training is explicitly disabled to prevent fabricated/overfitted predictions."
            ),
            "fallback_policy": (
                "Use deterministic CraftBio biophysics/triage descriptors annotated with WP-02 "
                "baseline calibration/AD caveats."
            ),
        }

    rows = [
        json.loads(line)
        for line in labeled_dataset_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    labeled = [r for r in rows if r.get("activity_label") is not None]
    if len(labeled) < min_labeled_samples:
        return {
            "training_allowed": False,
            "status": "skipped_insufficient_labeled_data",
            "target": target,
            "indication": indication,
            "modality": modality,
            "n_labeled_found": len(labeled),
            "min_required": min_labeled_samples,
            "calibration_status": "uncalibrated_pending_wp02",
            "reason": (
                f"Only {len(labeled)} labeled samples (< {min_labeled_samples} minimum); "
                "refusing to train underpowered activity model."
            ),
        }

    return {
        "training_allowed": True,
        "status": "eligible_requires_wp02_anti_leakage_split",
        "target": target,
        "indication": indication,
        "modality": modality,
        "n_labeled_found": len(labeled),
        "dataset_sha256": canonical_sha256_hex(labeled),
        "calibration_status": "requires_wp02_conformal_calibration",
    }
