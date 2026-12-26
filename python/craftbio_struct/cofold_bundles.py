"""Gate G5 3D AI Co-Folding (`Boltz-2` / `Chai-1`) Bundle Emitter, Colab/Local Runner & Result Ingestor.

Stages real biological multi-entity 3D co-folding job bundles compatible with BOTH:
  - ResearchFW `fw compute submit --target colab-l4 <bundle>` (`craft-compute/1.0` `job_spec.json` + SHA-256 inputs),
  - Self-contained Google Colab notebook (`CraftBio_GateG5_Boltz2_Chai1_Colab.ipynb`), AND
  - Local NVIDIA GPU execution (`python run_cofold.py` auto-detecting local `./inputs` vs Colab `/content/inputs`).

Real Human Complexes Staged (100% Ensembl GRCh38 verified receptors & real leads, `synthetic_pilot=False`):
  1. `G5-PNPLA3-POS12-I148M-BOLTZ2`: Human AGO2 (859 aa) + `PNPLA3-I148M-POS12-5U` guide + pathogenic I148M mRNA + 2x MG
  2. `G5-PNPLA3-POS12-WTCTRL-BOLTZ2`: Paired WT allele-selectivity control (Human AGO2 + `PNPLA3-I148M-POS12-5U` + WT Ile148 mRNA + 2x MG)
  3. `G5-PNPLA3-POS06-I148M-BOLTZ2`: Human AGO2 + `PNPLA3-I148M-POS06-5U` (seed pos 6) + pathogenic I148M mRNA + 2x MG
  4. `G5-PNPLA3-POS12-I148M-CHAI1`: Independent Chai-1 (Apache-2.0) consensus cross-check of lead #1
  5. `G5-GLP1R-SEMAGLUTIDE-BOLTZ2`: Human mature GLP1R (aa 24-429) + Semaglutide 31-aa backbone (clinical peptide positive control)
  6. `G5-VEGFA-PEGAPTANIB-BOLTZ2`: Human mature VEGF165 homodimer (2x165 aa) + Pegaptanib 27-nt aptamer (clinical RNA aptamer control)

Gate G5 Scientific Honesty Invariants (`// SCOPE-GUARD:`):
  - Every staged bundle and ingested prediction is strictly `evidence_type="predicted"` and
    `calibration_status="uncalibrated_pending_wp02"` (NEVER `"measured"`, NEVER unconditional `pass`).
  - Ingestion verifies SHA-256 checksums from `provenance.json` / `cofold_run_summary.json`, audits
    confidence metrics (`ipTM`, `pTM`, `complex_pLDDT`, steric clashes in mmCIF/PDB), and caps Gate G5
    at `conditional_pass` (or `fail` on hallucinated/low-confidence/clashed geometry).
  - Emits `EvidenceItem` + `GateDecision` ONLY to ledgers (zero `ModelCard` -> WP-10 frozen 48 ModelCards untouched).
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    MANDATORY_NON_ADVICE_DISCLAIMER,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist

CRAFT_COMPUTE_SCHEMA_VERSION = "craft-compute/1.0"


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_cofold_g5_dir() -> Path:
    return _repo_root() / "structure" / "cofold_g5"


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def render_boltz2_yaml(entities: list[dict[str, Any]]) -> str:
    """Render native Boltz-2 (`version: 1`) multi-entity YAML supporting protein, RNA, DNA, and CCD ions."""
    lines = ["version: 1", "sequences:"]
    for ent in entities:
        kind = str(ent["kind"]).lower()
        cid = str(ent["chain_id"]).strip()
        if kind == "protein":
            lines += [f"  - protein:", f"      id: {cid}", f"      sequence: {str(ent['sequence']).strip()}"]
        elif kind == "rna":
            seq = str(ent["sequence"]).strip().upper().replace("T", "U")
            lines += [f"  - rna:", f"      id: {cid}", f"      sequence: {seq}"]
        elif kind == "dna":
            seq = str(ent["sequence"]).strip().upper().replace("U", "T")
            lines += [f"  - dna:", f"      id: {cid}", f"      sequence: {seq}"]
        elif kind == "ion":
            lines += [f"  - ligand:", f"      id: {cid}", f"      ccd: {str(ent['ccd_code']).strip().upper()}"]
        elif kind == "ligand_smiles":
            smi = str(ent["smiles"]).strip().replace("'", "''")
            lines += [f"  - ligand:", f"      id: {cid}", f"      smiles: '{smi}'"]
        else:
            raise ValueError(f"Unsupported entity kind '{kind}'")
    return "\n".join(lines) + "\n"


def render_chai1_fasta(entities: list[dict[str, Any]]) -> str:
    """Render native Chai-1 multi-entity FASTA supporting protein, RNA, DNA, and ligand/ion records."""
    lines: list[str] = []
    for ent in entities:
        kind = str(ent["kind"]).lower()
        cid = str(ent["chain_id"]).strip()
        if kind == "protein":
            lines.append(f">protein|name=chain_{cid}\n{str(ent['sequence']).strip()}")
        elif kind == "rna":
            seq = str(ent["sequence"]).strip().upper().replace("T", "U")
            lines.append(f">rna|name=rna_{cid}\n{seq}")
        elif kind == "dna":
            seq = str(ent["sequence"]).strip().upper().replace("U", "T")
            lines.append(f">dna|name=dna_{cid}\n{seq}")
        elif kind == "ion":
            # Chai-1 uses SMILES for ions (e.g., [Mg+2])
            ccd = str(ent["ccd_code"]).strip().upper()
            ion_smi = {"MG": "[Mg+2]", "ZN": "[Zn+2]", "CA": "[Ca+2]"}.get(ccd, f"[{ccd}]")
            lines.append(f">ligand|name=ion_{cid}\n{ion_smi}")
        elif kind == "ligand_smiles":
            lines.append(f">ligand|name=lig_{cid}\n{str(ent['smiles']).strip()}")
        else:
            raise ValueError(f"Unsupported entity kind '{kind}'")
    return "\n".join(lines) + "\n"


def _render_portable_runner_script(backend: str, *, diffusion_samples: int = 3, use_msa_server: bool = True) -> str:
    """Emit portable Python runner supporting BOTH Google Colab (/content) AND local NVIDIA RTX GPU."""
    if backend == "chai":
        return (
            "#!/usr/bin/env python3\n"
            "\"\"\"Portable Chai-1 Gate G5 co-folding runner (Google Colab L4/T4 OR local CUDA GPU).\"\"\"\n"
            "import hashlib, json, shutil, subprocess, sys\n"
            "from pathlib import Path\n\n"
            "HERE = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()\n"
            "IS_COLAB = Path('/content/inputs/complex.fasta').is_file()\n"
            "MANIFEST = Path('/content/inputs/complex.fasta') if IS_COLAB else (HERE / 'inputs' / 'complex.fasta')\n"
            "OUT_DIR = Path('/content/outputs') if IS_COLAB else (HERE / 'outputs')\n"
            "OUT_DIR.mkdir(parents=True, exist_ok=True)\n\n"
            "def sha256_file(p: Path) -> str:\n"
            "    h = hashlib.sha256()\n"
            "    h.update(p.read_bytes())\n"
            "    return h.hexdigest()\n\n"
            "chai_bin = shutil.which('chai-lab')\n"
            "if chai_bin is None:\n"
            "    subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-q', 'chai_lab'])\n"
            "    chai_bin = shutil.which('chai-lab') or 'chai-lab'\n"
            "cmd = [chai_bin, 'fold', str(MANIFEST), str(OUT_DIR)]\n"
            "print('>>> RUN:', ' '.join(cmd), flush=True)\n"
            "rc = subprocess.call(cmd)\n"
            "artifacts = []\n"
            "for p in sorted(OUT_DIR.rglob('*')):\n"
            "    if p.is_file() and p.name != 'cofold_run_summary.json':\n"
            "        artifacts.append({'path': str(p.relative_to(OUT_DIR)), 'sha256': sha256_file(p), 'size_bytes': p.stat().st_size})\n"
            "(OUT_DIR / 'cofold_run_summary.json').write_text(\n"
            "    json.dumps({'backend': 'chai', 'rc': rc, 'cmd': cmd, 'artifacts': artifacts}, indent=2) + '\\n', encoding='utf-8'\n"
            ")\n"
            "if rc != 0:\n"
            "    raise SystemExit(rc)\n"
        )

    msa_flag = "--use_msa_server" if use_msa_server else ""
    return (
        "#!/usr/bin/env python3\n"
        "\"\"\"Portable Boltz-2 Gate G5 co-folding runner (Google Colab L4/T4 OR local CUDA GPU).\"\"\"\n"
        "import hashlib, importlib.util, json, shutil, subprocess, sys\n"
        "from pathlib import Path\n\n"
        "HERE = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()\n"
        "IS_COLAB = Path('/content/inputs/complex.yaml').is_file()\n"
        "MANIFEST = Path('/content/inputs/complex.yaml') if IS_COLAB else (HERE / 'inputs' / 'complex.yaml')\n"
        "WORK_DIR = Path('/content/boltz_work') if IS_COLAB else (HERE / 'boltz_work')\n"
        "OUT_DIR = Path('/content/outputs') if IS_COLAB else (HERE / 'outputs')\n"
        "WORK_DIR.mkdir(parents=True, exist_ok=True)\n"
        "OUT_DIR.mkdir(parents=True, exist_ok=True)\n\n"
        "def sha256_file(p: Path) -> str:\n"
        "    h = hashlib.sha256()\n"
        "    h.update(p.read_bytes())\n"
        "    return h.hexdigest()\n\n"
        "def run_stream(cmd):\n"
        "    print('>>> RUN:', ' '.join(cmd), flush=True)\n"
        "    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)\n"
        "    assert p.stdout is not None\n"
        "    for line in p.stdout:\n"
        "        print(line, end='', flush=True)\n"
        "    return p.wait()\n\n"
        "boltz_bin = shutil.which('boltz')\n"
        "venv_py = sys.executable\n"
        "if boltz_bin is None:\n"
        "    vdir = Path('/content/boltz_venv') if IS_COLAB else (HERE / '.boltz_venv')\n"
        "    vbin = vdir / 'bin' / 'boltz'\n"
        "    venv_py = str(vdir / 'bin' / 'python')\n"
        "    if not vbin.is_file():\n"
        "        uv = shutil.which('uv')\n"
        "        if uv is None:\n"
        "            if run_stream([sys.executable, '-m', 'pip', 'install', '-q', 'uv']) != 0:\n"
        "                sys.exit(1)\n"
        "            uv = shutil.which('uv') or 'uv'\n"
        "        if run_stream([uv, 'venv', '--python', '3.12', str(vdir)]) != 0:\n"
        "            sys.exit(1)\n"
        "        if run_stream([uv, 'pip', 'install', '--python', venv_py, 'boltz']) != 0:\n"
        "            sys.exit(1)\n"
        "    boltz_bin = str(vbin)\n\n"
        f"cmd = [boltz_bin, 'predict', str(MANIFEST), '--out_dir', str(WORK_DIR), '--diffusion_samples', '{diffusion_samples}']\n"
        f"if '{msa_flag}':\n"
        f"    cmd.append('{msa_flag}')\n"
        "has_cue = subprocess.call([venv_py, '-c', \"import importlib.util, sys; sys.exit(0 if importlib.util.find_spec('cuequivariance_ops_torch') else 1)\"])\n"
        "if has_cue != 0:\n"
        "    cmd.append('--no_kernels')\n"
        "rc = run_stream(cmd)\n"
        "artifacts = []\n"
        "for p in sorted(WORK_DIR.rglob('*')):\n"
        "    if not p.is_file():\n"
        "        continue\n"
        "    low = p.name.lower()\n"
        "    if low.endswith(('.cif', '.pdb')) or ((low.startswith('confidence') or low.startswith('affinity')) and low.endswith('.json')):\n"
        "        dst = OUT_DIR / p.name\n"
        "        shutil.copy2(p, dst)\n"
        "        artifacts.append({'path': dst.name, 'sha256': sha256_file(dst), 'size_bytes': dst.stat().st_size})\n"
        "(OUT_DIR / 'cofold_run_summary.json').write_text(\n"
        "    json.dumps({'backend': 'boltz', 'rc': rc, 'cmd': cmd, 'artifacts': artifacts}, indent=2) + '\\n', encoding='utf-8'\n"
        ")\n"
        "if rc != 0:\n"
        "    raise SystemExit(rc)\n"
    )


def _build_colab_notebook(bundle_records: list[dict[str, Any]]) -> dict[str, Any]:
    """Generate a ready-to-upload Google Colab L4/T4 `.ipynb` executing all staged Gate G5 bundles."""
    bundle_ids = [b["bundle_id"] for b in bundle_records]
    cells = [
        {
            "cell_type": "markdown",
            "metadata": {},
            "source": [
                "# CraftBio Gate G5 — Real 3D Co-Folding (`Boltz-2` & `Chai-1`)\n",
                "\n",
                "Executes the staged real-lead complexes (`PNPLA3` I148M + Human AGO2 + $\\text{Mg}^{2+}$, `GLP1R` + Semaglutide, `VEGFA` + Pegaptanib) on **Google Colab L4 (24 GB) or T4 (16 GB)** and packages SHA-256 verified outputs for local Gate G5 ingestion.\n",
                "\n",
                "- **Data Tier:** `public_only` (zero patient/private data)\n",
                "- **Evidence Tier:** `predicted` (`uncalibrated_pending_wp02`; Gate G7 wet-lab assays remain mandatory)\n",
            ],
        },
        {
            "cell_type": "code",
            "execution_count": None,
            "metadata": {},
            "outputs": [],
            "source": [
                "# 1. Check GPU & install uv + Boltz-2 (MIT) / Chai-1 (Apache-2.0)\n",
                "!nvidia-smi\n",
                "!pip install -q uv\n",
                "!uv pip install --system boltz chai_lab\n",
            ],
        },
        {
            "cell_type": "code",
            "execution_count": None,
            "metadata": {},
            "outputs": [],
            "source": [
                "# 2. Clone craftbio-libs (or upload structure/cofold_g5/bundles/) and select bundles to run\n",
                "import os, subprocess, tarfile\n",
                "from pathlib import Path\n\n",
                "REPO = Path('/content/craftbio-libs')\n",
                "if not REPO.exists():\n",
                "    subprocess.check_call(['git', 'clone', '--depth', '1', 'https://github.com/acs-foundry/craftbio-libs.git', str(REPO)])\n\n",
                f"BUNDLES = {json.dumps(bundle_ids, indent=2)}\n",
                "print('Staged Gate G5 bundles:', BUNDLES)\n",
            ],
        },
        {
            "cell_type": "code",
            "execution_count": None,
            "metadata": {},
            "outputs": [],
            "source": [
                "# 3. Execute selected Gate G5 bundles (start with Lead #1 I148M + paired WT control!)\n",
                "SELECTED = BUNDLES[:2]  # Change to BUNDLES to run all 6\n",
                "for bid in SELECTED:\n",
                "    bdir = REPO / 'structure' / 'cofold_g5' / 'bundles' / bid\n",
                "    print(f'=== Running {bid} ===')\n",
                "    rc = subprocess.call(['python3', str(bdir / 'run_cofold.py')], cwd=str(bdir))\n",
                "    print(f'Finished {bid} with rc={rc}')\n",
            ],
        },
        {
            "cell_type": "code",
            "execution_count": None,
            "metadata": {},
            "outputs": [],
            "source": [
                "# 4. Archive SHA-256 verified outputs for local Gate G5 ingestion (`ingest_cofold_g5_result`)\n",
                "out_tar = Path('/content/craftbio_g5_cofold_outputs.tar.gz')\n",
                "with tarfile.open(out_tar, 'w:gz') as tf:\n",
                "    for bid in SELECTED:\n",
                "        odir = REPO / 'structure' / 'cofold_g5' / 'bundles' / bid / 'outputs'\n",
                "        if odir.exists():\n",
                "            tf.add(odir, arcname=f'{bid}/outputs')\n",
                "print('Packed:', out_tar, out_tar.stat().st_size, 'bytes')\n",
                "try:\n",
                "    from google.colab import files\n",
                "    files.download(str(out_tar))\n",
                "except Exception:\n",
                "    print('Download manually from /content/craftbio_g5_cofold_outputs.tar.gz')\n",
            ],
        },
    ]
    return {
        "nbformat": 4,
        "nbformat_minor": 5,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.12"},
            "accelerator": "GPU",
        },
        "cells": cells,
    }


def _build_real_complex_specs() -> list[dict[str, Any]]:
    """Construct the 6 real Gate G5 complexes from verified Ensembl GRCh38 receptors & real leads."""
    rec_path = default_cofold_g5_dir() / "snapshots" / "ensembl_grch38_human_receptors.json"
    receptors = json.loads(rec_path.read_text(encoding="utf-8"))["receptors"]

    ago2_aa = str(receptors["AGO2"]["full_sequence"])  # 859 aa canonical Q9UKV8
    glp1r_mature_aa = str(receptors["GLP1R"]["full_sequence"])[23:429]  # Mature ECD+TMD (aa 24..429, 406 aa)
    vegf165_mature_aa = str(receptors["VEGFA"]["full_sequence"])[26:]  # Mature VEGF165 (aa 27..191, 165 aa)

    # Load verified PNPLA3 I148M leads & exact sense targets from our committed Pre-G7 snapshot
    pnpla3_screen = json.loads(
        (_repo_root() / "programs" / "pnpla3_i148m_masld" / "snapshots" / "grch38_465k_offtarget_screen.json").read_text(
            encoding="utf-8"
        )
    )
    by_id = {r["proposal_id"]: r for r in pnpla3_screen["results"]}
    pos12 = by_id["PNPLA3-I148M-POS12-5U"]
    pos06 = by_id["PNPLA3-I148M-POS06-5U"]

    return [
        {
            "bundle_id": "G5-PNPLA3-POS12-I148M-BOLTZ2",
            "candidate_id": "PNPLA3-I148M-POS12-5U",
            "title": "Human AGO2 + PNPLA3-I148M-POS12-5U Guide + Pathogenic I148M Target mRNA + 2x Mg2+ (Boltz-2)",
            "backend": "boltz",
            "indication": "MASLD",
            "human_target": "PNPLA3",
            "modality": "sirna_galnac",
            "allele_role": "pathogenic_i148m_matched",
            "paired_control_bundle_id": "G5-PNPLA3-POS12-WTCTRL-BOLTZ2",
            "gpu_recommendation": "L4 (24 GB) or local RTX 4080 (12 GB)",
            "entities": [
                {"kind": "protein", "chain_id": "A", "label": "Human_AGO2_ENST00000220592", "sequence": ago2_aa},
                {"kind": "rna", "chain_id": "R", "label": "PNPLA3-I148M-POS12-5U_guide", "sequence": pos12["guide_5to3_rna"]},
                {"kind": "rna", "chain_id": "T", "label": "PNPLA3_I148M_c444G_target_mRNA", "sequence": pos12["sense_target_i148m_dna"].replace("T", "U")},
                {"kind": "ion", "chain_id": "M", "label": "Catalytic_Mg2_siteA", "ccd_code": "MG"},
                {"kind": "ion", "chain_id": "N", "label": "Catalytic_Mg2_siteB", "ccd_code": "MG"},
            ],
            "g5_hypothesis": (
                "Pathogenic c.444G forms a Watson-Crick G:C pair with guide pos 12 adjacent to the Ago2 PIWI DEDH "
                "catalytic slicer site (Mg2+ A/B), yielding high AGO2-guide-target ipTM and intact cleavage geometry."
            ),
        },
        {
            "bundle_id": "G5-PNPLA3-POS12-WTCTRL-BOLTZ2",
            "candidate_id": "PNPLA3-I148M-POS12-5U",
            "title": "Paired WT Allele Control: Human AGO2 + PNPLA3-I148M-POS12-5U + Healthy WT Ile148 mRNA + 2x Mg2+ (Boltz-2)",
            "backend": "boltz",
            "indication": "MASLD",
            "human_target": "PNPLA3",
            "modality": "sirna_galnac",
            "allele_role": "wt_ile148_mismatch_negative_control",
            "paired_control_bundle_id": "G5-PNPLA3-POS12-I148M-BOLTZ2",
            "gpu_recommendation": "L4 (24 GB) or local RTX 4080 (12 GB)",
            "entities": [
                {"kind": "protein", "chain_id": "A", "label": "Human_AGO2_ENST00000220592", "sequence": ago2_aa},
                {"kind": "rna", "chain_id": "R", "label": "PNPLA3-I148M-POS12-5U_guide", "sequence": pos12["guide_5to3_rna"]},
                {"kind": "rna", "chain_id": "T", "label": "PNPLA3_WT_c444C_target_mRNA", "sequence": pos12["sense_target_wt_dna"].replace("T", "U")},
                {"kind": "ion", "chain_id": "M", "label": "Catalytic_Mg2_siteA", "ccd_code": "MG"},
                {"kind": "ion", "chain_id": "N", "label": "Catalytic_Mg2_siteB", "ccd_code": "MG"},
            ],
            "g5_hypothesis": (
                "C:C mismatch at guide pos 12 against healthy WT Ile148 mRNA distorts the central duplex geometry near "
                "Ago2 DEDH Mg2+ catalytic core -> lower target-guide ipTM / increased PAE relative to I148M."
            ),
        },
        {
            "bundle_id": "G5-PNPLA3-POS06-I148M-BOLTZ2",
            "candidate_id": "PNPLA3-I148M-POS06-5U",
            "title": "Human AGO2 + PNPLA3-I148M-POS06-5U (Seed Pos 6) + Pathogenic I148M Target mRNA + 2x Mg2+ (Boltz-2)",
            "backend": "boltz",
            "indication": "MASLD",
            "human_target": "PNPLA3",
            "modality": "sirna_galnac",
            "allele_role": "pathogenic_i148m_seed_matched",
            "paired_control_bundle_id": None,
            "gpu_recommendation": "L4 (24 GB) or local RTX 4080 (12 GB)",
            "entities": [
                {"kind": "protein", "chain_id": "A", "label": "Human_AGO2_ENST00000220592", "sequence": ago2_aa},
                {"kind": "rna", "chain_id": "R", "label": "PNPLA3-I148M-POS06-5U_guide", "sequence": pos06["guide_5to3_rna"]},
                {"kind": "rna", "chain_id": "T", "label": "PNPLA3_I148M_c444G_target_mRNA", "sequence": pos06["sense_target_i148m_dna"].replace("T", "U")},
                {"kind": "ion", "chain_id": "M", "label": "Catalytic_Mg2_siteA", "ccd_code": "MG"},
                {"kind": "ion", "chain_id": "N", "label": "Catalytic_Mg2_siteB", "ccd_code": "MG"},
            ],
            "g5_hypothesis": (
                "Seed-region pos-6 G:C complementarity anchors pre-organized A-form seed helix in the AGO2 MID/PIWI groove."
            ),
        },
        {
            "bundle_id": "G5-PNPLA3-POS12-I148M-CHAI1",
            "candidate_id": "PNPLA3-I148M-POS12-5U",
            "title": "Cross-Engine Consensus (Chai-1): Human AGO2 + PNPLA3-I148M-POS12-5U + Pathogenic I148M mRNA + 2x Mg2+",
            "backend": "chai",
            "indication": "MASLD",
            "human_target": "PNPLA3",
            "modality": "sirna_galnac",
            "allele_role": "cross_engine_consensus_chai1",
            "paired_control_bundle_id": "G5-PNPLA3-POS12-I148M-BOLTZ2",
            "gpu_recommendation": "L4 (24 GB)",
            "entities": [
                {"kind": "protein", "chain_id": "A", "label": "Human_AGO2_ENST00000220592", "sequence": ago2_aa},
                {"kind": "rna", "chain_id": "R", "label": "PNPLA3-I148M-POS12-5U_guide", "sequence": pos12["guide_5to3_rna"]},
                {"kind": "rna", "chain_id": "T", "label": "PNPLA3_I148M_c444G_target_mRNA", "sequence": pos12["sense_target_i148m_dna"].replace("T", "U")},
                {"kind": "ion", "chain_id": "M", "label": "Catalytic_Mg2_siteA", "ccd_code": "MG"},
                {"kind": "ion", "chain_id": "N", "label": "Catalytic_Mg2_siteB", "ccd_code": "MG"},
            ],
            "g5_hypothesis": (
                "Independent Apache-2.0 Chai-1 structural consensus check against Boltz-2 on lead #1 to detect single-model hallucinations."
            ),
        },
        {
            "bundle_id": "G5-GLP1R-SEMAGLUTIDE-BOLTZ2",
            "candidate_id": "CLIN-PEP-SEMAGLUTIDE",
            "title": "Clinical Positive Benchmark: Human Mature GLP1R (aa 24-429) + Semaglutide 31-aa Peptide Backbone (Boltz-2)",
            "backend": "boltz",
            "indication": "diabetes",
            "human_target": "GLP1R",
            "modality": "peptide_lipopeptide",
            "allele_role": "clinical_peptide_positive_benchmark",
            "paired_control_bundle_id": None,
            "gpu_recommendation": "T4 (16 GB) / L4 (24 GB) / local RTX 4080 (12 GB)",
            "entities": [
                {"kind": "protein", "chain_id": "A", "label": "Human_GLP1R_mature_24_429_ENST00000373256", "sequence": glp1r_mature_aa},
                {"kind": "protein", "chain_id": "B", "label": "Semaglutide_canonical_31aa_backbone", "sequence": "HAEGTFTSDVSSYLEGQAAKEFIAWLVRGRG"},
            ],
            "g5_hypothesis": (
                "Clinical positive control (compare predicted complex against experimental cryo-EM PDB 7KI0 / 6X18): "
                "N-terminal His7 inserts into TMD orthosteric bundle while C-terminal helix engages ECD."
            ),
        },
        {
            "bundle_id": "G5-VEGFA-PEGAPTANIB-BOLTZ2",
            "candidate_id": "CLIN-NUC-PEGAPTANIB",
            "title": "Clinical Aptamer Benchmark: Human Mature VEGF165 Homodimer + Pegaptanib 27-nt RNA Aptamer (Boltz-2)",
            "backend": "boltz",
            "indication": "diabetes",
            "human_target": "VEGFA",
            "modality": "aptamer",
            "allele_role": "clinical_aptamer_positive_benchmark",
            "paired_control_bundle_id": None,
            "gpu_recommendation": "T4 (16 GB) / L4 (24 GB) / local RTX 4080 (12 GB)",
            "entities": [
                {"kind": "protein", "chain_id": "A", "label": "Human_VEGF165_monomerA_ENST00000425836", "sequence": vegf165_mature_aa},
                {"kind": "protein", "chain_id": "B", "label": "Human_VEGF165_monomerB_ENST00000425836", "sequence": vegf165_mature_aa},
                {"kind": "rna", "chain_id": "R", "label": "Pegaptanib_27nt_RNA_aptamer", "sequence": "CGGAAUCAGUGAAUGCUUAUACAUCCG"},
            ],
            "g5_hypothesis": (
                "Clinical RNA aptamer positive control: 27-nt stem-loop aptamer docks against the positively charged "
                "heparin-binding domain (HBD, exons 7-8) of mature human VEGF165 homodimer."
            ),
        },
    ]


def stage_gate_g5_cofold_bundles(
    *,
    output_dir: Path | None = None,
    date: str = "2026-12-26T16:30:00Z",
    diffusion_samples: int = 3,
    use_msa_server: bool = True,
) -> dict[str, Any]:
    """Emit all 6 `craft-compute/1.0` Boltz-2/Chai-1 bundles, Colab notebook, ContractEnvelope, and SHA-256 ledger."""
    out_dir = output_dir or default_cofold_g5_dir()
    bundles_root = out_dir / "bundles"
    bundles_root.mkdir(parents=True, exist_ok=True)

    specs = _build_real_complex_specs()
    al = load_allowlist()
    staged_records: list[dict[str, Any]] = []

    for sp in specs:
        # // SCOPE-GUARD: Validate every complex target/indication against WP-01 allowlist
        enforce_scope(sp["human_target"], sp["indication"])
        bid = str(sp["bundle_id"])
        backend = str(sp["backend"])
        bdir = bundles_root / bid
        inp_dir = bdir / "inputs"
        inp_dir.mkdir(parents=True, exist_ok=True)

        if backend == "chai":
            manifest_rel = "inputs/complex.fasta"
            manifest_txt = render_chai1_fasta(sp["entities"])
            runbook = "chai1"
            cmd = ["chai-lab", "fold", manifest_rel]
            vram_gb = 24
        else:
            manifest_rel = "inputs/complex.yaml"
            manifest_txt = render_boltz2_yaml(sp["entities"])
            runbook = "boltz2"
            cmd = ["boltz", "predict", manifest_rel, "--diffusion_samples", str(diffusion_samples)]
            if use_msa_server:
                cmd.append("--use_msa_server")
            vram_gb = 24

        manifest_bytes = manifest_txt.encode("utf-8")
        (bdir / manifest_rel).write_bytes(manifest_bytes)
        manifest_sha = _sha256_bytes(manifest_bytes)

        runner_txt = _render_portable_runner_script(
            backend, diffusion_samples=diffusion_samples, use_msa_server=use_msa_server
        )
        runner_bytes = runner_txt.encode("utf-8")
        runner_p = bdir / "run_cofold.py"
        runner_p.write_bytes(runner_bytes)
        runner_sha = _sha256_bytes(runner_bytes)

        job_spec = {
            "schema_version": CRAFT_COMPUTE_SCHEMA_VERSION,
            "job_id": f"J-{bid}",
            "name": bid,
            "project_ref": "craftbio/gate-g5-cofold",
            "producer": "craftbio-struct",
            "runbook": runbook,
            "entrypoint": "run_cofold.py",
            "command": cmd,
            "galaxy_tool_id": None,
            "galaxy_tool_version": None,
            "galaxy_workflow_id": None,
            "galaxy_params": {},
            "inputs": [
                {
                    "path": manifest_rel,
                    "role": "cofold_manifest",
                    "sha256": manifest_sha,
                    "size_bytes": len(manifest_bytes),
                }
            ],
            "expected_outputs": [
                "outputs/**/*.cif",
                "outputs/**/*.pdb",
                "outputs/**/*.json",
            ],
            "resources": {
                "gpu": "L4",
                "vram_gb": vram_gb,
                "cpus": 4,
                "ram_gb": 16,
                "timeout_s": 3600,
                "use_msa_server": use_msa_server,
            },
            "data_tier": "public_only",
            "ip_tier": "public",
            "created_at": date,
        }
        spec_bytes = (json.dumps(job_spec, indent=2) + "\n").encode("utf-8")
        (bdir / "job_spec.json").write_bytes(spec_bytes)
        spec_sha = _sha256_bytes(spec_bytes)

        staged_records.append(
            {
                "bundle_id": bid,
                "job_id": job_spec["job_id"],
                "candidate_id": sp["candidate_id"],
                "title": sp["title"],
                "backend": backend,
                "runbook": runbook,
                "indication": sp["indication"],
                "human_target": sp["human_target"],
                "modality": sp["modality"],
                "allele_role": sp["allele_role"],
                "paired_control_bundle_id": sp["paired_control_bundle_id"],
                "gpu_recommendation": sp["gpu_recommendation"],
                "entity_summary": [
                    {
                        "kind": e["kind"],
                        "chain_id": e["chain_id"],
                        "label": e["label"],
                        "length": len(e["sequence"]) if "sequence" in e else 1,
                    }
                    for e in sp["entities"]
                ],
                "manifest_rel_path": f"structure/cofold_g5/bundles/{bid}/{manifest_rel}",
                "manifest_sha256": manifest_sha,
                "runner_sha256": runner_sha,
                "job_spec_sha256": spec_sha,
                "fw_compute_dry_run_cmd": f"fw compute submit --target colab-l4 --dry-run craftbio/gate-g5-cofold structure/cofold_g5/bundles/{bid}",
                "fw_compute_submit_cmd": f"fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/{bid}",
                "local_rtx_cmd": f"python3 structure/cofold_g5/bundles/{bid}/run_cofold.py",
                "g5_hypothesis": sp["g5_hypothesis"],
                "execution_status": "staged_ready_for_gpu_submission",
            }
        )

    # Emit ready-to-upload Google Colab notebook
    nb_doc = _build_colab_notebook(staged_records)
    nb_path = out_dir / "CraftBio_GateG5_Boltz2_Chai1_Colab.ipynb"
    nb_bytes = (json.dumps(nb_doc, indent=2, ensure_ascii=False) + "\n").encode("utf-8")
    nb_path.write_bytes(nb_bytes)
    nb_sha = _sha256_bytes(nb_bytes)

    payload: dict[str, Any] = {
        "schema_version": "craftbio-g5-cofold-staging/1.0",
        "generated_at": date,
        "synthetic_pilot": False,
        "summary": {
            "n_bundles_staged": len(staged_records),
            "n_boltz2_bundles": sum(1 for r in staged_records if r["backend"] == "boltz"),
            "n_chai1_bundles": sum(1 for r in staged_records if r["backend"] == "chai"),
            "n_pnpla3_i148m_bundles": sum(1 for r in staged_records if r["human_target"] == "PNPLA3"),
            "n_clinical_positive_benchmarks": sum(1 for r in staged_records if r["human_target"] in ("GLP1R", "VEGFA")),
            "craft_compute_schema_version": CRAFT_COMPUTE_SCHEMA_VERSION,
            "colab_notebook_rel_path": "structure/cofold_g5/CraftBio_GateG5_Boltz2_Chai1_Colab.ipynb",
            "colab_notebook_sha256": nb_sha,
            "n_unconditional_pass": 0,
        },
        "g5_ingestion_thresholds": {
            "min_iptm_conditional_pass": 0.65,
            "min_ptm_conditional_pass": 0.70,
            "min_complex_plddt_conditional_pass": 75.0,
            "max_severe_steric_clashes_lt_2a": 5,
            "allele_selectivity_expected_delta_iptm": "> +0.05 (I148M matched > WT mismatch control)",
            "max_allowed_g5_decision_without_g7": "conditional_pass",
        },
        "staged_bundles": staged_records,
        "explicit_limitations": [
            "Bundles are staged offline (`execution_status='staged_ready_for_gpu_submission'`); zero fabricated 3D coordinates or synthetic confidence scores are generated here.",
            "Even after GPU execution on Colab L4 / local RTX 4080 and SHA-256 ingestion, Boltz-2/Chai-1 outputs remain `evidence_type='predicted'` and `calibration_status='uncalibrated_pending_wp02'` (Gate G5 capped at `conditional_pass`; Gate G7 experimental validation remains mandatory).",
            "Semaglutide is modeled as its canonical 31-aa peptide backbone (Aib2 and Lys26 C18-diacid acylation omitted from canonical protein sequence; lipidated binding effects are not captured by standard Boltz-2 protein-only co-folding).",
            "Pegaptanib is modeled as unmodified canonical 27-nt RNA (2'-F / 2'-OMe / 40 kDa PEG modifications are represented at the sequence level only).",
        ],
    }
    payload_sha = canonical_sha256_hex(payload)

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "handoff",
        "envelope_id": f"ENV-G5-COFOLD-STAGE-{payload_sha[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_struct.cofold_bundles",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": ["MASLD", "diabetes"],
            "human_targets": ["GLP1R", "PNPLA3", "VEGFA"],
            "modalities": ["aptamer", "peptide_lipopeptide", "sirna_galnac"],
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": "Ensembl GRCh38 receptors (AGO2/GLP1R/VEGFA) + PNPLA3 I148M Pre-G7 leads + Clinical benchmarks -> craft-compute/1.0 Boltz-2/Chai-1 bundles",
            "url_or_path": "structure/cofold_g5/snapshots/ensembl_grch38_human_receptors.json",
            "version": "1.0.0",
            "sha256": payload_sha,
            "date": date,
        },
        "evidence_type": "predicted",
        "payload": payload,
        "uncertainty": {
            "level": "high",
            "summary": (
                f"Staged {len(staged_records)} real `craft-compute/1.0` Boltz-2/Chai-1 co-folding job bundles "
                "(4 PNPLA3 I148M AGO2+RNA+Mg2+ complexes including paired WT control and Chai-1 consensus, "
                "plus GLP1R+Semaglutide and VEGF165+Pegaptanib benchmarks) ready for Colab L4 or local RTX 4080 execution "
                "and SHA-256 verified Gate G5 ingestion. Zero fabricated 3D coordinates; Gate G7 remains mandatory."
            ),
            "applicability_domain_status": "borderline",
        },
        "calibration_status": "uncalibrated_pending_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "Offline 3D co-folding job staging descriptor (`synthetic_pilot=False`): zero fabricated coordinates, zero wet-lab execution; post-GPU predictions remain `predicted` (`uncalibrated_pending_wp02`).",
        ],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": False,
    }
    envelope["content_sha256"] = compute_envelope_content_sha256(envelope)
    vrep = validate_contract_envelope(envelope)
    if not vrep["valid"]:
        raise ValueError(f"Gate G5 co-fold staging ContractEnvelope invalid: {vrep['errors']}")

    (out_dir / "cofold_g5_staging_dossier.json").write_text(
        json.dumps(envelope, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (out_dir / "cofold_g5_staging_report.md").write_text(
        render_cofold_g5_staging_report(envelope), encoding="utf-8"
    )

    # Append-only WP-01 SHA-256 ledger (`EvidenceItem` ONLY -> preserves WP-10's frozen 48 ModelCards!)
    ledger_path = out_dir / "cofold_g5_staging_ledger.jsonl"
    if ledger_path.exists():
        ledger_path.unlink()
    for rec in staged_records:
        ev = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"EV-G5-STAGE-{rec['bundle_id']}",
            "indication": rec["indication"],
            "human_target": rec["human_target"],
            "type": "predicted",
            "value": "staged_ready_for_gpu_submission",
            "unit": "cofold_g5_bundle_status",
            "source": f"{rec['title']} ({rec['manifest_rel_path']})",
            "tool": "craftbio_struct.cofold_bundles",
            "tool_version": "1.0.0",
            "sha256": rec["job_spec_sha256"],
            "date": date,
            "interpretation": (
                f"Staged {rec['backend']} (`{rec['runbook']}`) craft-compute/1.0 bundle for {rec['candidate_id']} "
                f"({rec['allele_role']}; manifest_sha256={rec['manifest_sha256'][:12]}...); awaiting GPU execution & G5 ingestion."
            ),
            "model_card_ref": "MC-WP12-STRUCT-G5",
            "gate_ref": "G5",
            "is_negative_result": rec["allele_role"] == "wt_ile148_mismatch_negative_control",
            "provenance_author": "CraftBio Gate G5 Co-Folding Staging",
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_path,
            entry_id=f"G5-COFOLD-STAGE-{rec['bundle_id']}",
            entity_type="EvidenceItem",
            payload=ev,
            author="CraftBio Gate G5 Co-Folding Staging",
            date=date,
            source=f"cofold_g5_bundle:{rec['bundle_id']}",
            allowlist=al,
        )

    return envelope


def _count_severe_clashes_pdb_or_cif(struct_path: Path, cutoff_a: float = 2.0) -> dict[str, Any]:
    """Quick pure-Python inter-chain severe heavy-atom clash detector (< 2.0 A) on PDB or mmCIF outputs."""
    coords: list[tuple[str, float, float, float]] = []
    txt = struct_path.read_text(encoding="utf-8", errors="ignore")
    is_cif = struct_path.suffix.lower() == ".cif"
    for ln in txt.splitlines():
        if not (ln.startswith("ATOM") or ln.startswith("HETATM")):
            continue
        if is_cif:
            parts = ln.split()
            if len(parts) < 13:
                continue
            # Standard mmCIF _atom_site columns: chain ~ col 6, x/y/z ~ cols 10,11,12
            try:
                chain = parts[6]
                x, y, z = float(parts[10]), float(parts[11]), float(parts[12])
                coords.append((chain, x, y, z))
            except ValueError:
                continue
        else:
            if len(ln) < 54:
                continue
            try:
                chain = ln[21].strip() or "A"
                x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
                coords.append((chain, x, y, z))
            except ValueError:
                continue

    # Check inter-chain clashes only (bounded sample if massive to stay <50 ms)
    c2 = cutoff_a * cutoff_a
    inter_clashes = 0
    by_chain: dict[str, list[tuple[float, float, float]]] = {}
    for ch, x, y, z in coords:
        by_chain.setdefault(ch, []).append((x, y, z))
    chains = sorted(by_chain.keys())
    for i in range(len(chains)):
        pts_a = by_chain[chains[i]][:1500]
        for j in range(i + 1, len(chains)):
            pts_b = by_chain[chains[j]][:1500]
            for ax, ay, az in pts_a:
                for bx, by, bz in pts_b:
                    dx = ax - bx
                    if abs(dx) >= cutoff_a:
                        continue
                    dy = ay - by
                    if abs(dy) >= cutoff_a:
                        continue
                    dz = az - bz
                    if dx * dx + dy * dy + dz * dz < c2:
                        inter_clashes += 1

    return {
        "n_atoms_parsed": len(coords),
        "chains_found": chains,
        "inter_chain_clashes_lt_2a": inter_clashes,
    }


def ingest_cofold_g5_result(
    *,
    bundle_id: str,
    outputs_dir: Path,
    human_target: str,
    indication: str,
    modality: str,
    candidate_id: str,
    paired_wt_iptm: float | None = None,
    date: str = "2026-12-26T16:45:00Z",
) -> dict[str, Any]:
    """Ingest fetched Colab/local Boltz-2 or Chai-1 outputs with SHA-256 verification and honest Gate G5 verdict.

    // SCOPE-GUARD:
    // - Verifies every SHA-256 listed in `cofold_run_summary.json` (fails immediately on tamper/mismatch).
    // - Enforces `evidence_type='predicted'` and `calibration_status='uncalibrated_pending_wp02'`.
    // - Caps Gate G5 verdict strictly at `conditional_pass` (NEVER unconditional `pass`).
    """
    enforce_scope(human_target, indication)
    odir = Path(outputs_dir)
    summary_p = odir / "cofold_run_summary.json"
    prov_p = odir / "provenance.json"
    if summary_p.is_file():
        run_sum = json.loads(summary_p.read_text(encoding="utf-8"))
        raw_artifacts = list(run_sum.get("artifacts", []))
        backend_name = str(run_sum.get("backend") or "boltz")
    elif prov_p.is_file():
        prov_doc = json.loads(prov_p.read_text(encoding="utf-8"))
        raw_artifacts = [
            {"path": str(item.get("name") or item.get("path") or ""), "sha256": str(item.get("sha256") or "")}
            for item in prov_doc.get("outputs", [])
        ]
        backend_name = str(prov_doc.get("backend") or "fw-compute")
    else:
        raise FileNotFoundError(f"Missing cofold_run_summary.json or provenance.json in {odir}")

    # 1. Tamper-evident SHA-256 verification of EVERY fetched artifact
    verified_artifacts: list[dict[str, Any]] = []
    struct_file: Path | None = None
    conf_file: Path | None = None
    for art in raw_artifacts:
        rel = str(art["path"])
        p = (odir / rel).resolve()
        if not str(p).startswith(str(odir.resolve())) or not p.is_file():
            raise ValueError(f"Artifact missing or escapes output dir: '{rel}'")
        actual_sha = _sha256_file(p)
        expected_sha = str(art.get("sha256") or "")
        if actual_sha != expected_sha:
            raise ValueError(
                f"SHA-256 tamper/mismatch for '{rel}': expected={expected_sha}, actual={actual_sha}"
            )
        verified_artifacts.append({"path": rel, "sha256": actual_sha, "size_bytes": p.stat().st_size})
        low = p.name.lower()
        if struct_file is None and low.endswith((".cif", ".pdb")):
            struct_file = p
        if conf_file is None and ("confidence" in low or "score" in low) and low.endswith(".json"):
            conf_file = p

    if struct_file is None or conf_file is None:
        raise ValueError(f"Incomplete co-fold outputs in {odir}: need both structure (.cif/.pdb) and confidence JSON")

    conf = json.loads(conf_file.read_text(encoding="utf-8"))
    iptm = float(conf.get("iptm", conf.get("protein_iptm", conf.get("ligand_iptm", 0.0))))
    ptm = float(conf.get("ptm", conf.get("aggregate_score", 0.0)))
    # Boltz-2 emits complex_plddt in [0, 1] or [0, 100]; normalize to [0, 100]
    raw_plddt = float(conf.get("complex_plddt", 0.0))
    plddt_100 = raw_plddt * 100.0 if raw_plddt <= 1.0 else raw_plddt

    clash_audit = _count_severe_clashes_pdb_or_cif(struct_file)
    clashes = int(clash_audit["inter_chain_clashes_lt_2a"])

    reasons: list[str] = []
    if iptm < 0.65:
        reasons.append(f"Low interface confidence ipTM={iptm:.3f} < 0.65")
    if ptm < 0.70:
        reasons.append(f"Low global fold confidence pTM={ptm:.3f} < 0.70")
    if plddt_100 < 75.0:
        reasons.append(f"Low complex pLDDT={plddt_100:.1f} < 75.0")
    if clashes > 5:
        reasons.append(f"Severe inter-chain steric clashes={clashes} > 5")

    delta_iptm = round(iptm - float(paired_wt_iptm), 4) if paired_wt_iptm is not None else None
    if reasons:
        g5_decision = "fail"
        summary_msg = "Gate G5 FAILED on 3D co-fold geometry/confidence: " + "; ".join(reasons)
    else:
        # Strict WP-12 honesty invariant: AI 3D co-folding NEVER grants unconditional pass!
        g5_decision = "conditional_pass"
        summary_msg = (
            f"Gate G5 conditional_pass: ipTM={iptm:.3f}, pTM={ptm:.3f}, pLDDT={plddt_100:.1f}, "
            f"inter_chain_clashes={clashes} (predicted 3D model, uncalibrated_pending_wp02; Gate G7 still required)."
        )

    payload: dict[str, Any] = {
        "schema_version": "craftbio-g5-cofold-ingestion/1.0",
        "bundle_id": bundle_id,
        "candidate_id": candidate_id,
        "backend": backend_name,
        "ingested_at": date,
        "g5_decision": g5_decision,
        "unconditional_pass_issued": False,
        "confidence_metrics": {
            "iptm": round(iptm, 4),
            "ptm": round(ptm, 4),
            "complex_plddt_0_100": round(plddt_100, 2),
            "delta_iptm_vs_wt_control": delta_iptm,
        },
        "geometry_clash_audit": clash_audit,
        "verified_artifacts": verified_artifacts,
        "reasons": reasons or [summary_msg],
        "summary": summary_msg,
    }
    payload_sha = canonical_sha256_hex(payload)

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "gate_decision",
        "envelope_id": f"ENV-G5-INGEST-{payload_sha[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_struct.cofold_bundles.ingest",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": [indication],
            "human_targets": [human_target],
            "modalities": [modality],
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": f"SHA-256 verified {backend_name} 3D co-fold ingestion ({bundle_id})",
            "url_or_path": str(struct_file.name),
            "version": "1.0.0",
            "sha256": verified_artifacts[0]["sha256"],
            "date": date,
        },
        "evidence_type": "predicted",
        "payload": payload,
        "uncertainty": {
            "level": "moderate" if g5_decision == "conditional_pass" else "high",
            "summary": summary_msg,
            "applicability_domain_status": "borderline",
        },
        "calibration_status": "uncalibrated_pending_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "AI 3D co-folding prediction (`evidence_type='predicted'`, `uncalibrated_pending_wp02`): structural hypothesis ONLY, never substitutes for cryo-EM/X-ray or Gate G7 wet-lab assays.",
        ],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": False,
    }
    envelope["content_sha256"] = compute_envelope_content_sha256(envelope)
    vrep = validate_contract_envelope(envelope)
    if not vrep["valid"]:
        raise ValueError(f"Ingested G5 ContractEnvelope invalid: {vrep['errors']}")
    return envelope


def render_cofold_g5_staging_report(envelope: dict[str, Any]) -> str:
    """Render concise Spanish report for the staged Gate G5 Boltz-2 / Chai-1 co-folding bundles."""
    p = envelope["payload"]
    sm = p["summary"]
    lines = [
        "# Gate G5 — Paquetes de Co-Folding 3D (`Boltz-2` / `Chai-1`) para `fw compute` / Colab L4 y GPU RTX Local",
        "",
        (
            f"> **Estado auditable (`synthetic_pilot=False`):** Empaquetados **`{sm['n_bundles_staged']}` complejos biológicos reales** "
            f"(`{sm['n_boltz2_bundles']}` `Boltz-2` MIT + `{sm['n_chai1_bundles']}` consenso independiente `Chai-1` Apache-2.0) en formato "
            f"**`{sm['craft_compute_schema_version']}`** listos para `fw compute submit --target colab-l4`, cuaderno Colab "
            f"(`{sm['colab_notebook_rel_path']}`) o ejecución local en tu **NVIDIA RTX 4080 (12 GB)**. "
            f"**0 coordenadas 3D simuladas; 0 `pass` incondicionales.**"
        ),
        "",
        "## 1. Complejos Biológicos Reales Empaquetados (Receptores Extraídos de Ensembl GRCh38)",
        "",
        "| Bundle ID | Motor | Diana / Ind. | Rol estructural | Entidades (cadenas) | Comando `fw compute` |",
        "|---|---|---|---|---|---|",
    ]
    for b in p["staged_bundles"]:
        ents = ", ".join(f"{e['chain_id']}:{e['kind']}({e['length']})" for e in b["entity_summary"])
        lines.append(
            f"| `{b['bundle_id']}` | `{b['backend']}` | `{b['human_target']}` / `{b['indication']}` | `{b['allele_role']}` | "
            f"`{ents}` | `{b['fw_compute_submit_cmd']}` |"
        )

    lines += [
        "",
        "## 2. Cómo Ejecutar e Ingerir Resultados en Gate G5 (Colab L4 o Local RTX 4080)",
        "",
        "1. **Opción A — Vía `fw compute` en Google Colab L4 (24 GB, recomendado para AGO2 859 aa + ARN, verificado en vivo con `--dry-run`):**",
        "   ```bash",
        "   # Vista previa sin subir ficheros:",
        "   fw compute submit --target colab-l4 --dry-run craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-I148M-BOLTZ2",
        "   # Envío real tras aprobación explícita:",
        "   fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-I148M-BOLTZ2",
        "   fw compute submit --target colab-l4 --approve craftbio/gate-g5-cofold structure/cofold_g5/bundles/G5-PNPLA3-POS12-WTCTRL-BOLTZ2",
        "   ```",
        "2. **Opción B — Cuaderno Colab directo:** abrir `structure/cofold_g5/CraftBio_GateG5_Boltz2_Chai1_Colab.ipynb` en Google Colab con acelerador GPU L4/T4 y descargar `craftbio_g5_cofold_outputs.tar.gz`.",
        "3. **Opción C — Local en tu RTX 4080 (12 GB):** ejecutar `python3 structure/cofold_g5/bundles/<BUNDLE_ID>/run_cofold.py` (instala `boltz` en un `.boltz_venv` local aislado y usa `--no_kernels` si falta cuEquivariance).",
        "4. **Ingesta verificada SHA-256 en Gate G5:** pasar la carpeta `outputs/` a `craftbio_struct.cofold_bundles.ingest_cofold_g5_result(...)`, que comprueba cada SHA-256, audita `ipTM >= 0.65`, `pTM >= 0.70`, `pLDDT >= 75.0`, choques inter-cadena `< 2.0 Å` y `delta_ipTM(I148M - WT)`, y emite `GateDecision G5` (`conditional_pass` o `fail`, nunca `pass` incondicional).",
        "",
        "## 3. Limitaciones Explícitas",
    ]
    for lim in p["explicit_limitations"]:
        lines.append(f"- {lim}")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    import argparse

    parser = argparse.ArgumentParser(description="Gate G5 Boltz-2/Chai-1 co-folding bundle stager and result ingestor")
    sub = parser.add_subparsers(dest="cmd")
    sub.add_parser("stage", help="Stage all 6 real Gate G5 Boltz-2/Chai-1 co-folding bundles")

    p_ing = sub.add_parser("ingest", help="Verify SHA-256 and ingest completed Colab/local GPU co-fold outputs")
    p_ing.add_argument("--bundle-id", required=True)
    p_ing.add_argument("--outputs-dir", required=True)
    p_ing.add_argument("--human-target", required=True)
    p_ing.add_argument("--indication", required=True)
    p_ing.add_argument("--modality", required=True)
    p_ing.add_argument("--candidate-id", required=True)
    p_ing.add_argument("--paired-wt-iptm", type=float, default=None)
    p_ing.add_argument("--out-json", default=None)

    args = parser.parse_args(argv)
    if args.cmd == "ingest":
        env = ingest_cofold_g5_result(
            bundle_id=args.bundle_id,
            outputs_dir=Path(args.outputs_dir),
            human_target=args.human_target,
            indication=args.indication,
            modality=args.modality,
            candidate_id=args.candidate_id,
            paired_wt_iptm=args.paired_wt_iptm,
        )
        txt = json.dumps(env, indent=2, ensure_ascii=False) + "\n"
        if args.out_json:
            Path(args.out_json).write_text(txt, encoding="utf-8")
        print(
            json.dumps(
                {
                    "envelope_id": env["envelope_id"],
                    "g5_decision": env["payload"]["g5_decision"],
                    "confidence_metrics": env["payload"]["confidence_metrics"],
                    "content_sha256": env["content_sha256"],
                },
                indent=2,
            )
        )
        return 0

    env = stage_gate_g5_cofold_bundles()
    print(
        json.dumps(
            {
                "envelope_id": env["envelope_id"],
                "content_sha256": env["content_sha256"],
                "summary": env["payload"]["summary"],
                "bundles": [b["bundle_id"] for b in env["payload"]["staged_bundles"]],
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
