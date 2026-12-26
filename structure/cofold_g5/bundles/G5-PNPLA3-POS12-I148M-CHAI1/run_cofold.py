#!/usr/bin/env python3
"""Portable Chai-1 Gate G5 co-folding runner (Google Colab L4/T4 OR local CUDA GPU)."""
import hashlib, json, shutil, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
IS_COLAB = Path('/content/inputs/complex.fasta').is_file()
MANIFEST = Path('/content/inputs/complex.fasta') if IS_COLAB else (HERE / 'inputs' / 'complex.fasta')
OUT_DIR = Path('/content/outputs') if IS_COLAB else (HERE / 'outputs')
OUT_DIR.mkdir(parents=True, exist_ok=True)

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()

chai_bin = shutil.which('chai-lab')
if chai_bin is None:
    subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-q', 'chai_lab'])
    chai_bin = shutil.which('chai-lab') or 'chai-lab'
cmd = [chai_bin, 'fold', str(MANIFEST), str(OUT_DIR)]
print('>>> RUN:', ' '.join(cmd), flush=True)
rc = subprocess.call(cmd)
artifacts = []
for p in sorted(OUT_DIR.rglob('*')):
    if p.is_file() and p.name != 'cofold_run_summary.json':
        artifacts.append({'path': str(p.relative_to(OUT_DIR)), 'sha256': sha256_file(p), 'size_bytes': p.stat().st_size})
(OUT_DIR / 'cofold_run_summary.json').write_text(
    json.dumps({'backend': 'chai', 'rc': rc, 'cmd': cmd, 'artifacts': artifacts}, indent=2) + '\n', encoding='utf-8'
)
if rc != 0:
    raise SystemExit(rc)
