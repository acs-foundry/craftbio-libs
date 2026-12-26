#!/usr/bin/env python3
"""Portable Boltz-2 Gate G5 co-folding runner (Google Colab T4/L4 OR local CUDA GPU)."""
import hashlib, importlib.util, json, os, shutil, subprocess, sys
from pathlib import Path

os.environ.setdefault('PYTORCH_CUDA_ALLOC_CONF', 'expandable_segments:True')
HERE = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
IS_COLAB = Path('/content/inputs/complex.yaml').is_file()
MANIFEST = Path('/content/inputs/complex.yaml') if IS_COLAB else (HERE / 'inputs' / 'complex.yaml')
WORK_DIR = Path('/content/boltz_work') if IS_COLAB else (HERE / 'boltz_work')
OUT_DIR = Path('/content/outputs') if IS_COLAB else (HERE / 'outputs')
WORK_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()

def run_stream(cmd):
    print('>>> RUN:', ' '.join(cmd), flush=True)
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    assert p.stdout is not None
    for line in p.stdout:
        print(line, end='', flush=True)
    return p.wait()

boltz_bin = shutil.which('boltz')
venv_py = sys.executable
if boltz_bin is None:
    vdir = Path('/content/boltz_venv') if IS_COLAB else (HERE / '.boltz_venv')
    vbin = vdir / 'bin' / 'boltz'
    venv_py = str(vdir / 'bin' / 'python')
    if not vbin.is_file():
        uv = shutil.which('uv')
        if uv is None:
            if run_stream([sys.executable, '-m', 'pip', 'install', '-q', 'uv']) != 0:
                raise SystemExit(1)
            uv = shutil.which('uv') or 'uv'
        if run_stream([uv, 'venv', '--python', '3.12', str(vdir)]) != 0:
            raise SystemExit(1)
        if run_stream([uv, 'pip', 'install', '--python', venv_py, 'boltz']) != 0:
            raise SystemExit(1)
    boltz_bin = str(vbin)

cmd = [boltz_bin, 'predict', str(MANIFEST), '--out_dir', str(WORK_DIR), '--diffusion_samples', '3', '--max_parallel_samples', '1', '--max_msa_seqs', '512', '--num_subsampled_msa', '256', '--seed', '42']
if '--use_msa_server':
    cmd.append('--use_msa_server')
has_cue = subprocess.call([venv_py, '-c', "import importlib.util, sys; sys.exit(0 if importlib.util.find_spec('cuequivariance_ops_torch') else 1)"])
if has_cue != 0:
    cmd.append('--no_kernels')
rc = run_stream(cmd)
artifacts = []
has_struct = False
for p in sorted(WORK_DIR.rglob('*')):
    if not p.is_file():
        continue
    low = p.name.lower()
    if low.endswith(('.cif', '.pdb')) or ((low.startswith('confidence') or low.startswith('affinity')) and low.endswith('.json')):
        dst = OUT_DIR / p.name
        shutil.copy2(p, dst)
        artifacts.append({'path': dst.name, 'sha256': sha256_file(dst), 'size_bytes': dst.stat().st_size})
        if low.endswith(('.cif', '.pdb')):
            has_struct = True
if rc == 0 and not has_struct:
    print('ERROR: Boltz-2 exited 0 with zero structure artifacts (likely GPU VRAM OOM).', flush=True)
    rc = 2
(OUT_DIR / 'cofold_run_summary.json').write_text(
    json.dumps({'backend': 'boltz', 'rc': rc, 'cmd': cmd, 'artifacts': artifacts}, indent=2) + '\n', encoding='utf-8'
)
if rc != 0:
    raise SystemExit(rc)
