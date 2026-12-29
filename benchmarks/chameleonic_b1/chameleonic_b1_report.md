# Benchmark `CycPeptMPDB` (`B1`) — Física Camaleónica de Macrociclos (`IMHB` + Transferencia Dieléctrica + `RDKit 3D ETKDGv3`)

> **Comparación estricta sin fuga (`n_cal=315`, `n_test=485`, `split_sha256` idéntico a Opción B, `synthetic_pilot=False`):** `ROC AUC` **`0.5985 → 0.5378`** (`-0.0607`), `Spearman ρ` **`0.178 → 0.1216`** (`-0.0564`), `MAE` `0.9668 → 1.0697`, estado honesto: **`uncalibrated_no_improvement_over_1d_baseline`**.

| Modelo (mismo split `315 / 485`) | ROC AUC | PR AUC | ECE | Brier | Spearman ρ (`log Papp`) | MAE |
|---|---:|---:|---:|---:|---:|---:|
| Opción B v1 (descriptores 1D planos) | `0.5985` | `0.6832` | `0.1464` | `0.256` | `0.178` | `0.9668` |
| **Física Camaleónica `IMHB` + `ΔG_transfer` v2** | **`0.5378`** | **`0.5957`** | **`0.2019`** | **`0.2835`** | **`0.1216`** | **`1.0697`** |

## Ensambles 3D Reales `RDKit ETKDGv3 (useMacrocycleTorsions=True) + MMFF94s` (`n=12` péptidos cíclicos)
| Record ID | Conf. 3D | $E_{\min}$ `MMFF94s` | `IMHB` ($E_{\min}$) | Rango camaleónico `IMHB` | $<R_g>$ (Å) | `log Papp` exp. |
|---|---:|---:|---:|---|---:|---:|
| `CYCPEPT-0002` | `16` | `166.51` | `2` | `0..3` (span `3`) | `4.972` | `-6.2` |
| `CYCPEPT-0003` | `16` | `172.87` | `2` | `1..2` (span `1`) | `4.859` | `-7.2` |
| `CYCPEPT-0004` | `16` | `167.96` | `2` | `0..2` (span `2`) | `4.916` | `-7.3` |
| `CYCPEPT-0005` | `16` | `165.12` | `3` | `0..3` (span `3`) | `4.906` | `-7.3` |
| `CYCPEPT-0006` | `16` | `160.04` | `0` | `0..3` (span `3`) | `4.938` | `-7.3` |
| `CYCPEPT-0007` | `16` | `166.27` | `1` | `0..3` (span `3`) | `4.965` | `-8.1` |
| `CYCPEPT-0080` | `16` | `218.76` | `0` | `0..2` (span `2`) | `5.014` | `-5.52` |
| `CYCPEPT-0108` | `16` | `86.18` | `1` | `0..3` (span `3`) | `3.828` | `-8.3` |
| `CYCPEPT-0109` | `16` | `85.52` | `3` | `0..3` (span `3`) | `3.827` | `-8.2` |
| `CYCPEPT-0110` | `16` | `85.84` | `3` | `0..3` (span `3`) | `3.893` | `-8.2` |
| `CYCPEPT-0111` | `16` | `83.85` | `3` | `0..3` (span `3`) | `3.91` | `-8.3` |
| `CYCPEPT-0112` | `16` | `113.73` | `2` | `0..2` (span `2`) | `3.874` | `-7.0` |
