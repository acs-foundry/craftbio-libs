# Benchmark 3D Real de Doble Dieléctrico ($\varepsilon=78.5 \to 4.0$) en Macrociclos `CycPeptMPDB`

> **Física 3D *clean-room* (`RDKit ETKDGv3 + MMFF94s + rdFreeSASA`):** **`286 / 800`** macrociclos reales (`35.75%` en dominio 3D; `119` cal / `167` test en split sin fuga por clúster de scaffold/Jaccard, `12` confórmeros 3D por macrociclo; monómeros `Mono*` no mapeados en abstención OOD).

| Modelo (mismo conjunto held-out 3D `n_test=167`) | `ROC AUC` | `PR AUC` | `ECE` | `Brier` | `Spearman ρ` | `MAE logPapp` |
|---|---:|---:|---:|---:|---:|---:|
| Baseline 1D (Opción B) | `0.6363` | `0.6465` | `0.0934` | `0.2409` | `0.2348` | `1.0295` |
| Física 3D Doble Dieléctrico pura (`ΔG_transfer` + `3D-PSA` + `IMHB`) | `0.6875` | `0.6777` | `0.1272` | `0.2377` | `0.3234` | `0.9571` |
| **Combinado 1D + 3D Doble Dieléctrico** | **`0.6539`** (`+0.0176`) | `0.6687` | `0.1037` | `0.2364` | **`0.2468`** (`+0.0120`) | `1.0149` |

**Veredicto empírico honesto:** `uncalibrated_no_decisive_improvement_over_1d_baseline`.
