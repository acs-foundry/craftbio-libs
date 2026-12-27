# Gate G5 — Relajación Energética Local `OpenMM Amber14 + OBC2` sobre Estructuras Reales `Boltz-2 v2.2.1`

> **Protocolo físico real (`synthetic_pilot=False`, `evidence_type=predicted`, `uncalibrated_pending_wp02`):** `12` complejos reales minimizados con `OpenMM` (`amber14-all.xml + amber14/tip3p.xml + implicit/obc2.xml`, restricciones armónicas `k=10 kcal/mol·Å²`, 300 iteraciones L-BFGS en GPU `OpenCL`). **`9/12` quedan con `0` choques `<2.0 Å` y RMSD máximo `0.156 Å`**, sin rescatar nunca plegamientos de baja confianza (`ipTM < 0.65` / `pTM < 0.70` siguen `fail`; `0` `pass` incondicionales).

| Complejo | Diana / Ind. | `ipTM` | `pTM` | Choques `<2 Å` (crudo → Amber14) | RMSD pesados (Å) | $\Delta E$ (kcal/mol) | Mg²⁺–P (crudo → Amber14) | Gate G5 (crudo → post-relax) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `G5-PNPLA3-POS12-I148M-MIDPIWI-BOLTZ2` | `PNPLA3` / `MASLD` | `0.9612` | `0.9734` | `0 → 1` | `0.1119` | `-3075.0` | `4.6 → 4.38 Å` | `conditional_pass` → **`conditional_pass`** |
| `G5-PNPLA3-POS12-WTCTRL-MIDPIWI-BOLTZ2` | `PNPLA3` / `MASLD` | `0.9572` | `0.9716` | `3 → 0` | `0.1179` | `-3404.7` | `9.95 → 9.37 Å` | `conditional_pass` → **`conditional_pass`** |
| `G5-GLP1R-SEMAGLUTIDE-BOLTZ2` | `GLP1R` / `diabetes` | `0.9557` | `0.9168` | `1 → 0` | `0.1178` | `-2634.1` | — | `conditional_pass` → **`conditional_pass`** |
| `G5-VEGFA-PEGAPTANIB-BOLTZ2` | `VEGFA` / `diabetes` | `0.5429` | `0.5867` | `12 → 0` | `0.156` | `-80327.1` | — | `fail` → **`fail`** |
| `G5-KRAS-G12D-P15-MUT-MIDPIWI-BOLTZ2` | `KRAS` / `cancer` | `0.9458` | `0.9559` | `5 → 1` | `0.1276` | `-5919.2` | `3.43 → 3.16 Å` | `conditional_pass` → **`conditional_pass`** |
| `G5-KRAS-G12D-P15-WTCTRL-MIDPIWI-BOLTZ2` | `KRAS` / `cancer` | `0.9501` | `0.9622` | `7 → 0` | `0.122` | `-24841941.4` | `3.58 → 3.47 Å` | `fail` → **`conditional_pass`** |
| `G5-KRAS-G12V-P16-MUT-MIDPIWI-BOLTZ2` | `KRAS` / `cancer` | `0.9654` | `0.9737` | `8 → 0` | `0.1234` | `-5588.2` | `5.96 → 6.09 Å` | `fail` → **`conditional_pass`** |
| `G5-KRAS-G12V-P16-WTCTRL-MIDPIWI-BOLTZ2` | `KRAS` / `cancer` | `0.9622` | `0.9709` | `4 → 0` | `0.12` | `-6076.2` | `4.23 → 4.14 Å` | `conditional_pass` → **`conditional_pass`** |
| `G5-KRAS-G12D-P10-MM13C-MUT-MIDPIWI-BOLTZ2` | `KRAS` / `cancer` | `0.9549` | `0.9698` | `12 → 0` | `0.1245` | `-12336.5` | `5.65 → 5.49 Å` | `fail` → **`conditional_pass`** |
| `G5-KRAS-G12D-P10-MM13C-WTCTRL-MIDPIWI-BOLTZ2` | `KRAS` / `cancer` | `0.9637` | `0.9767` | `4 → 1` | `0.1173` | `-82273.4` | `4.74 → 4.79 Å` | `conditional_pass` → **`conditional_pass`** |
| `G5-KRAS-G12V-P11-5U-MUT-MIDPIWI-BOLTZ2` | `KRAS` / `cancer` | `0.9537` | `0.9687` | `11 → 0` | `0.1384` | `-64537.7` | `5.87 → 5.83 Å` | `fail` → **`conditional_pass`** |
| `G5-KRAS-G12V-P11-5U-WTCTRL-MIDPIWI-BOLTZ2` | `KRAS` / `cancer` | `0.9631` | `0.9726` | `0 → 0` | `0.1138` | `-3135.9` | `6.69 → 6.91 Å` | `conditional_pass` → **`conditional_pass`** |
