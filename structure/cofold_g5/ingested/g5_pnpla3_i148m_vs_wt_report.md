# Gate G5 — Ingesta Verificada SHA-256 de Co-Folding 3D Real (`Boltz-2 v2.2.1`): `PNPLA3` I148M vs Control WT

> **Ejecución real en GPU (`synthetic_pilot=False`, `evidence_type=predicted`, `uncalibrated_pending_wp02`):** `3` ejecuciones reales de `Boltz-2 v2.2.1` verificadas por SHA-256 (RTX 4080 12 GB local con `cuequivariance` CUDA 13 + réplica remota Google Colab Tesla T4 vía `fw compute submit`: `colab_t4_end_to_end_verified=True`). **Veredicto Gate G5 acotado a `conditional_pass` (0 `pass` incondicionales).**

| Corrida (`AGO2` MID–PIWI aa 440–859 + guía 21nt + ARNm 21nt + 2× Mg²⁺) | Hardware | `ipTM` | `ligand_ipTM` (Mg²⁺) | `pTM` | `pLDDT` | `iPDE` (Å) | Choques `<2 Å` | Dist. mín Mg²⁺–P diana (Å) | Gate G5 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| **`I148M` patogénico (`c.444G:C`)** | RTX 4080 (local, seed=42) | **`0.9612`** | **`0.9311`** | `0.9734` | `93.59` | `0.4799` | **`0`** | **`4.6`** | **`conditional_pass`** |
| Control WT `Ile148` (`c.444C:C` mismatch) | RTX 4080 (local, seed=42) | `0.9572` | `0.8891` | `0.9716` | `93.07` | `0.5457` | `3` | `9.95` | `conditional_pass` |
| Control WT `Ile148` (réplica remota) | **Google Colab Tesla T4** (`fw compute`) | `0.9575` | `0.8849` | `0.9721` | `93.15` | `0.5516` | `3` | `9.95` | `conditional_pass` |

## Interpretación Estructural Honesta
- Real Boltz-2 3D co-folding favors pathogenic I148M over WT mismatch across all 3 diffusion samples (0 vs 3 inter-chain clashes, ligand_ipTM +0.0419, catalytic Mg2+ closer to target scissile backbone by 5.35 A in I148M vs displaced to 9.95 A in WT). However, global ipTM shifts by only +0.0040 because 20 matched nucleotides + AGO2 dominate global ipTM; therefore AI co-folding is strictly `predicted` (`uncalibrated_pending_wp02`), caps Gate G5 at `conditional_pass`, and CANNOT replace Gate G7 wet-lab hepatocyte allele-selectivity RT-qPCR (>=10x IC50 ratio).
- **Límite de memoria verificado empíricamente:** el complejo `AGO2` completo (859 aa = 903 tokens) supera los 12 GB de la RTX 4080 y los 16 GB sin kernels de Colab T4; queda empaquetado para GPUs de 24 GB (L4/A100), mientras el lóbulo catalítico MID–PIWI (464 tokens) completa 3 muestras en ~45 s en RTX 4080 local y en ~8 min 22 s extremo a extremo en Colab T4 (incluyendo instalación limpia de `boltz` y descarga de pesos).
