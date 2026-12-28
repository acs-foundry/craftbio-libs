# Gate G5 — Dinámica Molecular a 300 K (`OpenMM` GPU) y $\Delta\Delta G_{\text{MM/GBSA}}$ Multi-Frame de Selectividad Alélica

> **Física 300 K *clean-room* (`synthetic_pilot=False`, `seed=42`, `Amber14 + OBC2`):** `8` trayectorias MD en sitio activo flexible (`12 Å` sin restricciones alrededor de ARN + `2× Mg²⁺`), midiendo $\Delta\Delta G_{\text{MM/GBSA}}(\text{WT} - \text{Mut})$ en `kcal/mol` donde `ipTM` estático se satura. **0 `pass` incondicionales.**

| Par terapéutico (Mutante vs WT sano) | Diana / Ind. | $\Delta G_{\text{Mut}}$ 300 K (kcal/mol) | $\Delta G_{\text{WT}}$ 300 K (kcal/mol) | **$\Delta\Delta G$ (WT−Mut)** | `<Mg²⁺–P>` 300 K (Mut vs WT) | RMSF ARNm (Mut vs WT) |
|---|---|---:|---:|---:|---|---|
| `PNPLA3-POS12-I148M-VS-WT` (Central pos. 12 C:C mismatch) | `PNPLA3` / `MASLD` | `-300.34 ± 3.29` | `-262.74 ± 2.35` | **`+37.60 ± 4.04`** | `4.12 vs 8.44 Å` | `0.57 vs 0.599 Å` |
| `KRAS-G12V-CENTRAL-P11-VS-WT` (Central scissile pos. 11 A:G clash) | `KRAS` / `cancer` | `-340.94 ± 7.63` | `-272.73 ± 3.88` | **`+68.21 ± 8.56`** | `4.81 vs 7.23 Å` | `0.607 vs 0.65 Å` |
| `KRAS-G12D-CENTRAL-P10-VS-WT` (Central pos. 10 G:U + pos. 13 C:C) | `KRAS` / `cancer` | `-294.55 ± 2.63` | `-291.47 ± 3.24` | **`+3.08 ± 4.17`** | `3.73 vs 3.4 Å` | `0.63 vs 0.562 Å` |
| `KRAS-G12V-SUPPL-P16-VS-WT` (Supplementary pos. 16 A:G clash) | `KRAS` / `cancer` | `-276.18 ± 3.99` | `-277.75 ± 3.22` | **`-1.57 ± 5.13`** | `8.02 vs 3.39 Å` | `0.655 vs 0.662 Å` |
