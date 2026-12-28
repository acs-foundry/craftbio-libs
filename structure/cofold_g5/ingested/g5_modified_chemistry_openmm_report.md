# Gate G5 — Química Modificada Explícita en 3D (`OpenMM`: `2'-F`, `2'-OMe`, `PS` quiral `Rp/Sp`, `Aib2`)

> **Implementación *clean-room* (`AGENTS.md`, `synthetic_pilot=False`, `ΔQ = 0.0000 e`):** **`101` modificaciones químicas explícitas en 3D** relajadas en GPU `OpenCL` sobre `5` complejos reales `Boltz-2` (`5/5` con `0` choques no metálicos `<2.0 Å`).

| Complejo modificado | Diana / Ind. | Química 3D aplicada | `N` mods | Choques no-metal `<2 Å` | RMSD (Å) | $\Delta E$ (kcal/mol) | Dist. Mg²⁺–P |
|---|---|---|---:|---:|---:|---:|---:|
| `GLP1R + Semaglutide (Aib2)` | `GLP1R` / `diabetes` | Pos. 2 Ala→Aib (Cα-dimetil resistente a DPP-4) | `1` | **`0`** | `0.057` | `-259.9` | — |
| `VEGF165 + Pegaptanib (2-F + 2-OMe)` | `VEGFA` / `diabetes` | Macugen: 13x 2-F pirimidinas + 12x 2-OMe purinas | `25` | **`0`** | `0.0778` | `-107501.1` | — |
| `AGO2 + PNPLA3-I148M-POS12-5U (ESC PS-Rp)` | `PNPLA3` / `MASLD` | ESC: 4x 2-F + 17x 2-OMe + 4x PS (Rp) | `25` | **`0`** | `0.0594` | `-47157.6` | `4.73 Å` |
| `AGO2 + PNPLA3-I148M-POS12-5U (ESC PS-Sp)` | `PNPLA3` / `MASLD` | ESC: 4x 2-F + 17x 2-OMe + 4x PS (Sp) | `25` | **`0`** | `0.058` | `-65347.0` | `4.74 Å` |
| `AGO2 + KRAS-G12V-P11-5U (ESC PS-Rp)` | `KRAS` / `cancer` | ESC: 4x 2-F + 17x 2-OMe + 4x PS (Rp) | `25` | **`0`** | `0.0734` | `-4509.8` | `5.87 Å` |
