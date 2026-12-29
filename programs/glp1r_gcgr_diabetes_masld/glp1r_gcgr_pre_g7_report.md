# Programa Terapéutico Real #3 Pre-G7 — Agonista Dual De-inmunizado `GLP1R / GCGR` (Diabetes + MASLD)

> **Programa real (`synthetic_pilot=False`, `0` `pass` incondicionales):** Receptores humanos reales Ensembl GRCh38 `GLP1R` (`ENST00000373256.5`, `406 aa` maduro) + `GCGR` (`ENST00000400723.8`, `405 aa` maduro); `30` variantes cribadas frente a `5` controles clínicos con **Track 2A `HLA-DRB1`**, **B0 `MHC-I`**, **B2 `HAPPENN`** y **Track 2B `PBPK t1/2`**; paisaje vivo **ClinicalTrials.gov v2 (`81` ensayos)** + **EuropePMC (`930` artículos)**.

## 1. Comparativa frente a Controles Clínicos y Nativos

| Candidato | Rol | `HLA-DRB1` low-imm (Track 2A) | `MHC-I` low-imm (B0) | `HAPPENN` no-hem. (B2) | Estab. proteol. | Liab. quím. | `t1/2` cal. (IC90%) | G4 / G6 |
|---|---|---:|---:|---:|---:|---:|---|---|
| `BENCH-NATIVE-GLUCAGON` | `native_benchmark` | `0.95` (`pass`) | `0.5373` (`pass`) | `0.7859` | `0.492` | `3` | — | benchmark |
| `BENCH-NATIVE-GLP1` | `native_benchmark` | `0.95` (`pass`) | `0.3564` (`flag`) | `0.7384` | `0.2491` | `0` | — | benchmark |
| `BENCH-SEMAGLUTIDE` | `clinical_benchmark` | `0.4556` (`pass`) | `0.3564` (`flag`) | `0.751` | `0.99` | `0` | — | benchmark |
| `BENCH-SURVODUTIDE-CLASS` | `clinical_benchmark` | `0.5564` (`pass`) | `0.5373` (`pass`) | `0.7754` | `0.99` | `3` | — | benchmark |
| `BENCH-TIRZEPATIDE-CLASS` | `clinical_benchmark` | `0.1921` (`flag`) | `0.4757` (`pass`) | `0.7244` | `0.99` | `1` | — | benchmark |
| **`DUAL-GG-08`** | `lead` | **`0.5117`** (`pass`) | **`0.6555`** (`pass`) | `0.8415` | `0.99` | **`0`** | `77.3 h` `[3–2312]` | `conditional_pass` / `conditional_pass` |
| **`DUAL-GG-29`** | `lead` | **`0.4007`** (`pass`) | **`0.7089`** (`pass`) | `0.8559` | `0.99` | **`0`** | `77.4 h` `[3–2315]` | `conditional_pass` / `conditional_pass` |
| **`DUAL-GG-18`** | `lead` | **`0.4445`** (`pass`) | **`0.6555`** (`pass`) | `0.8201` | `0.99` | **`0`** | `77.7 h` `[3–2324]` | `conditional_pass` / `conditional_pass` |
| **`DUAL-GG-12`** | `lead` | **`0.4445`** (`pass`) | **`0.5373`** (`pass`) | `0.8058` | `0.99` | **`0`** | `77.1 h` `[3–2307]` | `conditional_pass` / `conditional_pass` |

## 2. Secuencias de los 4 Leads Seleccionados (`Aib2` + `C18-diácido`, 0 liabilidades `Met`/`Asp-Ser`/`Asn`)
- **`DUAL-GG-08`** (`29 aa`): `HAQGTFTSDYEEYEEAKQAQEFAEWLEAG` — Aib2 (DPP-4 resistant), Lys17(gammaGlu-OEG2-C18-diacid) albumin-binding lipopeptide, C-term amide (Anionic solubility & HLA-DRB1/MHC-I suppression design)
- **`DUAL-GG-29`** (`29 aa`): `HAQGTFTSDYEQQEEAKEAQEFQAWLLEG` — Aib2 (DPP-4 resistant), Lys17(gammaGlu-OEG2-C18-diacid) albumin-binding lipopeptide, C-term amide (Max-de-immunization 29-aa dual agonist (R17K-C18))
- **`DUAL-GG-18`** (`33 aa`): `HAQGTFTSDYSEQEEAKQAQEFAEWLEGGGPSS` — Aib2 (DPP-4 resistant), Lys17(gammaGlu-OEG2-C18-diacid) albumin-binding lipopeptide, C-term amide (33-aa de-immunized C-capped dual agonist)
- **`DUAL-GG-12`** (`29 aa`): `HAQGTFTSDYSEQEEAAKAKEFAEWLAGG` — Aib2 (DPP-4 resistant), Lys20(gammaGlu-OEG2-C18-diacid) albumin-binding lipopeptide, C-term amide (Compact GLP1R/GCGR chimera with full oxidation/isomerization/deamidation removal)
