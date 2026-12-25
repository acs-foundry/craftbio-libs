# Dossier Regulatorio, FTO Preliminar, TPP y Gate G9 (WP-09) — `mrna_fgf21_masld`

> **DISCLAIMER (NOT LEGAL, REGULATORY, OR INVESTMENT ADVICE): This WP-09 artifact is an in silico technical program-decision descriptor citing public regulatory guidelines, public patent records, and public clinical/scientific literature. It does NOT constitute legal advice, a formal patent attorney freedom-to-operate (FTO) or patentability opinion, binding regulatory advice from FDA/EMA/ICH, nor investment advice. No regulatory submission, commercial purchase, synthesis, or wet-lab execution is authorized or performed. Independent qualified patent counsel, regulatory affairs specialists, and experimental validation (Gate G7) are mandatory prior to any clinical, IP, or capital commitment.**

- **Diana humana / Indicación:** `FGF21` / `MASLD`
- **Candidato líder:** `RNA-FGF21-MRNA-CAP1-M1PSI` (`mrna_linear`)
- **Decisión de campaña Gate G9:** **`conditional_pass`** (`pass=0`, `conditional_pass=3`, `fail=1` / `4`)
- **Vía regulatoria propuesta (no vinculante):** FDA `CBER or CDER (confirm jurisdiction at Pre-IND; therapeutic protein-encoding mRNA often CBER/CDER case-by-case)` | EMA `EMA ITF / Scientific Advice (CHMP/BWP; therapeutic mRNA/circRNA outside infectious vaccine guideline scope) -> CTA (CTIS) -> Centralised MAA`
- **FTO técnico preliminar (líder):** riesgo **`high`** (`5` familias públicas citadas; `1` búsquedas negativas/huecos preservados)
- **eCTD Módulo 3 (WP-08):** `in_silico_only=3`, `requires_experimental_wp07_g7=4`, `not_started=2`
- **Ledger WP-01:** `g9_ledger.jsonl` (`verified=True`, `entries=14`, `negatives=6`, `gates=5`, `chain=e7becaae2c9f9c6926ee49e1ac596ad61293f96bf7dedd7fb8d7244cfc46da66`)

## Matriz de candidatos (Gate G8 → G9)

| Candidato | Modalidad | G8→G9 | Riesgo FTO | Familias públicas | Negativos/zero-hit | `pending_wp09` resueltos / pendientes |
| :--- | :--- | :---: | :---: | ---: | ---: | :---: |
| `RNA-FGF21-MRNA-CAP1-M1PSI` | `mrna_linear` | `conditional_pass` → **conditional_pass** | `high` | 5 | 1 | 4 / 1 |
| `RNA-FGF21-CIRCRNA-PIE-IRES` | `circrna` | `conditional_pass` → **conditional_pass** | `high` | 4 | 1 | 4 / 1 |
| `RNA-FGF21-SARNA-SUBGENOMIC` | `sarna` | `conditional_pass` → **conditional_pass** | `high` | 5 | 1 | 4 / 1 |
| `RNA-FGF21-MRNA-NEG-UNCAPPED` | `mrna_linear` | `fail` → **fail** | `high` | 3 | 1 | 4 / 1 |
