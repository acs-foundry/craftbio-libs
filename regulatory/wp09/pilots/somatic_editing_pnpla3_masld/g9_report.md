# Dossier Regulatorio, FTO Preliminar, TPP y Gate G9 (WP-09) — `somatic_editing_pnpla3_masld`

> **DISCLAIMER (NOT LEGAL, REGULATORY, OR INVESTMENT ADVICE): This WP-09 artifact is an in silico technical program-decision descriptor citing public regulatory guidelines, public patent records, and public clinical/scientific literature. It does NOT constitute legal advice, a formal patent attorney freedom-to-operate (FTO) or patentability opinion, binding regulatory advice from FDA/EMA/ICH, nor investment advice. No regulatory submission, commercial purchase, synthesis, or wet-lab execution is authorized or performed. Independent qualified patent counsel, regulatory affairs specialists, and experimental validation (Gate G7) are mandatory prior to any clinical, IP, or capital commitment.**

- **Diana humana / Indicación:** `PNPLA3` / `MASLD`
- **Candidato líder:** `EDIT-PNPLA3-CAS9-FE-01` (`somatic_crispr_cas9`)
- **Decisión de campaña Gate G9:** **`conditional_pass`** (`pass=0`, `conditional_pass=8`, `fail=1` / `9`)
- **Vía regulatoria propuesta (no vinculante):** FDA `CBER (OTAT / OTP - Human Gene Therapy & Genome Editing)` | EMA `ATMP (Gene Therapy Medicinal Product - CAT/CHMP); ITF briefing + EMA Scientific Advice -> CTA (CTIS) -> Centralised MAA`
- **FTO técnico preliminar (líder):** riesgo **`high`** (`4` familias públicas citadas; `1` búsquedas negativas/huecos preservados)
- **eCTD Módulo 3 (WP-08):** `in_silico_only=3`, `requires_experimental_wp07_g7=4`, `not_started=2`
- **Ledger WP-01:** `g9_ledger.jsonl` (`verified=True`, `entries=29`, `negatives=11`, `gates=10`, `chain=ce221f4976446be0f1e2e5a4d646e30298d0d76ed13a10d103186dba898b4a32`)

## Matriz de candidatos (Gate G8 → G9)

| Candidato | Modalidad | G8→G9 | Riesgo FTO | Familias públicas | Negativos/zero-hit | `pending_wp09` resueltos / pendientes |
| :--- | :--- | :---: | :---: | ---: | ---: | :---: |
| `EDIT-PNPLA3-CAS9-FE-01` | `somatic_crispr_cas9` | `conditional_pass` → **conditional_pass** | `high` | 4 | 1 | 4 / 1 |
| `EDIT-PNPLA3-BE-01` | `somatic_base_editing` | `conditional_pass` → **conditional_pass** | `high` | 5 | 1 | 4 / 1 |
| `EDIT-PNPLA3-PE-01` | `somatic_prime_editing` | `conditional_pass` → **conditional_pass** | `high` | 5 | 1 | 4 / 1 |
| `EDIT-PNPLA3-CAS9-FE-02` | `somatic_crispr_cas9` | `conditional_pass` → **conditional_pass** | `high` | 4 | 1 | 4 / 1 |
| `EDIT-PNPLA3-BE-02` | `somatic_base_editing` | `conditional_pass` → **conditional_pass** | `high` | 5 | 1 | 4 / 1 |
| `EDIT-PNPLA3-PE-02` | `somatic_prime_editing` | `conditional_pass` → **conditional_pass** | `high` | 5 | 1 | 4 / 1 |
| `EDIT-PNPLA3-NEG-OFFTARGET-BYSTANDER` | `somatic_crispr_cas9` | `fail` → **fail** | `high` | 4 | 1 | 4 / 1 |
| `OLIGO-PNPLA3-SIRNA_GALNAC-01` | `sirna_galnac` | `conditional_pass` → **conditional_pass** | `high` | 1 | 1 | 4 / 0 |
| `OLIGO-PNPLA3-ASO_GAPMER-01` | `aso_gapmer` | `conditional_pass` → **conditional_pass** | `unclear` | 0 | 2 | 4 / 0 |
