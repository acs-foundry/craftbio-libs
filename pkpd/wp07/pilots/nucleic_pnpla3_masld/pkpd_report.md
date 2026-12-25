# Ficha de Dosis, PBPK/PD y Gate G6 (WP-07) — `nucleic_pnpla3_masld`

- **Diana / Indicación:** `PNPLA3` / `MASLD`
- **Decisión de campaña Gate G6:** **`conditional_pass`** (`pass=0`, `conditional_pass=12`, `fail=0` / `12`)
- **Ledger WP-01:** `g6_pkpd_ledger.jsonl` (`verified=True`, `entries=26`, `negatives=0`, `gates=13`, `chain=d54b70588d9ad11eed1c8f7cb7e8654e083c1db21fb79226ae8435fa75825c36`)
- **Separación de evidencia:** conservación de masa ODE es `computed` (`<1e-6`); `t1/2` tiene calibración condicional en `craftbio-bench`; EC50/IC50, escape endosomal y proxies de entrega WP-06 permanecen `uncalibrated_pending_wp02` (bloquean `pass` incondicional).

| Candidato | Modalidad | G4→G6 | Régimen | t1/2 (h) | Kp diana | PD pico / valle (%) | Margen | Especie | Driver sensibilidad |
| :--- | :--- | :---: | :--- | ---: | ---: | :---: | ---: | :--- | :--- |
| `NUC-PNPLA3-007` | `somatic_crispr_cas9` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.368 | 59.16 / 39.76 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `NUC-PNPLA3-008` | `somatic_crispr_cas9` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.368 | 59.16 / 39.76 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `NUC-PNPLA3-009` | `somatic_crispr_cas9` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.368 | 59.16 / 39.76 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `NUC-PNPLA3-010` | `somatic_prime_editing` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.366 | 29.42 / 19.78 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `NUC-PNPLA3-011` | `somatic_prime_editing` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.366 | 29.42 / 19.78 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `NUC-PNPLA3-012` | `somatic_prime_editing` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.366 | 29.42 / 19.78 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `NUC-PNPLA3-001` | `sirna_galnac` | `conditional_pass` → **conditional_pass** | `150.0 mg SC q90.0d` | 31.245 | 27.998 | 91.89 / 90.75 | 6.0x | `cynomolgus_monkey` | `endosomal_escape_f_esc` |
| `NUC-PNPLA3-004` | `aso_gapmer` | `conditional_pass` → **conditional_pass** | `200.0 mg SC q14.0d` | 24.884 | 6.492 | 87.41 / 87.13 | 3.0x | `cynomolgus_monkey` | `clearance_CL` |
| `NUC-PNPLA3-002` | `sirna_galnac` | `conditional_pass` → **conditional_pass** | `150.0 mg SC q90.0d` | 31.245 | 27.998 | 91.89 / 90.75 | 6.0x | `cynomolgus_monkey` | `endosomal_escape_f_esc` |
| `NUC-PNPLA3-003` | `sirna_galnac` | `conditional_pass` → **conditional_pass** | `150.0 mg SC q90.0d` | 31.245 | 27.998 | 91.89 / 90.75 | 6.0x | `cynomolgus_monkey` | `endosomal_escape_f_esc` |
| `NUC-PNPLA3-005` | `aso_gapmer` | `conditional_pass` → **conditional_pass** | `200.0 mg SC q14.0d` | 24.884 | 6.492 | 87.41 / 87.13 | 3.0x | `cynomolgus_monkey` | `clearance_CL` |
| `NUC-PNPLA3-006` | `aso_gapmer` | `conditional_pass` → **conditional_pass** | `200.0 mg SC q14.0d` | 24.884 | 6.492 | 87.41 / 87.13 | 3.0x | `cynomolgus_monkey` | `clearance_CL` |
