# Ficha de Dosis, PBPK/PD y Gate G6 (WP-07) — `somatic_editing_pnpla3_masld`

- **Diana / Indicación:** `PNPLA3` / `MASLD`
- **Decisión de campaña Gate G6:** **`conditional_pass`** (`pass=0`, `conditional_pass=8`, `fail=1` / `9`)
- **Ledger WP-01:** `g6_pkpd_ledger.jsonl` (`verified=True`, `entries=20`, `negatives=2`, `gates=10`, `chain=fb0e199cc9c47d89429525d69a00b9f50daaab06069152cda59112bebcf2bba1`)
- **Separación de evidencia:** conservación de masa ODE es `computed` (`<1e-6`); `t1/2` tiene calibración condicional en `craftbio-bench`; EC50/IC50, escape endosomal y proxies de entrega WP-06 permanecen `uncalibrated_pending_wp02` (bloquean `pass` incondicional).

| Candidato | Modalidad | G4→G6 | Régimen | t1/2 (h) | Kp diana | PD pico / valle (%) | Margen | Especie | Driver sensibilidad |
| :--- | :--- | :---: | :--- | ---: | ---: | :---: | ---: | :--- | :--- |
| `EDIT-PNPLA3-CAS9-FE-01` | `somatic_crispr_cas9` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.368 | 59.16 / 39.76 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `EDIT-PNPLA3-BE-01` | `somatic_base_editing` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.367 | 56.84 / 38.21 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `EDIT-PNPLA3-PE-01` | `somatic_prime_editing` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.366 | 29.42 / 19.78 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `EDIT-PNPLA3-CAS9-FE-02` | `somatic_crispr_cas9` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.368 | 59.16 / 39.76 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `EDIT-PNPLA3-BE-02` | `somatic_base_editing` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.367 | 56.84 / 38.21 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `EDIT-PNPLA3-PE-02` | `somatic_prime_editing` | `conditional_pass` → **conditional_pass** | `21.0 mg IV q180.0d` | 16.234 | 13.366 | 29.42 / 19.78 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `EDIT-PNPLA3-NEG-OFFTARGET-BYSTANDER` | `somatic_crispr_cas9` | `fail` → **fail** | `21.0 mg IV q180.0d` | 16.234 | 13.368 | 59.16 / 39.76 | 3.33x | `cynomolgus_monkey` | `clearance_CL` |
| `OLIGO-PNPLA3-SIRNA_GALNAC-01` | `sirna_galnac` | `conditional_pass` → **conditional_pass** | `150.0 mg SC q90.0d` | 31.245 | 27.998 | 91.89 / 90.75 | 6.0x | `cynomolgus_monkey` | `endosomal_escape_f_esc` |
| `OLIGO-PNPLA3-ASO_GAPMER-01` | `aso_gapmer` | `conditional_pass` → **conditional_pass** | `200.0 mg SC q14.0d` | 24.884 | 6.492 | 87.41 / 87.13 | 3.0x | `cynomolgus_monkey` | `clearance_CL` |
