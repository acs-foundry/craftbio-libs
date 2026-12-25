# Ficha de Dosis, PBPK/PD y Gate G6 (WP-07) — `mrna_fgf21_masld`

- **Diana / Indicación:** `FGF21` / `MASLD`
- **Decisión de campaña Gate G6:** **`conditional_pass`** (`pass=0`, `conditional_pass=3`, `fail=1` / `4`)
- **Ledger WP-01:** `g6_pkpd_ledger.jsonl` (`verified=True`, `entries=10`, `negatives=2`, `gates=5`, `chain=d08e9076f9e18d510ec4956b36a1bf1af9eda45d89cad55abfd425608eb5d62b`)
- **Separación de evidencia:** conservación de masa ODE es `computed` (`<1e-6`); `t1/2` tiene calibración condicional en `craftbio-bench`; EC50/IC50, escape endosomal y proxies de entrega WP-06 permanecen `uncalibrated_pending_wp02` (bloquean `pass` incondicional).

| Candidato | Modalidad | G4→G6 | Régimen | t1/2 (h) | Kp diana | PD pico / valle (%) | Margen | Especie | Driver sensibilidad |
| :--- | :--- | :---: | :--- | ---: | ---: | :---: | ---: | :--- | :--- |
| `RNA-FGF21-MRNA-CAP1-M1PSI` | `mrna_linear` | `conditional_pass` → **conditional_pass** | `14.0 mg IV q14.0d` | 18.662 | 13.478 | 94.82 / 73.97 | 5.0x | `cynomolgus_monkey` | `clearance_CL` |
| `RNA-FGF21-CIRCRNA-PIE-IRES` | `circrna` | `conditional_pass` → **conditional_pass** | `14.0 mg IV q14.0d` | 18.662 | 13.521 | 94.96 / 94.67 | 5.0x | `cynomolgus_monkey` | `clearance_CL` |
| `RNA-FGF21-SARNA-SUBGENOMIC` | `sarna` | `conditional_pass` → **conditional_pass** | `14.0 mg IV q14.0d` | 18.662 | 13.413 | 94.97 / 94.9 | 5.0x | `cynomolgus_monkey` | `clearance_CL` |
| `RNA-FGF21-MRNA-NEG-UNCAPPED` | `mrna_linear` | `fail` → **fail** | `14.0 mg IV q14.0d` | 18.662 | 13.579 | 94.91 / 82.88 | 5.0x | `cynomolgus_monkey` | `clearance_CL` |
