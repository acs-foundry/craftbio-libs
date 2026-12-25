# Ficha de Dosis, PBPK/PD y Gate G6 (WP-07) — `aptamer_vegfa_diabetes`

- **Diana / Indicación:** `VEGFA` / `diabetes`
- **Decisión de campaña Gate G6:** **`conditional_pass`** (`pass=0`, `conditional_pass=3`, `fail=3` / `6`)
- **Ledger WP-01:** `g6_pkpd_ledger.jsonl` (`verified=True`, `entries=14`, `negatives=6`, `gates=7`, `chain=2e59fed089e4e9693b82d4bae6e6f886708feafeabd09afab65a7bdedb203c3f`)
- **Separación de evidencia:** conservación de masa ODE es `computed` (`<1e-6`); `t1/2` tiene calibración condicional en `craftbio-bench`; EC50/IC50, escape endosomal y proxies de entrega WP-06 permanecen `uncalibrated_pending_wp02` (bloquean `pass` incondicional).

| Candidato | Modalidad | G4→G6 | Régimen | t1/2 (h) | Kp diana | PD pico / valle (%) | Margen | Especie | Driver sensibilidad |
| :--- | :--- | :---: | :--- | ---: | ---: | :---: | ---: | :--- | :--- |
| `APT-VEGFA-SL-FULL-01` | `aptamer` | `fail` → **fail** | `30.0 mg SC q7.0d` | 17.224 | 0.55 | 94.57 / 6.66 | 10.0x | `cynomolgus_monkey` | `clearance_CL` |
| `APT-VEGFA-SL-TRUNC-02` | `aptamer` | `conditional_pass` → **conditional_pass** | `30.0 mg SC q7.0d` | 17.224 | 0.55 | 94.57 / 6.66 | 10.0x | `cynomolgus_monkey` | `clearance_CL` |
| `APT-VEGFA-SL-STAB-03` | `aptamer` | `conditional_pass` → **conditional_pass** | `30.0 mg SC q7.0d` | 17.224 | 0.55 | 94.57 / 6.66 | 10.0x | `cynomolgus_monkey` | `clearance_CL` |
| `APT-VEGFA-G4-04` | `aptamer` | `conditional_pass` → **conditional_pass** | `30.0 mg SC q7.0d` | 17.224 | 0.55 | 94.57 / 6.66 | 10.0x | `cynomolgus_monkey` | `clearance_CL` |
| `APT-VEGFA-NEG-UNMOD-UNFOLDED` | `aptamer` | `fail` → **fail** | `30.0 mg SC q7.0d` | 0.219 | 0.556 | 90.4 / 0.0 | 10.0x | `cynomolgus_monkey` | `clearance_CL` |
| `CASS-VEGFA-LNP_CPG_DEPLETED_PDNA` | `plasmid_dna_vector` | `fail` → **fail** | `25.0 mg IV q28.0d` | 8.315 | 0.142 | 0.13 / 0.03 | 2.4x | `cynomolgus_monkey` | `clearance_CL` |
