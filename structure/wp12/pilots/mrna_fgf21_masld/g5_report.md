# Informe Estructural Gate G5 — `mrna_fgf21_masld` (`FGF21` / `MASLD`)

- **Decisión de campaña Gate G5:** **`conditional_pass`** (`pass=0`, `conditional_pass=2`, `fail=2`, total=`4`)
- **Honestidad G5:** toda hipótesis estructural es `predicted` (NUNCA `measured`); G5 nunca desbloquea ni promueve G4/G6/G8/G9.
- **Ledger SHA-256:** `wp12_ledger.jsonl` (`entries=10`, `negatives=4`, `chain=639480b320dd824e...`)

| Candidato | Modalidad | G5 | Estructura 3D | Accesibilidad | Complejo / Dinámica | Membrana / Endosoma | Motivo principal |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `RNA-FGF21-MRNA-CAP1-M1PSI` | `mrna_linear` | **`conditional_pass`** | `abstain_windowed` | `flag` | `flag` | `conditional_ok` | Full-length 3D abstained (len=732 nt > 320 nt AD); evaluated bounded <=120 nt functional window |
| `RNA-FGF21-CIRCRNA-PIE-IRES` | `circrna` | **`conditional_pass`** | `abstain_windowed` | `conditional_ok` | `flag` | `conditional_ok` | Full-length 3D abstained (len=504 nt > 320 nt AD); evaluated bounded <=120 nt functional window |
| `RNA-FGF21-SARNA-SUBGENOMIC` | `sarna` | **`fail`** | `abstain_windowed` | `fail` | `flag` | `conditional_ok` | Severe secondary-structure occlusion in 5prime_kozak_aug_initiation_window (DeltaG_open=43.59 k |
| `RNA-FGF21-MRNA-NEG-UNCAPPED` | `mrna_linear` | **`fail`** | `abstain_windowed` | `fail` | `flag` | `conditional_ok` | Severe secondary-structure occlusion in 5prime_kozak_aug_initiation_window (DeltaG_open=18.46 k |
