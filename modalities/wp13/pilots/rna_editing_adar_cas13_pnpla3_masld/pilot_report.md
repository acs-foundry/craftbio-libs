# Piloto WP-13 — `rna_editing_adar_cas13_pnpla3_masld` (`PNPLA3` / `MASLD`)

- **Familia de modalidad:** `rna_editing_adar_cas13` | **G3:** `conditional_pass` | **G5 (lead `WP13-ADAR-PNPLA3-01`):** **`fail`** (`predicted`, nunca `measured`)
- **Conteo:** total=`3`, `conditional_pass=2`, `fail/negativos=1`, `pass incondicional=0`
- **Ledger SHA-256:** `wp13_ledger.jsonl` (`entries=6`, `negatives=2`, `chain=2e6e2cce720a22f5...`)

| ID | Subtipo / Química | Veredicto | Negativo | Motivo |
| :--- | :--- | :---: | :---: | :--- |
| `WP13-ADAR-PNPLA3-01` | `adar_arrna_recruiting_guide_bystander_shielded` | **`conditional_pass`** | `False` | Transient somatic ADAR A->I guide (51 nt, 2 G-A bystander shields); 47-gene prototype off-target scan onl |
| `WP13-CAS13D-PNPLA3-02` | `rfxcas13d_transcript_knockdown_guide` | **`conditional_pass`** | `False` | Transient somatic RfxCas13d guide (DR+24nt spacer); collateral trans-cleavage & full transcriptome off-ta |
| `WP13-RNAEDIT-NEG-PNPLA3-03` | `negative_control_unshielded_bystander_tlr_polyu` | **`fail`** | `True` | Preserved negative control: poly-U + TLR7/8 UGUGU/GUCCUUCAA motifs and zero bystander G-A shielding -> FA |
