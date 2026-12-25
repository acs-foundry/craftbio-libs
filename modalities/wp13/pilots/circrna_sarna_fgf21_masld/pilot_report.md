# Piloto WP-13 — `circrna_sarna_fgf21_masld` (`FGF21` / `MASLD`)

- **Familia de modalidad:** `circrna_sarna_advanced` | **G3:** `conditional_pass` | **G5 (lead `WP13-CIRC-FGF21-01`):** **`conditional_pass`** (`predicted`, nunca `measured`)
- **Conteo:** total=`5`, `conditional_pass=4`, `fail/negativos=1`, `pass incondicional=0`
- **Ledger SHA-256:** `wp13_ledger.jsonl` (`entries=8`, `negatives=1`, `chain=601de036c79bda03...`)

| ID | Subtipo / Química | Veredicto | Negativo | Motivo |
| :--- | :--- | :---: | :---: | :--- |
| `WP13-CIRC-FGF21-01` | `PIE_anabaena_homology_arms` | **`conditional_pass`** | `False` | PIE_anabaena_homology_arms (CVB3_IRES, scar=18 nt): exact CDS translation verified; innate safety=0.031;  |
| `WP13-CIRC-FGF21-02` | `scarless_ligase_or_cleaved_intron` | **`conditional_pass`** | `False` | scarless_ligase_or_cleaved_intron (HRV_B3_IRES, scar=0 nt): exact CDS translation verified; innate safety |
| `WP13-CIRC-FGF21-03` | `PIE_anabaena_homology_arms` | **`conditional_pass`** | `False` | PIE_anabaena_homology_arms (EMCV_COMPACT_IRES, scar=18 nt): exact CDS translation verified; innate safety |
| `WP13-SARNA-TA-FGF21-04` | `trans_amplifying_goi_descriptor` | **`conditional_pass`** | `False` | Trans-amplifying saRNA therapeutic expression descriptor (replication_gain_of_function=False); exact CDS  |
| `WP13-CIRC-NEG-FGF21-05` | `negative_control_uncapped_dsrna_tlr` | **`fail`** | `True` | Preserved negative control: uncapped + TLR7/8/dsRNA motifs drive innate safety score=0.059 -> FAIL. |
