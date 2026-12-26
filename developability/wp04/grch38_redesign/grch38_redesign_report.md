# Opción A — Rediseño Real de Candidatos Nucleicos sobre Ensembl GRCh38 Completo

> **Referencia verificada:** `Homo_sapiens.GRCh38.cdna.all.fa.gz` (`465,769` transcritos humanos, `1,276,790,359` pb, SHA-256 `683eb19310c40bf1396e4718f45afa2ce86755717c0990f47a171f535d248ea1`, `full_grch38_verified=True`). Solo descriptores in silico (`purchasing_enabled=False`, `wet_execution_enabled=False`); Gate G7 experimental sigue pendiente (`0` `pass` incondicionales).

## 1. Comparativa Antes vs Después (Pilotos Sintéticos WP-03 vs GRCh38 Completo)

| Sonda sintética WP-03 | Diana | Hits *on-target* GRCh38 | Hits *off-target* `<=2mm` en 465 769 transcritos | Genes off-target principales |
|---|---|---:|---:|---|
| `NUC-PNPLA3-CRISPR-SYNTH-WP03` (`AGGTGATCTTCTGGATCCTG`) | `PNPLA3` | 0 | **116** | HADHB |
| `NUC-PNPLA3-SIRNA-SYNTH-WP03` (`CCAGAAGATCACCTGCTCCA`) | `PNPLA3` | 0 | **8** | GRID1, MLLT1 |

## 2. Shortlist Rediseñada sobre Exones Reales de Ensembl GRCh38 (`14` aprobados en off-target / `45` cribados)

| ID | Diana / Indicación | Modalidad | Transcrito Ensembl (pos 1-based) | Secuencia terapéutica | PAM | GC% | Isoformas | Turner MFE | On-target GRCh38 | Off-target `<=2mm` | Veredicto Off-target / G4 |
|---|---|---|---|---|---|---:|---:|---:|---:|---:|---|
| `GRCH38-PNPLA3-SIRNA-01` | `PNPLA3` / MASLD | `sirna_galnac` | `ENST00000216180.8`:568 | `UCUGAAGGAAGGAGGGAUAAU` | `—` | 45.0 | 10/10 | 0.0 | **28** | **0** | `pass` / `conditional_pass` |
| `GRCH38-PNPLA3-SIRNA-02` | `PNPLA3` / MASLD | `sirna_galnac` | `ENST00000216180.8`:530 | `UGAAGCAGGAACAUACCAAGU` | `—` | 45.0 | 10/10 | 0.0 | **28** | **0** | `pass` / `conditional_pass` |
| `GRCH38-PNPLA3-ASO-01` | `PNPLA3` / MASLD | `aso_gapmer` | `ENST00000216180.8`:553 | `GATAAGGCCACTGTAGAAGG` | `—` | 50.0 | 10/10 | 0.0 | **28** | **0** | `pass` / `conditional_pass` |
| `GRCH38-PNPLA3-CAS9-02` | `PNPLA3` / MASLD | `somatic_crispr_cas9` | `ENST00000216180.8`:1874 | `ATGACAGGTGTTTGGATGGG` | `TGG` | 50.0 | 9/10 | 0.0 | **20** | **0** | `pass` / `conditional_pass` |
| `GRCH38-PNPLA3-CAS9-04` | `PNPLA3` / MASLD | `somatic_crispr_cas9` | `ENST00000216180.8`:947 | `CATGAGTCTGGATTCTTCCC` | `CGG` | 50.0 | 9/10 | -1.11 | **23** | **0** | `pass` / `conditional_pass` |
| `GRCH38-PCSK9-SIRNA-04` | `PCSK9` / MASLD | `sirna_galnac` | `ENST00000302118.5`:2724 | `UGGAGACCUGAGGAUUGAAUU` | `—` | 45.0 | 7/7 | 0.0 | **15** | **0** | `pass` / `conditional_pass` |
| `GRCH38-PCSK9-SIRNA-05` | `PCSK9` / MASLD | `sirna_galnac` | `ENST00000302118.5`:2899 | `UAGAUGCCAUCCAGAAAGCUU` | `—` | 45.0 | 7/7 | 0.0 | **15** | **0** | `pass` / `conditional_pass` |
| `GRCH38-PCSK9-CAS9-01` | `PCSK9` / MASLD | `somatic_crispr_cas9` | `ENST00000302118.5`:1665 | `ACTGTATGGTCAGCACACTC` | `GGG` | 50.0 | 7/7 | 0.0 | **15** | **0** | `pass` / `conditional_pass` |
| `GRCH38-PCSK9-CAS9-04` | `PCSK9` / MASLD | `somatic_crispr_cas9` | `ENST00000302118.5`:3146 | `GGAAGAAACCTGGAACCAGA` | `GGG` | 50.0 | 7/7 | 0.0 | **15** | **0** | `pass` / `conditional_pass` |
| `GRCH38-VEGFA-SIRNA-03` | `VEGFA` / diabetes | `sirna` | `ENST00000523873.6`:1397 | `UUGUUGUGCUGUAGGAAGCUU` | `—` | 45.0 | 19/20 | -1.2 | **24** | **0** | `pass` / `conditional_pass` |
| `GRCH38-VEGFA-SIRNA-04` | `VEGFA` / diabetes | `sirna` | `ENST00000523873.6`:1043 | `UGCACCCAAGACAGCAGAAAU` | `—` | 50.0 | 18/20 | 0.0 | **21** | **0** | `pass` / `conditional_pass` |
| `GRCH38-VEGFA-ASO-02` | `VEGFA` / diabetes | `aso_gapmer` | `ENST00000523873.6`:1245 | `GGATGGCTTGAAGATGTACT` | `—` | 45.0 | 20/20 | 0.0 | **24** | **0** | `pass` / `conditional_pass` |
| `GRCH38-VEGFA-ASO-04` | `VEGFA` / diabetes | `aso_gapmer` | `ENST00000523873.6`:1043 | `TGCACCCAAGACAGCAGAAA` | `—` | 50.0 | 18/20 | 0.0 | **21** | **0** | `pass` / `conditional_pass` |
| `GRCH38-KRAS-CAS9-05` | `KRAS` / cancer | `somatic_crispr_cas9` | `ENST00000256078.10`:1597 | `GGCAGACCCAGTATGAAATG` | `GGG` | 50.0 | 12/20 | 0.0 | **18** | **0** | `pass` / `conditional_pass` |

## 3. Resultados Negativos Preservados (`28` candidatos reales descartados por off-target `<=2mm`)

| Propuesta descartada | Diana | Modalidad | Hits off-target `<=2mm` | Primeros genes off-target |
|---|---|---|---:|---|
| `GRCH38-PNPLA3-SIRNA-03` | `PNPLA3` | `sirna_galnac` | 16 | PTPN1, TTLL5 |
| `GRCH38-PNPLA3-SIRNA-05` | `PNPLA3` | `sirna_galnac` | 36 | ARHGEF2, GSG1L, PDZRN4 |
| `GRCH38-PNPLA3-ASO-02` | `PNPLA3` | `aso_gapmer` | 16 | NR2C2, TTLL5 |
| `GRCH38-PNPLA3-ASO-03` | `PNPLA3` | `aso_gapmer` | 6 | OR56B3P, SDK1, TOR1AIP1 |
| `GRCH38-PNPLA3-ASO-04` | `PNPLA3` | `aso_gapmer` | 7 | SPRING1 |
| `GRCH38-PNPLA3-ASO-05` | `PNPLA3` | `aso_gapmer` | 174 | AKT1, GLI1 |
| `GRCH38-PNPLA3-CAS9-01` | `PNPLA3` | `somatic_crispr_cas9` | 17 | AXIN1, NBL1 |
| `GRCH38-PNPLA3-CAS9-03` | `PNPLA3` | `somatic_crispr_cas9` | 2 | MED12L |
| `GRCH38-PCSK9-SIRNA-01` | `PCSK9` | `sirna_galnac` | 1 | COL13A1 |
| `GRCH38-PCSK9-SIRNA-02` | `PCSK9` | `sirna_galnac` | 82 | C4BPA, PTPRQ |
| `GRCH38-PCSK9-SIRNA-03` | `PCSK9` | `sirna_galnac` | 3 | WRAP73 |
| `GRCH38-PCSK9-CAS9-02` | `PCSK9` | `somatic_crispr_cas9` | 10 | EFCAB14, KDR, RGP1 |
| `GRCH38-PCSK9-CAS9-03` | `PCSK9` | `somatic_crispr_cas9` | 4 | CARD8, PGR |
| `GRCH38-VEGFA-SIRNA-01` | `VEGFA` | `sirna` | 40 | ST6GAL1 |
| `GRCH38-VEGFA-SIRNA-02` | `VEGFA` | `sirna` | 1 | PGAM4 |
| `GRCH38-VEGFA-SIRNA-05` | `VEGFA` | `sirna` | 23 | ENST00000417716.1, ENST00000432235.1, NR2C2 |
| `GRCH38-VEGFA-ASO-01` | `VEGFA` | `aso_gapmer` | 7 | CDH20, MIB2 |
| `GRCH38-VEGFA-ASO-03` | `VEGFA` | `aso_gapmer` | 1 | PFKFB1 |
| `GRCH38-VEGFA-ASO-05` | `VEGFA` | `aso_gapmer` | 1 | PGAM4 |
| `GRCH38-KRAS-ASO-01` | `KRAS` | `aso_gapmer` | 1 | KRASP1 |
| `GRCH38-KRAS-ASO-02` | `KRAS` | `aso_gapmer` | 4 | ETFRF1, NUP62CL |
| `GRCH38-KRAS-ASO-03` | `KRAS` | `aso_gapmer` | 27 | ETFRF1, GALM |
| `GRCH38-KRAS-ASO-04` | `KRAS` | `aso_gapmer` | 5 | ETFRF1, IGLJCOR18, KRASP1 |
| `GRCH38-KRAS-ASO-05` | `KRAS` | `aso_gapmer` | 36 | KRASP1, NRAS, POU5F1 |
| `GRCH38-KRAS-CAS9-01` | `KRAS` | `somatic_crispr_cas9` | 1 | KRASP1 |
| `GRCH38-KRAS-CAS9-02` | `KRAS` | `somatic_crispr_cas9` | 36 | KRASP1, NRAS, POU5F1 |
| `GRCH38-KRAS-CAS9-03` | `KRAS` | `somatic_crispr_cas9` | 12 | ETFRF1, FGF12 |
| `GRCH38-KRAS-CAS9-04` | `KRAS` | `somatic_crispr_cas9` | 6 | APOL2, ETFRF1 |

## 4. Limitaciones Explícitas
- El cribado exacto `<=2mm` cubre los **465 769 transcritos cDNA de Ensembl GRCh38** (`full_grch38_verified=True`), pero NO cubre ADN intrónico/intergénico, *bulges* ARN/ADN ni accesibilidad de cromatina (requiere GUIDE-seq/RNA-seq en Gate G7).
- Todos los candidatos quedan honestamente en **`G4 = conditional_pass`** (`0` `pass` incondicionales) hasta calibrar entrega/potencia (Opción B) y validar en laboratorio húmedo (G7).
