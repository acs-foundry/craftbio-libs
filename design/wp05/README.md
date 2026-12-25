# WP-05 — Diseño de Constructos de ARN, Edición Somática y Aptámeros (`craftbio-rna`)

> **Ámbito estricto:** Terapéuticas humanas *in silico* para **`diabetes`**, **`MASLD`** y **`cancer`** (mRNA lineal, circRNA, saRNA, siRNA/ASO/miRNA con química posicional, edición somática `somatic_only=true`, aptámeros estructurados y casetes vectoriales terapéuticos sin modificar replicación ni tropismo). Solo descriptores/PNT; sin ejecución experimental, compras ni envíos. Integrado de punta a punta con WP-01 (`craftbio-pnt`), WP-03 (`craftbio-discover`) y WP-04 (`craftbio-develop` Gate G4).

## Estructura de entregables

```text
design/wp05/
├── README.md                              # Esta guía (reglas, Turner-2004, pilotos, límites, WP-06)
└── pilots/
    ├── mrna_fgf21_masld/                  # FGF21/MASLD: mRNA Cap1/m1Ψ + circRNA PIE/IRES + saRNA + control negativo
    ├── somatic_editing_pnpla3_masld/      # PNPLA3/MASLD: SpCas9 FE + BE bystander + PE PBS/RTT + siRNA/ASO posicional + control negativo
    └── aptamer_vegfa_diabetes/            # VEGFA/diabetes: stem-loop largo/truncado/estabilizado + G4 + control negativo + casete somático
```

---

## 1. Herramientas, versiones y licencias

| Componente | Versión | Licencia | Rol en WP-05 |
| :--- | :--- | :--- | :--- |
| **`craftbio_rna.turner2004`** (implementación pura en Python) | `1.0.0` | MIT OR Apache-2.0 | Plegado Zuker MFE 2D, dúplex $\Delta G$ / asimetría 5'-3' y accesibilidad por ventana con parámetros **Turner-2004** (Mathews et al. *PNAS* 2004; NNDB 2010). Reemplaza la ausencia local de ViennaRNA (`RNAfold`) sin confundir la escala propia de `BiomolCraft`. |
| **`seqcraft-cli`** | `1.1.0` | MIT OR Apache-2.0 | Optimización base de codones `hek293`, SantaLucia 1998 `tm` (ASO y PBS de prime editing), `guides` SpCas9/Cas12a, `pegrna` y `oligo`. |
| **`biomolcraft-cli`** | `1.3.0` | MIT OR Apache-2.0 | Selección de sitios `design-oligo` (siRNA/ASO) y auditoría `rna-fold` integrada en WP-04 (`nuc_innate_immunogenicity`). |
| **`craftbio-develop` (WP-04)** | `1.0.0` | MIT OR Apache-2.0 | Triaje explicable Gate G4 (inmunogenicidad innata 6 sensores, estabilidad química, índice off-target 7-mer de 47 genes, seguridad edición somática y genotoxicidad). |
| **`craftbio-pnt` (WP-01 Python/Rust)** | `1.0.0` | MIT OR Apache-2.0 | Validación estricta v1.0.0 de `TherapeuticCandidate`, `ModelCard`, `EvidenceItem`, `GateDecision` G3/G4 y ledger SHA-256 encadenado. |

---

## 2. Reglas de diseño y metodología de scoring explicable

Ningún diseño usa un score agregado opaco; cada constructo emite un desglose por criterio con umbral y motivo:

1. **Plegado termodinámico Turner-2004 (`turner2004.py`):**
   - Matriz completa 6×6 de apilamiento (`AU`, `CG`, `GC`, `UA`, `GU`, `UG`), iniciación de horquillas (`3..30` + extrapolación Jacobson-Stockmayer), bonos de tetraloops (`CUUCGG`, `GGAAAC`, `GGCAAC`, etc.), bulges/loops internos con asimetría Ninio y penalización terminal AU/GU (`+0.50 kcal/mol`).
   - Validación analítica exacta: `GGGCUUCGGCCC` → `((((....))))`, `MFE = -7.34 kcal/mol`.
2. **Constructos mRNA / circRNA / saRNA (`mrna_designer.py`):**
   - Optimización sinónima de codones humanos maximizando CAI y minimizando uridina (y CpG cuando `avoid_cpg=True`), eliminando sitios de restricción (`EcoRI`, `BamHI`, `HindIII`, `XbaI`, `PstI`, `BsaI`, `BsmBI`), sitios de empalme crípticos (`GUAAGU`/`AGGUAAGU`), homopolímeros $\ge 5$ nt, repeticiones en tándem, motivos `AUUUA` y motivos `UGUGU`/`GUCCUUCAA`, con verificación obligatoria de traducción inversa exacta (`translate_rna(cds) == protein`).
   - Arquitecturas: `mrna_linear` (`hba1` 5'-UTR + Kozak + `CleanCap AG Cap1` + `100% m1Ψ` + 3'-UTR `AES-mtRNR1` + poly(A) segmentada `A30-L10-A70`), `circrna` (brazos `PIE` + `CVB3 IRES`), y `sarna` (descriptor subgenómico terapéutico + Cap1 + 5mC, sin modificación de replicación ni tropismo).
3. **Oligonucleótidos posicionales y edición somática (`oligo_editing_designer.py`):**
   - `sirna_galnac`: patrón posicional ESC+ (`5'-VP`, `2'-F` en posiciones RISC 2/6/14/16, `2'-OMe` en el resto, `2× PS` terminales, `GalNAc` 3'-pasajera) + asimetría $\Delta\Delta G_{5'-3'}$ Turner-2004.
   - `aso_gapmer` (`5-10-5` `2'-MOE`/`PS` + `5-Me-C` en CpGs y `3-10-3` `LNA`/`PS`) y `aso_splice_switching` (uniforme `2'-MOE`/`PS`) con `Tm` SantaLucia 1998.
   - Edición somática (`somatic_only=true` obligatorio): `SpCas9` con scaffold `FE` seguro para Pol-III, `Base Editing` (CBE/ABE con mapa de ventana nt 4–8, conteo de bystanders y recomendación de editor de ventana estrecha `YE1-BE4max`/`ABE8e-V106W`) y `Prime Editing` (`PBS` 11–13 nt optimizado por Tm SantaLucia + `RTT` no solapante + verificación de mutación sinónima disruptora de PAM `NGG`).
4. **Aptámeros y casetes vectoriales (`aptamer_cassette_designer.py`):**
   - Aptámeros `stem-loop` completos vs truncados racionales (24 nt) y `G-quadruplex` con química `2'-F`/`2'-OMe`/`3'-idT`; el proxy de afinidad se etiqueta siempre `evidence_type=predicted`, `calibration_status=uncalibrated_pending_wp02`.
   - Casetes vectoriales con `// SCOPE-GUARD:`: estrictamente `somatic_only=True`, tejidos humanos autorizados (`liver`, `pancreas`, `tumor`), serotipos/backbones existentes sin modificar replicación ni tropismo (`modify_replication=False`, `modify_tropism=False`), control de empaquetamiento ($\le 4.7$ kb ssAAV / $\le 2.3$ kb scAAV) y depleción sinónima de CpG.

---

## 3. Comandos CLI reproducibles (`craftbio-rna`)

```bash
export PYTHONPATH=/home/acs/Projects/dev/data/craftbio-libs/python

# Plegado Turner-2004 y energía de dúplex
python3 -m craftbio_rna fold --seq GGGCUUCGGCCC --duplex

# Piloto 1: Constructos ARN (mRNA lineal + circRNA + saRNA + control negativo) -> Gate G3/G4
python3 -m craftbio_rna design-mrna --target FGF21 --indication MASLD \
  --architectures mrna_linear,circrna,sarna --out-dir design/wp05/pilots/mrna_fgf21_masld

# Piloto 2: Edición somática (Cas9 FE, BE bystander, PE PBS/RTT) + oligos posicionales -> Gate G3/G4
python3 -m craftbio_rna design-editing --target PNPLA3 --indication MASLD \
  --max-guides 2 --with-positional-oligos --out-dir design/wp05/pilots/somatic_editing_pnpla3_masld

# Piloto 3: Aptámeros (stem-loop, truncado, G4) + casete somático -> Gate G3/G4
python3 -m craftbio_rna design-aptamer --target VEGFA --indication diabetes \
  --with-cassette --out-dir design/wp05/pilots/aptamer_vegfa_diabetes

# Verificación de ledgers WP-01 en Rust y Python
./target/debug/craftbio-pnt ledger verify design/wp05/pilots/mrna_fgf21_masld/wp05_ledger.jsonl
./target/debug/craftbio-pnt ledger verify design/wp05/pilots/somatic_editing_pnpla3_masld/wp05_ledger.jsonl
./target/debug/craftbio-pnt ledger verify design/wp05/pilots/aptamer_vegfa_diabetes/wp05_ledger.jsonl
```

---

## 4. Limitaciones y siguiente paso (WP-06)

- **Limitaciones explícitas:**
  - `turner2004.py` no modela pseudoknots, plegado terciario dependiente de $\text{Mg}^{2+}$ ni desplazamientos $\Delta\Delta G$ específicos de `m1Ψ` o `2'-OMe`/`LNA`.
  - Los constructos `mRNA`/`circRNA`/`saRNA` > 320 nt superan el límite de plegado 2D de `BiomolCraft` en WP-04 (`abstain` honesto en `nuc_innate_immunogenicity` de WP-04, complementado con el perfil deslizante Turner-2004 de WP-05).
  - La eficiencia real de traducción, edición (indels/bystander), knockdown RISC y afinidad SPR de aptámeros son predicciones no calibradas (`uncalibrated_pending_wp02`); el escaneo off-target por defecto usa el prototipo indexado de 47 genes (`full_grch38_verified=False`).
  - Los criterios de entrega y formulación permanecen en `pending_wp06`, por lo que ningún piloto recibe `pass` incondicional en G4.
- **Siguiente paso (WP-06 — Entrega y formulación):**
  1. Modelado cuantitativo de **LNP** (lípido ionizable, pKa aparente, ratios molares, N/P, tamaño/PDI, encapsulación, tropismo hepático/extrahepático y estabilidad).
  2. Conjugados **GalNAc**, lípidos, péptidos y anticuerpos (captación ASGPR/receptor y escape endosomal).
  3. Selección de serotipos/casetes terapéuticos existentes para hígado, páncreas y tumor con guardrails de seguridad y handoff trazable hacia CMC (WP-08), cerrando el estado `pending_wp06` en Gate G4.
