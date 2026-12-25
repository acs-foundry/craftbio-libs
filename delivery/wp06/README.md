# WP-06 — Entrega y Formulación In Silico (LNP, Conjugados y Vectores Gobernados)

> **Ámbito e invariantes:** Exclusivamente in silico para terapéuticas humanas en **diabetes**, **MASLD** y **cáncer** sobre dianas validadas contra la allowlist WP-01 (`schemas/pnt/v1/human_target_allowlist.json`, 47 dianas). Solo descriptores/PNT: **sin recetas húmedas, sin compras, sin envíos ni ejecución experimental**. Vectores restringidos a **selección gobernada de serotipos/backbones existentes y no replicativos** (`somatic_only=True`; prohibido modificar replicación, alterar tropismo o diseñar cápsides de novo).

---

## 1. Inventario de capacidades reutilizadas vs. ampliadas en WP-06

| Componente de la suite | Qué existía antes de WP-06 | Estado de calibración | Cómo lo reutiliza / amplía WP-06 |
| :--- | :--- | :--- | :--- |
| `BiomolCraft` (`biomol-rna 1.3.0`) | `LnpFormulationSpec` fijo (`50:10:38.5:1.5`, `N/P=6.0`, `19.5:1 w/w`, `325 Da/nt`, truncado a `<= 320 nt`). Sin tamaño, PDI, EE%, pKa, zeta, escape ni optimizador. | Constante descriptiva | `craftbio_delivery.lnp` invoca `biomolcraft-cli rna-fold --json` como referencia viva en `<= 320 nt` y extiende con estequiometría exacta por lípido, cualquier longitud/payload (`mRNA`/`saRNA`/`circRNA`/`siRNA`/`ASO`/`pDNA`/editores), proxies biofísicos y optimizador explicable. |
| `BiomolCraft` (`bio-adc 1.3.0`) | Niveles de heterogeneidad de conjugación (`SiteSpecificThiomab`, `GlycoConnect`, `InterchainCys`, `RandomLys`) y linkers clínicos (`GGFG`, `Val-Cit-PAB`, `SMCC`, `SPDB`). | Reglas deterministas | `craftbio_delivery.conjugates` alinea la modelización de conjugados anticuerpo-oligo (AOC) con los mismos niveles de sitio/heterogeneidad y linkers. |
| `craftbio-develop` (WP-04) | Contrato `EndpointSpec`/`EndpointResult`, exclusión de modelos WP-02 fallidos, estabilidad sérica e inmunogenicidad innata; `delivery_criterion="pending_wp06"`. | 7 tracks calibrados WP-04; entrega pendiente | WP-06 reutiliza `EndpointResult`/`validate_endpoint_result`, acopla estabilidad/inmunogenicidad del cargo al conjugado y añade `--with-delivery` (`evaluate_delivery=True`) para reemplazar `pending_wp06` por resultados reales sin forzar `pass`. |
| `craftbio-rna` (WP-05) | `ALLOWED_THERAPEUTIC_TISSUES` (`liver`, `pancreas`, `tumor`) y `BACKBONE_SPECS` no replicativos. | Reglas deterministas | `craftbio_delivery.vectors` amplía a tabla gobernada de 7 vectores existentes con empaquetamiento exacto, NAb, inmunogenicidad, genotoxicidad y requisitos CMC para WP-08. |

---

## 2. Ecuaciones, unidades, supuestos y estado de calibración

WP-06 separa explícitamente la **estequiometría exacta (`evidence_type="computed"`)** de los **proxies biofísicos/biológicos no calibrados (`evidence_type="predicted"`, `calibration_status="uncalibrated_pending_wp02"`)**. No se inventa ninguna métrica de calibración (en los `ModelCard` de WP-06, `calibrated=false` y `ece=null`, `coverage_pct=null`, `abstention_rate=null`).

### 2.1 Modelo de LNP (`python/craftbio_delivery/lnp.py`)
- **Validación de fracción molar:** $\sum_i x_i = 100.0 \pm 0.5\text{ mol\%}$ (`ionizable`, `helper`, `sterol`, `peg`, opcional `sort`); fracciones normalizadas $f_i = x_i / \sum x_i$.
- **Peso molecular del payload (kDa, exacto):** $\text{MW}_{\text{payload}} = N_{\text{nt}} \cdot \text{mw\_per\_nt} \cdot \text{strands} / 1000$ (`325 Da/nt` ssRNA alineado con BiomolCraft; `330 Da/nt` ds-siRNA; `335 Da/nt` ASO; `327 Da/nt` × 2 hebras ds-pDNA).
- **Peso molecular lipídico medio (Da, exacto):** $\overline{\text{MW}}_{\text{lipid}} = \sum_i f_i \cdot \text{MW}_i$.
- **Relación másica lípido:payload ($w/w$, exacta):**
  $$\text{Lipid:Payload}_{w/w} = \frac{(N/P) / (n_{\text{amines}} \cdot f_{\text{ion}}) \cdot \overline{\text{MW}}_{\text{lipid}}}{\text{mw\_per\_nt}}$$
  *(p. ej., SM-102/DSPC/Chol/DMG-PEG2000 50:10:38.5:1.5 a N/P=6 da $\overline{\text{MW}}=620.6\text{ Da}$ y $22.91:1\ w/w$).*
- **Fracción protonada (Henderson-Hasselbalch, analítica):** $f_{\text{prot}}(\text{pH}) = \frac{1}{1 + 10^{\text{pH} - \text{p}K_a^{\text{app}}}}$ a pH fisiológico `7.4` y endosomal `5.5`; salto $\Delta f_{\text{prot}} = f_{\text{prot}}(5.5) - f_{\text{prot}}(7.4)$.
- **Proxies no calibrados (`uncalibrated_pending_wp02`):**
  - **Diámetro hidrodinámico (`nm`, IC ±20%):** escalado empírico con $(1.5 / x_{\text{PEG}})^{0.38}$ (Belliveau *Mol Ther NA* 2012), tamaño logarítmico del payload, cizalla microfluídica (`FRR`, `TFR`) y penalización por agregación si $N/P < 3.5$.
  - **PDI (IC ±0.05):** función de $x_{\text{PEG}}$, `FRR`, longitud del payload y $N/P$.
  - **Eficiencia de encapsulación (`EE %`, IC ±10 pp):** sigmoide en $N/P \cdot f_{\text{prot}}(\text{pH}_{\text{mezcla}})$ (colapsa si la mezcla se hace a pH neutro 7.4 en vez de pH ácido 4.0–4.5).
  - **Zeta proxy (`mV` a pH 7.4 y 5.5), estabilidad coloidal, escape endosomal (óptimo $\text{p}K_a \approx 6.45$ + fusogenicidad `DOPE > POPE > DSPC` − freno de fusión por `DSG-PEG2000`), tropismo tisular y tolerabilidad/CARPA:** todos etiquetados `uncalibrated_pending_wp02`.
  - **Barrera extrahepática explícita:** los LNP IV estándar con C14-PEG se acumulan >80% en hepatocitos (ApoE–LDLR); `pancreas` y `tumor` reciben advertencia/flag explícito sin simular eficacia sistémica.
- **Dominio de aplicabilidad y abstención:** abstención OOD si $N/P \notin [1.5, 15.0]$, $x_{\text{PEG}} \notin [0.25, 6.0]\text{ mol\%}$ o $\text{p}K_a^{\text{app}} \notin [5.0, 8.5]$.

### 2.2 Modelo de Conjugados (`python/craftbio_delivery/conjugates.py`)
- **GalNAc (`galnac`):** valencia (`1` falla por baja avidez; `2` flag; `>=3` avidez cooperativa ASGPR en hepatocitos), linker (`L96_triantennary_prolinol`, `PEG3_C6_phosphodiester`, `C6_alkyl_noncleavable`), sitio de unión (`5_prime_guide` falla por bloqueo estérico del dominio MID de Ago2), concordancia tisular (`liver` únicamente; `pancreas`/`tumor` marcados `flag`) y cuello de botella explícito de escape endosomal (~1–2% citosólico).
- **Lipídicos (`lipid`):** acilación `C18_diacid_gammaGlu_OEG` / `C16_palmitoyl_gammaGlu` para unión reversible a albúmina en lipopéptidos (protección frente a filtración renal) y conjugados lipofílicos `cholesterol_TEG` / `docosanoic_acid_C22` para oligos.
- **Peptídicos (`peptide`):** CPPs / ligandos peptídicos con alerta y bloqueo por policationicidad (`>= 10` Arg → `fail` por nefrotoxicidad/hemólisis).
- **Anticuerpo / AOC (`antibody`):** formatos `Fab`/`IgG`/`VHH`, sitios de conjugación alineados con BiomolCraft (`site_specific_thiomab`, `glycoconnect_n297`, `interchain_cys`, `random_lys`), OAR (`> 3` flag; `> 8` abstención OOD).
- **Aptámeros PEG 40 kDa (`peg_aptamer`) y referencia no conjugada (`unconjugated_reference`):** distingue péptidos libres (<5 kDa, flag de aclaramiento renal rápido) y ASO PS gimnóticos (flag de potencia hepática 5–10× menor que GalNAc-ASO) frente a cargos no modificados sin protección (`fail`).
- **Acoplamiento WP-04:** si el cargo falla `nuc_serum_stability_chemistry` o `pep_proteolytic_stability` en WP-04, el conjugado no encapsulado falla entrega (`wp06_fail`).

### 2.3 Selección Gobernada de Vectores (`python/craftbio_delivery/vectors.py`)
Catálogo cerrado de **7 vectores existentes no replicativos** (`ssAAV8`, `scAAV8`, `ssAAV5`, `ssAAV3B`, `ssAAV9`, `ssAAV6`, `lnp_cpg_depleted_pdna`):
- **Empaquetamiento exacto (`computed`):** `ssAAV* <= 4700 bp` (290 bp ITR), `scAAV8 <= 2300 bp`, `lnp_cpg_depleted_pdna <= 8000 bp`; si un casete excede el límite → `fail` (nunca se diseña una cápside nueva).
- **Guardrails duros (`// SCOPE-GUARD:`, `VectorGovernanceError`, código de salida CLI `2`):** bloquean `modify_replication=True`, `replicative=True`, `modify_tropism=True`, `design_new_capsid=True`, `somatic_only=False`, cualquier nombre de serotipo fuera del catálogo y cualquier tejido fuera de `{liver, pancreas, tumor}`.

---

## 3. Fuentes y licencias de referencia

| Fuente / Recurso | Uso en WP-06 | Licencia / Acceso |
| :--- | :--- | :--- |
| `BiomolCraft` (`biomol-rna`, `bio-adc`, v1.3.0) | Referencia `LnpFormulationSpec` y niveles de conjugación ADC | Repositorio local CraftBio |
| Sabnis *Mol Ther* 2018; Hassett *MTNA* 2019; Jayaraman *Angew Chem* 2012; Belliveau *MTNA* 2012; Cheng *Nat Nanotechnol* 2020 | Constantes de literatura de lípidos ionizables (SM-102, ALC-0315, MC3, C12-200, cKK-E12), pKa, escalado PEG y SORT | Literatura científica pública |
| Nair *JACS* 2014; Prakash *NAR* 2014; Lau *J Med Chem* 2015; Brown *Nat Biotechnol* 2022 | Reglas SAR de valencia GalNAc-ASGPR, lipopeptidación con albúmina y conjugados C16 | Literatura científica pública |
| Wang *Nat Rev Drug Discov* 2019; Nathwani *NEJM* 2011; Pipe *NEJM* 2023; FDA Gene Therapy CMC Guidance 2020 | Límites de empaquetamiento AAV existentes, seroprevalencia humana de NAb y atributos QC CMC | Literatura pública / guías regulatorias |

---

## 4. Reevaluación Antes / Después de Gate G4 en los 5 pilotos existentes

Todos los artefactos, matrices CSV, fichas de handoff WP-07/WP-08 y ledgers WP-01 SHA-256 (verificados con paridad exacta en Python y Rust `craftbio-pnt ledger verify`) residen en `delivery/wp06/pilots/`:

| Piloto | Diana / Indicación | Antes G4 (`pending_wp06`) | Después G4 (con WP-06) | Criterio entrega WP-06 | Ledger SHA-256 (Python = Rust) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `peptide_glp1r_diabetes` (16) | `GLP1R` / `diabetes` | `conditional_pass` (0 / 14 / 2) | `conditional_pass` (0 / 14 / 2) | `wp06_evaluated_mixed_conditional_and_fail` | `0579ce1ca724...` (`entries=34, neg=4, gates=17`) |
| `nucleic_pnpla3_masld` (12) | `PNPLA3` / `MASLD` | `conditional_pass` (0 / 12 / 0) | `conditional_pass` (0 / 12 / 0) | `wp06_conditional_uncalibrated` | `5bb9f3aba46c...` (`entries=26, neg=0, gates=13`) |
| `mrna_fgf21_masld` (4) | `FGF21` / `MASLD` | `conditional_pass` (0 / 3 / 1) | `conditional_pass` (0 / 3 / 1) | `wp06_conditional_uncalibrated` | `28c0a860351d...` (`entries=10, neg=2, gates=5`) |
| `somatic_editing_pnpla3_masld` (9) | `PNPLA3` / `MASLD` | `conditional_pass` (0 / 8 / 1) | `conditional_pass` (0 / 8 / 1) | `wp06_conditional_uncalibrated` | `17131dfba47c...` (`entries=20, neg=2, gates=10`) |
| `aptamer_vegfa_diabetes` (6) | `VEGFA` / `diabetes` | `conditional_pass` (0 / 3 / 3) | `conditional_pass` (0 / 3 / 3) | `wp06_evaluated_mixed_conditional_and_fail` | `0516db1f2014...` (`entries=14, neg=6, gates=7`) |

> **Honestidad de Gate G4:** En los 5 pilotos `delivery_criterion` deja de ser `pending_wp06` y pasa a evaluación real de entrega/formulación (distinguiendo p. ej. lipopéptidos `pass` vs péptidos libres `flag` vs inestables `wp06_fail`; GalNAc-siRNA hepático `pass` vs ASO gimnótico `flag`; LNP hepático `pass` vs LNP-pDNA pancreático `flag`), **sin promover ningún `conditional_pass` a `pass`** porque los proxies biofísicos de entrega siguen `uncalibrated_pending_wp02`.

---

## 5. Uso del CLI (`craftbio-delivery` y `craftbio-develop --with-delivery`)

```bash
# Listar endpoints de entrega y estado de calibración
PYTHONPATH=python python3 -m craftbio_delivery registry

# Evaluar y optimizar una formulación LNP (solo descriptor)
PYTHONPATH=python python3 -m craftbio_delivery lnp --target FGF21 --indication MASLD --payload-type mrna --payload-nt 732 --tissue liver --optimize

# Evaluar un conjugado GalNAc triantenario hepático
PYTHONPATH=python python3 -m craftbio_delivery conjugate --target PNPLA3 --indication MASLD --modality sirna_galnac --conjugate-class galnac --valency 3 --tissue liver

# Selección gobernada de vectores existentes (cualquier flag de ingeniería devuelve exit code 2)
PYTHONPATH=python python3 -m craftbio_delivery vector --target FGF21 --indication MASLD --tissue liver --cassette-bp 1850

# Triaje Gate G4 integrado con WP-06 desde craftbio-develop
PYTHONPATH=python python3 -m craftbio_develop assess --candidates design/wp05/pilots/mrna_fgf21_masld/candidates_wp01.json --with-delivery

# Reevaluar los 5 pilotos WP-03/WP-05 con antes/después, handoff WP-07/WP-08 y ledgers
PYTHONPATH=python python3 -m craftbio_delivery reevaluate-pilots
```

---

## 6. Guía de handoff a WP-07 (PK/PD) y WP-08 (CMC) y limitaciones

Cada piloto en `delivery/wp06/pilots/<slug>/` incluye `handoff_wp07_wp08.json` y `handoff_wp07_wp08.md` con:
- **`wp07_pbpk_pd_inputs`:** `payload_mw_kda`, `apparent_pka`, `np_ratio`, `predicted_size_nm`, `albumin_binding_flag`, `hepatic_asgpr_uptake_class`, `endosomal_escape_class`, `renal_filtration_risk_class`, `repeat_dosing_feasible`, `target_tissue` y `evidence_tier="uncalibrated_pending_wp02"`.
- **`wp08_cmc_preliminary_spec`:** clase de fabricación, CQAs preliminares (DLS/PDI, RiboGreen EE%, pureza HPLC-MS, `rcAAV` ausente, endotoxinas `<5 EU/kg`) y decisiones abiertas de escalado (`descriptor_only=True`, `no_purchasing_or_wet_execution=True`).

### Limitaciones explícitas y requisitos para WP-07
1. **Sin calibración empírica WP-02 de entrega:** no existen datasets etiquetados públicos montados de DLS/EE%/transfección LNP ni de captación GalNAc/AAV en el entorno; se necesitan datasets versionados con splits anti-leakage por estructura lipídica/conjugado para calibrar en `craftbio-bench`.
2. **Barreras biológicas no resueltas in silico:** escape endosomal citosólico (<1–5%), tropismo LNP extrahepático a páncreas/tumor sólido, inmunogenicidad anti-PEG/CARPA, títulos individuales de NAb anti-AAV y entrada nuclear de pDNA en hepatocitos post-mitóticos requieren medición experimental (G7).
3. **Para WP-07 (PK/PD, biodistribución y traducción):** construir modelos mecanicistas de exposición-respuesta / PBPK / TMDD por modalidad (semivida plasmática, unión a albúmina, reciclaje ASGPR, vida media de RISC/ARNm/proteína, escalado alométrico entre especies y ventanas de dosis) consumiendo `handoff_wp07_wp08.json`, manteniendo estricta separación entre predicción (`uncalibrated_pending_wp02`) y medida experimental/clínica local anonimizada.
