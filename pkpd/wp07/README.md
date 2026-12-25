# WP-07 — PK/PD, Biodistribución, Escalado Interespecie y Gate G6

> **Ámbito e invariantes:** Exclusivamente in silico para terapéuticas humanas en **diabetes**, **MASLD** y **cáncer** sobre las 47 dianas de la allowlist WP-01 (`schemas/pnt/v1/human_target_allowlist.json`). Solo descriptores/PNT: **sin compras, sin recetas húmedas, sin envíos ni prescripción clínica**. **AdmetCraft** está bloqueado de forma dura en PK de péptidos (fallo confirmado en WP-02) y restringido a fragmentos pequeño-moleculares/lipídicos dentro de su AD. La ingesta local compatible con `omics-analyst` bloquea rutas privadas y cualquier columna o patrón PII.

---

## 1. Inventario de capacidades reutilizadas vs. ampliadas en WP-07

| Componente de la suite | Qué existía antes de WP-07 | Estado de calibración | Uso / extensión en WP-07 |
| :--- | :--- | :--- | :--- |
| `BiomolCraft` (`bio-adc/biopk.rs`) | Simulador RK4 Minimal-PBPK + FcRn + QSS TMDD para anticuerpos/VHH/ADC (no cubre péptidos, siRNA-GalNAc, ASO, mRNA-LNP, edición ni AAV). | Parámetros de literatura de mAb | WP-07 alinea la ecuación QSS TMDD (`_qss_free`) y extiende a PBPK fisiológico de 7 compartimentos para todas las modalidades peptídicas y de ácidos nucleicos. |
| `AdmetCraft` (`admetcraft-cli 1.4.0`) | QSAR TDC (32 endpoints, cobertura conformal 92.7% en moléculas pequeñas) + `pk-dose` IVIVE. **Falló en péptidos en WP-02** (MAE `1.029`, $\rho=-0.143$, CI90 `50%`). | Calibrado solo en moléculas pequeñas; **EXCLUIDO en péptidos** | `craftbio_pkpd.admet_adapter` bloquea cualquier llamada sobre péptidos (`ExcludedModelError`) y solo evalúa componentes pequeño-moleculares/lipídicos/linkers dentro de su AD. |
| `omics-analyst` (`la_pk_nca` / `la_dose_response` v0.1.0) | Módulos locales (`experimental`) de PK NCA trapezoidal y ajuste 4PL IC50/EC50. | Experimental (datos medidos locales) | `craftbio_pkpd.omics_bridge` implementa el puente local anonimizado compatible (trapezoidal NCA + 4PL empírico), con `PrivacyViolationError` ante rutas privadas o PII, etiquetando salidas `evidence_type="measured"`. |
| `craftbio-delivery` (WP-06) | `handoff_wp07_wp08.json` (`wp07_pbpk_pd_inputs`) y evaluaciones G4 de los 5 pilotos. | Proxies biofísicos `uncalibrated_pending_wp02` | `craftbio_pkpd.gate_g6` consume directamente `wp07_pbpk_pd_inputs`, hereda la trazabilidad `handoff_sha256` y mantiene el bloqueo a `pass` incondicional en G6. |

---

## 2. Ecuaciones, compartimentos, parámetros y supuestos

### 2.1 PBPK fisiológico humano (70 kg) con conservación exacta de masa (`python/craftbio_pkpd/pbpk.py`)
Compartimentos (Davies & Morris *Pharm Res* 1993; Brown *Toxicol Ind Health* 1997):
- `depot_sc` (absorción $F_{\text{SC}}, k_a$), `plasma` ($3.12\text{ L}$), `liver` ($1.69\text{ L}$), `pancreas` ($0.14\text{ L}$), `tumor` ($0.05\text{ L}$), `kidney` ($0.31\text{ L}$, $\text{GFR}=7.5\text{ L/h}$), `peripheral` ($11.5\text{ L}$), más acumulador `eliminated_cumulative` y pérdida no absorbida SC.
- **Conservación de masa (`evidence_type="computed"`):**
  $$M_{\text{in}}(t) = A_{\text{depot}}(t) + \sum_{c} A_c(t) + A_{\text{elim}}(t) + A_{\text{unabs}}(t), \qquad \max \frac{|M_{\text{accounted}} - M_{\text{in}}|}{M_{\text{in}}} < 10^{-6}$$
- **Integrador:** RK4 determinista en 2 fases (paso fino en las primeras 72 h post-dosis + paso estabilizado en la cola multi-mes) y actualización exponencial exacta en los estados PD lentos.

### 2.2 Mecanismos PD y duración por modalidad (`evidence_type="predicted"` / `"assumption"`)
- **Péptidos y lipopéptidos:** $CL_{\text{renal}} = \text{GFR} \cdot f_u \cdot \theta(\text{MW}_{\text{eff}})$ (complejo reversible con albúmina $\sim 68\text{ kDa}$, $f_u \approx 0.012$ en lipopéptidos vs. $f_u = 0.85$ en lineales libres y $f_u = 0.14$ en macrociclos bRo5) + $CL_{\text{prot}}$ acoplado a WP-04 + ocupación QSS TMDD (`RO%`).
- **siRNA-GalNAc:** captación hepática saturable ASGPR Michaelis-Menten ($V_{\max}, K_m$) + escape endosomal explícito ($f_{\text{esc}} = 1.5\%$, cuello de botella no calibrado) + carga/decaimiento Ago2-RISC ($t_{1/2,\text{RISC}} \approx 28\text{ d}$).
- **ASO gapmer:** alta unión a proteínas plasmáticas ($f_u = 0.08$), partición hígado ($K_p=6.5$) y corteza renal ($K_p=9.5$), retención tisular ($t_{1/2} \approx 18\text{ d}$).
- **LNP-mRNA / circRNA / saRNA:** aclaramiento LNP ApoE-LDLR, liberación endosomal, traducción $M_{\text{cyto}} \to P$ diferenciando vida media de ARNm (`18 h` lineal, `66 h` circRNA, `120 h` saRNA) y arresto traduccional PKR/eIF4E en ARN sin cap/no modificado.
- **Edición somática (`somatic_only=True`):** exposición transitoria del editor LNP ($t_{1/2} \sim 14\text{ h}$) generando fracción alélica editada persistente con recambio hepatocitario lento ($t_{1/2} \approx 300\text{ d}$).
- **Aptámeros y vectores gobernados:** aptámeros PEG 40 kDa (escudo glomerular, QSS TMDD extracelular) frente a desnudos ($t_{1/2} \approx 0.22\text{ h}$); vectores existentes no replicativos (guardrails WP-06) con persistencia episomal AAV vs. barrera de entrada nuclear pDNA.
- **Exposición-respuesta (Hill Emax):** $E(C) = E_0 + E_{\max}\frac{C^n}{EC_{50}^n + C^n}$.
- **Escalado interespecie y sensibilidad (`python/craftbio_pkpd/scaling_sensitivity.py`):** $CL_{\text{sp}} = CL_{\text{human}}(W_{\text{sp}}/70)^{b_{CL}}$ con exponentes por modalidad (`0.75–0.90`, sensibilidad $\pm 0.10$), selección de especie primaria (`cynomolgus_monkey` para lipopéptidos/GalNAc/LNP/edición/AAV; `rat` para péptidos no acilados) y análisis OAT (`0.5×`–`2.0×` en $CL$, $f_{\text{esc}}$, $EC_{50}$) generando bandas `[P5, P50, P95]`.

---

## 3. Calibración y validación en `craftbio-bench` (`pkpd/wp07/calibration/`)

Datasets versionados con splits anti-leakage (`zero_leakage_verified=True`):
1. `benchmarks/wp02/datasets/peptides_halflife_regression_v1.jsonl` (`n=12`, SHA-256 `515f63de...`, split `scaffold_and_kmer_jaccard_cluster`).
2. `pkpd/wp07/datasets/pk_modality_literature_anchors_v1.jsonl` (`n=14`, SHA-256 `92f869aa...`, manifiesto `pkpd/wp07/datasets/manifest.json`, split `gene_and_seed_cluster`; etiquetas FDA/EMA y literatura pública + 3 fixtures sintéticos, cero PII).

| Track (`craftbio-bench` held-out test) | MAE `log10(h)` | RMSE `log10(h)` | Spearman $\rho$ | Cobertura CI90 | Abstención | Estado |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| *Referencia WP-02:* `AdmetCraft` en péptidos | `1.029` | — | `-0.143` | `50.0%` | `0%` (fallo AD) | **EXCLUIDO** |
| **WP-07 PBPK** en `peptides_halflife_regression_v1` (`n_test=8`) | **`0.321`** (`IC95 [0.142, 0.501]`) | **`0.419`** | **`0.970`** | **`87.5%`** | `0.0%` | Condicional (`n` pequeño) |
| **WP-07 PBPK** en `pk_modality_literature_anchors_v1` (`n_test=8`) | **`0.365`** (`IC95 [0.133, 0.642]`) | **`0.543`** | **`1.000`** | **`75.0%`** | `0.0%` | Condicional (`n` pequeño) |

> **Endpoints declarados explícitamente `uncalibrated_pending_wp02` (sin métricas inventadas):** `EC50`/`IC50` y margen terapéutico por candidato, escape endosomal citosólico ($f_{\text{esc}}$), biodistribución tisular humana ($K_p$) e inmunogenicidad clínica (ADA/CARPA/NAb). Ledger de calibración: `pkpd/wp07/calibration/calibration_ledger.jsonl` (verificado Python = Rust, `chain=bcfc050f1065...`).

---

## 4. Reevaluación Gate G6 de los 5 pilotos existentes (`pkpd/wp07/pilots/`)

Todos los pilotos consumen el `handoff_wp07_wp08.json` de WP-06 y emiten `pkpd_dossiers.json`, `g6_pkpd_matrix.csv`, `pkpd_report.md`, `handoff_wp08_cmc.json` y `g6_pkpd_ledger.jsonl` (verificados con paridad exacta Python/Rust):

| Piloto (`n`) | G4 (WP-06) | G6 (WP-07) | Hallazgo discriminativo WP-07 | Ledger G6 SHA-256 (Python = Rust) |
| :--- | :--- | :--- | :--- | :--- |
| `peptide_glp1r_diabetes` (16) | `cond_pass` (`0/14/2`) | `cond_pass` (`0/9/7`) | 5 péptidos lineales de aclaramiento rápido ($t_{1/2}\approx 0.25\text{ h}$, valle `0%`) fallan G6; lipopéptidos (`81.6 h`, valle `83.7%` QW) lideran | `76b3691ef0ed...` (`entries=34, neg=14, gates=17`) |
| `nucleic_pnpla3_masld` (12) | `cond_pass` (`0/12/0`) | `cond_pass` (`0/12/0`) | GalNAc-siRNA ($K_p=28\times$, RISC `90.8%` Q3M), ASO (`87.1%` Q2W), Cas9 (`39.8%` d180) vs PE (`19.8%` d180) | `d54b70588d9a...` (`entries=26, neg=0, gates=13`) |
| `mrna_fgf21_masld` (4) | `cond_pass` (`0/3/1`) | `cond_pass` (`0/3/1`) | Durabilidad Q2W: `saRNA` (`94.9%`) $\approx$ `circRNA` (`94.7%`) $>$ `mRNA` lineal (`74.0%`); control sin cap falla G6 | `d08e9076f9e1...` (`entries=10, neg=2, gates=5`) |
| `somatic_editing_pnpla3_masld` (9) | `cond_pass` (`0/8/1`) | `cond_pass` (`0/8/1`) | Edición hepática persistente a 180 d (dosis única IV); control off-target retenido como `fail` | `fb0e199cc9c4...` (`entries=20, neg=2, gates=10`) |
| `aptamer_vegfa_diabetes` (6) | `cond_pass` (`0/3/3`) | `cond_pass` (`0/3/3`) | Aptámeros PEG-40k ($t_{1/2}=17.2\text{ h}$) vs desnudo ($0.22\text{ h}$, `fail`) y LNP-pDNA páncreas ($K_p=0.14\times$, `0.13%` PD, `fail`) | `2e59fed089e4...` (`entries=14, neg=6, gates=7`) |

---

## 5. Uso del CLI (`craftbio-pkpd`)

```bash
# PBPK 7 compartimentos + PD con auditoría de conservación de masa
PYTHONPATH=python python3 -m craftbio_pkpd pbpk --target PNPLA3 --indication MASLD --modality sirna_galnac --tissue liver

# Escalado interespecie + sensibilidad OAT
PYTHONPATH=python python3 -m craftbio_pkpd scale --target GLP1R --indication diabetes --modality peptide_lipopeptide --tissue pancreas --human-cl 0.04 --human-vd 6.5 --human-dose-mg 1.0 --with-sensitivity

# Evaluar un componente pequeño-molecular/lipídico con AdmetCraft (role=peptide_pk -> exit code 2)
PYTHONPATH=python python3 -m craftbio_pkpd admet-component --name C18_diacid --smiles "O=C(O)CCCCCCCCCCCCCCCCC(=O)O" --role lipid_tail --parent-modality peptide_lipopeptide

# Ingesta local anonimizada compatible con omics-analyst la_pk_nca (rutas privadas / PII -> exit code 2)
PYTHONPATH=python python3 -m craftbio_pkpd ingest-nca --file tabla_anonimizada.csv --dose-mg-kg 1.0

# Ejecutar calibración + Gate G6 sobre los 5 pilotos existentes
PYTHONPATH=python python3 -m craftbio_pkpd run-pilots
```

---

## 6. Limitaciones, plan de validación y siguiente paso (WP-08 CMC)

- **Limitaciones explícitas:** (1) cohortes de calibración $t_{1/2}$ pequeñas ($n=12\text{–}14$) → calibración condicional; (2) `EC50`/`IC50`, $f_{\text{esc}}$, $K_p$ tisular humano, ADA/NAb y márgenes de toxicología son supuestos `uncalibrated_pending_wp02`; (3) el PBPK agrupa subcompartimentos vascular/intersticial y no modela cirrosis MASLD avanzada; (4) `pep_mhc1_immunogenicity` sigue `not_evaluated` y el escaneo off-target usa el prototipo de 47 genes.
- **Plan de validación experimental (G7):** estabilidad en plasma humano LC-MS y $f_u$, bioensayo 4PL en células humanas primarias (`la_dose_response`), PK/PD en especie seleccionada (`cynomolgus_monkey` o `rat` según modalidad; NCA vía `la_pk_nca` local anonimizado) y disparo automático de revocación de G4/G6 si $t_{1/2}$ medido cae $>5\times$ o $f_{\text{esc}}/K_p$ cae $>3\times$.
- **Handoff a WP-08 (CMC, producción y QC):** cada piloto entrega `handoff_wp08_cmc.json` con dosis unitaria proyectada, consumo anual de API (mg/paciente/año), concentración mínima de inyección SC ($\le 1.5\text{ mL}$), requisitos de estabilidad y disparadores de falsación hacia WP-04/WP-06 (siempre `descriptor_only=True`, sin compras ni ejecución húmeda).
