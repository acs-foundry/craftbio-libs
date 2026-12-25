# WP-12 — Métodos, Ecuaciones, Fuentes, Calibración y Limitaciones

## 1. Política estricta de separación de 3 escalas energéticas/estructurales

Heredada de WP-11 (`CanonicalRnaFoldingAdapter`), WP-12 jamás mezcla numéricamente las tres escalas:

1. **`turner_2004_kcal_mol`** (`craftbio_rna.turner2004`): programación dinámica exacta de Zuker con parámetros nearest-neighbor Turner-2004 a 37 °C y 1 M NaCl (kcal/mol).
2. **`biomolcraft_inhouse_2d`** (`biomolcraft-cli 1.3.0 rna-fold`): escala propia de apilamiento 2D de BiomolCraft (límite AD 320 nt; no es Turner-2004 ni energía 3D).
3. **`coarse_grained_3d_descriptor`** (`craftbio_struct.rna_3d` + plantillas `BiomolCraft build/gbsa/anm`): coordenadas 3D geométricas coarse-grained y proxies de contacto/solvatación (no es energía libre 3D calibrada ni estructura experimental).

## 2. Ecuaciones y supuestos por módulo

### 2.1 Estructura 3D coarse-grained de ARN (`rna_3d.py`)
- **Representación:** 3 cuentas/nucleótido (`P`, `C4'`, `N9`/`N1`) en formato PDB estándar (`B-factor` = confianza heurística `0–100`).
- **Tallos A-form:** paso axial $h = 2.81\text{ \AA/pb}$, giro $\Delta\theta = 32.7^\circ/\text{pb}$, $r_{C4'} = 8.9\text{ \AA}$, $r_P = 9.8\text{ \AA}$, $r_{\text{base}} = 4.2\text{ \AA}$, hebra antiparalela desplazada $150^\circ$.
- **Horquillas (hairpin loops):** arco semicircular 3D en $+Z$ con altura $H = \max(4.2, 1.35 \cdot L_{\text{loop}})\text{ \AA}$.
- **Cuádruplex de guanina (G4):** cuartetos planos Hoogsteen apilados con paso $3.40\text{ \AA}$, simetría $C_4$ ($r_{C4'} = 7.4\text{ \AA}$, $r_P = 8.6\text{ \AA}$) y lazos externos.
- **Relajación estérica determinista:** hasta 8 iteraciones de repulsión lineal para garantizar distancia no enlazada $d(C4'_i, C4'_j) \ge 3.6\text{ \AA}$ ($|i-j| \ge 2$).
- **Dominio de aplicabilidad (AD) y abstención:** para constructos $> 320\text{ nt}$ (mRNA/circRNA/saRNA de FGF21), la predicción 3D completa se abstiene (`abstain=True`, `ad_status="out_of_domain"`) y se evalúan 3 ventanas funcionales acotadas $\le 120\text{ nt}$ (`5'UTR/Kozak`, núcleo `CDS/IRES`, `3'UTR/unión`) con `windowed_domain_proxy_only=True`.

### 2.2 Accesibilidad de sitio y energía de apertura (`accessibility.py`)
- **Energía de apertura exacta Turner-2004 ($\Delta G_{\text{open}}$, kcal/mol):** plegado Zuker restringido (`forbid_unpaired_span=(s, e)`) prohibiendo emparejamientos que toquen el intervalo $[s, e)$ mientras las regiones flanqueantes siguen libres de aparearse:
  $$\Delta G_{\text{open}}(s, e) = \max\left(0,\; \text{MFE}_{\text{restringido}}([s, e)\text{ desapareado}) - \text{MFE}_{\text{libre}}\right)$$
  Un lazo apical ya desapareado produce exactamente $\Delta G_{\text{open}} = 0.0\text{ kcal/mol}$.
- **Proxy SASA 3D:** oclusión sobre esfera de Fibonacci determinista de 24 rayos ($r_{\text{ef}} = r_{\text{cuenta}} + r_{\text{sonda}} = 3.2 + 1.4 = 4.6\text{ \AA}$) con factor $0.65$ para bases emparejadas Watson–Crick.
- **Asimetría de extremos siRNA (Ago2 RISC):** $\Delta\Delta G_{5'-3'} = \Delta G_{5',4\text{pb}} - \Delta G_{3',4\text{pb}}$ en kcal/mol Turner-2004 ($\ge 0$ favorece carga de la hebra guía).
- **Cruce genómico GRCh38:** reutiliza `discovery/wp03/catalogs/nucleic_grch38_catalog_v1.jsonl` (coordenadas, SNPs como `rs738409` en `PNPLA3`, distancia a sitios de empalme y sitios miRNA).

### 2.3 Complejos y dinámica elástica proxy (`complexes.py`)
- **Complejos:** reglas geométricas/termodinámicas por modalidad (R-loop guía–Cas9/BE/PE con `somatic_only=True`, Ago2–RISC, RNase H1–ASO, aptámero–VEGFA, ARN–LNP/ribosoma 43S, péptido–GLP1R, descriptor de superficie de vector existente no replicativo).
- **Co-folding externo (`Boltz-2` / `Chai-1` vía `dockcraft-cli co-fold`):** verificado ausente mediante `--check-env` → devuelto como **stub explícito (`is_stub=True`)** con `predicted_iptm=None`, `predicted_plddt=None`, `predicted_delta_g_kcal_mol=None`.
- **Dinámica/flexibilidad proxy (GNM):** grado de contacto $k_i$ a corte $13.0\text{ \AA}$ sobre nodos `C4'`/`Cα`, fluctuación cuadrática media proxy $\text{MSF}_i \propto (k_i + 1)^{-1}$, índice de rigidez normalizado con banda de sensibilidad $\pm 20\%$ y contraste opcional con modos normales `biomolcraft-cli anm`. Declarado explícitamente `replaces_atomistic_md=False`.

### 2.4 Membranas y endosomas (`membranes.py`)
- **Protonación endosomal LNP (Henderson–Hasselbalch exacta, `evidence_type="computed"`):**
  $$f_{\text{prot}}(\text{pH}) = \frac{1}{1 + 10^{\text{pH} - \text{p}K_a^{\text{app}}}}, \qquad \Delta f_{\text{prot}} = f_{\text{prot}}(5.5) - f_{\text{prot}}(7.4)$$
- **Índice de disrupción de membrana $H_{II}$ (`MDI`, `evidence_type="predicted"`, `uncalibrated_pending_wp02`):**
  $$\text{MDI} = \text{clip}_{[0.05, 0.95]}\!\left(0.55\,\Delta f_{\text{prot}} + 0.20\,\min(1, \tfrac{\%\text{ion}}{50})\,\text{clip}_{[0.35,1]}(\tfrac{N/P}{6}) + B_{\text{helper}} + B_{\text{sterol}} - P_{\text{PEG}}\right)$$
  **Nunca reclama `f_esc` calibrado** (`claims_calibrated_f_esc=False`). Se abstiene (`abstain=True`) si falta `pKa`, `N/P` o fracción molar ionizable.
- **Péptidos/lipopéptidos–membrana (Eisenberg 1982, `evidence_type="computed"`):** hidrofobicidad media $\langle H \rangle$ y momento hidrofóbico helicoidal $\alpha$ ($\delta = 100^\circ$):
  $$\mu_H = \frac{1}{N}\sqrt{\left(\sum_{k=0}^{N-1} H_k \sin(k\delta)\right)^2 + \left(\sum_{k=0}^{N-1} H_k \cos(k\delta)\right)^2}$$
- **Vectores AAV/pDNA:** únicamente tabla curada de serotipos existentes no replicativos de WP-06; cualquier intento de alterar tropismo, replicación o cápside se bloquea (`VectorGovernanceError`).

## 3. Fuentes y licencias

| Recurso / Herramienta | Versión | Licencia | Rol en WP-12 |
| :--- | :--- | :--- | :--- |
| Mathews et al., *PNAS* 2004; NNDB 2010 | Turner-2004 | Parámetros públicos académicos | `craftbio_rna.turner2004` (kcal/mol exacto) |
| Eisenberg et al., *Nature* 1982 (299:371–374) | Consenso 1982 | Literatura pública | Momento hidrofóbico $\mu_H$ en péptidos |
| Sabnis 2018 / Jayaraman 2012 / Kulkarni 2018 / Patel 2020 | Catálogo WP-06 | Literatura pública | Parámetros $\text{p}K_a^{\text{app}}$, lípidos helper/PEG/esteroles |
| `biomolcraft-cli` | 1.3.0 | MIT OR Apache-2.0 (repo privado, CLI solo lectura) | Auditoría 2D, plantilla hélice/GBSA, ANM |
| `dockcraft-cli` | 1.1.0 | MIT OR Apache-2.0 | Verificación `--check-env` de co-fold (stub) |
| `craftbio-libs` (`craftbio_pnt`..`craftbio_struct`) | 1.0.0 | MIT OR Apache-2.0 | Orquestación, contrato v1, ledger Python/Rust |

## 4. Tabla de límites y estado de calibración

| Dimensión | Límite real confirmado | Estado de calibración | Mitigación en WP-12 |
| :--- | :--- | :--- | :--- |
| Pseudoknots (p. ej. `tevopreQ1`) | No modelados en Turner-2004 ni en CG-3D | `uncalibrated_pending_wp02` | Flag explícito en AD + G5 capado a `conditional_pass` |
| Coordinación terciaria $\text{Mg}^{2+}/\text{K}^+$ | No modelada explícitamente (solo geometría G4/A-form) | `uncalibrated_pending_wp02` | Declarado en `limitations` y `uncertainty` |
| Químicas modificadas (`m1Ψ`, `2'-OMe`, `2'-F`, `2'-MOE`, `LNA`, `PS`, `Aib`, D-aa, N-Me) | Sin parámetros $\Delta G$ ni rotámeros no canónicos | `uncalibrated_pending_wp02` | `ad_status="borderline"` + penalización de confianza |
| Longitud de ARN $> 320\text{ nt}$ | Fuera de dominio 3D/BiomolCraft completo | `out_of_domain` | Abstención 3D completa + ventanas funcionales $\le 120\text{ nt}$ |
| Co-folding 3D (`Boltz-2` / `Chai-1`) | Pesos/binarios no instalados localmente | `connector_stub` | `is_stub=True`, métricas `null`, jamás simuladas |
| Dinámica molecular atomística (MD) | Sin MD explícito ARN-$\text{Mg}^{2+}$ ni bicapa lipídica en suite offline (`OpenMM 8.6.1` opt-in sin recetas de bicapa/ARN modificado) | `uncalibrated_pending_wp02` | Proxy GNM determinista con `replaces_atomistic_md=False` |
| Escape endosomal `f_esc` y $K_d$/$\text{IC}_{50}$ | Sin datos experimentales G7 locales | `uncalibrated_pending_wp02` | `claims_calibrated_f_esc=False`; 0 `pass` incondicional en G5 |
| Off-target genómico y MHC-I péptidos | Panel prototipo 47 genes (`full_grch38_verified=False`); `pep_mhc1_immunogenicity=not_evaluated` | Heredado WP-04/WP-11 | Preservado intacto sin simular cobertura |
