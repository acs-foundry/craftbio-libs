"""WP-08 CMC Production Route Comparator & Stoichiometric Mass/Yield Estimator (Descriptor-Only).

Covers all six manufacturing route classes:
1. `spps_fmoc_peptide` (linear, cyclic, N-methylated, D-amino, stapled, lipopeptide)
2. `phosphoramidite_oligo` (siRNA-GalNAc, siRNA, ASO gapmer/SSO, PEGylated aptamer)
3. `ivt_rna_construct` (mRNA linear, circRNA PIE, saRNA)
4. `lnp_microfluidic_formulation` (paired downstream unit op for LNP payloads)
5. `governed_vector_production` (existing non-replicating AAV serotypes or CpG-depleted pDNA)
6. `recombinant_expression` (comparator route for canonical peptides/miniproteins where feasible)

Strict Evidence Separation:
- `computed`: exact multi-step overall yield from declared step efficiencies, net annual API mass
  for cohort size, gross starting-material mass (`net / yield`), exact total lipid mass (`API * w/w`).
- `assumption` / `literature`: step efficiencies, purification recoveries, impurity ratings, and
  order-of-magnitude USD cost ranges (reference year 2026; explicitly NOT real commercial quotes).
"""

from __future__ import annotations

import math
from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex

COST_REFERENCE_YEAR = 2026
COST_CURRENCY = "USD"
COST_DISCLAIMER = (
    "In silico order-of-magnitude CMC cost range (USD 2026 assumption/literature reference); "
    "NOT a commercial CDMO quotation or procurement offer."
)


def _estimate_monomer_count(sequence_or_structure: str, modality: str) -> int:
    seq = sequence_or_structure.strip()
    if "PEPTIDE1{" in seq:
        inner = seq.split("PEPTIDE1{", 1)[1].split("}", 1)[0]
        toks = [t for t in inner.split(".") if t and t not in ("[am]", "[ac]")]
        return max(5, len(toks))
    return max(5, len([c for c in seq if c.isalpha()]))


def _route_record(
    *,
    route_id: str,
    route_name: str,
    applicable: bool,
    applicability_reason: str,
    unit_steps: list[str],
    step_yields: list[dict[str, Any]],
    overall_yield: float,
    net_api_g_year_100pts: float,
    gross_input_g_year_100pts: float,
    lipid_total_g_year_100pts: float | None,
    critical_impurities: list[str],
    cost_usd_min: float,
    cost_usd_base: float,
    cost_usd_high: float,
    bottlenecks: list[str],
    scalability: str,
    risks: list[str],
    parameter_sources: str,
) -> dict[str, Any]:
    return {
        "route_id": route_id,
        "route_name": route_name,
        "applicable": applicable,
        "applicability_reason": applicability_reason,
        "unit_steps": unit_steps,
        "step_yields_assumptions": step_yields,
        "computed_mass_balance": {
            "evidence_type": "computed",
            "overall_yield_fraction": round(overall_yield, 5),
            "overall_yield_pct": round(overall_yield * 100.0, 2),
            "net_api_g_year_cohort_100": round(net_api_g_year_100pts, 4),
            "gross_starting_api_equiv_g_year_cohort_100": round(gross_input_g_year_100pts, 4),
            "lipid_total_g_year_cohort_100": (
                round(lipid_total_g_year_100pts, 4) if lipid_total_g_year_100pts is not None else None
            ),
            "equations": {
                "overall_yield": "prod(step_yield_i)",
                "gross_input_g": "net_api_g / overall_yield",
                "lipid_total_g": "net_api_g * lipid_to_payload_ww / lnp_recovery",
            },
        },
        "critical_impurities": critical_impurities,
        "cost_estimate_descriptor": {
            "evidence_type": "assumption",
            "calibration_status": "uncalibrated_pending_wp02",
            "currency": COST_CURRENCY,
            "reference_year": COST_REFERENCE_YEAR,
            "cohort_basis": "Preclinical tox + 100-patient Phase-1 annual API supply (order of magnitude)",
            "min_usd": round(cost_usd_min, 0),
            "base_usd": round(cost_usd_base, 0),
            "high_usd": round(cost_usd_high, 0),
            "disclaimer": COST_DISCLAIMER,
        },
        "bottlenecks": bottlenecks,
        "scalability": scalability,
        "risks": risks,
        "parameter_sources": parameter_sources,
    }


def compare_production_routes(
    *,
    target: str,
    indication: str,
    modality: str,
    sequence_or_structure: str,
    modifications_summary: str = "",
    annual_api_mg_per_patient: float = 500.0,
    cohort_patients: int = 100,
    lipid_to_payload_ww: float | None = None,
    cassette_bp: int | None = None,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Compare CMC production routes for a candidate with exact mass balance & labeled assumptions."""
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    if annual_api_mg_per_patient < 0.0 or cohort_patients < 1:
        raise ValueError("annual_api_mg_per_patient >= 0 and cohort_patients >= 1 required")

    n_units = _estimate_monomer_count(sequence_or_structure, modality)
    net_g = max(0.05, (annual_api_mg_per_patient * cohort_patients) / 1000.0)
    mod_low = modifications_summary.lower()
    routes: list[dict[str, Any]] = []

    # ---- PEPTIDE ROUTES (SPPS vs Recombinant comparator) ----
    if modality.startswith("peptide_") or modality == "miniprotein":
        is_non_canonical = modality in (
            "peptide_cyclic",
            "peptide_n_methylated",
            "peptide_d_amino",
            "peptide_stapled",
            "peptide_nrp",
            "peptide_lipopeptide",
            "peptide_conjugate",
        ) or any(tok in sequence_or_structure for tok in ("[Aib]", "[me", "[d", "cyclo", "PEPTIDE1{"))
        per_step_eff = 0.955 if modality in ("peptide_n_methylated", "peptide_stapled") else (0.975 if is_non_canonical else 0.985)
        chain_yield = math.pow(per_step_eff, max(1, n_units - 1))
        cycl_or_lip_yield = 0.72 if modality in ("peptide_cyclic", "peptide_stapled", "peptide_lipopeptide") else 0.95
        hplc_yield = 0.58
        salt_lyo_yield = 0.90
        ov_spps = max(0.02, chain_yield * cycl_or_lip_yield * hplc_yield * salt_lyo_yield)
        gross_spps = net_g / ov_spps
        c_base = 85_000.0 + gross_spps * (220.0 if is_non_canonical else 120.0)
        routes.append(
            _route_record(
                route_id="spps_fmoc_peptide",
                route_name="Fmoc Solid-Phase Peptide Synthesis (SPPS) + RP-HPLC + Acetate Counterion Exchange",
                applicable=n_units <= 50,
                applicability_reason=(
                    f"Standard Fmoc-SPPS feasible for {n_units}-mer peptide (supports Aib, D-aa, N-Me, cyclization, C16/C18 acylation)."
                    if n_units <= 50
                    else f"Length ({n_units} aa) exceeds typical linear SPPS yield sweet spot (<=50 aa); fragment condensation or recombinant required."
                ),
                unit_steps=[
                    "Resin loading & iterative Fmoc deprotection / amino-acid coupling",
                    "On-resin or solution-phase cyclization / fatty-acid acylation (if applicable)",
                    "Acidolytic cleavage & global side-chain deprotection",
                    "Preparative RP-HPLC purification (deletion & epimer removal)",
                    "TFA-to-acetate counterion exchange & lyophilization",
                ],
                step_yields=[
                    {"step": f"chain_assembly ({n_units} aa @ {per_step_eff:.3f}/step)", "yield": round(chain_yield, 4), "evidence_type": "computed_from_assumption"},
                    {"step": "cyclization_or_acylation", "yield": cycl_or_lip_yield, "evidence_type": "assumption"},
                    {"step": "prep_rp_hplc_purification", "yield": hplc_yield, "evidence_type": "assumption"},
                    {"step": "counterion_exchange_lyophilization", "yield": salt_lyo_yield, "evidence_type": "assumption"},
                ],
                overall_yield=ov_spps,
                net_api_g_year_100pts=net_g,
                gross_input_g_year_100pts=gross_spps,
                lipid_total_g_year_100pts=None,
                critical_impurities=[
                    "n-1 deletion peptides & truncated sequences",
                    "D/L racemization / epimerization (especially His/Cys/C-term)",
                    "Residual trifluoroacetate (TFA) counterion",
                    "Residual DMF / NMP / piperidine solvents (ICH Q3C)",
                    "Aspartimide / deamidation / Met-Trp oxidation products",
                ],
                cost_usd_min=c_base * 0.65,
                cost_usd_base=c_base,
                cost_usd_high=c_base * 1.65,
                bottlenecks=[
                    "High Process Mass Intensity (PMI ~2000-5000 kg solvent/kg API) in DMF/acetonitrile",
                    "Steric hindrance on N-methyl / Aib couplings requiring double-coupling monitoring",
                ],
                scalability="High to multi-kg GMP (standard peptide CDMO infrastructure; green-solvent shift ongoing)",
                risks=[
                    "Hydrophobic lipopeptides can gel or foul RP-HPLC columns",
                    "TFA carryover causes cellular toxicity if counterion exchange is incomplete",
                ],
                parameter_sources="Isidro-Llobet et al., J Org Chem 2019; Bray, Nat Rev Drug Discov 2003; WP-08 assumptions",
            )
        )

        # Recombinant comparator route (applicable ONLY if canonical L-aa sequence without non-canonical monomers)
        rec_applicable = not is_non_canonical
        ov_rec = 0.28
        gross_rec = net_g / ov_rec
        rec_base = 240_000.0 + gross_rec * 45.0
        routes.append(
            _route_record(
                route_id="recombinant_expression",
                route_name="Recombinant Microbial/Yeast Expression (E. coli / Pichia) + Enzymatic Cleavage + HPLC",
                applicable=rec_applicable,
                applicability_reason=(
                    "Feasible for canonical L-amino-acid sequence (lower PMI at multi-kg scale, higher upfront cell-bank/process dev)."
                    if rec_applicable
                    else "NOT applicable directly: sequence contains non-canonical D-aa / N-Me / Aib / macrocycle / synthetic lipid acylation incompatible with standard ribosomal translation (requires semi-synthesis)."
                ),
                unit_steps=[
                    "Expression strain MCB/WCB fermentation (E. coli or Pichia pastoris)",
                    "Cell harvest, lysis / secretion capture & tag cleavage",
                    "Chromatography polishing (IEX + RP-HPLC) & ultrafiltration",
                ],
                step_yields=[
                    {"step": "upstream_capture_recovery", "yield": 0.65, "evidence_type": "assumption"},
                    {"step": "enzymatic_cleavage_and_refold", "yield": 0.72, "evidence_type": "assumption"},
                    {"step": "polishing_and_ufdf", "yield": 0.60, "evidence_type": "assumption"},
                ],
                overall_yield=ov_rec,
                net_api_g_year_100pts=net_g,
                gross_input_g_year_100pts=gross_rec,
                lipid_total_g_year_100pts=None,
                critical_impurities=[
                    "Host-cell proteins (HCP) & host-cell DNA (HCD)",
                    "Bacterial endotoxin (LAL)",
                    "N-terminal Met variants & proteolytic clips",
                ],
                cost_usd_min=rec_base * 0.7,
                cost_usd_base=rec_base,
                cost_usd_high=rec_base * 1.6,
                bottlenecks=["Upfront MCB/WCB generation & viral/endotoxin clearance validation"],
                scalability="High for canonical sequences at commercial ton/multi-kg scale (e.g. liraglutide semi-synthesis backbone)",
                risks=["Cannot directly incorporate D-amino acids, N-methylation, or hydrocarbon staples"],
                parameter_sources="Lau et al., J Med Chem 2015; standard bioprocess assumptions",
            )
        )

    # ---- OLIGONUCLEOTIDE PHOSPHORAMIDITE ROUTES (siRNA / ASO / Aptamer) ----
    elif modality in ("sirna_galnac", "sirna", "aso_gapmer", "aso_splice_switching", "aptamer", "mirna_mimic", "antagomir", "decoy_odn"):
        is_duplex = modality in ("sirna_galnac", "sirna", "mirna_mimic")
        is_galnac = modality == "sirna_galnac"
        is_apt = modality == "aptamer"
        n_cycles = n_units * (2 if is_duplex else 1)
        cyc_eff = 0.985 if not is_apt else 0.980
        synth_yield = math.pow(cyc_eff, max(1, n_units - 1))
        conj_yield = 0.78 if (is_galnac or is_apt) else 0.95
        purif_yield = 0.60
        anneal_uf_yield = 0.88 if is_duplex else 0.92
        ov_oligo = max(0.05, synth_yield * conj_yield * purif_yield * anneal_uf_yield)
        gross_oligo = net_g / ov_oligo
        c_base = 140_000.0 + gross_oligo * (310.0 if is_galnac else (280.0 if is_apt else 190.0))
        routes.append(
            _route_record(
                route_id="phosphoramidite_oligo",
                route_name=(
                    "Solid-Phase Phosphoramidite Synthesis (2'-OMe/2'-F/PS) + Triantennary GalNAc + Duplex Annealing"
                    if is_galnac
                    else (
                        "Solid-Phase Phosphoramidite Synthesis (2'-F/2'-OMe/3'-inv-dT) + 40 kDa PEGylation"
                        if is_apt
                        else "Solid-Phase Phosphoramidite Synthesis (5-10-5 2'-MOE/LNA PS Gapmer) + IEX/TFF"
                    )
                ),
                applicable=n_units <= 60,
                applicability_reason=f"Solid-phase phosphoramidite chemistry well-established for {n_units}-nt {'duplex' if is_duplex else 'single-strand'} modified oligonucleotide.",
                unit_steps=[
                    f"Automated solid-phase phosphoramidite cycles ({n_cycles} total cycles; 2'-OMe/2'-F/2'-MOE/LNA + sulfurization)",
                    "Cleavage from CPG/polymer support & base deprotection",
                    "Conjugation (triantennary GalNAc L96 or 40 kDa branched PEG, if applicable)",
                    "Anion-exchange (IEX) / IP-RP-HPLC purification & TFF desalting",
                    "Equimolar sense/antisense annealing (if duplex) & lyophilization",
                ],
                step_yields=[
                    {"step": f"phosphoramidite_assembly ({n_units} nt @ {cyc_eff:.3f}/cycle)", "yield": round(synth_yield, 4), "evidence_type": "computed_from_assumption"},
                    {"step": "conjugation_or_pegylation", "yield": conj_yield, "evidence_type": "assumption"},
                    {"step": "iex_hplc_purification", "yield": purif_yield, "evidence_type": "assumption"},
                    {"step": "annealing_tff_desalt", "yield": anneal_uf_yield, "evidence_type": "assumption"},
                ],
                overall_yield=ov_oligo,
                net_api_g_year_100pts=net_g,
                gross_input_g_year_100pts=gross_oligo,
                lipid_total_g_year_100pts=None,
                critical_impurities=[
                    "n-1 shortmers & n+1 branching impurities",
                    "P=O (phosphodiester) partial-desulfurization impurities in PS backbones",
                    "PS diastereomer mixture heterogeneity",
                    "Abasic / depurination impurities & cyanoethyl adducts",
                    "Residual acetonitrile / acrylonitrile / amine solvents (ICH Q3C)",
                    "Unconjugated free oligo or free PEG/GalNAc",
                ],
                cost_usd_min=c_base * 0.65,
                cost_usd_base=c_base,
                cost_usd_high=c_base * 1.7,
                bottlenecks=[
                    "Modified phosphoramidite & GalNAc-L96 / 40kDa-PEG raw-material lead times",
                    "Acetonitrile solvent PMI & IEX chromatographic capacity at kg scale",
                ],
                scalability="High to multi-100 kg GMP (commercial inclisiran/nusinersen/pegaptanib precedent)",
                risks=[
                    "Truncated aptamers (>35 nt) suffer steep exponential yield drop",
                    "High-concentration SC PEG-aptamer/oligo viscosity requires formulation control",
                ],
                parameter_sources="Sanghvi, Curr Protoc Nucleic Acid Chem 2011; Andrews et al., Org Process Res Dev 2021",
            )
        )

    # ---- IVT RNA + LNP FORMULATION ROUTES (mRNA / circRNA / saRNA / Somatic Editing LNP) ----
    elif modality in (
        "mrna_linear",
        "circrna",
        "sarna",
        "somatic_crispr_cas9",
        "somatic_base_editing",
        "somatic_prime_editing",
        "somatic_cas12_cas13",
        "somatic_adar",
    ):
        is_circ = modality == "circrna"
        is_sarna = modality == "sarna"
        is_edit = modality.startswith("somatic_")
        ivt_y = 0.78 if not is_sarna else 0.60
        circ_or_cap_y = 0.48 if is_circ else 0.88
        dsrna_purif_y = 0.58 if not is_sarna else 0.45
        lnp_rec_y = 0.82
        ov_ivt = max(0.05, ivt_y * circ_or_cap_y * dsrna_purif_y * lnp_rec_y)
        gross_rna = net_g / ov_ivt
        ww = float(lipid_to_payload_ww or 22.91)
        lipid_g = (net_g / lnp_rec_y) * ww
        c_base = (360_000.0 if is_edit else 280_000.0) + gross_rna * 1200.0 + lipid_g * 35.0

        routes.append(
            _route_record(
                route_id="ivt_rna_plus_lnp_formulation",
                route_name=(
                    "Co-Manufactured IVT Editor mRNA + Solid-Phase sgRNA/pegRNA + Microfluidic Ionizable LNP"
                    if is_edit
                    else (
                        "Linearized pDNA -> T7 IVT -> PIE Circularization -> HPLC dsRNA Removal -> Microfluidic LNP"
                        if is_circ
                        else f"Linearized pDNA -> T7 IVT ({'saRNA replicon' if is_sarna else 'Cap1/m1Psi mRNA'}) -> dsRNA Removal -> Microfluidic LNP"
                    )
                ),
                applicable=True,
                applicability_reason=(
                    f"Standard GMP IVT + ionizable LNP platform ({'co-formulated editor mRNA + guide' if is_edit else modality}); "
                    f"lipid mass computed exactly at {ww}:1 w/w."
                ),
                unit_steps=[
                    "GMP linearized plasmid DNA template preparation & QC",
                    "T7 RNA polymerase IVT (with CleanCap AG Cap1 + m1Psi, or PIE circularization for circRNA)",
                    "DNase I digestion & oligo-dT / cellulose / RP-HPLC dsRNA removal",
                    "Synthetic sgRNA/pegRNA phosphoramidite synthesis (for somatic editing co-cargo)" if is_edit else "TFF diafiltration into acidic citrate/acetate buffer",
                    "Microfluidic LNP encapsulation (ionizable:DSPC:Chol:PEG-lipid), TFF ethanol removal & 0.22 um filtration",
                ],
                step_yields=[
                    {"step": "t7_ivt_transcription", "yield": ivt_y, "evidence_type": "assumption"},
                    {"step": "pie_circularization_or_capping", "yield": circ_or_cap_y, "evidence_type": "assumption"},
                    {"step": "dsrna_purification_tff", "yield": dsrna_purif_y, "evidence_type": "assumption"},
                    {"step": "lnp_microfluidic_encapsulation_filtration", "yield": lnp_rec_y, "evidence_type": "assumption"},
                ],
                overall_yield=ov_ivt,
                net_api_g_year_100pts=net_g,
                gross_input_g_year_100pts=gross_rna,
                lipid_total_g_year_100pts=lipid_g,
                critical_impurities=[
                    "Double-stranded RNA (dsRNA) activating MDA5/PKR/OAS",
                    "Abortive / truncated RNA transcripts & incomplete 5'-capping (5'-ppp RIG-I trigger)",
                    "Poly(A) tail length heterogeneity (or linear nicked/precursor RNA in circRNA)",
                    "Residual template pDNA, T7 RNAP, DNase I & endotoxin",
                    "Ionizable lipid oxidation/aldehyde RNA-lipid adducts & residual ethanol (ICH Q3C)",
                    "Unencapsulated free RNA & subvisible LNP aggregates",
                ],
                cost_usd_min=c_base * 0.7,
                cost_usd_base=c_base,
                cost_usd_high=c_base * 1.75,
                bottlenecks=[
                    "GMP Cap1 reagent (CleanCap AG), m1Psi NTPs & GMP ionizable lipid supply",
                    "dsRNA clearance without shear-degrading long saRNA or Cas9/PE editor mRNAs (>4.5 kb)",
                    "PIE circularization purity & separation of nicked linear RNA for circRNA",
                ],
                scalability="High for mRNA-LNP (commercial precedent); moderate/emerging for circRNA & full-length saRNA (>8 kb)",
                risks=[
                    "Aldehyde impurities in ionizable lipids form covalent RNA adducts during storage",
                    "Co-encapsulation ratio drift (editor mRNA : sgRNA/pegRNA) requires dual-assay release QC",
                ],
                parameter_sources="Rosa et al., Vaccine 2021; Schoenmaker et al., Int J Pharm 2021; EMA Comirnaty/Spikevax EPARs",
            )
        )

    # ---- GOVERNED VECTOR PRODUCTION ROUTES (Existing Non-Replicating AAV / CpG-Depleted pDNA) ----
    else:
        is_aav = modality == "viral_vector_aav"
        bp = int(cassette_bp or 2500)
        up_y = 0.65 if is_aav else 0.72
        cap_y = 0.55 if is_aav else 0.78
        pol_y = 0.48 if is_aav else 0.76  # Empty/full AEX loss in AAV vs supercoiled pDNA
        ov_vec = max(0.05, up_y * cap_y * pol_y)
        gross_vec = net_g / ov_vec
        ww = None if is_aav else float(lipid_to_payload_ww or 22.91)
        lipid_g = None if is_aav else (net_g / 0.82) * float(ww)
        c_base = 850_000.0 if is_aav else 220_000.0 + gross_vec * 320.0
        routes.append(
            _route_record(
                route_id="governed_vector_production",
                route_name=(
                    "Governed Non-Replicating Existing AAV Serotype Production (HEK293 Triple-Transfection + Affinity + AEX)"
                    if is_aav
                    else "E. coli GMP CpG-Depleted Plasmid/Minicircle Fermentation + Microfluidic LNP Encapsulation"
                ),
                applicable=(bp <= 4700) if is_aav else (bp <= 8000),
                applicability_reason=(
                    f"Existing non-replicating vector descriptor ({bp} bp); strictly governed somatic delivery without replication/tropism modification."
                ),
                unit_steps=(
                    [
                        "Suspension HEK293 triple-transfection (Rep/Cap wild-type serotype + Helper + ITR transgene)",
                        "Cell lysis, nuclease (Benzonase) host-DNA digestion & clarification",
                        "Affinity capture chromatography (AAVX/POROS)",
                        "Anion-exchange (AEX) empty-vs-full capsid enrichment & TFF formulation",
                        "0.22 um sterile filtration & mandatory rcAAV absence release QC",
                    ]
                    if is_aav
                    else [
                        "E. coli antibiotic-free minicircle / CpG-depleted plasmid fermentation",
                        "Alkaline lysis, flocculation, RNA/endotoxin removal & hydrophobic/AEX purification",
                        "Supercoiled isoform enrichment (>=90% CCC) & TFF buffer exchange",
                        "Microfluidic LNP encapsulation & 0.22 um sterile filtration",
                    ]
                ),
                step_yields=[
                    {"step": "upstream_harvest_clarification", "yield": up_y, "evidence_type": "assumption"},
                    {"step": "capture_purification", "yield": cap_y, "evidence_type": "assumption"},
                    {"step": "full_capsid_or_supercoiled_polish", "yield": pol_y, "evidence_type": "assumption"},
                ],
                overall_yield=ov_vec,
                net_api_g_year_100pts=net_g,
                gross_input_g_year_100pts=gross_vec,
                lipid_total_g_year_100pts=lipid_g,
                critical_impurities=(
                    [
                        "Empty & partially filled capsids",
                        "Replication-competent AAV (rcAAV) — mandatory absence biosafety release",
                        "Residual plasmid DNA, host-cell DNA (HEK293) & host-cell proteins",
                        "Capsid aggregates & endotoxin (LAL)",
                    ]
                    if is_aav
                    else [
                        "Open-circular / linear / concatemeric non-supercoiled pDNA isoforms",
                        "Bacterial genomic DNA, RNA, host proteins & LPS endotoxin",
                        "Unmethylated CpG islands (TLR9 trigger) & LNP residual ethanol",
                    ]
                ),
                cost_usd_min=c_base * 0.7,
                cost_usd_base=c_base,
                cost_usd_high=c_base * 1.9,
                bottlenecks=(
                    ["GMP triple-plasmid supply, AEX empty/full resolution & 2000L bioreactor COGs"]
                    if is_aav
                    else ["Minicircle recombination efficiency & supercoiled DNA shear sensitivity during LNP mixing"]
                ),
                scalability="Moderate/high capital intensity for AAV; high scalability for non-viral pDNA-LNP",
                risks=(
                    ["Empty capsid load increases clinical complement/hepatotoxicity risk"]
                    if is_aav
                    else ["Low non-dividing nuclear entry efficiency limits clinical dose efficiency"]
                ),
                parameter_sources="Wang et al., Nat Rev Drug Discov 2019; FDA Gene Therapy CMC Guidance 2020; Hardee Genes 2017",
            )
        )

    applicable_routes = [r for r in routes if r["applicable"]]
    applicable_routes.sort(key=lambda r: (r["cost_estimate_descriptor"]["base_usd"], -r["computed_mass_balance"]["overall_yield_fraction"]))
    selected = applicable_routes[0] if applicable_routes else routes[0]

    out = {
        "schema_version": "craftbio-wp08-route-comparison/1.0",
        "descriptor_only": True,
        "no_purchasing_or_wet_execution": True,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "monomer_or_nt_count": n_units,
        "annual_api_mg_per_patient": annual_api_mg_per_patient,
        "cohort_patients": cohort_patients,
        "selected_route_id": selected["route_id"],
        "selected_route_applicable": selected["applicable"],
        "routes_compared": routes,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    out["comparison_sha256"] = canonical_sha256_hex(out)
    return out
