"""WP-08 Modality QC/CoA Specifications & Pending-Measurement CoA Template Generator.

Invariants:
- Non-binding target CMC specifications only (`non_binding_not_regulatory_advice=True`); every
  acceptance criterion is tagged `literature`, `assumption`, or `pending_wp09` with explicit
  reference version/date when pharmacopeial/ICH guidelines are cited.
- CoA templates NEVER simulate measured values: EVERY test entry strictly carries
  `result="pending_measurement"` and `status="pending_measurement"`.
"""

from __future__ import annotations

from typing import Any

from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex

NON_BINDING_DISCLAIMER = (
    "Target CMC analytical specifications for in silico planning only; NOT binding regulatory advice "
    "or approved clinical release specifications (regulatory alignment deferred to WP-09 / agency advice)."
)


def _spec_item(
    attribute: str,
    method: str,
    desired_spec: str,
    evidence_type: str,
    reference: str,
) -> dict[str, Any]:
    return {
        "attribute": attribute,
        "analytical_method": method,
        "desired_specification": desired_spec,
        "evidence_type": evidence_type,  # literature | assumption | pending_wp09
        "reference": reference,
    }


def build_qc_specification(
    *,
    target: str,
    indication: str,
    modality: str,
    delivery_route_class: str = "unspecified",
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Generate modality-specific QC specification table (non-binding CMC descriptor)."""
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)
    tests: list[dict[str, Any]] = [
        _spec_item(
            "Identity (intact mass & structure/modifications)",
            "HRMS / LC-MS (ESI-QTOF) + peptide mapping or oligo digestion LC-MS/MS",
            "Matches theoretical monoisotopic/average mass within +/- 20 ppm (peptide/oligo) or confirmed sequence",
            "literature",
            "ICH Q6A (1999) / ICH Q6B (1999) general identity principles",
        ),
        _spec_item(
            "Appearance",
            "Visual inspection",
            "White/off-white lyophilized cake or clear-to-opalescent solution free of visible particulates",
            "assumption",
            "USP <790> (2024) general visual inspection concept",
        ),
        _spec_item(
            "Water Content (if lyophilized)",
            "Coulometric Karl Fischer titration",
            "<= 5.0% w/w (target descriptor; adjust after excipient development)",
            "assumption",
            "USP <921> (2023) Water Determination",
        ),
        _spec_item(
            "Residual Solvents",
            "Headspace GC-FID / GC-MS",
            "Within ICH Q3C Class 2/3 permitted limits (e.g. ACN <=410 ppm, DMF <=880 ppm, EtOH <=5000 ppm)",
            "pending_wp09",
            "ICH Q3C(R8) (2021) Impurities: Guideline for Residual Solvents",
        ),
        _spec_item(
            "Bacterial Endotoxins",
            "Kinetic chromogenic LAL or recombinant Factor C (rFC)",
            "< 5 EU/kg maximum clinical dose (or stricter per route/product)",
            "pending_wp09",
            "USP <85> (2024) / Ph. Eur. 2.6.14 / ICH Q6B",
        ),
        _spec_item(
            "Bioburden / Sterility",
            "Membrane filtration / direct inoculation",
            "Sterile (for parenteral DP) or bioburden <= 10 CFU/100 mL pre-filtration (DS)",
            "pending_wp09",
            "USP <71> (2024) Sterility Tests / USP <61>",
        ),
        _spec_item(
            "Subvisible Particulate Matter (parenteral DP)",
            "Light obscuration / MFI",
            "Meets parenteral particle thresholds (>=10 um and >=25 um per container)",
            "pending_wp09",
            "USP <788> (2024) Particulate Matter in Injections",
        ),
    ]

    if modality.startswith("peptide_") or modality == "miniprotein":
        tests.extend(
            [
                _spec_item("Purity & Related Substances", "RP-HPLC / UPLC-UV (214/220 nm)", ">= 95.0% main peak; single unspecified impurity <= 1.0%", "assumption", "Ph. Eur. 2034 (Substances for Pharmaceutical Use, peptide guidance)"),
                _spec_item("Peptide Content / Assay", "RP-HPLC against reference standard / AAA / qNMR", "80-95% anhydrous free base (mass balance accounted with acetate & water)", "assumption", "Industry synthetic peptide CMC practice"),
                _spec_item("Counterion (Acetate) & Residual TFA", "Ion Chromatography (IC) / 19F-NMR", "Acetate stoichiometric; residual TFA <= 0.1-0.5% w/w", "literature", "Synthetic peptide CMC literature (Isidro-Llobet 2019)"),
                _spec_item("Aggregation / HMW Species", "SEC-HPLC + ThT fibrillation check (if lipopeptide)", "HMW <= 2.0%; no visible gelation/fibrils", "assumption", "Peptide formulation CMC best practice"),
            ]
        )
    elif modality in ("sirna_galnac", "sirna", "aso_gapmer", "aso_splice_switching", "aptamer", "mirna_mimic", "antagomir", "decoy_odn"):
        tests.extend(
            [
                _spec_item("Full-Length Product (FLP) Purity", "IP-RP-UPLC & Anion-Exchange (IEX-HPLC)", ">= 85.0-90.0% FLP (each strand); n-1/n+1 characterized", "literature", "FDA Oligonucleotide CMC literature / EMA reflection papers"),
                _spec_item("Assay / Oligonucleotide Content", "UV A260 (extinction coeff) & IP-RP-HPLC", "90.0-110.0% of label claim", "assumption", "Oligonucleotide analytical CMC practice"),
                _spec_item("PS / P=O Backbone Ratio & Chemical Pattern", "31P-NMR & LC-HRMS", "Phosphorothioate sulfurization >= 99.0% per PS linkage", "literature", "Crooke / Sanghvi oligonucleotide analytical literature"),
                _spec_item("Duplex Purity / Single-Strand Excess (if siRNA)", "Non-denaturing IEX-HPLC / SEC", "Duplex >= 95%; excess single strand <= 2.0%", "assumption", "siRNA clinical CMC practice"),
                _spec_item("Aggregates / HMW", "SEC-HPLC", "HMW <= 2.0%", "assumption", "Oligonucleotide CMC practice"),
            ]
        )
        if modality == "aptamer":
            tests.append(
                _spec_item(
                    "Aptamer Folding / G-Quadruplex Integrity & 40 kDa PEGylation",
                    "Circular Dichroism (CD) / UV-Tm melting + SEC-MALS",
                    "Confirmed folded secondary/G4 signature; unconjugated free aptamer <= 2.0%",
                    "assumption",
                    "PEGylated aptamer CMC practice (Pegaptanib/Avacincaptad class)",
                )
            )
    elif modality in ("mrna_linear", "circrna", "sarna") or modality.startswith("somatic_"):
        tests.extend(
            [
                _spec_item("RNA Integrity (Full-Length %)", "Capillary Gel Electrophoresis (CGE / Fragment Analyzer)", ">= 75-85% intact full-length transcript (lower target threshold flagged for >4.5 kb saRNA/editor mRNA)", "literature", "USP Draft mRNA Analytical Procedures (2023/2024); EMA EPARs"),
                _spec_item("Double-Stranded RNA (dsRNA) Impurity", "Anti-dsRNA J2 ELISA / Immuno-dot blot", "<= 0.1-0.5% w/w (or <0.05 ng/ug target for repeat systemic IV)", "literature", "Kariko / USP Draft mRNA Analytical Procedures (2023/2024)"),
                _spec_item("5'-Capping Efficiency (Cap1 vs Cap0/uncapped)" if modality != "circrna" else "Circularization Efficiency & Nicked Linear RNA", "RNase H cleavage LC-MS" if modality != "circrna" else "RNase R resistance + CGE", ">= 90% Cap1 (mRNA/saRNA) or >= 80% closed circle (circRNA)", "literature", "USP Draft mRNA Analytical Procedures (2023/2024)"),
                _spec_item("Poly(A) Tail Length Distribution (if linear mRNA/saRNA)", "RNase T1 digestion LC-MS / CGE", "Matches designed segmented A30-L10-A70 within +/- 10 nt", "assumption", "mRNA CMC characterization literature"),
                _spec_item("Residual Template pDNA & T7 RNAP", "qPCR (pDNA) & ELISA (T7 RNAP)", "Residual pDNA <= 10 ng/mg RNA; T7 RNAP below LOQ", "pending_wp09", "USP Draft mRNA Analytical Procedures (2023/2024)"),
            ]
        )
    else:  # AAV / pDNA vector
        if modality == "viral_vector_aav":
            tests.extend(
                [
                    _spec_item("Vector Genome Titer", "ddPCR / qPCR (ITR & transgene amplicons)", "Report target vg/mL within +/- 15% of nominal", "literature", "FDA CMC Information for Human Gene Therapy INDs (Jan 2020)"),
                    _spec_item("Full-to-Empty Capsid Ratio", "Analytical Ultracentrifugation (SV-AUC) / Cryo-TEM / CD-MS", ">= 70-80% full capsids (minimize empty capsid immunogenicity)", "literature", "FDA Gene Therapy CMC Guidance (2020)"),
                    _spec_item("Replication-Competent AAV (rcAAV)", "Infectivity amplification + qPCR (mandatory biosafety test)", "Not Detected (< 1 rcAAV per 1e8-1e10 vg)", "pending_wp09", "FDA Gene Therapy CMC Guidance (Jan 2020)"),
                    _spec_item("Capsid Purity & VP1:VP2:VP3 Ratio", "CE-SDS / LC-MS", "Purity >= 95%; nominal ~1:1:10 VP stoichiometry", "literature", "AAV analytical CMC practice"),
                    _spec_item("Capsid Aggregates & Residual HEK293 DNA/HCP", "SEC-MALS / DLS + qPCR/ELISA", "Aggregates <= 5%; residual HEK293 DNA < 10 ng/dose (<= 200 bp)", "pending_wp09", "FDA Gene Therapy CMC Guidance (Jan 2020)"),
                ]
            )
        else:
            tests.extend(
                [
                    _spec_item("Supercoiled (CCC) Plasmid / Minicircle Fraction", "AEX-HPLC / Capillary Gel Electrophoresis", ">= 90% supercoiled covalently closed circular DNA", "literature", "FDA Plasmid DNA Vaccine/Gene Therapy CMC Guidance"),
                    _spec_item("Residual E. coli gDNA, RNA & HCP", "qPCR, HPLC & ELISA", "gDNA <= 1%, RNA non-detectable, HCP <= 1%", "pending_wp09", "Ph. Eur. 5.14 / FDA plasmid CMC guidance"),
                ]
            )

    # Append LNP-specific release panel whenever LNP formulation is used
    if delivery_route_class in ("lnp_formulation", "lnp_plus_governed_pdna_vector") or modality in ("mrna_linear", "circrna", "sarna", "plasmid_dna_vector") or modality.startswith("somatic_"):
        tests.extend(
            [
                _spec_item("LNP Hydrodynamic Diameter (Z-avg) & PDI", "Dynamic Light Scattering (DLS)", "Z-avg 60-100 nm; PDI <= 0.15", "literature", "Schoenmaker Int J Pharm 2021; EMA Comirnaty/Spikevax EPARs"),
                _spec_item("LNP Encapsulation Efficiency (EE%)", "RiboGreen fluorescence (+/- Triton X-100)", ">= 85% encapsulated nucleic acid", "literature", "EMA Comirnaty/Spikevax EPARs"),
                _spec_item("LNP Apparent pKa & Surface Zeta Potential", "TNS fluorescence titration & ELS (pH 7.4)", "pKa 6.0-6.8; zeta within -10 to +5 mV at pH 7.4", "assumption", "Sabnis Mol Ther 2018; Jayaraman 2012"),
                _spec_item("LNP Lipid Composition, N/P Ratio & Lipid Degradation Products", "RP-HPLC-CAD / LC-MS", "Each lipid within +/- 10% nominal; N/P within +/- 10%; oxidized lipid adducts controlled", "literature", "Packer et al., Nat Commun 2021 (RNA-lipid adducts)"),
            ]
        )

    spec = {
        "schema_version": "craftbio-wp08-qc-spec/1.0",
        "descriptor_only": True,
        "non_binding_not_regulatory_advice": True,
        "disclaimer": NON_BINDING_DISCLAIMER,
        "indication": indication,
        "human_target": target,
        "modality": modality,
        "delivery_route_class": delivery_route_class,
        "n_analytical_tests": len(tests),
        "tests": tests,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
    }
    spec["qc_spec_sha256"] = canonical_sha256_hex(spec)
    return spec


def generate_coa_template(
    *,
    qc_spec: dict[str, Any],
    candidate_id: str,
    batch_placeholder: str = "BATCH-TEMPLATE-PENDING-GMP",
) -> dict[str, Any]:
    """Generate a descriptive Certificate of Analysis (CoA) template with ZERO simulated results."""
    entries = [
        {
            "attribute": t["attribute"],
            "analytical_method": t["analytical_method"],
            "target_specification": t["desired_specification"],
            "spec_evidence_type": t["evidence_type"],
            "result": "pending_measurement",
            "status": "pending_measurement",
        }
        for t in qc_spec["tests"]
    ]
    coa = {
        "schema_version": "craftbio-wp08-coa-template/1.0",
        "descriptor_only": True,
        "template_status": "pending_measurement",
        "no_simulated_results": True,
        "candidate_id": candidate_id,
        "indication": qc_spec["indication"],
        "human_target": qc_spec["human_target"],
        "modality": qc_spec["modality"],
        "batch_id": batch_placeholder,
        "qc_spec_sha256": qc_spec["qc_spec_sha256"],
        "disclaimer": NON_BINDING_DISCLAIMER,
        "analytical_results": entries,
        "qa_release_signoff": "pending_human_qp_and_analytical_measurements",
    }
    coa["coa_template_sha256"] = canonical_sha256_hex(coa)
    return coa
