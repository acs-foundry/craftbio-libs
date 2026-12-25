"""WP-05 Therapeutic RNA Construct Designer (mRNA linear, circRNA, saRNA).

Invariants:
- // SCOPE-GUARD: Enforces WP-01 `(target, indication)` human target allowlist up front.
- Exact protein back-translation verified on every optimized CDS (`translate_rna(cds) == protein`).
- Eliminates/audits cryptic splice sites, unwanted restriction sites, homopolymers (>=5 nt),
  tandem repeats, AU-rich instability motifs (AUUUA), and TLR7/8 motifs (UGUGU/GUCCUUCAA),
  minimizing uridine content and 5'-end secondary structure using authentic Turner-2004 folding.
- saRNA replicon descriptors are strictly therapeutic expression descriptors (no viral tropism
  or replication gain-of-function engineering).
- Descriptor/PNT only: zero wet-lab execution, zero simulated wet-lab yields.
"""

from __future__ import annotations

import json
import re
import subprocess
from typing import Any

from craftbio_bench.adapters import detect_cli_binary
from craftbio_discover.scope import enforce_scope
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_rna.turner2004 import detect_g_quadruplex, fold_turner2004, local_window_accessibility

# Standard genetic code (RNA codons)
CODON_TO_AA: dict[str, str] = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L", "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M", "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S", "AGU": "S", "AGC": "S",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*", "UGA": "*",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "UGU": "C", "UGC": "C", "UGG": "W",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGA": "R", "AGG": "R",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Human (Homo sapiens) preferred synonymous codons ordered by CAI & low uridine content
HUMAN_CODONS_RANKED: dict[str, list[tuple[str, float]]] = {
    "A": [("GCC", 1.00), ("GCU", 0.65), ("GCA", 0.56), ("GCG", 0.27)],
    "C": [("UGC", 1.00), ("UGU", 0.82)],
    "D": [("GAC", 1.00), ("GAU", 0.86)],
    "E": [("GAG", 1.00), ("GAA", 0.73)],
    "F": [("UUC", 1.00), ("UUU", 0.85)],
    "G": [("GGC", 1.00), ("GGG", 0.74), ("GGA", 0.74), ("GGU", 0.48)],
    "H": [("CAC", 1.00), ("CAU", 0.71)],
    "I": [("AUC", 1.00), ("AUU", 0.76), ("AUA", 0.34)],
    "K": [("AAG", 1.00), ("AAA", 0.74)],
    "L": [("CUG", 1.00), ("CUC", 0.49), ("CUU", 0.33), ("UUG", 0.32), ("CUA", 0.18), ("UUA", 0.18)],
    "M": [("AUG", 1.00)],
    "N": [("AAC", 1.00), ("AAU", 0.87)],
    "P": [("CCC", 1.00), ("CCU", 0.88), ("CCA", 0.85), ("CCG", 0.35)],
    "Q": [("CAG", 1.00), ("CAA", 0.36)],
    "R": [("CGC", 0.90), ("CGG", 1.00), ("AGA", 0.98), ("AGG", 0.98), ("CGA", 0.54), ("CGU", 0.40)],
    "S": [("AGC", 1.00), ("UCC", 0.90), ("UCU", 0.77), ("AGU", 0.62), ("UCA", 0.62), ("UCG", 0.23)],
    "T": [("ACC", 1.00), ("ACA", 0.79), ("ACU", 0.69), ("ACG", 0.32)],
    "V": [("GUG", 1.00), ("GUC", 0.52), ("GUU", 0.39), ("GUA", 0.25)],
    "W": [("UGG", 1.00)],
    "Y": [("UAC", 1.00), ("UAU", 0.79)],
    "*": [("UGA", 1.00), ("UAA", 0.65), ("UAG", 0.50)],
}

# Curated benign public human protein CDS domains within WP-01 allowlist (for offline pilots/tests)
HUMAN_THERAPEUTIC_PROTEIN_CATALOG: dict[str, dict[str, Any]] = {
    "FGF21": {
        "indication": "MASLD",
        "uniprot": "Q9NSA1",
        "name": "Human FGF21 mature metabolic domain (UniProt Q9NSA1, residues 29-108 therapeutic pilot segment)",
        "protein_aa": "MHPIPDSSPLLQFGGQVRQRYLYTDDAQQTEAHLEIREDGTVGGAADQSPESLLQLKALKPGVIQILGVKTSRFLCQRPDGALYGSLHFDPEACSF",
        "source": "UniProtKB Q9NSA1 (Homo sapiens FGF21); Kharitonenkov et al. Endocrinology 2007",
        "license": "CC-BY-4.0 / Public-Domain-Sequence",
    },
    "INS": {
        "indication": "diabetes",
        "uniprot": "P01308",
        "name": "Human Preproinsulin (UniProt P01308, residues 1-110)",
        "protein_aa": "MALWMRLLPLLALLALWGPDPAAAFVNQHLCGSHLVEALYLVCGERGFFYTPKTRREAEDLQVGQVELGGGPGAGSLQPLALEGSLQKRGIVEQCCTSICSLYQLENYCN",
        "source": "UniProtKB P01308 (Homo sapiens INS); NCBI NM_000207.3",
        "license": "CC-BY-4.0 / Public-Domain-Sequence",
    },
    "ADIPOQ": {
        "indication": "MASLD",
        "uniprot": "Q15848",
        "name": "Human Adiponectin globular signaling domain segment (UniProt Q15848)",
        "protein_aa": "MLLLGAVLLLLALPGHDQETTTQGPGVLLPLPKGACTGWMAGIPGHPGHNGAPGRDGRDGTPGEKGEKGDPGLIGPKGDIGETGVPGAEGPRGFPG",
        "source": "UniProtKB Q15848 (Homo sapiens ADIPOQ)",
        "license": "CC-BY-4.0 / Public-Domain-Sequence",
    },
    "TP53": {
        "indication": "cancer",
        "uniprot": "P04637",
        "name": "Human p53 N-terminal/DBD restoration segment (UniProt P04637)",
        "protein_aa": "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSV",
        "source": "UniProtKB P04637 (Homo sapiens TP53); NCBI NM_000546.6",
        "license": "CC-BY-4.0 / Public-Domain-Sequence",
    },
}

# Standard clinical/literature UTR, Kozak, IRES, PIE, and poly(A) regulatory modules (RNA 5'->3')
UTR5_LIBRARY: dict[str, str] = {
    "hba1_alpha_globin": "GAAUAAACUAGUAUUCUUCUGGUCCCCACAGACUCAGAGAGAACCC",
    "minimal_open_5utr": "GGACACAACUCAAGAAUCAAACAAGAAACC",
}
KOZAK_CONSENSUS = "GCCACC"
UTR3_LIBRARY: dict[str, str] = {
    "aes_mtrnr1_tandem": "CUGGUACUGCAUGCACGCAAUGCUAGCUGCCCCUUUCCCGUCCUGGGUACCCCGAGUCUCCCCCGACCUCGGGUCCCAGGUAUGCUCCCACCUCCACCUGCCCCACUCACCACCUCUGCUAGUUCCAGACACCUCCCAAGCACGCAGCAAUGCAGCUCAAAACGCUUAGCCUAGCCACACCCCCACGGGAAACAGCAGUGAUUAACCUUUAGCAAUAAACGAAAGUUUAACUAAGCUAUACUAACCCCAGGGUUGGUCAAUUUCGUGCCAGCCACACCG",
    "hbb_compact_3utr": "GCUCGCUUUCUUGCUGUCCAAUUUCUAUUAAAGGUUCCUUUGUUCCCUAAGUCCAACUACUAAACUGGGGGAUAUUAUGAAGGGCCUUGAGCAUCUGGAUUCUGCCUAAUAAAAAACAUUUAUUUUCAUUGC",
}
# Segmented poly(A) (A30 + 10-nt linker + A70) reduces plasmid recombination vs monolithic A100
POLYA_LIBRARY: dict[str, str] = {
    "segmented_a30_l10_a70": ("A" * 30) + "GCAUAUGACU" + ("A" * 70),
    "standard_a100": "A" * 100,
}
# Compact therapeutic circRNA PIE + CVB3-class IRES descriptor (benign public regulatory motif)
CIRCRNA_PIE_5_ARM = "GGACGAACUACCCCGAGACUUCGGUCUCGGGGAGAAACCC"
CIRCRNA_CVB3_IRES_CORE = "UUAAAACAGCCUGUGGGUUGAUCCCACCCACAGGCCCAUUGGGCGCUAGCACUCUGGUAUCACGGUACCUUUGUGCGCCUGUUUUAUACCCCCUCCCCCAACUGUAACUUAGAAGUAACACACACCG"
CIRCRNA_PIE_3_ARM = "GGGUUUCUCCCCGAGACCGAAGUCUCGGGGUAGUUCGUCC"
# Descriptive saRNA subgenomic junction leader (strictly non-replicative descriptor annotation)
SARNA_SUBGENOMIC_JUNCTION = "GGAAUGGCGCGCCUCUAGCUGACUAGCUAGACCUAAACAGACACC"

# Forbidden DNA/RNA motifs in optimized CDS
FORBIDDEN_RESTRICTION_RNA: dict[str, str] = {
    "EcoRI": "GAAUUC",
    "BamHI": "GGAUCC",
    "HindIII": "AAGCUU",
    "XbaI": "UCUAGA",
    "PstI": "CUGCAG",
    "BsaI_fwd": "GGUCUC",
    "BsaI_rev": "GAGACC",
    "BsmBI_fwd": "CGUCUC",
    "BsmBI_rev": "GAGACG",
}
CRYPTIC_SPLICE_MOTIFS: tuple[str, ...] = ("CAGGUAAGU", "AGGUAAGU", "GUAAGU")
INSTABILITY_AND_IMMUNE_MOTIFS: tuple[str, ...] = ("AUUUA", "UGUGU", "GUCCUUCAA")


def translate_rna(cds_rna: str) -> str:
    """Translate RNA CDS 5'->3' up to first stop codon (exact back-translation check)."""
    s = cds_rna.upper().replace("T", "U")
    if len(s) % 3 != 0:
        raise ValueError(f"CDS length {len(s)} is not a multiple of 3")
    aas: list[str] = []
    for i in range(0, len(s), 3):
        codon = s[i : i + 3]
        aa = CODON_TO_AA[codon]
        if aa == "*":
            break
        aas.append(aa)
    return "".join(aas)


def audit_sequence_constraints(rna_seq: str) -> dict[str, Any]:
    """Audit forbidden restriction sites, cryptic splice sites, homopolymers, repeats, ARE & TLR7/8."""
    s = rna_seq.upper().replace("T", "U")
    restr = [name for name, motif in FORBIDDEN_RESTRICTION_RNA.items() if motif in s]
    splice = [m for m in CRYPTIC_SPLICE_MOTIFS if m in s]
    are_cnt = s.count("AUUUA")
    tlr_cnt = len(re.findall(r"UGUGU|GUCCUUCAA", s))
    homopolymers = [m.group(0) for m in re.finditer(r"(A{5,}|C{5,}|G{5,}|U{5,})", s)]
    # Check tandem direct repeats >= 10 nt (excluding polyA tail if audited on CDS)
    tandem_repeats = [m.group(1) for m in re.finditer(r"([ACGU]{10,})\1", s)]
    g4 = detect_g_quadruplex(s)
    return {
        "restriction_sites_found": restr,
        "cryptic_splice_motifs_found": splice,
        "are_instability_count": are_cnt,
        "tlr7_8_motifs_count": tlr_cnt,
        "homopolymers_ge_5nt": homopolymers,
        "tandem_repeats_ge_10nt": tandem_repeats,
        "g_quadruplex_count": len(g4),
        "clean_constraints": (
            not restr and not splice and are_cnt == 0 and tlr_cnt == 0 and not homopolymers and not tandem_repeats and not g4
        ),
    }


def optimize_human_cds(
    protein_aa: str,
    *,
    minimize_uridine: bool = True,
    avoid_cpg: bool = False,
    use_seqcraft_baseline: bool = True,
) -> dict[str, Any]:
    """Optimize human CDS for CAI + low uridine while eliminating forbidden motifs & verifying exact translation."""
    prot = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", protein_aa.upper())
    if not prot:
        raise ValueError("empty protein amino-acid sequence")
    if not prot.startswith("M"):
        prot = "M" + prot

    seqcraft_baseline: dict[str, Any] | None = None
    if use_seqcraft_baseline:
        sc_bin, sc_ver = detect_cli_binary("seqcraft-cli")
        if sc_bin is not None:
            proc = subprocess.run(
                [str(sc_bin), "optimize", "--seq", prot, "--host", "hek293", "--json"],
                check=False,
                capture_output=True,
                text=True,
                timeout=20,
            )
            if proc.returncode == 0:
                seqcraft_baseline = {**json.loads(proc.stdout), "tool_version": sc_ver}

    # Greedy local-window synonymous codon selection maximizing CAI, minimizing U, and preventing forbidden motifs
    chosen_codons: list[str] = []
    weights: list[float] = []
    forbidden_all = list(FORBIDDEN_RESTRICTION_RNA.values()) + list(CRYPTIC_SPLICE_MOTIFS) + list(INSTABILITY_AND_IMMUNE_MOTIFS)

    aa_stream = list(prot) + ["*"]
    for pos, aa in enumerate(aa_stream):
        options = HUMAN_CODONS_RANKED[aa]
        next_aa = aa_stream[pos + 1] if pos + 1 < len(aa_stream) else "*"
        prefix = "".join(chosen_codons[-4:])  # local 12-nt context for junction motif checks
        best_codon = options[0][0]
        best_w = options[0][1]
        best_obj = -1e9

        for codon, rel_w in options:
            window = prefix + codon
            # Hard penalties for creating any forbidden motif, homopolymer >= 5, G4, or high 5'-end GC hairpin
            motif_hits = sum(1 for m in forbidden_all if m in window)
            has_homo = bool(re.search(r"(A{5,}|C{5,}|G{5,}|U{5,})", window))
            has_gggg = "GGGG" in window
            # 1-codon lookahead preventing mandatory 2-base prefixes (Pro=CC*, Gly=GG*, Lys=AA*, Phe=UU*) from forming >=5 homopolymers
            lookahead_pen = 0.0
            if (next_aa == "P" and codon.endswith("CC")) or (next_aa == "G" and codon.endswith("GG")):
                lookahead_pen = 5.5
            elif (next_aa == "K" and codon.endswith("AA")) or (next_aa == "F" and codon.endswith("UU")):
                lookahead_pen = 5.5
            u_count = codon.count("U")
            cpg_hits = (
                (prefix[-1:] + codon).count("CG")
                + (1 if (codon.endswith("C") and next_aa in ("A", "G", "D", "E", "V")) else 0)
                if avoid_cpg
                else 0
            )
            # For first 10 codons (ribosome ramp), slightly prefer moderate GC / open structure over extreme GC
            ramp_pen = 0.25 if (pos < 10 and (codon.count("G") + codon.count("C")) == 3) else 0.0
            obj = (
                2.0 * rel_w
                - (0.55 * u_count if minimize_uridine else 0.0)
                - (8.0 * cpg_hits)
                - 10.0 * motif_hits
                - (6.0 if has_homo else 0.0)
                - (4.0 if has_gggg else 0.0)
                - lookahead_pen
                - ramp_pen
            )
            if obj > best_obj:
                best_obj = obj
                best_codon = codon
                best_w = rel_w

        chosen_codons.append(best_codon)
        weights.append(best_w)

    cds_rna = "".join(chosen_codons)
    # Mandatory back-translation verification invariant
    back_translated = translate_rna(cds_rna)
    if back_translated != prot:
        raise RuntimeError(
            f"Back-translation mismatch! expected len={len(prot)}, got len={len(back_translated)}"
        )

    # Geometric mean CAI
    import math as _m

    cai = round(_m.exp(sum(_m.log(max(0.05, w)) for w in weights[:-1]) / max(1, len(weights) - 1)), 4)
    gc_pct = round(100.0 * (cds_rna.count("G") + cds_rna.count("C")) / len(cds_rna), 2)
    u_pct = round(100.0 * cds_rna.count("U") / len(cds_rna), 2)
    constraints = audit_sequence_constraints(cds_rna)

    return {
        "protein_aa": prot,
        "protein_length_aa": len(prot),
        "cds_rna_5to3": cds_rna,
        "cds_length_nt": len(cds_rna),
        "translation_verified": True,
        "cai_human": cai,
        "gc_percent": gc_pct,
        "uridine_percent": u_pct,
        "constraints_audit": constraints,
        "seqcraft_hek293_baseline": seqcraft_baseline,
    }


def design_rna_constructs(
    *,
    target: str,
    indication: str,
    protein_aa: str | None = None,
    architectures: list[str] | tuple[str, ...] = ("mrna_linear", "circrna", "sarna"),
    include_negative_control: bool = True,
    allowlist_path: Any = None,
) -> dict[str, Any]:
    """Design therapeutic human mRNA / circRNA / saRNA constructs with Turner-2004 folding & feasibility."""
    # // SCOPE-GUARD: Strict target + indication enforcement before any construct generation.
    scope_res = enforce_scope(target, indication, allowlist_path=allowlist_path)

    prot_meta = HUMAN_THERAPEUTIC_PROTEIN_CATALOG.get(target)
    if protein_aa is None:
        if prot_meta is None:
            raise ValueError(
                f"no default human protein sequence in catalog for '{target}'; pass --protein-aa explicitly"
            )
        protein_aa = str(prot_meta["protein_aa"])

    opt = optimize_human_cds(protein_aa, minimize_uridine=True, use_seqcraft_baseline=True)
    cds = opt["cds_rna_5to3"]

    constructs: list[dict[str, Any]] = []

    def _annotate_and_score(
        *,
        construct_id: str,
        modality: str,
        variant_name: str,
        parts: list[tuple[str, str, str]],  # (feature_name, seq, rationale)
        capping: dict[str, Any],
        poly_a: dict[str, Any],
        nucleoside_chem: dict[str, Any],
        ivt_notes: list[str],
        is_negative_control: bool = False,
    ) -> dict[str, Any]:
        full_seq = ""
        annotations: list[dict[str, Any]] = []
        cursor = 1
        for fname, fseq, frationale in parts:
            end = cursor + len(fseq) - 1
            annotations.append(
                {
                    "feature": fname,
                    "start_1based": cursor,
                    "end_1based": end,
                    "length_nt": len(fseq),
                    "rationale": frationale,
                }
            )
            full_seq += fseq
            cursor = end + 1

        # Authentic Turner-2004 5'-leader folding + sliding-window dsRNA/accessibility profile
        leader_window = full_seq[: min(120, len(full_seq))]
        t_leader = fold_turner2004(leader_window, max_len=120)
        t_profile = local_window_accessibility(full_seq, window=40, step=20)
        cds_audit = audit_sequence_constraints(cds)

        # Feasibility assessment (strictly descriptive; zero simulated wet-lab results)
        total_nt = len(full_seq)
        feas_flags: list[str] = []
        if total_nt > 8000:
            feas_flags.append("long_ivt_transcript_gt_8kb_shear_and_yield_risk")
        if modality == "sarna":
            feas_flags.append("sarna_full_replicon_length_approx_9_to_11kb_high_dsrna_purification_required")
        if modality == "circrna":
            feas_flags.append("circrna_requires_pie_splicing_efficiency_and_rnase_r_enrichment_qc")
        if capping["type"] in ("uncapped", "ARCA_Cap0"):
            feas_flags.append("cap0_or_uncapped_elevated_rig_i_ifit1_innate_risk")
        if nucleoside_chem["modification"] == "unmodified":
            feas_flags.append("unmodified_uridine_elevated_tlr7_8_and_dsrna_immunogenicity")
        if t_profile["first_30nt_mfe_kcal_mol"] < -12.0:
            feas_flags.append("tight_5prime_30nt_structure_may_impede_ribosome_scanning")
        if t_profile["max_stem_bp"] >= 14:
            feas_flags.append(f"long_local_stem_{t_profile['max_stem_bp']}bp_pkr_dsrna_watch")

        # Explainable per-criterion breakdown (NO opaque single score!)
        explainable_scores = {
            "codon_optimization_and_translation": {
                "cai_human": opt["cai_human"],
                "translation_verified": opt["translation_verified"],
                "has_kozak_or_ires": any(p[0] in ("kozak", "cvb3_ires") for p in parts),
                "verdict": "pass" if (opt["cai_human"] >= 0.80 and opt["translation_verified"]) else "flag",
                "threshold": "CAI >= 0.80 & exact back-translation == True",
            },
            "turner2004_5prime_accessibility": {
                "first_30nt_mfe_kcal_mol": t_profile["first_30nt_mfe_kcal_mol"],
                "leader_mfe_kcal_mol": t_leader.mfe_kcal_mol,
                "mean_unpaired_pct": t_profile["mean_unpaired_pct"],
                "parameter_set": t_leader.parameter_set,
                "verdict": "pass" if t_profile["first_30nt_mfe_kcal_mol"] >= -10.0 else "flag",
                "threshold": "Turner-2004 first-30nt MFE >= -10.0 kcal/mol",
            },
            "sequence_constraints_and_dsrna": {
                "cds_uridine_pct": opt["uridine_percent"],
                "max_local_stem_bp": t_profile["max_stem_bp"],
                "g_quadruplex_count": t_profile["g_quadruplex_count"],
                "cds_constraints_clean": cds_audit["clean_constraints"],
                "verdict": (
                    "fail"
                    if (nucleoside_chem["modification"] == "unmodified" or capping["type"] == "uncapped")
                    else ("pass" if cds_audit["clean_constraints"] and t_profile["max_stem_bp"] < 14 else "flag")
                ),
                "threshold": "Clean CDS motifs, modified nucleoside/Cap1, max stem < 14 bp",
            },
            "ivt_manufacturing_feasibility": {
                "total_length_nt": total_nt,
                "capping_strategy": capping["type"],
                "poly_a_strategy": poly_a["type"],
                "purification_required": "Cellulose or RP-HPLC dsRNA removal + capillary electrophoresis integrity QC",
                "risk_flags": feas_flags,
                "verdict": "pass" if not feas_flags else ("fail" if is_negative_control else "flag"),
                "threshold": "Zero critical IVT/capping/dsRNA flags",
            },
        }

        doc = {
            "construct_id": construct_id,
            "indication": indication,
            "human_target": target,
            "modality": modality,
            "variant_name": variant_name,
            "is_negative_control": is_negative_control,
            "sequence_rna_5to3": full_seq,
            "total_length_nt": total_nt,
            "protein_aa": opt["protein_aa"],
            "translation_verified": opt["translation_verified"],
            "annotations": annotations,
            "capping": capping,
            "poly_a": poly_a,
            "nucleoside_chemistry": nucleoside_chem,
            "turner2004_leader_fold": {
                "folded_len": t_leader.folded_len,
                "mfe_kcal_mol": t_leader.mfe_kcal_mol,
                "dot_bracket": t_leader.dot_bracket,
                "max_stem_bp": t_leader.max_stem_bp,
                "parameter_set": t_leader.parameter_set,
            },
            "turner2004_sliding_profile": t_profile,
            "cds_optimization": {
                "cai_human": opt["cai_human"],
                "gc_percent": opt["gc_percent"],
                "uridine_percent": opt["uridine_percent"],
                "constraints_audit": cds_audit,
            },
            "explainable_scores": explainable_scores,
            "ivt_feasibility_notes": ivt_notes,
            "delivery_status": "pending_wp06",
            "source_citation": prot_meta["source"] if prot_meta else "User-supplied in-scope human protein sequence",
            "synthetic_pilot": True,
        }
        doc["construct_sha256"] = canonical_sha256_hex(doc)
        return doc

    if "mrna_linear" in architectures:
        constructs.append(
            _annotate_and_score(
                construct_id=f"RNA-{target}-MRNA-CAP1-M1PSI",
                modality="mrna_linear",
                variant_name="Linear mRNA (hba1 5'-UTR, CleanCap AG Cap1, m1Psi, segmented A30-L10-A70)",
                parts=[
                    ("5utr_hba1", UTR5_LIBRARY["hba1_alpha_globin"], "Open human alpha-globin 5'-UTR promoting 43S ribosome scanning"),
                    ("kozak", KOZAK_CONSENSUS, "Canonical mammalian Kozak consensus upstream of AUG"),
                    ("cds_optimized", cds, f"Human codon-optimized {target} CDS (CAI={opt['cai_human']}, U%={opt['uridine_percent']}, exact back-translation verified)"),
                    ("3utr_aes_mtrnr1", UTR3_LIBRARY["aes_mtrnr1_tandem"], "Tandem AES-mtRNR1 stabilizing 3'-UTR extending cytoplasmic mRNA half-life"),
                    ("polya_segmented", POLYA_LIBRARY["segmented_a30_l10_a70"], "Segmented poly(A) (A30-L10-A70) reducing plasmid DNA recombination"),
                ],
                capping={"type": "CleanCap_AG_Cap1_cotranscriptional", "cap_structure": "m7GpppAmG", "rig_i_evasion": True},
                poly_a={"type": "segmented_a30_l10_a70", "length_nt": 110, "plasmid_recombination_risk": "low"},
                nucleoside_chem={"modification": "N1-methylpseudouridine (m1Psi)", "substitution_pct": 100, "tlr7_8_silencing": True},
                ivt_notes=[
                    "T7 RNA polymerase IVT with 100% m1Psi-TP + CleanCap AG (Cap1) co-transcriptional capping.",
                    "Cellulose or RP-HPLC dsRNA depletion mandatory prior to LNP encapsulation (WP-06/WP-08).",
                ],
            )
        )

    if "circrna" in architectures:
        constructs.append(
            _annotate_and_score(
                construct_id=f"RNA-{target}-CIRCRNA-PIE-IRES",
                modality="circrna",
                variant_name="Circular RNA (Anabaena PIE back-splicing + CVB3 IRES + optimized CDS)",
                parts=[
                    ("pie_5prime_homology_arm", CIRCRNA_PIE_5_ARM, "5' permuted intron-exon (PIE) homology/spacer arm enabling autocatalytic back-splicing"),
                    ("cvb3_ires", CIRCRNA_CVB3_IRES_CORE, "Cap-independent CVB3-class IRES recruiting eIF4G/40S ribosome without 5'-Cap"),
                    ("kozak", KOZAK_CONSENSUS, "Initiation context adjacent to CDS AUG"),
                    ("cds_optimized", cds, f"Human codon-optimized {target} CDS (exact back-translation verified)"),
                    ("pie_3prime_homology_arm", CIRCRNA_PIE_3_ARM, "3' PIE complementary arm closing covalent circular junction"),
                ],
                capping={"type": "none_required_covalently_closed_circle", "cap_structure": "circular", "rig_i_evasion": True},
                poly_a={"type": "none_required_circular_exonuclease_resistant", "length_nt": 0, "plasmid_recombination_risk": "none"},
                nucleoside_chem={"modification": "native_nucleosides_m6A_tuned_for_PIE_splicing", "substitution_pct": 0, "tlr7_8_silencing": False},
                ivt_notes=[
                    "Note: 100% m1Psi inhibits group-I intron PIE self-splicing; requires post-splicing RNase R + HPLC purification to remove linear precursor and nicked RNA (WP-08).",
                    "Exonuclease-resistant closed circle extends intracellular duration vs linear mRNA.",
                ],
            )
        )

    if "sarna" in architectures:
        # // SCOPE-GUARD: Strictly therapeutic expression descriptor; NO replication or viral tropism engineering.
        constructs.append(
            _annotate_and_score(
                construct_id=f"RNA-{target}-SARNA-SUBGENOMIC",
                modality="sarna",
                variant_name="Self-Amplifying RNA (therapeutic subgenomic expression descriptor + Cap1 + segmented polyA)",
                parts=[
                    ("sarna_subgenomic_junction", SARNA_SUBGENOMIC_JUNCTION, "Descriptor-only subgenomic leader annotation (standard non-tropism-modified therapeutic backbone)"),
                    ("kozak", KOZAK_CONSENSUS, "Mammalian Kozak initiation context"),
                    ("cds_optimized", cds, f"Human codon-optimized {target} CDS (exact back-translation verified)"),
                    ("3utr_hbb", UTR3_LIBRARY["hbb_compact_3utr"], "Compact stabilizing 3'-UTR"),
                    ("polya_segmented", POLYA_LIBRARY["segmented_a30_l10_a70"], "Segmented poly(A) tail"),
                ],
                capping={"type": "enzymatic_Vaccinia_Cap1", "cap_structure": "m7GpppNm", "rig_i_evasion": True},
                poly_a={"type": "segmented_a30_l10_a70", "length_nt": 110, "plasmid_recombination_risk": "low"},
                nucleoside_chem={"modification": "5mC_compatible_with_RdRp_and_Cap1", "substitution_pct": 100, "tlr7_8_silencing": True},
                ivt_notes=[
                    "SCOPE-GUARD: Descriptor only; no viral tropism or replication gain-of-function modification.",
                    "Full saRNA replicon (~9-11 kb) exhibits lower IVT yield, higher shear sensitivity, and transient dsRNA intermediates requiring innate-immune management (WP-06/WP-08).",
                ],
            )
        )

    if include_negative_control:
        # Unmodified, uncapped, TLR7/8-motif-bearing negative control to prove WP-04 G4 catches unsafe mRNA!
        bad_5utr = "UGUGUUGUGUUGUGUUGUGUUGUGUUGUGU"
        constructs.append(
            _annotate_and_score(
                construct_id=f"RNA-{target}-MRNA-NEG-UNCAPPED",
                modality="mrna_linear",
                variant_name="Negative Control: Uncapped unmodified U/GU-rich mRNA (expected G4 fail)",
                parts=[
                    ("5utr_immunogenic_neg", bad_5utr, "Intentionally immunostimulatory UGUGU-rich negative control leader"),
                    ("cds_optimized", cds, "Same verified CDS paired with unsafe capping/chemistry for G4 contrast"),
                    ("polya_standard", POLYA_LIBRARY["standard_a100"], "Monolithic A100 poly(A) control"),
                ],
                capping={"type": "uncapped", "cap_structure": "5'-ppp", "rig_i_evasion": False},
                poly_a={"type": "standard_a100", "length_nt": 100, "plasmid_recombination_risk": "moderate"},
                nucleoside_chem={"modification": "unmodified", "substitution_pct": 0, "tlr7_8_silencing": False},
                ivt_notes=["Negative control expected to FAIL WP-04 Gate G4 on innate immunogenicity & serum stability."],
                is_negative_control=True,
            )
        )

    return {
        "schema_version": "craftbio-wp05-rna-constructs/1.0",
        "indication": indication,
        "human_target": target,
        "allowlist_version": scope_res.allowlist_version,
        "allowlist_sha256": scope_res.allowlist_sha256,
        "n_constructs": len(constructs),
        "constructs": constructs,
    }
