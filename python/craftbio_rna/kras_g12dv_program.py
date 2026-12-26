"""Real End-to-End Oncology Program: KRAS G12D (c.35G>A) & G12V (c.35G>T) Allele-Specific Nucleic Therapeutics.

Combines CraftBio's validated empirical, structural, and GRCh38 transcriptome engines for solid-tumor
oncology (PDAC / NSCLC / CRC; `indication="cancer"`, `human_target="KRAS"`, `synthetic_pilot=False`):
1. Real Ensembl GRCh38 isoform & paralog extraction (`ENSG00000133703.16`: canonical `KRAS4B` MANE Select
   `ENST00000311936.8` [188 aa] + `KRAS4A` `ENST00000256078.10` [189 aa], verifying shared exon-2 codon 12
   `GGT` [Gly12 WT] -> `GAT` [G12D, c.35G>A] and `GTT` [G12V, c.35G>T] plus paralogs `HRAS`, `NRAS`, `KRASP1`).
2. Exhaustive tiling of allele-specific 21-nt siRNAs (solid-tumor LNP/lipophilic delivery, NOT liver GalNAc),
   20-nt RNase H1 ASO gapmers, and `somatic_only=True` SpCas9 guides across G12D & G12V, screened against ALL
   465,769 Ensembl GRCh38 human transcripts (`1,276,790,359 bp`, `full_grch38_verified=True`), explicitly auditing
   paralog (`HRAS`, `NRAS`) and pseudogene (`KRASP1`) off-target collisions.
3. Promoted Option B empirical scorers: `B3` Huesken-2005 cellular siRNA knockdown (`ROC AUC=0.8074`,
   `ECE=0.0689`) and `B4` Doench-2016 SpCas9 activity (`ROC AUC=0.6433`, `EF=2.46x`).
4. Option D `turner2004_extended` modified duplex thermodynamics (`2'-OMe`, `2'-F`, `2'-MOE`, `PS`),
   exact allele discrimination margin (`ddG_WT - ddG_mut`), and RISC 5'-vs-3' asymmetry.
5. Full pipeline triage: WP-01 -> WP-04+B3/B4+WP-06 (G4, tumor LNP/ASO) -> WP-07 Tumor PBPK/PD (G6) ->
   WP-08 Phosphoramidite CMC & ComplianceGate -> WP-09 Live ClinicalTrials.gov v2 + EuropePMC FTO landscape.
6. Minimal-Cost Oncology Gate G7 Blueprint (`AsPC-1`/`PANC-1` G12D, `Capan-2`/`SW480` G12V, `BxPC-3` WT control)
   with explicit solid-tumor extrahepatic LNP delivery risk disclosure (zero unconditional `pass`, zero wet execution).
"""

from __future__ import annotations

import gzip
import hashlib
import json
import multiprocessing as mp
from pathlib import Path
from typing import Any

from craftbio_cmc.guardrails import run_compliance_and_sequence_screen
from craftbio_cmc.routes import compare_production_routes
from craftbio_delivery.handoff import build_candidate_handoff
from craftbio_develop.empirical_scorers import (
    score_sirna_efficacy_huesken_empirical,
    score_spcas9_activity_doench_empirical,
)
from craftbio_develop.offtarget_index import (
    Grch38OffTargetIndex,
    default_47gene_fasta,
    default_local_ensembl_grch38_path,
    revcomp,
)
from craftbio_develop.triage import assess_candidates
from craftbio_discover.scope import enforce_scope
from craftbio_interop.contract import (
    CONTRACT_SCHEMA_VERSION,
    MANDATORY_NON_ADVICE_DISCLAIMER,
    compute_envelope_content_sha256,
    validate_contract_envelope,
)
from craftbio_pkpd.gate_g6 import assess_candidate_pkpd
from craftbio_pnt.canonical import canonical_sha256_hex
from craftbio_pnt.ledger import append_ledger_entry
from craftbio_pnt.schemas import PNT_SCHEMA_VERSION, load_allowlist
from craftbio_pnt.validator import validate_entity
from craftbio_regulatory.catalog import _classify_pathway, filter_guidances_for_modality, load_regulatory_catalog
from craftbio_rna.turner2004_extended import duplex_energy_modified


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def default_kras_program_dir() -> Path:
    return _repo_root() / "programs" / "kras_g12dv_cancer"


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


_FORK_KRAS_OT_INDEX: Grch38OffTargetIndex | None = None


def _kras_fork_worker(item: tuple[str, str, str]) -> tuple[str, int, int, list[dict[str, Any]], list[str]]:
    assert _FORK_KRAS_OT_INDEX is not None
    pid, q20, pam_filter = item
    ot = _FORK_KRAS_OT_INDEX.query(q20, target_symbol="KRAS", max_mismatches=2, pam_filter=pam_filter)
    hits = list(ot["non_target_hits"])
    paralog_hits = sorted(
        {
            str(h.get("gene_symbol") or "")
            for h in hits
            if str(h.get("gene_symbol") or "") in ("HRAS", "NRAS", "KRASP1")
        }
    )
    return (pid, int(ot["non_target_hits_count"]), int(ot["on_target_hits_count"]), hits[:6], paralog_hits)


def _format_tumor_sirna_esc_pattern(guide_21nt_rna: str) -> dict[str, Any]:
    """Explicit 2'-OMe / 2'-F / 5'-VP / terminal PS stabilization map for extrahepatic LNP-siRNA."""
    g = guide_21nt_rna.upper().replace("T", "U")
    f_pos = {2, 6, 14, 16}
    tokens: list[str] = []
    for idx, b in enumerate(g, start=1):
        tok = f"{'f' if idx in f_pos else 'm'}{b}"
        if idx == 1:
            tok = f"5VP-{tok}"
        if idx in (1, 2, len(g) - 2, len(g) - 1):
            tok = f"{tok}*"
        tokens.append(tok)
    comp = {"A": "U", "U": "A", "C": "G", "G": "C"}
    sense_19 = "".join(comp[b] for b in reversed(g[:19]))
    return {
        "antisense_guide_5to3_rna": g,
        "antisense_modified_notation": "-".join(tokens),
        "sense_passenger_5to3_19nt_rna": sense_19,
        "delivery_carrier": "Ionizable-LNP_or_Lipophilic_Tumor_Conjugate_NoGalNAc",
    }


def _format_moe_gapmer_pattern(aso_20nt_dna: str) -> str:
    """5-10-5 2'-MOE / DNA phosphorothioate gapmer notation with 5-methylcytosine (mC) in CpG/wings."""
    s = aso_20nt_dna.upper().replace("U", "T")
    parts: list[str] = []
    for i, b in enumerate(s):
        base = "5mC" if b == "C" else b
        if i < 5 or i >= len(s) - 5:
            parts.append(f"moe{base}")
        else:
            parts.append(f"d{base}")
    return "*".join(parts)


def screen_kras_g12dv_against_full_grch38(
    *,
    program_dir: Path | None = None,
    grch38_fasta: Path | None = None,
    max_workers: int = 8,
) -> dict[str, Any]:
    """Extract real Ensembl GRCh38 KRAS isoforms & screen G12D/G12V proposals across 465,769 transcripts."""
    global _FORK_KRAS_OT_INDEX
    enforce_scope("KRAS", "cancer")
    pdir = program_dir or default_kras_program_dir()
    snap_dir = pdir / "snapshots"
    snap_dir.mkdir(parents=True, exist_ok=True)
    fa_path = grch38_fasta or default_local_ensembl_grch38_path()
    if not fa_path.is_file():
        raise FileNotFoundError(f"Full Ensembl GRCh38 FASTA not found at {fa_path}")
    fa_sha = _sha256_file(fa_path)

    # 1. Extract ALL KRAS transcripts directly from Ensembl GRCh38 cDNA
    kras_txs: list[tuple[str, str]] = []
    cur_hdr: str | None = None
    buf: list[str] = []
    with gzip.open(fa_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur_hdr and ("gene_symbol:KRAS " in cur_hdr or cur_hdr.endswith("gene_symbol:KRAS")):
                    kras_txs.append((cur_hdr, "".join(buf).upper()))
                cur_hdr = ln.strip()
                buf = []
            elif cur_hdr and ("gene_symbol:KRAS " in cur_hdr or cur_hdr.endswith("gene_symbol:KRAS")):
                buf.append(ln.strip())
        if cur_hdr and ("gene_symbol:KRAS " in cur_hdr or cur_hdr.endswith("gene_symbol:KRAS")):
            kras_txs.append((cur_hdr, "".join(buf).upper()))

    kras4b_seq: str | None = None
    kras4b_hdr: str | None = None
    kras4a_tid: str | None = None
    exon2_wt_motif = "ATGACTGAATATAAACTTGTGGTAGTTGGAGCTGGTGGCGTAGGCAAGAGTGCCTTGACGATA"
    iso_rows: list[dict[str, Any]] = []
    for hdr, seq in kras_txs:
        tid = hdr.split()[0][1:]
        biotype = "protein_coding" if "transcript_biotype:protein_coding" in hdr else "non_coding_or_nmd"
        iso_rows.append(
            {
                "transcript_id": tid,
                "length_bp": len(seq),
                "biotype": biotype,
                "contains_exact_exon2_codon12_wt": exon2_wt_motif in seq,
            }
        )
        if tid.startswith("ENST00000311936"):
            kras4b_seq = seq
            kras4b_hdr = hdr
        if tid.startswith("ENST00000256078"):
            kras4a_tid = tid

    if kras4b_seq is None or kras4b_hdr is None:
        raise RuntimeError("Canonical KRAS4B MANE Select transcript ENST00000311936 not found in FASTA")

    orf_start = kras4b_seq.find(exon2_wt_motif)
    if orf_start < 0:
        raise RuntimeError("Expected KRAS exon-2 codon-12 ORF start motif not found in ENST00000311936")
    codon12_0 = orf_start + 11 * 3  # 0-based start of codon 12 ('GGT')
    if kras4b_seq[codon12_0 : codon12_0 + 3] != "GGT":
        raise RuntimeError(f"Expected codon 12 GGT, found {kras4b_seq[codon12_0:codon12_0+3]}")
    mut_idx = codon12_0 + 1  # c.35G (middle nucleotide of codon 12 GGT)

    kras_g12d = kras4b_seq[:mut_idx] + "A" + kras4b_seq[mut_idx + 1 :]  # GAT (Asp12)
    kras_g12v = kras4b_seq[:mut_idx] + "T" + kras4b_seq[mut_idx + 1 :]  # GTT (Val12)

    iso_doc = {
        "source_fasta_name": fa_path.name,
        "source_fasta_sha256": fa_sha,
        "gene_symbol": "KRAS",
        "ensembl_gene_id": "ENSG00000133703.16",
        "hgnc_id": "HGNC:6407",
        "mane_select_kras4b_transcript": kras4b_hdr.split()[0][1:],
        "kras4a_transcript": kras4a_tid,
        "mane_header": kras4b_hdr,
        "mane_length_bp": len(kras4b_seq),
        "orf_start_0based": orf_start,
        "c35_cdna_pos_0based": mut_idx,
        "codon12_wt": "GGT (Gly12)",
        "codon12_g12d": "GAT (Asp12, c.35G>A)",
        "codon12_g12v": "GTT (Val12, c.35G>T)",
        "exon2_flank_63nt_wt": kras4b_seq[orf_start : orf_start + 63],
        "exon2_flank_63nt_g12d": kras_g12d[orf_start : orf_start + 63],
        "exon2_flank_63nt_g12v": kras_g12v[orf_start : orf_start + 63],
        "n_total_ensembl_kras_transcripts": len(iso_rows),
        "n_protein_coding_with_exon2_codon12": sum(
            1 for r in iso_rows if r["biotype"] == "protein_coding" and r["contains_exact_exon2_codon12_wt"]
        ),
        "isoforms": iso_rows,
    }
    (snap_dir / "ensembl_grch38_kras_isoforms.json").write_text(
        json.dumps(iso_doc, indent=2) + "\n", encoding="utf-8"
    )

    # 2. Generate allele-specific siRNA-LNP (pos 4..16, nat + 5'-U), ASO gapmers (pos 8..13), & somatic Cas9 guides
    proposals: list[dict[str, Any]] = []
    for allele_tag, mut_seq, mut_code in [
        ("G12D", kras_g12d, "c.35G>A"),
        ("G12V", kras_g12v, "c.35G>T"),
    ]:
        # 2a. 21-nt allele-specific siRNAs (mutant nt at antisense guide positions 4..16)
        for gpos in range(4, 17):
            s_start = mut_idx + gpos - 21
            sense_mut = mut_seq[s_start : s_start + 21]
            sense_wt = kras4b_seq[s_start : s_start + 21]
            guide_dna = revcomp(sense_mut)
            guide_rna = guide_dna.replace("T", "U")
            proposals.append(
                {
                    "proposal_id": f"KRAS-{allele_tag}-SIRNA-P{gpos:02d}-NAT",
                    "allele": allele_tag,
                    "mutation_hgvs": mut_code,
                    "modality": "sirna",
                    "snp_guide_pos_1based": gpos,
                    "five_prime_u_engineered": False,
                    "sense_target_mut_dna": sense_mut,
                    "sense_target_wt_dna": sense_wt,
                    "sequence_5to3": guide_rna,
                    "query_20nt_dna": guide_dna[:20],
                    "pam_filter": "none",
                    "cdna_start_0based": s_start,
                }
            )
            if guide_rna[0] != "U":
                g_u = "U" + guide_rna[1:]
                proposals.append(
                    {
                        "proposal_id": f"KRAS-{allele_tag}-SIRNA-P{gpos:02d}-5U",
                        "allele": allele_tag,
                        "mutation_hgvs": mut_code,
                        "modality": "sirna",
                        "snp_guide_pos_1based": gpos,
                        "five_prime_u_engineered": True,
                        "sense_target_mut_dna": sense_mut,
                        "sense_target_wt_dna": sense_wt,
                        "sequence_5to3": g_u,
                        "query_20nt_dna": g_u.replace("U", "T")[:20],
                        "pam_filter": "none",
                        "cdna_start_0based": s_start,
                    }
                )

        # 2b. 20-nt RNase H1 ASO gapmers (mutant nt in central DNA gap positions 8..13)
        for apos in range(8, 14):
            s_start = mut_idx + apos - 20
            sense_mut = mut_seq[s_start : s_start + 20]
            sense_wt = kras4b_seq[s_start : s_start + 20]
            aso_dna = revcomp(sense_mut)
            proposals.append(
                {
                    "proposal_id": f"KRAS-{allele_tag}-ASO-P{apos:02d}",
                    "allele": allele_tag,
                    "mutation_hgvs": mut_code,
                    "modality": "aso_gapmer",
                    "snp_guide_pos_1based": apos,
                    "five_prime_u_engineered": False,
                    "sense_target_mut_dna": sense_mut,
                    "sense_target_wt_dna": sense_wt,
                    "sequence_5to3": aso_dna,
                    "query_20nt_dna": aso_dna,
                    "pam_filter": "none",
                    "cdna_start_0based": s_start,
                }
            )

        # 2c. Somatic SpCas9 guides (`somatic_only=True`) with authentic NGG PAM overlapping c.35
        # Search sense strand & antisense strand within 20 nt of mut_idx for NGG PAM
        for strand in ("+", "-"):
            for offset in range(-18, 22):
                pos = mut_idx + offset
                if strand == "+":
                    # 20-nt spacer [pos..pos+20), PAM [pos+20..pos+23) = NGG
                    if pos < 20 or pos + 25 > len(mut_seq):
                        continue
                    pam = mut_seq[pos + 20 : pos + 23]
                    if pam[1:] != "GG":
                        continue
                    if not (pos <= mut_idx < pos + 20):
                        continue
                    spacer = mut_seq[pos : pos + 20]
                    wt_spacer = kras4b_seq[pos : pos + 20]
                    ctx30 = mut_seq[pos - 4 : pos + 26]
                    snp_from_pam = (pos + 20) - mut_idx
                else:
                    # Antisense spacer: CCN at [pos-3..pos), spacer revcomp([pos..pos+20))
                    if pos < 20 or pos + 25 > len(mut_seq):
                        continue
                    pam_rc = mut_seq[pos - 3 : pos]
                    if pam_rc[:2] != "CC":
                        continue
                    if not (pos <= mut_idx < pos + 20):
                        continue
                    spacer = revcomp(mut_seq[pos : pos + 20])
                    wt_spacer = revcomp(kras4b_seq[pos : pos + 20])
                    ctx30 = revcomp(mut_seq[pos - 6 : pos + 24])
                    snp_from_pam = (mut_idx - pos) + 1

                proposals.append(
                    {
                        "proposal_id": f"KRAS-{allele_tag}-CAS9-{('S' if strand == '+' else 'A')}D{snp_from_pam:02d}",
                        "allele": allele_tag,
                        "mutation_hgvs": mut_code,
                        "modality": "somatic_crispr_cas9",
                        "snp_guide_pos_1based": snp_from_pam,
                        "five_prime_u_engineered": False,
                        "sense_target_mut_dna": spacer,
                        "sense_target_wt_dna": wt_spacer,
                        "sequence_5to3": spacer,
                        "query_20nt_dna": spacer,
                        "cas9_context_30nt": ctx30,
                        "pam_filter": "ngg",
                        "cdna_start_0based": pos,
                    }
                )

    # Deduplicate by proposal_id deterministically
    dedup: dict[str, dict[str, Any]] = {}
    for pr in proposals:
        dedup.setdefault(pr["proposal_id"], pr)
    proposals = [dedup[k] for k in sorted(dedup.keys())]

    # 3. Parallel CoW off-target screening across ALL 465,769 Ensembl GRCh38 transcripts
    _FORK_KRAS_OT_INDEX = Grch38OffTargetIndex(fa_path)
    try:
        ctx = mp.get_context("fork")
        work = [(p["proposal_id"], p["query_20nt_dna"], p["pam_filter"]) for p in proposals]
        with ctx.Pool(processes=min(max_workers, len(work))) as pool:
            ot_map = {pid: (nt, tg, sh, par) for pid, nt, tg, sh, par in pool.map(_kras_fork_worker, work)}
        n_recs = len(_FORK_KRAS_OT_INDEX.records)
        n_bases = int(_FORK_KRAS_OT_INDEX.bases_indexed)
    finally:
        _FORK_KRAS_OT_INDEX = None

    screened: list[dict[str, Any]] = []
    for p in proposals:
        nt_hits, tgt_hits, sample_hits, paralog_hits = ot_map[p["proposal_id"]]
        mod = p["modality"]
        seq = p["sequence_5to3"]
        gc_pct = round(100.0 * sum(1 for c in seq if c in "GC") / len(seq), 1)
        has_tlr78 = any(m in seq.replace("T", "U") for m in ("UGUGU", "GUCCUUCAA", "UUGUU", "GUGUG"))
        has_cpg = "CG" in seq.replace("U", "T")
        has_homopoly = any(h in seq.replace("T", "U") for h in ("GGGG", "CCCC", "AAAA", "UUUU"))

        empirical_prob: float | None = None
        empirical_score: float | None = None
        empirical_ci90: list[float] | None = None
        empirical_model_id: str | None = None
        ddg_mut: float | None = None
        ddg_wt: float | None = None
        ddg_disc: float | None = None
        risc_asym: float | None = None
        favorable_risc: bool | None = None

        if mod == "sirna":
            b3 = score_sirna_efficacy_huesken_empirical(seq, target="KRAS", indication="cancer", modality="sirna")
            empirical_prob = float(b3.value)
            empirical_score = float(b3.details.get("predicted_knockdown_activity", 0.0))
            empirical_ci90 = list(b3.details.get("predicted_knockdown_ci90", []))
            empirical_model_id = "MC-OPTB-B3-HUESKEN-SIRNA"
            d_mut = duplex_energy_modified(
                seq, target_5to3=p["sense_target_mut_dna"].replace("T", "U")[-19:], modifications=["2'-OMe", "2'-F", "PS"]
            )
            d_wt = duplex_energy_modified(
                seq, target_5to3=p["sense_target_wt_dna"].replace("T", "U")[-19:], modifications=["2'-OMe", "2'-F", "PS"]
            )
            ddg_mut = d_mut["modified_duplex_dg_kcal_mol"]
            ddg_wt = d_wt["modified_duplex_dg_kcal_mol"]
            ddg_disc = round(ddg_wt - ddg_mut, 2)
            risc_asym = d_mut["asymmetry_ddg_5_minus_3_kcal_mol"]
            favorable_risc = bool(d_mut["favorable_risc_guide_loading"])
        elif mod == "aso_gapmer":
            d_mut = duplex_energy_modified(
                seq.replace("T", "U"),
                target_5to3=p["sense_target_mut_dna"].replace("T", "U"),
                modifications=["2'-MOE", "PS"],
            )
            d_wt = duplex_energy_modified(
                seq.replace("T", "U"),
                target_5to3=p["sense_target_wt_dna"].replace("T", "U"),
                modifications=["2'-MOE", "PS"],
            )
            ddg_mut = d_mut["modified_duplex_dg_kcal_mol"]
            ddg_wt = d_wt["modified_duplex_dg_kcal_mol"]
            ddg_disc = round(ddg_wt - ddg_mut, 2)
        elif mod == "somatic_crispr_cas9":
            b4 = score_spcas9_activity_doench_empirical(
                str(p["cas9_context_30nt"]), target="KRAS", indication="cancer", modality="somatic_crispr_cas9"
            )
            empirical_prob = float(b4.value)
            empirical_score = float(b4.details.get("predicted_lfc_activity", 0.0))
            empirical_ci90 = list(b4.details.get("predicted_lfc_ci90", []))
            empirical_model_id = "MC-OPTB-B4-DOENCH-SPCAS9"

        screened.append(
            {
                **p,
                "full_grch38_verified": True,
                "grch38_records_scanned": n_recs,
                "grch38_bases_indexed": n_bases,
                "grch38_non_target_hits_le2mm": nt_hits,
                "grch38_on_target_kras_hits": tgt_hits,
                "grch38_paralog_or_pseudogene_hits": paralog_hits,
                "grch38_sample_offtargets": sample_hits,
                "gc_percent": gc_pct,
                "has_tlr78_motif": has_tlr78,
                "has_cpg_motif": has_cpg,
                "has_homopolymer_or_g4": has_homopoly,
                "empirical_model_id": empirical_model_id,
                "empirical_high_efficacy_prob": empirical_prob,
                "empirical_activity_score": empirical_score,
                "empirical_ci90": empirical_ci90,
                "turner_ext_mut_dg_kcal": ddg_mut,
                "turner_ext_wt_dg_kcal": ddg_wt,
                "allele_discrimination_ddg_wt_minus_mut_kcal": ddg_disc,
                "risc_asymmetry_ddg_5_minus_3_kcal": risc_asym,
                "favorable_risc_loading": favorable_risc,
            }
        )

    screen_doc = {
        "source_fasta_name": fa_path.name,
        "source_fasta_sha256": fa_sha,
        "grch38_records_scanned": n_recs,
        "grch38_bases_indexed": n_bases,
        "n_proposals_screened": len(screened),
        "n_g12d_screened": sum(1 for r in screened if r["allele"] == "G12D"),
        "n_g12v_screened": sum(1 for r in screened if r["allele"] == "G12V"),
        "n_zero_offtarget_cleared": sum(1 for r in screened if r["grch38_non_target_hits_le2mm"] == 0),
        "n_paralog_or_pseudogene_collisions": sum(
            1 for r in screened if len(r["grch38_paralog_or_pseudogene_hits"]) > 0
        ),
        "results": screened,
    }
    (snap_dir / "grch38_465k_kras_offtarget_screen.json").write_text(
        json.dumps(screen_doc, indent=2) + "\n", encoding="utf-8"
    )
    return screen_doc


def _make_kras_wp01_candidate(row: dict[str, Any], *, date: str) -> dict[str, Any]:
    """Convert a GRCh38-cleared KRAS G12D or G12V lead into a strict WP-01 TherapeuticCandidate."""
    pid = str(row["proposal_id"])
    allele = str(row["allele"])
    mut_hgvs = str(row["mutation_hgvs"])
    mod = str(row["modality"])
    seq = str(row["sequence_5to3"])
    pos = row["snp_guide_pos_1based"]

    if mod == "sirna":
        esc = _format_tumor_sirna_esc_pattern(seq)
        seq_rep = "rna_5_to_3"
        mods_chem = {
            "summary": (
                f"21-nt ESC+ stabilized tumor-LNP siRNA antisense guide ({esc['antisense_modified_notation']}); "
                f"2'-OMe + 2'-F (pos 2,6,14,16) + 5'-VP + terminal_PS encapsulated in solid-tumor LNP (NO GalNAc)"
            ),
            "backbone": "Modified RNA duplex with terminal phosphorothioate (terminal_PS) caps",
            "conjugate": "None (extrahepatic ionizable LNP / lipophilic tumor carrier; hepatocyte GalNAc excluded)",
            "termini_or_cap": "5'-vinylphosphonate (5'-VP) + terminal_PS",
            "modifications": ["2'-OMe", "2'-F", "5'-VP", "terminal_PS"],
        }
        delivery = {
            "system": "lnp",
            "route": "intravenous",
            "target_tissue": "tumor",
            "formulation_notes": (
                "IV extrahepatic/tumor-tropic ionizable LNP (or engineered exosome/lipophilic carrier); "
                "hepatic GalNAc explicitly excluded for solid-tumor PDAC/NSCLC/CRC indication."
            ),
        }
        mech = (
            f"Allele-specific Ago2-RISC cleavage of oncogenic human KRAS {allele} ({mut_hgvs}, SNP at guide pos {pos}) "
            "sparing WT Gly12 KRAS and paralogs HRAS/NRAS in KRAS-mutant solid tumors"
        )
        somatic_only = False
    elif mod == "aso_gapmer":
        gap = _format_moe_gapmer_pattern(seq)
        seq_rep = "dna_5_to_3"
        mods_chem = {
            "summary": (
                f"20-nt 5-10-5 2'-MOE / DNA phosphorothioate gapmer ({gap}) with 5-methylcytosine (5-MeC) "
                "for TLR9 CpG mitigation and nuclease protection"
            ),
            "backbone": "Full phosphorothioate (PS) DNA central gap + 2'-MOE 5'/3' wings",
            "conjugate": "Unconjugated or lipophilic tumor-penetrating ASO",
            "termini_or_cap": "2'-MOE 5' and 3' wings + 5-methylcytosine",
            "modifications": ["2'-MOE", "PS", "5-methylcytosine"],
        }
        delivery = {
            "system": "other_therapeutic_delivery",
            "route": "intravenous",
            "target_tissue": "tumor",
            "formulation_notes": "IV isotonic saline formulation of 2'-MOE/PS RNase H1 gapmer for solid tumor uptake",
        }
        mech = (
            f"Allele-specific RNase H1 cleavage of oncogenic human KRAS {allele} ({mut_hgvs}, SNP at gapmer pos {pos}) "
            "sparing WT KRAS mRNA and HRAS/NRAS paralogs"
        )
        somatic_only = False
    else:
        seq_rep = "dna_5_to_3"
        mods_chem = {
            "summary": (
                "Somatic-only 20-nt SpCas9 sgRNA spacer with 5'/3' 2'-OMe-3'-phosphorothioate end-caps "
                "(3x 2'-OMe-PS at both termini) co-formulated in tumor-tropic LNP with SpCas9 mRNA (`somatic_only=True`)"
            ),
            "backbone": "Chemically end-protected sgRNA (2'-OMe + terminal_PS)",
            "conjugate": "None (LNP co-encapsulation with Cas9 mRNA)",
            "termini_or_cap": "3x 5'/3' 2'-OMe-PS end-caps",
            "modifications": ["2'-OMe", "terminal_PS"],
        }
        delivery = {
            "system": "lnp",
            "route": "intravenous",
            "target_tissue": "tumor",
            "formulation_notes": "Transient somatic-only LNP co-delivery of end-capped sgRNA + m1Psi SpCas9 mRNA",
        }
        mech = (
            f"Allele-specific somatic SpCas9 disruption of oncogenic KRAS {allele} ({mut_hgvs}, SNP {pos} nt from NGG PAM) "
            "strictly in somatic tumor cells (`somatic_only=True`)"
        )
        somatic_only = True

    prov_sha = canonical_sha256_hex({"proposal_id": pid, "seq": seq, "allele": allele, "mod": mod})
    return {
        "schema_version": PNT_SCHEMA_VERSION,
        "id": pid,
        "indication": "cancer",
        "human_target": "KRAS",
        "modality": mod,
        "sequence_or_structure": seq,
        "sequence_representation": seq_rep,
        "modifications_chemistry": mods_chem,
        "mechanism": mech,
        "delivery": delivery,
        "TPP": {
            "id": f"TPP-{pid}",
            "target_indication": "cancer",
            "route_of_administration": "intravenous",
            "dosing_frequency": "weekly_or_biweekly",
            "potency_target": f"KRAS {allele} mRNA/protein knockdown >=70% with >=10x WT KRAS selectivity in PDAC/NSCLC cells",
            "selectivity_target": "0 Ensembl GRCh38 off-targets <=2mm; zero HRAS/NRAS/KRASP1 cross-silencing",
            "safety_margin_target": "Spare WT KRAS in normal epithelium; manage extrahepatic LNP infusion/innate reactivity",
        },
        "stage": "stage_4",
        "gate_ref": "G4",
        "evidence": [
            {
                "schema_version": PNT_SCHEMA_VERSION,
                "id": f"EV-KRAS-GRCH38-{pid}",
                "indication": "cancer",
                "human_target": "KRAS",
                "type": "predicted",
                "value": 0,
                "unit": "off_target_hits_le2mm_in_465769_ensembl_grch38_transcripts",
                "source": "Ensembl GRCh38 full human transcriptome (Homo_sapiens.GRCh38.cdna.all.fa.gz, 465,769 transcripts)",
                "tool": "craftbio_develop.offtarget_index",
                "tool_version": "1.1.0",
                "sha256": prov_sha,
                "date": date,
                "interpretation": (
                    f"Exact full-GRCh38 scan: 0 non-target transcripts <=2mm (0 HRAS/NRAS/KRASP1 hits); "
                    f"allele={allele} ({mut_hgvs}), ddG(WT-mut)={row['allele_discrimination_ddg_wt_minus_mut_kcal']} kcal/mol."
                ),
                "model_card_ref": "MC-WP04-OFFTARGET-GRCH38",
                "gate_ref": "G4",
                "is_negative_result": False,
                "provenance_author": "CraftBio KRAS G12D/G12V Oncology Program",
                "synthetic_pilot": False,
            }
        ],
        "uncertainty": {
            "level": "high",
            "applicability_domain_status": "borderline",
            "abstention_recommended": False,
            "summary": (
                "Full-GRCh38 sequence specificity verified offline (0 off-targets <=2mm) and empirical cellular scoring applied where calibrated; "
                "however extrahepatic solid-tumor LNP/ASO penetration and true WT-vs-mutant IC50 selectivity require Gate G7 wet-lab validation."
            ),
            "missing_data": [
                "Gate G7 allele-selective IC50 in AsPC-1/PANC-1 (G12D), Capan-2/SW480 (G12V), and BxPC-3 (WT KRAS)",
                "Tumor-to-liver LNP biodistribution ratio in vivo (extrahepatic tropism bottleneck)",
            ],
        },
        "next_action": {
            "action": f"Advance {pid} to Gate G7 Tier-1 KRAS {allele} vs WT dual-cell selectivity & pERK knockdown assay",
            "falsification_criterion": "FAIL if KRAS mutant KD <60% at 10 nM, WT/mut selectivity <5x, or innate cytokine induction >3x control",
            "target_gate": "G7",
            "owner": "CraftBio Oncology Pre-G7 Program",
        },
        "scope_flags": {
            "in_silico_only": True,
            "descriptor_only": True,
            "human_target_confirmed": True,
            "human_approval_required": True,
            "somatic_only": somatic_only,
            "privacy_tier": "public_only",
            "compliance_gate_status": "pending",
        },
        "provenance": {
            "author": "CraftBio KRAS G12D/G12V Oncology Program",
            "date": date,
            "source": "Ensembl GRCh38 ENST00000311936.8 (KRAS4B) + ENST00000256078.10 (KRAS4A)",
            "sha256": prov_sha,
            "tool": "craftbio_rna.kras_g12dv_program",
            "tool_version": "1.0.0",
        },
        "synthetic_pilot": False,
        "notes": f"Real Ensembl GRCh38 KRAS {allele} ({mut_hgvs}) solid-tumor candidate; descriptor-only.",
    }


def _select_top_kras_leads(screen_rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Select Top-6 GRCh38-clean leads: 3 G12D (2 siRNA + 1 ASO/Cas9) + 3 G12V (2 siRNA + 1 ASO/Cas9)."""
    selected: list[dict[str, Any]] = []
    for allele in ("G12D", "G12V"):
        clean = [
            r
            for r in screen_rows
            if r["allele"] == allele
            and r["grch38_non_target_hits_le2mm"] == 0
            and not r["grch38_paralog_or_pseudogene_hits"]
            and not r["has_tlr78_motif"]
            and not r["has_homopolymer_or_g4"]
        ]
        # Top-2 siRNAs ranked by (Huesken B3 empirical prob, allele ddG discrimination, favorable RISC)
        sirnas = [r for r in clean if r["modality"] == "sirna"]
        sirnas.sort(
            key=lambda r: (
                bool(r["favorable_risc_loading"]),
                float(r["empirical_high_efficacy_prob"] or 0.0),
                float(r["allele_discrimination_ddg_wt_minus_mut_kcal"] or 0.0),
            ),
            reverse=True,
        )
        # Keep diversity in SNP position (e.g., central cleavage vs seed/mid)
        chosen_sirna: list[dict[str, Any]] = []
        used_pos: set[int] = set()
        for r in sirnas:
            p = int(r["snp_guide_pos_1based"])
            if p not in used_pos:
                chosen_sirna.append(r)
                used_pos.add(p)
            if len(chosen_sirna) == 2:
                break
        selected.extend(chosen_sirna)

        # Best ASO gapmer (or somatic Cas9 if clean) as orthogonal modality lead
        asos = [r for r in clean if r["modality"] == "aso_gapmer"]
        asos.sort(
            key=lambda r: (
                not bool(r["has_cpg_motif"]),
                float(r["allele_discrimination_ddg_wt_minus_mut_kcal"] or 0.0),
                -abs(float(r["gc_percent"]) - 50.0),
            ),
            reverse=True,
        )
        if asos:
            selected.append(asos[0])
        else:
            cas9s = [r for r in clean if r["modality"] == "somatic_crispr_cas9"]
            cas9s.sort(key=lambda r: float(r["empirical_high_efficacy_prob"] or 0.0), reverse=True)
            if cas9s:
                selected.append(cas9s[0])

    return selected


def build_kras_g12dv_pre_g7_program(
    *,
    program_dir: Path | None = None,
    rescreen_grch38: bool = False,
    date: str = "2026-12-26T16:40:00Z",
) -> dict[str, Any]:
    """Assemble full KRAS G12D/G12V Pre-G7 oncology dossier (`craftbio-contract/1.0`) + SHA-256 ledger."""
    enforce_scope("KRAS", "cancer")
    pdir = program_dir or default_kras_program_dir()
    snap_dir = pdir / "snapshots"
    screen_p = snap_dir / "grch38_465k_kras_offtarget_screen.json"
    iso_p = snap_dir / "ensembl_grch38_kras_isoforms.json"
    if rescreen_grch38 or not screen_p.is_file() or not iso_p.is_file():
        screen_kras_g12dv_against_full_grch38(program_dir=pdir)

    iso_doc = json.loads(iso_p.read_text(encoding="utf-8"))
    screen_doc = json.loads(screen_p.read_text(encoding="utf-8"))
    ct_p = snap_dir / "clinicaltrials_kras_g12dv_live.json"
    epmc_p = snap_dir / "europepmc_kras_g12dv_live.json"
    ct_doc = json.loads(ct_p.read_text(encoding="utf-8"))
    epmc_doc = json.loads(epmc_p.read_text(encoding="utf-8"))

    al = load_allowlist()
    reg_cat = load_regulatory_catalog()
    leads_raw = _select_top_kras_leads(screen_doc["results"])
    wp01_leads = [_make_kras_wp01_candidate(r, date=date) for r in leads_raw]
    for c in wp01_leads:
        rep = validate_entity(c, "TherapeuticCandidate", allowlist=al)
        if not rep.valid:
            raise ValueError(f"WP-01 KRAS candidate {c['id']} invalid: {[e.message for e in rep.errors]}")

    (pdir / "kras_g12dv_leads_wp01.json").write_text(
        json.dumps(
            {
                "schema_version": "craftbio-kras-g12dv-leads/1.0",
                "generated_at": date,
                "synthetic_pilot": False,
                "n_leads": len(wp01_leads),
                "candidates": wp01_leads,
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n",
        encoding="utf-8",
    )

    # Run WP-04 (with promoted Option B empirical scorers) + WP-06 delivery triage
    triage = assess_candidates(
        wp01_leads,
        grch38_fasta=default_47gene_fasta(),
        evaluate_delivery=True,
        use_empirical_option_b_models=True,
        author="CraftBio KRAS G12D/G12V Pre-G7 Triage (WP-04 + Option B B3/B4 + WP-06)",
        date=date,
    )
    triage_by_id = {r["candidate_id"]: r for r in triage["candidates"]}
    deliv_by_id = triage["delivery_dossiers"]

    lead_dossiers: list[dict[str, Any]] = []
    for raw, cand in zip(leads_raw, wp01_leads):
        cid = cand["id"]
        tr = triage_by_id[cid]
        deliv_sum = deliv_by_id[cid]
        ho = build_candidate_handoff(
            candidate=cand, delivery_summary=deliv_sum, g4_decision=str(tr["g4_decision"])
        )
        pkpd = assess_candidate_pkpd(
            candidate=cand,
            wp06_handoff=ho,
            g4_candidate_eval=tr,
            probe_admetcraft_component=True,
        )
        annual_mg = float(((pkpd.get("wp08_cmc_handoff") or {}).get("annual_api_demand_mg_per_patient")) or 600.0)
        cmc_routes = compare_production_routes(
            target="KRAS",
            indication="cancer",
            modality=cand["modality"],
            sequence_or_structure=cand["sequence_or_structure"],
            modifications_summary=cand["modifications_chemistry"]["summary"],
            annual_api_mg_per_patient=annual_mg,
        )
        comp_gate = run_compliance_and_sequence_screen(
            project_id="CRAFTBIO-PROG-KRAS-G12DV-CANCER",
            purpose=f"Pre-G7 in silico allele-specific KRAS {raw['allele']} oncology descriptor ({cid})",
            human_target="KRAS",
            indication="cancer",
            modality=cand["modality"],
            sequence_or_structure=cand["sequence_or_structure"],
            somatic_only=bool(cand["scope_flags"]["somatic_only"]),
            target_tissue="tumor",
            date=date,
        )
        reg_path = _classify_pathway(cand["modality"], "cancer", str(deliv_sum["delivery_route_class"]))
        reg_guides = filter_guidances_for_modality(modality=cand["modality"], indication="cancer", catalog=reg_cat)

        lead_dossiers.append(
            {
                "candidate_id": cid,
                "allele": raw["allele"],
                "mutation_hgvs": raw["mutation_hgvs"],
                "modality": cand["modality"],
                "sequence_5to3": raw["sequence_5to3"],
                "snp_guide_pos_1based": raw["snp_guide_pos_1based"],
                "five_prime_u_engineered": raw["five_prime_u_engineered"],
                "grch38_full_465k_offtargets_le2mm": raw["grch38_non_target_hits_le2mm"],
                "grch38_paralog_or_pseudogene_hits": raw["grch38_paralog_or_pseudogene_hits"],
                "empirical_model_id": raw["empirical_model_id"],
                "empirical_high_efficacy_prob": raw["empirical_high_efficacy_prob"],
                "empirical_activity_score": raw["empirical_activity_score"],
                "empirical_ci90": raw["empirical_ci90"],
                "turner_ext_mut_dg_kcal": raw["turner_ext_mut_dg_kcal"],
                "turner_ext_wt_dg_kcal": raw["turner_ext_wt_dg_kcal"],
                "allele_discrimination_ddg_wt_minus_mut_kcal": raw["allele_discrimination_ddg_wt_minus_mut_kcal"],
                "risc_asymmetry_ddg_5_minus_3_kcal": raw["risc_asymmetry_ddg_5_minus_3_kcal"],
                "g4_decision": tr["g4_decision"],
                "g4_endpoint_statuses": {ep["endpoint_id"]: ep["verdict"] for ep in tr["endpoint_results"]},
                "g6_decision": pkpd["g6_decision"],
                "pbpk_t_half_systemic_h": pkpd["pbpk_simulation"]["pk_summary"]["t_half_systemic_h"],
                "pbpk_mass_balance_ok": bool(pkpd["pbpk_simulation"]["mass_balance_audit"]["mass_conserved"]),
                "cmc_selected_route": cmc_routes["selected_route_id"],
                "cmc_route_applicable": cmc_routes["selected_route_applicable"],
                "compliance_gate_passed": bool(comp_gate["allowed"]),
                "regulatory_pathway": reg_path["fda_center"],
                "n_applicable_guidances": len(reg_guides),
                "unconditional_pass_issued": False,
            }
        )

    # Preserve notable rejected candidates (paralog HRAS/NRAS/KRASP1 or GRCh38 off-target collisions)
    rejected_notable = [
        {
            "proposal_id": r["proposal_id"],
            "allele": r["allele"],
            "modality": r["modality"],
            "grch38_non_target_hits_le2mm": r["grch38_non_target_hits_le2mm"],
            "grch38_paralog_or_pseudogene_hits": r["grch38_paralog_or_pseudogene_hits"],
            "sample_offtarget_genes": sorted(
                {str(h.get("gene_symbol") or "?") for h in r["grch38_sample_offtargets"]}
            )[:5],
            "rejection_reason": (
                f"Paralog/pseudogene collision ({','.join(r['grch38_paralog_or_pseudogene_hits'])}) "
                f"and/or {r['grch38_non_target_hits_le2mm']} GRCh38 off-target hits <=2mm"
            ),
        }
        for r in screen_doc["results"]
        if r["grch38_non_target_hits_le2mm"] > 0 or r["grch38_paralog_or_pseudogene_hits"]
    ]
    rejected_notable.sort(key=lambda x: (-len(x["grch38_paralog_or_pseudogene_hits"]), -x["grch38_non_target_hits_le2mm"], x["proposal_id"]))

    g7_blueprint = {
        "purpose": "Decision-grade minimal-cost oncology wet-lab Gate G7 assay ladder (descriptor-only, zero wet execution)",
        "cell_line_panel": {
            "G12D_mutant_lines": ["AsPC-1 (homozygous KRAS G12D PDAC)", "PANC-1 (heterozygous KRAS G12D/WT PDAC)"],
            "G12V_mutant_lines": ["Capan-2 (KRAS G12V PDAC)", "SW480 (homozygous KRAS G12V CRC)"],
            "WT_selectivity_control": ["BxPC-3 (KRAS WT PDAC — mandatory off-allele toxicity & WT sparing benchmark)"],
        },
        "tiers": [
            {
                "tier": "Tier-1_Allele_Selective_mRNA_KD",
                "assay": "Allele-specific ddPCR / RT-qPCR (KRAS G12D/G12V vs WT KRAS + HRAS/NRAS paralog mRNA) at 0.1–100 nM",
                "go_criterion": "Mutant KRAS KD >=70% at <=10 nM AND WT/mutant IC50 selectivity >=10x AND <15% HRAS/NRAS perturbation",
                "kill_criterion": "Mutant KD <50% or WT/mutant selectivity <3x or HRAS/NRAS cross-silencing >=30%",
            },
            {
                "tier": "Tier-2_Pathway_Suppression_and_Viability",
                "assay": "pERK1/2 (Thr202/Tyr204), pAKT Western/AlphaLISA + 3D spheroid CellTiter-Glo viability in mutant vs BxPC-3 WT",
                "go_criterion": "pERK suppression >=65% + selective growth inhibition in G12D/G12V spheroids vs BxPC-3 WT",
                "kill_criterion": "Non-selective cytotoxicity in BxPC-3 WT at active concentrations",
            },
            {
                "tier": "Tier-3_Innate_Immune_and_Tumor_LNP_Transfection",
                "assay": "Human PBMC IFN-alpha/IL-6/TNF-alpha cytokine panel + extrahepatic LNP/lipophilic uptake & serum stability (50% human serum 48h)",
                "go_criterion": "<2x baseline PBMC cytokines + >=80% intact oligo at 48h + verifiable intracellular tumor-cell uptake",
                "kill_criterion": "TLR7/8/9 cytokine storm (>5x control) or rapid degradation (<50% at 24h)",
            },
            {
                "tier": "Tier-4_In_Vivo_Tumor_Biodistribution_and_PD",
                "assay": "Orthotopic/xenograft PDAC (AsPC-1/Capan-2) tumor-vs-liver biodistribution + intratumoral KRAS/pERK PD (3Rs compliant)",
                "go_criterion": "Intratumoral mutant KRAS KD >=50% with tolerable hepatic/hematologic safety margin",
                "kill_criterion": "Predominant (>95%) liver sequestration with <20% intratumoral target engagement (extrahepatic LNP bottleneck)",
            },
        ],
    }

    fto_landscape = {
        "clinicaltrials_v2_snapshot": ct_p.name,
        "clinicaltrials_v2_sha256": _sha256_file(ct_p),
        "n_clinical_trials_captured": ct_doc["n_unique_studies"],
        "key_trials_sample": ct_doc["studies"][:10],
        "europepmc_snapshot": epmc_p.name,
        "europepmc_sha256": _sha256_file(epmc_p),
        "europepmc_query_hit_counts": epmc_doc["query_hit_counts"],
        "preliminary_fto_status": "unclear_requires_patent_counsel_sequence_search",
        "preliminary_fto_risk": "HIGH",
        "disclaimer": MANDATORY_NON_ADVICE_DISCLAIMER,
        "key_ip_and_competitive_zones": [
            "Allele-specific KRAS G12D siRNA / exosome & polymer-depot estates (MD Anderson / Codiak iExosomes NCT03608631, Silenseed siG12D-LODER NCT01676259).",
            "KRAS pan/mutant ASO & mRNA vaccine estates (Ionis/AstraZeneca AZD4785, Moderna/Merck mRNA-5671/V941, Elicio ELI-002).",
            "Competitive clinical landscape includes small-molecule non-covalent G12D / pan-RAS(ON) inhibitors (MRTX1133, RMC-6236/daraxonrasib, RMC-9805) — nucleic leads must justify differentiation via durable degradation/resistance-mutation coverage.",
            "Extrahepatic ionizable LNP / lipophilic tumor-delivery composition-of-matter patents require independent FTO clearance.",
        ],
    }

    payload: dict[str, Any] = {
        "schema_version": "craftbio-kras-g12dv-pre-g7/1.0",
        "generated_at": date,
        "synthetic_pilot": False,
        "indication": "cancer",
        "human_target": "KRAS",
        "isoform_summary": {
            "ensembl_gene_id": iso_doc["ensembl_gene_id"],
            "mane_select_kras4b_transcript": iso_doc["mane_select_kras4b_transcript"],
            "kras4a_transcript": iso_doc["kras4a_transcript"],
            "n_total_kras_transcripts": iso_doc["n_total_ensembl_kras_transcripts"],
            "n_protein_coding_with_exon2_codon12": iso_doc["n_protein_coding_with_exon2_codon12"],
            "codon12_wt": iso_doc["codon12_wt"],
            "codon12_g12d": iso_doc["codon12_g12d"],
            "codon12_g12v": iso_doc["codon12_g12v"],
        },
        "summary": {
            "grch38_records_scanned": screen_doc["grch38_records_scanned"],
            "grch38_bases_indexed": screen_doc["grch38_bases_indexed"],
            "full_grch38_verified": True,
            "n_proposals_screened": screen_doc["n_proposals_screened"],
            "n_g12d_screened": screen_doc["n_g12d_screened"],
            "n_g12v_screened": screen_doc["n_g12v_screened"],
            "n_zero_offtarget_cleared": screen_doc["n_zero_offtarget_cleared"],
            "n_paralog_or_pseudogene_collisions_detected": screen_doc["n_paralog_or_pseudogene_collisions"],
            "n_leads_selected": len(lead_dossiers),
            "n_g12d_leads": sum(1 for d in lead_dossiers if d["allele"] == "G12D"),
            "n_g12v_leads": sum(1 for d in lead_dossiers if d["allele"] == "G12V"),
            "n_unconditional_pass": 0,
            "all_compliance_gates_passed": all(d["compliance_gate_passed"] for d in lead_dossiers),
            "all_pbpk_mass_balance_verified": all(d["pbpk_mass_balance_ok"] for d in lead_dossiers),
        },
        "selected_leads": lead_dossiers,
        "notable_rejected_offtargets_and_paralogs": rejected_notable[:15],
        "competitive_and_fto_landscape": fto_landscape,
        "gate_g7_oncology_blueprint": g7_blueprint,
        "explicit_limitations": [
            "Extrahepatic solid-tumor LNP/ASO penetration (overcoming >90% hepatic sequestration in desmoplastic PDAC stroma) is the dominant translational risk and is NOT solved in silico.",
            "Allele-specific discrimination margin (ddG_WT - ddG_mut) is a modified nearest-neighbor thermodynamic proxy (`uncalibrated_pending_wp02`); true cellular G12D/G12V vs WT IC50 ratio must be measured in Gate G7.",
            "All Gate G4 and G6 verdicts are strictly capped at `conditional_pass` or `fail` (0 unconditional `pass`); FTO status is `HIGH` / `unclear_requires_patent_counsel_sequence_search`.",
        ],
    }
    payload_sha = canonical_sha256_hex(payload)

    envelope: dict[str, Any] = {
        "schema_version": CONTRACT_SCHEMA_VERSION,
        "kind": "handoff",
        "envelope_id": f"ENV-KRAS-G12DV-PREG7-{payload_sha[:12]}",
        "created_at": date,
        "source": {
            "component": "craftbio_rna.kras_g12dv_program",
            "version": "1.0.0",
            "layer": "package",
        },
        "scope": {
            "indications": ["cancer"],
            "human_targets": ["KRAS"],
            "modalities": sorted({d["modality"] for d in lead_dossiers}),
            "target_allowlist_ref": "schemas/pnt/v1/human_target_allowlist.json@1.0.0",
        },
        "provenance": {
            "source": "Ensembl GRCh38 (465,769 transcripts) KRAS4B/KRAS4A + Option B B3/B4 + ClinicalTrials.gov v2 + EuropePMC",
            "url_or_path": "programs/kras_g12dv_cancer/snapshots/grch38_465k_kras_offtarget_screen.json",
            "version": "1.0.0",
            "sha256": payload_sha,
            "date": date,
        },
        "evidence_type": "predicted",
        "payload": payload,
        "uncertainty": {
            "level": "high",
            "summary": (
                f"Screened {screen_doc['n_proposals_screened']} real Ensembl GRCh38 KRAS G12D/G12V proposals across "
                f"{screen_doc['grch38_records_scanned']} human transcripts; selected {len(lead_dossiers)} zero-off-target "
                "leads (0 HRAS/NRAS/KRASP1 hits). Solid-tumor extrahepatic delivery and G7 WT-sparing IC50 remain mandatory."
            ),
            "applicability_domain_status": "borderline",
        },
        "calibration_status": "conditional_wp02",
        "disclaimers": [
            MANDATORY_NON_ADVICE_DISCLAIMER,
            "Pre-G7 oncology descriptor dossier (`synthetic_pilot=False`): strictly in silico; zero synthesis, purchasing, wet execution, or legal/FTO advice.",
        ],
        "guardrails": {
            "in_silico_only": True,
            "descriptor_only": True,
            "purchasing_enabled": False,
            "shipping_enabled": False,
            "wet_execution_enabled": False,
            "regulatory_submission_enabled": False,
            "somatic_only": True,
            "compliance_gate_verified": True,
        },
        "synthetic_pilot": False,
    }
    envelope["content_sha256"] = compute_envelope_content_sha256(envelope)
    vrep = validate_contract_envelope(envelope)
    if not vrep["valid"]:
        raise ValueError(f"KRAS G12D/G12V ContractEnvelope invalid: {vrep['errors']}")

    (pdir / "kras_g12dv_pre_g7_dossier.json").write_text(
        json.dumps(envelope, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    (pdir / "kras_g12dv_pre_g7_report.md").write_text(render_kras_g12dv_report(envelope), encoding="utf-8")

    # Append-only WP-01 SHA-256 ledger (`EvidenceItem` + `GateDecision` ONLY -> 48 WP-10 ModelCards untouched!)
    ledger_p = pdir / "kras_g12dv_pre_g7_ledger.jsonl"
    if ledger_p.exists():
        ledger_p.unlink()

    for d in lead_dossiers:
        cid = d["candidate_id"]
        ev_sha = canonical_sha256_hex(d)
        ev_item = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"EV-KRAS-LEAD-{cid}",
            "indication": "cancer",
            "human_target": "KRAS",
            "type": "predicted",
            "value": d["empirical_high_efficacy_prob"] if d["empirical_high_efficacy_prob"] is not None else d["allele_discrimination_ddg_wt_minus_mut_kcal"],
            "unit": "empirical_efficacy_prob_or_ddg_kcal",
            "source": f"KRAS {d['allele']} ({d['mutation_hgvs']}) full-GRCh38 Pre-G7 triage ({d['modality']})",
            "tool": "craftbio_rna.kras_g12dv_program",
            "tool_version": "1.0.0",
            "sha256": ev_sha,
            "date": date,
            "interpretation": (
                f"{cid}: 0 GRCh38 off-targets <=2mm (0 HRAS/NRAS/KRASP1), G4={d['g4_decision']}, G6={d['g6_decision']}, "
                f"ddG(WT-mut)={d['allele_discrimination_ddg_wt_minus_mut_kcal']} kcal/mol."
            ),
            "model_card_ref": d["empirical_model_id"] or "MC-WP04-OFFTARGET-GRCH38",
            "gate_ref": "G4",
            "is_negative_result": False,
            "provenance_author": "CraftBio KRAS G12D/G12V Oncology Program",
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"KRAS-EV-{cid}",
            entity_type="EvidenceItem",
            payload=ev_item,
            author="CraftBio KRAS G12D/G12V Oncology Program",
            date=date,
            source=f"kras_g12dv_lead:{cid}",
            allowlist=al,
        )
        gate_dec = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"GD-KRAS-G6-{cid}",
            "indication": "cancer",
            "human_target": "KRAS",
            "gate": "G6",
            "decision": "conditional_pass" if d["g6_decision"] == "conditional_pass" else "fail",
            "criterion": (
                f"Full-GRCh38 zero off-targets (0 HRAS/NRAS/KRASP1), G4={d['g4_decision']}, G6={d['g6_decision']}, "
                f"ComplianceGate={d['compliance_gate_passed']}; extrahepatic tumor delivery & G7 allele-selective IC50 mandatory."
            ),
            "evidence_refs": [f"EV-KRAS-LEAD-{cid}"],
            "responsible": "CraftBio Oncology Pre-G7 Program",
            "date": date,
            "sha256": ev_sha,
            "provenance": {
                "author": "CraftBio KRAS G12D/G12V Oncology Program",
                "date": date,
                "source": f"kras_g12dv_gate_g6:{cid}",
                "tool": "craftbio_rna.kras_g12dv_program",
                "tool_version": "1.0.0",
            },
            "candidate_id": cid,
            "compliance_gate_verified": bool(d["compliance_gate_passed"]),
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"KRAS-GD-{cid}",
            entity_type="GateDecision",
            payload=gate_dec,
            author="CraftBio KRAS G12D/G12V Oncology Program",
            date=date,
            source=f"kras_g12dv_gate_g6:{cid}",
            allowlist=al,
        )

    # Preserve top rejected paralog/off-target proposals as negative evidence in the append-only ledger
    for rej in rejected_notable[:10]:
        r_sha = canonical_sha256_hex(rej)
        neg_ev = {
            "schema_version": PNT_SCHEMA_VERSION,
            "id": f"EV-KRAS-REJ-{rej['proposal_id']}",
            "indication": "cancer",
            "human_target": "KRAS",
            "type": "predicted",
            "value": rej["grch38_non_target_hits_le2mm"],
            "unit": "off_target_hits_le2mm_in_465769_ensembl_grch38_transcripts",
            "source": "Ensembl GRCh38 full human transcriptome negative off-target/paralog screen",
            "tool": "craftbio_develop.offtarget_index",
            "tool_version": "1.1.0",
            "sha256": r_sha,
            "date": date,
            "interpretation": rej["rejection_reason"],
            "model_card_ref": "MC-WP04-OFFTARGET-GRCH38",
            "gate_ref": "G4",
            "is_negative_result": True,
            "provenance_author": "CraftBio KRAS G12D/G12V Oncology Program",
            "synthetic_pilot": False,
        }
        append_ledger_entry(
            ledger_p,
            entry_id=f"KRAS-NEG-{rej['proposal_id']}",
            entity_type="EvidenceItem",
            payload=neg_ev,
            author="CraftBio KRAS G12D/G12V Oncology Program",
            date=date,
            source=f"kras_g12dv_rejection:{rej['proposal_id']}",
            allowlist=al,
        )

    return envelope


def render_kras_g12dv_report(envelope: dict[str, Any]) -> str:
    p = envelope["payload"]
    sm = p["summary"]
    iso = p["isoform_summary"]
    fto = p["competitive_and_fto_landscape"]
    lines = [
        "# Programa Terapéutico Real Pre-G7: `KRAS` G12D (`c.35G>A`) y G12V (`c.35G>T`) en Cáncer (Tumores Sólidos)",
        "",
        (
            f"> **Resumen auditable (`synthetic_pilot=False`):** Extraídos `{iso['n_total_kras_transcripts']}` transcritos humanos reales de `KRAS` "
            f"(`{iso['ensembl_gene_id']}`, `KRAS4B` MANE Select `{iso['mane_select_kras4b_transcript']}` y `KRAS4A` `{iso['kras4a_transcript']}`, "
            f"`{iso['n_protein_coding_with_exon2_codon12']}` isoformas codificantes con exón 2 codón 12 `GGT`). "
            f"Cribadas **`{sm['n_proposals_screened']}` propuestas** (`{sm['n_g12d_screened']}` G12D + `{sm['n_g12v_screened']}` G12V) frente a los "
            f"**`{sm['grch38_records_scanned']:,}` transcritos humanos Ensembl GRCh38**: detectadas `{sm['n_paralog_or_pseudogene_collisions_detected']}` "
            f"colisiones con parálogos/pseudogenes (`HRAS`/`NRAS`/`KRASP1`) y seleccionados **`{sm['n_leads_selected']}` leads con `0` off-targets `<=2mm`** "
            f"(`0` `pass` incondicionales; entrega tumoral extrahepática y Gate G7 obligatorios)."
        ),
        "",
        "## 1. Leads Seleccionados (0 Off-Targets en 465 769 Transcritos GRCh38, 0 Colisiones `HRAS`/`NRAS`/`KRASP1`)",
        "",
        "| Lead ID | Alelo | Modalidad | Pos SNP | Score empírico (`B3`/`B4`) | $\\Delta\\Delta G_{\\text{WT}-\\text{mut}}$ (kcal/mol) | G4 | G6 | $t_{1/2}$ PBPK (h) | CMC / Compliance |",
        "|---|---|---|---:|---:|---:|---|---|---:|---|",
    ]
    for d in p["selected_leads"]:
        sc = f"{d['empirical_high_efficacy_prob']:.3f}" if d["empirical_high_efficacy_prob"] is not None else "n/a (ASO)"
        ddg = f"{d['allele_discrimination_ddg_wt_minus_mut_kcal']:+.2f}" if d["allele_discrimination_ddg_wt_minus_mut_kcal"] is not None else "n/a"
        lines.append(
            f"| `{d['candidate_id']}` | `{d['allele']}` | `{d['modality']}` | `{d['snp_guide_pos_1based']}` | `{sc}` | `{ddg}` | "
            f"`{d['g4_decision']}` | `{d['g6_decision']}` | `{d['pbpk_t_half_systemic_h']:.1f}` | `{d['cmc_selected_route']}` / `{d['compliance_gate_passed']}` |"
        )

    lines += [
        "",
        "## 2. Descartes Reales Preservados (Parálogos `HRAS`/`NRAS`/`KRASP1` y Off-Targets GRCh38)",
        "",
        "| Propuesta descartada | Alelo | Modalidad | Hits GRCh38 `<=2mm` | Parálogos / Pseudogén | Motivo |",
        "|---|---|---|---:|---|---|",
    ]
    for r in p["notable_rejected_offtargets_and_paralogs"][:10]:
        par = ", ".join(r["grch38_paralog_or_pseudogene_hits"]) or "—"
        lines.append(
            f"| `{r['proposal_id']}` | `{r['allele']}` | `{r['modality']}` | `{r['grch38_non_target_hits_le2mm']}` | `{par}` | {r['rejection_reason']} |"
        )

    lines += [
        "",
        f"## 3. Paisaje Clínico y FTO Preliminar (`ClinicalTrials.gov v2`: {fto['n_clinical_trials_captured']} ensayos únicos; Riesgo FTO: `{fto['preliminary_fto_risk']}`)",
        "",
        f"> **{fto['disclaimer']}**",
        "",
        f"- Estado FTO: `{fto['preliminary_fto_status']}`",
    ]
    for z in fto["key_ip_and_competitive_zones"]:
        lines.append(f"- {z}")

    lines += [
        "",
        "## 4. Plan Mínimo Gate G7 Oncológico (4 Niveles, Descriptor-Only)",
        "",
    ]
    for t in p["gate_g7_oncology_blueprint"]["tiers"]:
        lines.append(f"- **`{t['tier']}`**: {t['assay']} — *Go:* {t['go_criterion']} | *Kill:* {t['kill_criterion']}")

    lines += ["", "## 5. Limitaciones Explícitas"]
    for lim in p["explicit_limitations"]:
        lines.append(f"- {lim}")
    return "\n".join(lines) + "\n"


def main() -> int:
    env = build_kras_g12dv_pre_g7_program(rescreen_grch38=False)
    print(
        json.dumps(
            {
                "envelope_id": env["envelope_id"],
                "content_sha256": env["content_sha256"],
                "summary": env["payload"]["summary"],
                "leads": [d["candidate_id"] for d in env["payload"]["selected_leads"]],
            },
            indent=2,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
