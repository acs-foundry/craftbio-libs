"""Real CraftBio CLI adapters with WP-01 SCOPE-GUARD enforcement and version provenance.

Every adapter invokes the actual installed CraftBio CLI binary (no mock/fabricated scores)
and refuses any record outside the WP-01 human target allowlist or allowed indications.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from craftbio_pnt.schemas import ALLOWED_INDICATIONS, HumanTargetAllowlist


@dataclass(frozen=True)
class AdapterPrediction:
    record_id: str
    score: float
    raw_value: float
    applicability_domain: str  # InDomain | Borderline | OutOfDomain | Undeclared
    native_abstained: bool
    native_covered: bool | None
    ci_low: float | None
    ci_high: float | None
    raw_excerpt: dict[str, Any]


def detect_cli_binary(name: str) -> tuple[Path | None, str]:
    """Locate an installed CraftBio CLI binary and capture its exact `--version` string."""
    found = shutil.which(name)
    if not found:
        local_bin = Path.home() / ".local" / "bin" / name
        if local_bin.is_file() and os.access(local_bin, os.X_OK):
            found = str(local_bin)
    if not found:
        return None, "unavailable"
    proc = subprocess.run(
        [found, "--version"],
        check=False,
        capture_output=True,
        text=True,
        timeout=10,
    )
    ver = (proc.stdout.strip() or proc.stderr.strip() or "unknown").splitlines()[0]
    return Path(found), ver


def enforce_record_scope(record: dict[str, Any], allowlist: HumanTargetAllowlist) -> None:
    """// SCOPE-GUARD: Block any record outside diabetes/MASLD/cancer or human target allowlist."""
    ind = str(record.get("indication") or "").strip()
    tgt = str(record.get("human_target") or "").strip()
    if ind not in ALLOWED_INDICATIONS:
        raise ValueError(
            f"SCOPE-GUARD blocked record '{record.get('record_id')}': indication '{ind}' out of scope"
        )
    if not allowlist.is_allowed(tgt, ind):
        raise ValueError(
            f"SCOPE-GUARD blocked record '{record.get('record_id')}': human_target '{tgt}' not authorized for '{ind}'"
        )


def _run_json_cmd(
    cmd: list[str], *, env_extra: dict[str, str] | None = None, timeout_s: int = 30
) -> Any:
    env = os.environ.copy()
    if env_extra:
        env.update(env_extra)
    proc = subprocess.run(
        cmd,
        check=False,
        capture_output=True,
        text=True,
        timeout=timeout_s,
        env=env,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"command failed (rc={proc.returncode}): {' '.join(cmd)} | stderr={proc.stderr.strip()}"
        )
    return json.loads(proc.stdout)


def _craft_data_env() -> dict[str, str]:
    cur = os.environ.get("CRAFT_DATA_DIR", "").strip()
    if cur:
        return {"CRAFT_DATA_DIR": cur}
    default_dir = Path.home() / "Datos" / "CraftBio"
    if default_dir.is_dir():
        return {"CRAFT_DATA_DIR": str(default_dir)}
    return {}


class CraftBioAdapterRegistry:
    """Executes real CraftBio CLI binaries with per-run caching for deterministic speed."""

    def __init__(self, allowlist: HumanTargetAllowlist) -> None:
        self.allowlist = allowlist
        self._genecraft_cache: dict[str, dict[str, Any]] = {}
        self._admet_cache: dict[str, dict[str, Any]] = {}
        self.binaries: dict[str, tuple[Path | None, str]] = {
            "genecraft-cli": detect_cli_binary("genecraft-cli"),
            "seqcraft-cli": detect_cli_binary("seqcraft-cli"),
            "biomolcraft-cli": detect_cli_binary("biomolcraft-cli"),
            "admetcraft-cli": detect_cli_binary("admetcraft-cli"),
        }

    def tool_version(self, bin_name: str) -> str:
        _, ver = self.binaries.get(bin_name, (None, "unavailable"))
        return ver

    def _require_bin(self, bin_name: str) -> Path:
        path, _ = self.binaries.get(bin_name, (None, "unavailable"))
        if path is None:
            raise FileNotFoundError(f"required CraftBio CLI '{bin_name}' not found on PATH")
        return path

    def _genecraft_nrp_build(self, spec: str) -> dict[str, Any]:
        if spec not in self._genecraft_cache:
            exe = self._require_bin("genecraft-cli")
            self._genecraft_cache[spec] = _run_json_cmd([str(exe), "nrp", "build", spec, "--json"])
        return self._genecraft_cache[spec]

    def _admetcraft_eval(self, smiles: str, name: str) -> dict[str, Any]:
        if smiles not in self._admet_cache:
            exe = self._require_bin("admetcraft-cli")
            self._admet_cache[smiles] = _run_json_cmd(
                [str(exe), "eval", smiles, "--name", name],
                env_extra=_craft_data_env(),
            )
        return self._admet_cache[smiles]

    def predict(
        self,
        adapter_name: str,
        record: dict[str, Any],
        *,
        dataset_dir: Path,
        companion_files: list[dict[str, str]] | None = None,
    ) -> AdapterPrediction:
        # SCOPE-GUARD: Always validate therapeutic scope before calling any app binary.
        enforce_record_scope(record, self.allowlist)
        rid = str(record["record_id"])

        if adapter_name == "genecraft_proteolysis":
            out = self._genecraft_nrp_build(str(record["genecraft_spec"]))
            dev = out["developability"]
            active = int(dev["active_protease_sites"])
            shielded = int(dev["shielded_protease_sites"])
            total = active + shielded
            # Shielding ratio normalized to [0, 1]; 1.0 when zero active cleavage sites remain.
            score = 1.0 if total == 0 else (shielded / total)
            return AdapterPrediction(
                record_id=rid,
                score=round(score, 6),
                raw_value=float(active),
                applicability_domain="Undeclared",
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt={
                    "active_protease_sites": active,
                    "shielded_protease_sites": shielded,
                    "is_cyclic": dev["is_cyclic"],
                    "d_residue_count": dev["d_residue_count"],
                    "n_methyl_count": dev["n_methyl_count"],
                },
            )

        if adapter_name == "genecraft_bro5":
            out = self._genecraft_nrp_build(str(record["genecraft_spec"]))
            dev = out["developability"]
            bro5 = float(dev["bro5_oral_score"])
            return AdapterPrediction(
                record_id=rid,
                score=round(max(0.0, min(1.0, bro5)), 6),
                raw_value=bro5,
                applicability_domain="Undeclared",
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt={
                    "bro5_oral_score": bro5,
                    "bro5_verdict": dev["bro5_verdict"],
                    "average_mw": dev["average_mw"],
                    "tpsa": dev["tpsa"],
                    "hbd_exposed_est": dev["hbd_exposed_est"],
                },
            )

        if adapter_name == "seqcraft_solubility":
            exe = self._require_bin("seqcraft-cli")
            out = _run_json_cmd(
                [str(exe), "analyze", "--seq", str(record["aa_sequence"]), "--id", rid, "--json"]
            )
            sol = float(out["solubility_score_0_1"])
            return AdapterPrediction(
                record_id=rid,
                score=round(max(0.0, min(1.0, sol)), 6),
                raw_value=sol,
                applicability_domain="Undeclared",
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt={
                    "solubility_score_0_1": sol,
                    "solubility_verdict": out["solubility_verdict"],
                    "gravy": out["gravy"],
                    "isoelectric_point_pi": out["isoelectric_point_pi"],
                },
            )

        if adapter_name == "admetcraft_peptide_bioavailability":
            gc = self._genecraft_nrp_build(str(record["genecraft_spec"]))
            smiles = str(gc["developability"]["canonical_smiles"])
            admet = self._admetcraft_eval(smiles, str(record.get("name") or rid))
            qsar = admet["qsar"]
            ep = next(e for e in qsar["endpoints"] if e["endpoint_id"] == "bioavailability_ma")
            prob = float(ep["value"])
            call = str(ep["conformal_call"])
            ad_status = str(ep["applicability_domain"]["status"])
            abstained = "Uncertain" in call
            label = int(record["oral_bro5_label"])
            if "Uncertain" in call:
                covered = True  # {0, 1} conformal set covers both classes
            elif "Positive" in call:
                covered = label == 1
            elif "Negative" in call:
                covered = label == 0
            else:
                covered = False
            return AdapterPrediction(
                record_id=rid,
                score=round(max(0.0, min(1.0, prob)), 6),
                raw_value=prob,
                applicability_domain=ad_status,
                native_abstained=abstained,
                native_covered=covered,
                ci_low=float(ep["ci90_low"]),
                ci_high=float(ep["ci90_high"]),
                raw_excerpt={
                    "overall_ad": qsar["overall_ad"]["status"],
                    "endpoint_ad": ad_status,
                    "max_tanimoto": ep["applicability_domain"]["max_tanimoto"],
                    "descriptor_z_rms": ep["applicability_domain"]["descriptor_z_rms"],
                    "conformal_call": call,
                    "value": prob,
                },
            )

        if adapter_name == "admetcraft_peptide_halflife_reg":
            gc = self._genecraft_nrp_build(str(record["genecraft_spec"]))
            smiles = str(gc["developability"]["canonical_smiles"])
            admet = self._admetcraft_eval(smiles, str(record.get("name") or rid))
            qsar = admet["qsar"]
            ep = next(e for e in qsar["endpoints"] if e["endpoint_id"] == "half_life_obach")
            pred_val = float(ep["value"])
            lo = float(ep["ci90_low"])
            hi = float(ep["ci90_high"])
            ad_status = str(ep["applicability_domain"]["status"])
            return AdapterPrediction(
                record_id=rid,
                score=pred_val,
                raw_value=pred_val,
                applicability_domain=ad_status,
                native_abstained=(ad_status == "OutOfDomain"),
                native_covered=None,
                ci_low=lo,
                ci_high=hi,
                raw_excerpt={
                    "overall_ad": qsar["overall_ad"]["status"],
                    "endpoint_ad": ad_status,
                    "max_tanimoto": ep["applicability_domain"]["max_tanimoto"],
                    "value_log10_h": pred_val,
                    "ci90_low": lo,
                    "ci90_high": hi,
                },
            )

        if adapter_name == "biomolcraft_design_oligo":
            exe = self._require_bin("biomolcraft-cli")
            mod_raw = str(record["modality"])
            cli_mod = "aso" if "aso" in mod_raw else "sirna"
            organ = str(record.get("organ") or "systemic")
            out = _run_json_cmd(
                [
                    str(exe),
                    "design-oligo",
                    "--seq",
                    str(record["mrna_window_5to3"]),
                    "--modality",
                    cli_mod,
                    "--name",
                    str(record["human_target"]),
                    "--organ",
                    organ,
                    "--top",
                    "1",
                    "--json",
                ]
            )
            cands = out.get("candidates") or []
            top_score = float(cands[0]["design_score"]) if cands else 0.0
            norm = max(0.0, min(1.0, top_score / 100.0))
            return AdapterPrediction(
                record_id=rid,
                score=round(norm, 6),
                raw_value=top_score,
                applicability_domain="Undeclared",
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt={
                    "top_design_score": top_score,
                    "windows_evaluated": out.get("windows_evaluated", 0),
                    "top_gc_percent": cands[0]["gc_percent"] if cands else None,
                    "top_unpaired_pct": cands[0]["target_local_unpaired_pct"] if cands else None,
                    "top_tlr7_8_flag": cands[0]["tlr7_8_flag"] if cands else None,
                    "top_g4_flag": cands[0]["g4_flag"] if cands else None,
                },
            )

        if adapter_name == "seqcraft_offtarget":
            exe = self._require_bin("seqcraft-cli")
            if not companion_files:
                raise ValueError("seqcraft_offtarget requires companion reference FASTA")
            fasta_path = dataset_dir / companion_files[0]["file"]
            out = _run_json_cmd(
                [
                    str(exe),
                    "offtarget",
                    "--query",
                    str(record["query_dna"]),
                    "--fasta",
                    str(fasta_path),
                    "--max-mismatches",
                    str(record["max_mismatches"]),
                    "--pam-filter",
                    str(record["pam_filter"]),
                    "--json",
                ]
            )
            hits = out.get("hits") or []
            n_hits = len(hits)
            score = 1.0 if n_hits > 0 else 0.0
            return AdapterPrediction(
                record_id=rid,
                score=score,
                raw_value=float(n_hits),
                applicability_domain="InDomain",  # Local user-supplied FASTA domain explicitly met
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt={
                    "hits_count": n_hits,
                    "records_scanned": out.get("records_scanned", 0),
                    "pam_filter": out.get("pam_filter"),
                },
            )

        if adapter_name == "seqcraft_guides":
            exe = self._require_bin("seqcraft-cli")
            out = _run_json_cmd(
                [
                    str(exe),
                    "guides",
                    "--template",
                    str(record["template_dna"]),
                    "--nuclease",
                    str(record["nuclease"]),
                    "--max",
                    "3",
                    "--json",
                ]
            )
            top = out[0] if isinstance(out, list) and out else None
            score = float(top["design_score"]) if top else 0.0
            return AdapterPrediction(
                record_id=rid,
                score=round(max(0.0, min(1.0, score)), 6),
                raw_value=score,
                applicability_domain="Undeclared",
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt={
                    "candidates_found": len(out) if isinstance(out, list) else 0,
                    "top_design_score": score,
                    "top_gc_pct": top["gc_pct"] if top else None,
                    "top_poly_t_run": top["poly_t_run"] if top else None,
                },
            )

        if adapter_name == "biomolcraft_mrna_fold":
            exe = self._require_bin("biomolcraft-cli")
            seq = str(record["rna_sequence"])
            out = _run_json_cmd([str(exe), "rna-fold", "--seq", seq, "--json"])
            fold = out["fold"]
            has_kozak = bool(out["has_kozak_aug"])
            tlr_cnt = int(out["tlr7_8_motifs_count"])
            g4_cnt = len(out.get("g_quadruplex_motifs") or [])
            are_cnt = int(out["au_rich_elements_count"])
            first30_mfe = float(out["first_30nt_mfe_kcal_mol"])
            # Transparent deterministic composite readiness score from real BiomolCraft outputs:
            # Kozak (+0.45), open 5'-30nt structure (MFE >= -10 kcal/mol -> +0.25),
            # low innate/G4/ARE liability (+0.30 penalized by motif counts).
            open_bonus = 0.25 if first30_mfe >= -10.0 else max(0.0, 0.25 + (first30_mfe + 10.0) * 0.025)
            motif_pen = min(0.30, 0.10 * tlr_cnt + 0.15 * g4_cnt + 0.05 * are_cnt)
            readiness = (0.45 if has_kozak else 0.0) + open_bonus + (0.30 - motif_pen)
            ad_status = "InDomain" if len(seq) <= 320 else "OutOfDomain"
            return AdapterPrediction(
                record_id=rid,
                score=round(max(0.0, min(1.0, readiness)), 6),
                raw_value=first30_mfe,
                applicability_domain=ad_status,
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt={
                    "has_kozak_aug": has_kozak,
                    "first_30nt_mfe_kcal_mol": first30_mfe,
                    "mfe_kcal_mol": fold["mfe_kcal_mol"],
                    "tlr7_8_motifs_count": tlr_cnt,
                    "g_quadruplex_count": g4_cnt,
                    "au_rich_elements_count": are_cnt,
                    "uridine_percent": fold["uridine_percent"],
                },
            )

        # ---------------- WP-04 Calibration Adapters ----------------
        if adapter_name in (
            "wp04_pep_proteolytic_stability",
            "wp04_pep_bro5_recalibrated",
            "wp04_pep_hemolysis",
        ):
            from craftbio_develop.peptide_endpoints import (
                compute_hemolysis_safety_score,
                compute_proteolytic_stability_score,
                compute_recalibrated_bro5_score,
            )

            spec = str(record["genecraft_spec"])
            dev = self._genecraft_nrp_build(spec)["developability"]
            aa_seq = str(record.get("aa_sequence") or "")
            if adapter_name == "wp04_pep_proteolytic_stability":
                prob = compute_proteolytic_stability_score(dev, spec)
                excerpt = {"active_protease_sites": dev["active_protease_sites"], "shielded_protease_sites": dev["shielded_protease_sites"]}
            elif adapter_name == "wp04_pep_bro5_recalibrated":
                prob = compute_recalibrated_bro5_score(dev)
                excerpt = {"raw_bro5_oral_score": dev["bro5_oral_score"], "recalibrated_bro5_prob": prob}
            else:
                prob, excerpt = compute_hemolysis_safety_score(dev, aa_seq, spec)
            return AdapterPrediction(
                record_id=rid,
                score=prob,
                raw_value=prob,
                applicability_domain="InDomain",
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt=excerpt,
            )

        if adapter_name == "wp04_pep_mhc2_drb1":
            from craftbio_develop.peptide_endpoints import evaluate_peptide_hla_drb1

            aa_seq = str(record["aa_sequence"])
            res = evaluate_peptide_hla_drb1(aa_seq)
            ad_map = {"in_domain": "InDomain", "borderline": "Borderline", "out_of_domain": "OutOfDomain"}
            return AdapterPrediction(
                record_id=rid,
                score=float(res["low_immunogenicity_prob"]),
                raw_value=float(res["max_binding_score"] or 0.0),
                applicability_domain=ad_map.get(res["ad_status"], "Undeclared"),
                native_abstained=bool(res["abstain"]),
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt={"non_self_hotspots": len(res["non_self_hotspots"]), "tolerized_hits": res["tolerized_hits"]},
            )

        if adapter_name == "wp04_nuc_innate_immunity":
            from craftbio_develop.nucleic_endpoints import compute_innate_immunogenicity_score

            exe = self._require_bin("biomolcraft-cli")
            seq = str(record["rna_sequence"])
            fold_out = _run_json_cmd([str(exe), "rna-fold", "--seq", seq, "--json"]) if len(seq) <= 320 else None
            prob, meta = compute_innate_immunogenicity_score(
                seq=seq,
                modality=str(record["modality"]),
                chem_text=str(record.get("chem_text") or ""),
                fold_out=fold_out,
            )
            return AdapterPrediction(
                record_id=rid,
                score=prob,
                raw_value=prob,
                applicability_domain="InDomain" if len(seq) <= 320 else "OutOfDomain",
                native_abstained=len(seq) > 320,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt=meta,
            )

        if adapter_name == "wp04_nuc_serum_stability":
            from craftbio_develop.nucleic_endpoints import compute_nucleic_serum_stability_score

            prob, meta = compute_nucleic_serum_stability_score(
                seq=str(record["rna_sequence"]),
                modality=str(record["modality"]),
                chem_text=str(record.get("chem_text") or ""),
            )
            return AdapterPrediction(
                record_id=rid,
                score=prob,
                raw_value=prob,
                applicability_domain="InDomain",
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt=meta,
            )

        if adapter_name == "wp04_nuc_somatic_editing_safety":
            from craftbio_develop.nucleic_endpoints import compute_somatic_editing_safety_score

            prob, meta = compute_somatic_editing_safety_score(
                spacer_dna=str(record["query_dna"]),
                modality=str(record["modality"]),
                non_target_hits=int(record.get("non_target_hits", 0)),
                somatic_only=bool(record.get("somatic_only", False)),
            )
            return AdapterPrediction(
                record_id=rid,
                score=prob,
                raw_value=prob,
                applicability_domain="InDomain",
                native_abstained=False,
                native_covered=None,
                ci_low=None,
                ci_high=None,
                raw_excerpt=meta,
            )

        raise ValueError(f"unknown adapter '{adapter_name}'")


def run_blind_peptide_battery(
    registry: CraftBioAdapterRegistry,
    candidate: dict[str, Any],
) -> dict[str, Any]:
    """Run all available live peptide CLIs on a single blind candidate descriptor."""
    enforce_record_scope(candidate, registry.allowlist)
    spec = str(candidate["genecraft_spec"])
    aa_seq = str(candidate["aa_sequence"])
    cid = str(candidate["blind_id"])

    gc = registry._genecraft_nrp_build(spec)["developability"]
    seq_exe = registry._require_bin("seqcraft-cli")
    sc = _run_json_cmd([str(seq_exe), "analyze", "--seq", aa_seq, "--id", cid, "--json"])
    admet = registry._admetcraft_eval(str(gc["canonical_smiles"]), cid)
    qsar = admet["qsar"]
    bio_ep = next(e for e in qsar["endpoints"] if e["endpoint_id"] == "bioavailability_ma")
    t12_ep = next(e for e in qsar["endpoints"] if e["endpoint_id"] == "half_life_obach")

    total_sites = int(gc["active_protease_sites"]) + int(gc["shielded_protease_sites"])
    shield_ratio = 1.0 if total_sites == 0 else round(int(gc["shielded_protease_sites"]) / total_sites, 4)

    return {
        "blind_id": cid,
        "indication": candidate["indication"],
        "human_target": candidate["human_target"],
        "modality": candidate["modality"],
        "genecraft": {
            "tool_version": registry.tool_version("genecraft-cli"),
            "bro5_oral_score": gc["bro5_oral_score"],
            "bro5_verdict": gc["bro5_verdict"],
            "active_protease_sites": gc["active_protease_sites"],
            "shielded_protease_sites": gc["shielded_protease_sites"],
            "protease_shield_ratio": shield_ratio,
            "average_mw": gc["average_mw"],
            "tpsa": gc["tpsa"],
            "charge_ph74": gc["charge_ph74"],
            "is_cyclic": gc["is_cyclic"],
        },
        "seqcraft": {
            "tool_version": registry.tool_version("seqcraft-cli"),
            "solubility_score_0_1": sc["solubility_score_0_1"],
            "solubility_verdict": sc["solubility_verdict"],
            "gravy": sc["gravy"],
        },
        "admetcraft_domain_audit": {
            "tool_version": registry.tool_version("admetcraft-cli"),
            "overall_ad": qsar["overall_ad"]["status"],
            "bioavailability_prob": bio_ep["value"],
            "bioavailability_conformal_call": bio_ep["conformal_call"],
            "bioavailability_ad": bio_ep["applicability_domain"]["status"],
            "half_life_log10_h": t12_ep["value"],
            "half_life_ci90": [t12_ep["ci90_low"], t12_ep["ci90_high"]],
            "half_life_ad": t12_ep["applicability_domain"]["status"],
            "abstention_recommended": qsar["overall_ad"]["status"] == "OutOfDomain",
        },
        "composite_rank_score": round(
            0.50 * shield_ratio + 0.30 * float(gc["bro5_oral_score"]) + 0.20 * float(sc["solubility_score_0_1"]),
            4,
        ),
        "applicability_domain_note": (
            "GeneCraft/SeqCraft outputs are deterministic heuristics without native CI; "
            "AdmetCraft flags OutOfDomain for peptides (abstention recommended on small-mol QSAR)."
        ),
    }


def run_blind_nucleic_battery(
    registry: CraftBioAdapterRegistry,
    candidate: dict[str, Any],
    *,
    reference_fasta: Path,
) -> dict[str, Any]:
    """Run all available live nucleic-acid CLIs on a single blind siRNA candidate descriptor."""
    enforce_record_scope(candidate, registry.allowlist)
    cid = str(candidate["blind_id"])
    mrna_win = str(candidate["mrna_window_5to3"])
    guide_rna = str(candidate["guide_rna_5to3"])
    query_dna = str(candidate["target_site_dna_5to3"])

    bm_exe = registry._require_bin("biomolcraft-cli")
    sc_exe = registry._require_bin("seqcraft-cli")

    oligo_rep = _run_json_cmd(
        [
            str(bm_exe),
            "design-oligo",
            "--seq",
            mrna_win,
            "--modality",
            "sirna",
            "--name",
            str(candidate["human_target"]),
            "--organ",
            "liver",
            "--top",
            "1",
            "--json",
        ]
    )
    top = (oligo_rep.get("candidates") or [None])[0]
    fold_rep = _run_json_cmd([str(bm_exe), "rna-fold", "--seq", guide_rna, "--json"])
    ot_rep = _run_json_cmd(
        [
            str(sc_exe),
            "offtarget",
            "--query",
            query_dna,
            "--fasta",
            str(reference_fasta),
            "--max-mismatches",
            "2",
            "--pam-filter",
            "none",
            "--json",
        ]
    )
    # Count hits outside the intended target record
    target_prefix = f"{candidate['human_target']}_"
    off_target_hits = [
        h for h in (ot_rep.get("hits") or []) if not str(h.get("record_id", "")).startswith(target_prefix)
    ]
    design_score = float(top["design_score"]) if top else 0.0
    tlr_cnt = int(fold_rep["tlr7_8_motifs_count"])
    g4_cnt = len(fold_rep.get("g_quadruplex_motifs") or [])
    penalty = min(0.75, 0.45 * len(off_target_hits) + 0.08 * tlr_cnt + 0.25 * g4_cnt)
    rank_score = max(0.0, min(1.0, (design_score / 100.0) - penalty))

    return {
        "blind_id": cid,
        "indication": candidate["indication"],
        "human_target": candidate["human_target"],
        "modality": candidate["modality"],
        "biomolcraft_design_oligo": {
            "tool_version": registry.tool_version("biomolcraft-cli"),
            "top_design_score": design_score,
            "target_local_unpaired_pct": top["target_local_unpaired_pct"] if top else None,
            "five_prime_asymmetry_ok": top["five_prime_asymmetry_ok"] if top else None,
            "guide_self_mfe_kcal_mol": top["guide_self_mfe_kcal_mol"] if top else None,
            "tlr7_8_flag": top["tlr7_8_flag"] if top else None,
            "g4_flag": top["g4_flag"] if top else None,
        },
        "biomolcraft_rna_fold": {
            "tool_version": registry.tool_version("biomolcraft-cli"),
            "guide_mfe_kcal_mol": fold_rep["fold"]["mfe_kcal_mol"],
            "gc_percent": fold_rep["fold"]["gc_percent"],
            "uridine_percent": fold_rep["fold"]["uridine_percent"],
            "tlr7_8_motifs_count": tlr_cnt,
            "g_quadruplex_count": g4_cnt,
        },
        "seqcraft_offtarget": {
            "tool_version": registry.tool_version("seqcraft-cli"),
            "records_scanned": ot_rep.get("records_scanned", 0),
            "non_target_hits_le_2mm": len(off_target_hits),
            "offtarget_alert": len(off_target_hits) > 0,
        },
        "composite_rank_score": round(rank_score, 4),
        "applicability_domain_note": (
            "BiomolCraft uses an in-house 2D stacking scale (not Turner-2004); "
            "SeqCraft off-target scan covers only the local reference panel (0 hits != full transcriptome)."
        ),
    }
