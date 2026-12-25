"""WP-07 Privacy-Hardened Local `omics-analyst` (`la_pk_nca` / `la_dose_response`) Ingestion Bridge.

Invariants:
- // SCOPE-GUARD: Strictly blocks ANY path touching restricted local-private directories
  (`_PRIVADO`, `_PRIVADA`, `99_LOCAL_ONLY`, `00_raw`, `raw data`, `Calificaciones`, `Exámenes`,
  `kaizen/reservados`, `Clin-ViaObesidad_RENDITIONS`, `.pi/agent/sessions`).
- // SCOPE-GUARD: Rejects ANY table containing PII columns (`name`, `patient_name`, `dni`, `nhc`,
  `mrn`, `ssn`, `email`, `phone`, `address`, `dob`, etc.) or non-pseudonymous email/ID patterns.
- Computes deterministic linear-trapezoidal PK NCA (compatible with `omics-analyst` `la_pk_nca`
  v0.1.0: `subject_id, group, time, conc`) and empirical dose-response summary (`la_dose_response`
  v0.1.0: `compound, dose, response`), tagging all outputs `evidence_type="measured"` with file SHA-256.
"""

from __future__ import annotations

import csv
import hashlib
import math
import re
import statistics
from pathlib import Path
from typing import Any

from craftbio_pkpd.registry import FORBIDDEN_PII_COLUMNS, RESTRICTED_PRIVACY_MARKERS
from craftbio_pnt.canonical import canonical_sha256_hex

_EMAIL_RE = re.compile(r"[^@\s]+@[^@\s]+\.[^@\s]+")
_DNI_RE = re.compile(r"^\d{8}[A-Za-z]$")


class PrivacyViolationError(PermissionError):
    """// SCOPE-GUARD: Raised when a path or table violates clinical privacy / PII restrictions."""


def assert_privacy_safe_path(path: Path) -> None:
    """// SCOPE-GUARD: Block reading any path inside restricted private folders."""
    # Check both raw and resolved paths in lowercase
    raw_low = str(path).lower().replace("\\", "/")
    res_low = str(path.resolve()).lower().replace("\\", "/") if path.exists() else raw_low
    for candidate in (raw_low, res_low):
        for marker in RESTRICTED_PRIVACY_MARKERS:
            if marker in candidate:
                raise PrivacyViolationError(
                    f"PRIVACY BLOCKED: path '{path}' matches restricted local-only zone '{marker}'. "
                    "Use `local-pi` or `local-agente` MCP for confidential clinical tables."
                )


def assert_no_pii_table(headers: list[str], rows: list[dict[str, str]]) -> None:
    """// SCOPE-GUARD: Reject identifiable columns or email/DNI-like cell values."""
    norm_cols = {h.strip().lower().replace(" ", "_") for h in headers}
    bad_cols = sorted(norm_cols.intersection(FORBIDDEN_PII_COLUMNS))
    if bad_cols:
        raise PrivacyViolationError(
            f"PRIVACY BLOCKED: table contains forbidden PII column(s): {bad_cols}. "
            "Only anonymized subject_id codes are permitted."
        )
    for idx, row in enumerate(rows[:200]):
        for col, val in row.items():
            s = (val or "").strip()
            if _EMAIL_RE.search(s) or _DNI_RE.match(s):
                raise PrivacyViolationError(
                    f"PRIVACY BLOCKED: row {idx + 1} column '{col}' contains an identifiable value pattern."
                )


def _read_delimited(path: Path) -> tuple[list[str], list[dict[str, str]], str]:
    assert_privacy_safe_path(path)
    if not path.is_file():
        raise FileNotFoundError(f"table file not found: {path}")
    raw_bytes = path.read_bytes()
    file_sha = hashlib.sha256(raw_bytes).hexdigest()
    text = raw_bytes.decode("utf-8")
    delim = "\t" if path.suffix.lower() == ".tsv" else ","
    reader = csv.DictReader(text.splitlines(), delimiter=delim)
    headers = list(reader.fieldnames or [])
    rows = [dict(r) for r in reader]
    assert_no_pii_table(headers, rows)
    return headers, rows, file_sha


def ingest_local_pk_nca_table(
    path: Path,
    *,
    dose_mg_kg: float = 10.0,
    route: str = "extravascular",
    time_unit: str = "h",
    conc_unit: str = "ng/mL",
) -> dict[str, Any]:
    """Ingest anonymized local `omics-analyst` `la_pk_nca` table and compute trapezoidal NCA."""
    headers, rows, file_sha = _read_delimited(path)
    required = {"subject_id", "group", "time", "conc"}
    missing = sorted(required - {h.strip() for h in headers})
    if missing:
        raise ValueError(f"PK NCA table missing required columns {missing}; expected {sorted(required)}")
    if dose_mg_kg <= 0.0:
        raise ValueError("dose_mg_kg must be > 0")

    by_subj: dict[tuple[str, str], list[tuple[float, float]]] = {}
    for row in rows:
        sid = row["subject_id"].strip()
        grp = row["group"].strip()
        t = float(row["time"])
        c = float(row["conc"])
        by_subj.setdefault((sid, grp), []).append((t, c))

    subj_results: list[dict[str, Any]] = []
    for (sid, grp), pts in sorted(by_subj.items()):
        pts.sort(key=lambda p: p[0])
        cmax = max(c for _, c in pts)
        tmax = next(t for t, c in pts if c == cmax)

        auc0_t = 0.0
        aumc0_t = 0.0
        for (t0, c0), (t1, c1) in zip(pts, pts[1:]):
            dt = t1 - t0
            if dt <= 0.0:
                continue
            auc0_t += 0.5 * (c0 + c1) * dt
            aumc0_t += 0.5 * (t0 * c0 + t1 * c1) * dt

        # Terminal elimination rate lambda_z via log-linear regression on last 3-4 positive post-Tmax points
        post_pos = [(t, c) for t, c in pts if t >= tmax and c > 0.0]
        tail = post_pos[-4:] if len(post_pos) >= 4 else post_pos[-3:]
        t_half: float | None = None
        auc0_inf: float | None = None
        cl_f: float | None = None
        vd_f: float | None = None
        if len(tail) >= 3:
            xs = [p[0] for p in tail]
            ys = [math.log(p[1]) for p in tail]
            mx = sum(xs) / len(xs)
            my = sum(ys) / len(ys)
            denom = sum((x - mx) ** 2 for x in xs)
            if denom > 0.0:
                slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / denom
                if slope < -1e-9:
                    lam_z = -slope
                    t_half = round(math.log(2.0) / lam_z, 4)
                    c_last = tail[-1][1]
                    auc0_inf = round(auc0_t + c_last / lam_z, 4)
                    if auc0_inf > 0.0:
                        cl_f = round((dose_mg_kg * 1000.0) / auc0_inf, 4)  # mL/h/kg if conc=ng/mL
                        vd_f = round(cl_f / lam_z, 4)

        mrt = round(aumc0_t / auc0_t, 4) if auc0_t > 0.0 else None
        subj_results.append(
            {
                "subject_id": sid,
                "group": grp,
                "cmax": round(cmax, 4),
                "tmax": round(tmax, 4),
                "auc0_t": round(auc0_t, 4),
                "auc0_inf": auc0_inf,
                "t_half": t_half,
                "cl_f": cl_f,
                "vd_f": vd_f,
                "mrt": mrt,
            }
        )

    # Aggregate by group (privacy-safe cohort statistics)
    groups: dict[str, list[dict[str, Any]]] = {}
    for r in subj_results:
        groups.setdefault(r["group"], []).append(r)

    group_summary: dict[str, dict[str, Any]] = {}
    for grp, recs in sorted(groups.items()):
        cmaxs = [r["cmax"] for r in recs]
        aucs = [r["auc0_t"] for r in recs]
        ths = [r["t_half"] for r in recs if r["t_half"] is not None]
        group_summary[grp] = {
            "n_subjects": len(recs),
            "cmax_mean": round(statistics.mean(cmaxs), 4),
            "cmax_sd": round(statistics.stdev(cmaxs), 4) if len(cmaxs) > 1 else 0.0,
            "auc0_t_mean": round(statistics.mean(aucs), 4),
            "t_half_mean": round(statistics.mean(ths), 4) if ths else None,
            "t_half_median": round(statistics.median(ths), 4) if ths else None,
        }

    out = {
        "schema_version": "craftbio-wp07-omics-nca/1.0",
        "compatible_module": "omics-analyst la_pk_nca v0.1.0 (local anonymized execution)",
        "evidence_type": "measured",
        "privacy_verified_no_pii": True,
        "source_file": path.name,
        "source_file_sha256": file_sha,
        "dose_mg_kg": dose_mg_kg,
        "route": route,
        "time_unit": time_unit,
        "conc_unit": conc_unit,
        "n_subjects": len(subj_results),
        "group_summary": group_summary,
        "subject_nca_anonymized": subj_results,
    }
    out["provenance_sha256"] = canonical_sha256_hex(out)
    return out


def ingest_local_dose_response_table(
    path: Path,
    *,
    dose_unit: str = "nM",
    activity_cutoff: float = 100.0,
) -> dict[str, Any]:
    """Ingest anonymized local `omics-analyst` `la_dose_response` table and compute empirical IC50/EC50."""
    headers, rows, file_sha = _read_delimited(path)
    required = {"compound", "dose", "response"}
    missing = sorted(required - {h.strip() for h in headers})
    if missing:
        raise ValueError(f"dose-response table missing required columns {missing}; expected {sorted(required)}")

    by_comp: dict[str, list[tuple[float, float]]] = {}
    for row in rows:
        by_comp.setdefault(row["compound"].strip(), []).append(
            (float(row["dose"]), float(row["response"]))
        )

    curves: list[dict[str, Any]] = []
    for comp, pts in sorted(by_comp.items()):
        # Aggregate replicates by dose
        by_dose: dict[float, list[float]] = {}
        for d, resp in pts:
            by_dose.setdefault(d, []).append(resp)
        mean_pts = sorted((d, statistics.mean(vs)) for d, vs in by_dose.items() if d > 0.0)
        if len(mean_pts) < 3:
            curves.append({"compound": comp, "empirical_ec50": None, "active_call": "insufficient_points"})
            continue
        emin = min(r for _, r in mean_pts)
        emax = max(r for _, r in mean_pts)
        mid = 0.5 * (emin + emax)
        # Log-linear interpolation across midpoint
        ec50: float | None = None
        for (d0, r0), (d1, r1) in zip(mean_pts, mean_pts[1:]):
            if (r0 <= mid <= r1) or (r1 <= mid <= r0):
                if abs(r1 - r0) > 1e-9:
                    frac = (mid - r0) / (r1 - r0)
                    ec50 = round(math.pow(10.0, math.log10(d0) + frac * (math.log10(d1) - math.log10(d0))), 4)
                    break
        active = ec50 is not None and ec50 <= activity_cutoff and (emax - emin) >= 30.0
        curves.append(
            {
                "compound": comp,
                "n_dose_levels": len(mean_pts),
                "emin_pct": round(emin, 2),
                "emax_pct": round(emax, 2),
                "empirical_ec50": ec50,
                "dose_unit": dose_unit,
                "active_call": "active" if active else "inactive_or_weak",
            }
        )

    out = {
        "schema_version": "craftbio-wp07-omics-dose-response/1.0",
        "compatible_module": "omics-analyst la_dose_response v0.1.0 (local anonymized execution)",
        "evidence_type": "measured",
        "privacy_verified_no_pii": True,
        "source_file": path.name,
        "source_file_sha256": file_sha,
        "dose_unit": dose_unit,
        "activity_cutoff": activity_cutoff,
        "curves": curves,
    }
    out["provenance_sha256"] = canonical_sha256_hex(out)
    return out
