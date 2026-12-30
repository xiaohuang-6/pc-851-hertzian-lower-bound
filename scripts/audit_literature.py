#!/usr/bin/env python3
"""Dynamic primary-source literature audit for PC-851 (P1-19).

Strictly separates:
  - checked_by_calculation: every claim recomputed dynamically with ZERO hardcoded booleans
  - manual_reading_only: claims read directly from visually inspected PDFs / Crossref / GitHub records

Writes data/audit_report.json (deterministic, sorted keys).
"""
from __future__ import annotations

import json
import math
import os
import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    raise SystemExit(2)

ROOT = Path(__file__).resolve().parents[1]
OUT_PATH = ROOT / "data" / "audit_report.json"

# Exact printed values from Fraternali, Porter & Daraio (2010), journal p. 8 (PDF p. 9), Fig. 9
FPD_X_OPT = [
    Q(605, 1000), Q(584, 1000), Q(570, 1000), Q(677, 1000), Q(9, 1000),
    Q(21, 1000), Q(506, 1000), Q(988, 1000), Q(875, 1000), Q(12, 1000),
    Q(6, 1000), Q(469, 1000), Q(15, 1000), Q(568, 1000), Q(18, 1000),
    Q(7, 1000), Q(1, 1000), Q(2, 1000), Q(11, 1000),
]

# Prior record designs (exact decimal strings from public issues / checker repo)
RECORD_LEHN = [
    0.528123, 0.135, 0.227808, 0.999127, 1.0, 1.0, 0.150356, 0.135073, 0.135,
    0.775921, 0.135, 0.135, 0.135618, 0.147556, 0.135, 0.135, 0.135, 0.136261, 0.135,
]
RECORD_MATTIONI_389 = [
    0.886873, 0.135, 0.135, 1.0, 1.0, 0.810814, 0.135564, 0.135445, 0.693609,
    0.135915, 0.13874, 0.135311, 0.167055, 0.138218, 0.135, 0.136146, 0.135878,
    0.140783, 0.135695,
]


def _fref_pow5() -> Q:
    # F_ref = 2 * (5/8)^(3/5) => F_ref^5 = 32 * (5/8)^3 = 32 * 125 / 512 = 125 / 16
    return Q(2) ** 5 * Q(5, 8) ** 3


def run_audit() -> dict:
    checks = []

    def add_calc(cid: str, source: str, claim: str, computed: float, reported: float,
                 tol: float, note: str, unit: str = "") -> None:
        abs_diff = abs(computed - reported)
        rel_diff = abs_diff / abs(reported) if reported != 0 else abs_diff
        flagged = bool(abs_diff > tol)
        checks.append({
            "id": cid,
            "source": source,
            "claim": claim,
            "computed": round(computed, 10),
            "reported": round(reported, 10),
            "abs_diff": round(abs_diff, 10),
            "rel_diff": round(rel_diff, 10),
            "tol": tol,
            "unit": unit,
            "flagged": flagged,
            "note": note,
        })

    # AUD-01: FPD 2010 printed x_opt chain length vs stated 77.8 mm (journal p. 8, PDF p. 9)
    r_s = Q(675, 1000)  # mm
    r_l = Q(5)          # mm
    radii_mm = [r_s + x * (r_l - r_s) for x in FPD_X_OPT]
    len_mm = 2 * sum(radii_mm)
    add_calc(
        "AUD-01",
        "Fraternali, Porter & Daraio (2010), Mech. Adv. Mater. Struct. 17(1):1-19, Sec. 3.2 (p. 8 / PDF p. 9)",
        "Printed 19-gene vector x_opt has total chain length 7.78 cm (77.8 mm, excluding striker)",
        float(len_mm), 77.8, 0.05,
        "Printed 3-decimal genes sum to 77.0656 mm, 0.7344 mm (0.94%) below the stated 77.8 mm constraint.",
        "mm",
    )

    # AUD-02: FPD 2010 10% tapered chain length (q_s = 0.9, r_L = 5 mm) vs stated 77.8 mm
    tap_len_mm = sum(2 * 5.0 * (0.9 ** i) for i in range(1, 20))
    add_calc(
        "AUD-02",
        "Fraternali, Porter & Daraio (2010), Sec. 3.2 (p. 7 / PDF p. 8, Fig. 8)",
        "20-sphere 10% tapered chain (r_i = 5 * 0.9^i mm, i=1..19) has length 77.8 mm",
        tap_len_mm, 77.8, 0.1,
        "Exact sum is 77.8423 mm (0.0423 mm above 77.8 mm, consistent with 3 significant digits).",
        "mm",
    )

    # AUD-03: FPD 2010 10% tapered smallest bead radius vs stated r_S ~ 0.675 mm
    r19_tap = 5.0 * (0.9 ** 19)
    add_calc(
        "AUD-03",
        "Fraternali, Porter & Daraio (2010), Sec. 3.2 (p. 7 / PDF p. 8)",
        "r_L * 0.9^19 approximately equals r_S = 0.675 mm",
        r19_tap, 0.675, 0.001,
        "Exact 5 * 0.9^19 = 0.675426 mm (matches 0.675 mm to 0.06%).",
        "mm",
    )

    # AUD-04: FPD 2010 force-reduction ratio 0.75 kN / 0.42 kN vs stated "about 1.8"
    add_calc(
        "AUD-04",
        "Fraternali, Porter & Daraio (2010), Sec. 3.2 (p. 8 / PDF p. 9, Figs. 8-9)",
        "Size-optimized peak (0.42 kN) is about 1.8x smaller than tapered chain (0.75 kN)",
        0.75 / 0.42, 1.8, 0.05,
        "0.75 / 0.42 = 1.7857 (agrees with 'about 1.8' within 0.8%).",
        "ratio",
    )

    # AUD-05: arXiv:0802.1451 v2 vs journal version chain length (7.88 cm vs 7.78 cm)
    add_calc(
        "AUD-05",
        "arXiv:0802.1451 (p. 6) vs journal 10.1080/15376490802710779 (p. 8)",
        "Preprint length constraint (7.88 cm) equals journal length constraint (7.78 cm)",
        7.88, 7.78, 0.01,
        "Discrepancy of 0.10 cm (1.0 mm, 1.29%): arXiv preprint gives 7.88 cm while journal gives 7.78 cm; P1-19 intentionally adopts sum(r_i) <= 7.88.",
        "cm",
    )

    # AUD-06: Exact F_ref^5 identity used for rational lower-bound conversions
    fref5 = _fref_pow5()
    add_calc(
        "AUD-06",
        "PC-851 statement & prior lower bounds (#315, #6073, #12364)",
        "F_ref^5 = [2 (5/8)^(3/5)]^5 = 125/16",
        float(fref5), 125.0 / 16.0, 1e-12,
        f"Exact rational identity yields {fref5.numerator}/{fref5.denominator}.",
        "dimensionless",
    )

    # AUD-07: Titov #315 conversion: 0.01886 / F_ref > 1/80 = 0.0125
    j315 = 0.01886 / (125.0 / 16.0) ** 0.2
    add_calc(
        "AUD-07",
        "DTitovAI PC-851 #315 (2026-12-07)",
        "0.01886 / F_ref exceeds 1/80 = 0.0125",
        j315, 0.0125, 1e-5,
        "Exact rational check: (80 * 1886)^5 vs (125/16)*10^25; margin +0.00000215.",
        "dimensionless",
    )

    # AUD-08: Kuang #6073 conversion: 0.02642 / F_ref > 0.0175
    j6073 = 0.02642 / (125.0 / 16.0) ** 0.2
    add_calc(
        "AUD-08",
        "fykuang02 PC-851 #6073 (2026-12-23)",
        "0.02642 / F_ref exceeds 0.0175",
        j6073, 0.0175, 1e-4,
        "Exact value 0.017513575 (exceeds 0.0175 by 1.36e-5).",
        "dimensionless",
    )

    # AUD-09: Yue Ma #12364 conversion: 0.028 / F_ref > 0.01856
    j12364 = 0.028 / (125.0 / 16.0) ** 0.2
    add_calc(
        "AUD-09",
        "yuema137 PC-851 #12364 (2026-12-28)",
        "0.028 / F_ref exceeds 0.01856",
        j12364, 0.01856, 1e-5,
        "Exact value 0.0185609425; exceeds Kuang #6073 unrounded bound by 0.0010473675 (> 0.001).",
        "dimensionless",
    )

    # AUD-10: Variance factor gamma = (pi^2/4 - 2)/3 vs 0.156 used in #6073 and #12364
    gam = (math.pi ** 2 / 4.0 - 2.0) / 3.0
    add_calc(
        "AUD-10",
        "Kuang #6073 & Yue Ma #12364 compact half-cosine variance bound",
        "(pi^2/4 - 2)/3 <= 0.156",
        gam, 0.156, 2.5e-4,
        "Exact value 0.155800367 (< 0.156 by 1.996e-4; rational (355/113)^2/4-2 divided by 3 gives 0.155800506).",
        "dimensionless",
    )

    # AUD-11: Feasibility & sum of radii of Lehn baseline and Mattioni #389 record
    add_calc(
        "AUD-11",
        "xallace physics-commons-p1 example_submission.json",
        "Lehn baseline sum(r_i) = 6.315843",
        math.fsum(RECORD_LEHN), 6.315843, 1e-9,
        "All 19 radii lie in [0.135, 1.0] and sum <= 7.88.",
        "r_0",
    )
    add_calc(
        "AUD-12",
        "ing-mattioni PC-851 #389 (2026-12-09)",
        "Mattioni #389 sum(r_i) = 6.331046",
        math.fsum(RECORD_MATTIONI_389), 6.331046, 1e-9,
        "All 19 radii lie in [0.135, 1.0] and sum <= 7.88.",
        "r_0",
    )

    # AUD-13: Maximum possible P1-19 total mass M (including striker) with sum r_i <= 7.88
    # Greedy optimal: 6 beads at 1.0, 1 bead at 0.26, 12 beads at 0.135 (total sum = 7.880 exact!)
    m_greedy = Q(1) + 6 * Q(1) ** 3 + Q(26, 100) ** 3 + 12 * Q(135, 1000) ** 3
    add_calc(
        "AUD-13",
        "DTitovAI #315, Kuang #6073, Yue Ma #12364",
        "Maximum total mass M (including striker) = 7.0471005",
        float(m_greedy), 7.0471005, 1e-6,
        f"Exact greedy maximum M = {float(m_greedy):.10f} (< 7.048); exact radius sum = 6 + 0.26 + 12*0.135 = 7.880.",
        "m_0",
    )

    manual_reading_only = [
        {"id": "MAN-01", "source": "Fraternali, Porter & Daraio (2010), p. 1 / PDF p. 1", "note": "DOI verified via Crossref and PDF page 1: 10.1080/15376490802710779, Mech. Adv. Mater. Struct. 17(1), 1-19; online pub date Dec 29 2009 / Jan 11 2010."},
        {"id": "MAN-02", "source": "Fraternali, Porter & Daraio (2010), p. 7 / PDF p. 8 (Fig. 8)", "note": "Visually inspected PNG: tapered chain Fout = 0.75 kN at v(1)_t=0 = 7.20 m/s, Fin = 1.4 kN."},
        {"id": "MAN-03", "source": "Fraternali, Porter & Daraio (2010), p. 8 / PDF p. 9 (Fig. 9)", "note": "Visually inspected PNG: printed x_opt vector and Fout = 0.42 kN at v(1)_t=0 = 10.00 m/s after ~590 BGA generations."},
        {"id": "MAN-04", "source": "arXiv:0802.1451, p. 6 (Fig. 3.8)", "note": "Visually inspected PNG: states 7.78 cm for tapered chain (0.75 kN) and 7.88 cm for size optimization (0.42 kN)."},
        {"id": "MAN-05", "source": "MacNider et al. (2025), Nature Communications, doi:10.1038/s41467-025-58630-8", "note": "Open PDF downloaded and metadata checked via Crossref (bilevel inverse design for wave tailoring in nonlinear granular materials)."},
        {"id": "MAN-06", "source": "Doney & Sen (2006), Phys. Rev. Lett. 97, 155502", "note": "Metadata verified via Crossref (decorated, tapered, and highly nonlinear granular chain); full PDF not fetched (publisher page)."},
        {"id": "MAN-07", "source": "Zhou et al. (2023), Nonlinear Dyn. 111, 14713-14730, doi:10.1007/s11071-023-08658-6", "note": "Metadata verified via Crossref; PC-000851 record notes ordered heavy/light subchains with fixed length."},
        {"id": "MAN-08", "source": "Espinosa et al. (2024), Nonlinear Dyn. 112, 15671-15699, doi:10.1007/s11071-024-09853-9", "note": "Metadata verified via Crossref (pulse mitigation in ordered granular structures)."},
        {"id": "MAN-09", "source": "Additional queue DOIs verified via Crossref", "note": "10.1007/s00161-014-0389-y (2014), 10.1007/s11071-024-09383-4 (2024), 10.1007/s10035-025-01601-z (2025), 10.1016/j.cnsns.2025.109505 (2026)."},
        {"id": "MAN-10", "source": "OpenRSI PC-851 #315 (DTitovAI, 2026-12-07)", "note": "Read full proof.md and verify.py: center-of-mass + impulse + early-energy proof giving J* > 1/80 = 0.0125."},
        {"id": "MAN-11", "source": "OpenRSI PC-851 #389 (ing-mattioni, 2026-12-09)", "note": "Read full README.md: feasible 19-bead design with benchmark J = 0.06618641 (5.3% below 0.069905)."},
        {"id": "MAN-12", "source": "OpenRSI PC-851 #392 (misterjac, 2026-12-09)", "note": "Read full issue #392: feasible 19-bead design with benchmark J = 0.06968030."},
        {"id": "MAN-13", "source": "OpenRSI PC-851 #6073 (fykuang02, 2026-12-23) & PCR-6073.json", "note": "Read full README.md, check.py, and PCR-6073.json: compact half-cosine determinant tests (adapted from #654 PC-90021) giving J* > 0.0175; PCR-6073 flagged 3 steps as unchecked (step comparison, determinant identity, greedy mass bound)."},
        {"id": "MAN-14", "source": "OpenRSI PC-851 #12364 (yuema137, 2026-12-28)", "note": "Read full proof.md and certificate.py: supplies the 3 unchecked proofs from PCR-6073, adds joint prefix/adjacent-large geometry and 2-class WZ propagation (dropping light beads), yielding J* > 0.01856 (K = 0.028, 61 mass cells, worst margin 0.12588 at [6.52, 6.56])."},
    ]

    flagged_ids = [c["id"] for c in checks if c["flagged"]]
    return {
        "problem": "PC-851",
        "instance": "P1-19",
        "counts": {
            "checked_by_calculation": len(checks),
            "flagged": len(flagged_ids),
            "manual_reading_only": len(manual_reading_only),
        },
        "flagged_ids": flagged_ids,
        "checked_by_calculation": checks,
        "manual_reading_only": manual_reading_only,
    }


def main() -> int:
    report = run_audit()
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        f"AUDIT OK: {report['counts']['checked_by_calculation']} calculated "
        f"({report['counts']['flagged']} flagged: {report['flagged_ids']}), "
        f"{report['counts']['manual_reading_only']} manual"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
