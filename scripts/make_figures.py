#!/usr/bin/env python3
"""Generate publication-quality summary figure for PC-851 (P1-19).

Reads data/certificate_summary.json and data/analysis.json (never invents numbers)
and writes figures/pc851_bounds_summary.png.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "0") not in ("", "0"):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    raise SystemExit(2)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    cert = json.loads((ROOT / "data" / "certificate_summary.json").read_text(encoding="utf-8"))
    ana = json.loads((ROOT / "data" / "analysis.json").read_text(encoding="utf-8"))
    out_dir = ROOT / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_png = out_dir / "pc851_bounds_summary.png"

    plt.rcParams.update({
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "figure.dpi": 150,
    })
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))

    # Panel A: Certified lower bounds vs published / accepted upper-bound benchmarks
    ax = axes[0]
    labels = [
        "#315 Titov\n(lower)",
        "#6073 Kuang\n(lower)",
        "#12364 Ma\n(lower)",
        "This work\n(lower)",
        "#389 Mattioni\n(design)",
        "Lehn base\n(design)",
        "FPD 2010\n(printed GA)",
    ]
    vals = [0.0125, 0.0175, 0.01856, float(cert["J_lower_bound_certified"]), 0.06618641, 0.06990466, 0.085235]
    colors = ["#4C78A8", "#4C78A8", "#4C78A8", "#1F9D55", "#E45756", "#F58518", "#9D755D"]
    y = np.arange(len(labels))
    bars = ax.barh(y, vals, color=colors, edgecolor="#222222", linewidth=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel(r"Normalized peak wall force $J$")
    ax.set_title(r"PC-851 (P1-19): Lower-bound progression vs designs")
    ax.set_xlim(0.0, 0.105)
    ax.grid(axis="x", alpha=0.3, linestyle="--")
    for bar, v in zip(bars, vals):
        ax.text(v + 0.0014, bar.get_y() + bar.get_height() / 2, f"{v:.5f}", va="center", fontsize=8.5)
    # Shade open gap [J_lb, J_best]
    j_lb = float(cert["J_lower_bound_certified"])
    ax.axvspan(j_lb, 0.06618641, color="#BBBBBB", alpha=0.18, zorder=0)
    ax.text(0.046, 1.0, f"Open gap\n[{j_lb:.5f}, 0.06619]", ha="center", va="center", fontsize=8.5, color="#333333")

    # Panel B: Worst contradiction margin across mass cells [L, U]
    ax = axes[1]
    leaves = cert["leaves"]
    # Group minimum margin per [L, U] cell
    cell_min: dict[tuple[float, float], float] = {}
    for lf in leaves:
        key = (lf["L"], lf["U"])
        cell_min[key] = min(cell_min.get(key, float("inf")), lf["worst_margin"])
    keys = sorted(cell_min.keys())
    mids = [0.5 * (lo + hi) for lo, hi in keys]
    mgs = [cell_min[k] for k in keys]
    ax.plot(mids, mgs, marker="o", color="#1F9D55", linewidth=1.8, markersize=5, label=rf"Min leaf margin ($K={cert['K_float']:.4f}$)")
    ax.axhline(0.0, color="#CC0000", linewidth=1.0, linestyle="--", label="Contradiction threshold (0)")
    ax.set_xlabel(r"Total mass cell midpoint $M = 1 + \sum_{i=1}^{19} r_i^3$")
    ax.set_ylabel(r"Minimum contradiction margin")
    ax.set_title(r"Exact rational margins across $M \in [1, 7.048]$")
    ax.grid(alpha=0.3, linestyle="--")
    ax.legend(loc="upper right", fontsize=8.5)
    ax.set_ylim(-0.06, 1.34)
    worst_idx = int(np.argmin(mgs))
    ax.annotate(
        f"worst: {mgs[worst_idx]:.5f}\n[{keys[worst_idx][0]:.2f}, {keys[worst_idx][1]:.2f}]",
        xy=(mids[worst_idx], mgs[worst_idx]),
        xytext=(mids[worst_idx] - 0.10, 0.56),
        ha="center",
        arrowprops={"arrowstyle": "->", "color": "#333333", "lw": 0.9},
        fontsize=8.5,
    )

    fig.suptitle(
        f"PC-851 (P1-19): Certified lower bound J* > {j_lb:.6f}  |  "
        f"19-bead WZ gain on 6x1+13x0.135: +{ana['truncation_controls']['wz_arrival_gain_seconds']:.2f} s",
        fontsize=10.5,
        y=1.03,
    )
    plt.tight_layout()
    fig.savefig(out_png, bbox_inches="tight", metadata={"Software": None})
    plt.close(fig)
    print(f"FIGURE OK: {out_png} ({out_png.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
