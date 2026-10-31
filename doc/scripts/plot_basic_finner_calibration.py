# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Generate the calibration chapter table and one figure from the fitter's outputs.

  uv run --project doc python doc/scripts/plot_basic_finner_calibration.py
  # Optional PNG for visual inspection (not a documentation asset):
  uv run --project doc python doc/scripts/plot_basic_finner_calibration.py --png /path/to/check.png
"""
import argparse
import csv
import json
from pathlib import Path

from basic_finner_calibration import DATA, METHODS, ROOT
from make_plots import Figs, plt


def generate(png=None):
    folder = DATA / "calibration"
    lines = [".. csv-table:: 各手法に必要な校正（使用した Mach のみ）", '   :header: "手法", "量", "モデル", "n", "未校正 RMS", "適合内 RMS", "LOO RMS", "判定"', "", ]
    for method in METHODS:
        summary = json.loads((folder / method / "aero_calibration.json").read_text())
        for f in summary["families"]:
            factor = 1 / summary["diameter_m"] if f["quantity"] == "xcp" else 100
            unit = "cal" if f["quantity"] == "xcp" else "%"
            values = [f'{f[key] * factor:.3f} {unit}' for key in ("raw_rms", "in_sample_rms", "loo_rms")]
            lines.append("   " + ", ".join([method, f["quantity"], f["model"], str(f["n"]), *values, f["need"]]))
    (folder / "summary.rst").write_text("\n".join(lines) + "\n")
    with (folder / "rans/aero_calibration_report.csv").open() as stream:
        rows = list(csv.DictReader(line for line in stream if not line.startswith("#")))
    summary = json.loads((folder / "rans/aero_calibration.json").read_text())
    fig, axes = plt.subplots(3, 1, figsize=(7.1, 8), sharex=True)
    for ax, quantity, label in zip(axes, ("cna", "xcp", "ca0"), (r"$C_{N\alpha}$ error [%]", r"$x_{cp}$ error [cal]", r"$C_{X0}$ error [%]")):
        data = [r for r in rows if r["quantity"] == quantity]
        x = [float(r["mach"]) for r in data]
        scale = 1 / summary["diameter_m"] if quantity == "xcp" else 100
        raw = [(float(r["model_raw"]) - float(r["reference"])) * scale / (1 if quantity == "xcp" else abs(float(r["reference"]))) for r in data]
        ins = [float(r["in_sample_error_cal"] if quantity == "xcp" else r["in_sample_error"]) for r in data]
        loo = [float(r["loo_error_cal"] if quantity == "xcp" else r["loo_error"]) if r["loo_error"] else float("nan") for r in data]
        ax.axhline(0, color="#777777", linewidth=0.8)
        ax.plot(x, raw, "o-", color="#2a78d6", label="Raw")
        ax.plot(x, ins, "s-", color="#1baf7a", label="Calibrated")
        ax.plot(x, loo, "D--", color="#eb6834", label="Leave-one-Mach-out")
        excluded = [i for i, r in enumerate(data) if r["prediction_only"] == "1"]
        ax.scatter([x[i] for i in excluded], [ins[i] for i in excluded], marker="x", s=85, linewidths=2, color="black", zorder=5, label="Not used (prediction)")
        ax.set_ylabel(label)
    axes[0].legend(ncol=2, loc="best")
    axes[-1].set_xlabel("Mach")
    fig.tight_layout()
    if png:
        fig.savefig(png, dpi=150)
    output = ROOT / "doc/source/_generated/plots"
    Figs(output).save(fig, "basic_finner_calibration")
    svg = output / "basic_finner_calibration.svg"
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--png", type=Path)
    generate(parser.parse_args().png)
