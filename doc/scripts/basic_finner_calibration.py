# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Write only deterministic Basic Finner reference CSVs; never run a solver or fitter.

From the repository root:
  uv run --project doc python doc/scripts/basic_finner_calibration.py
  for method in barrowman panel euler rans; do
    target/release/ignisyeet calibrate \
      doc/data/validation/basic_finner/calibration/$method/reference.csv \
      --scope "$(uv run --project doc python doc/scripts/basic_finner_calibration.py --scope $method)" \
      --diameter 0.03 --length 0.3 --uncertainty \
      --out doc/data/validation/basic_finner/calibration/$method
  done

The measured column is the multiple-fit Table IX reference for every method.
The rans_measured column belongs to a different amplitude-adjusted comparison and
is deliberately not substituted. Probable error percentages are used numerically
as sigma_rel / weights as requested by this example; they are not independent
measurement standard deviations. Zero/blank entries supply no weight.
"""
import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "doc/data/validation/basic_finner"
METHODS = ("barrowman", "panel", "euler", "rans")
QUANTITIES = {"CNa": "cna", "Cma": "cma", "xcp": "xcp", "CX0": "ca0"}
COLUMNS = ("mach", "quantity", "value", "sigma_rel", "alpha_eff_deg", "unit", "model", "use", "source", "ref_point_cal")


def scope(method):
    setting = f"aero.method = {method}" if method in ("barrowman", "panel") else f"aero.method = cfd, model = {method}"
    return (f"Basic Finner (Army-Navy finner, DREV-TM-9703 model), {setting}, IgnisYeet 0.5.0, "
            "fitted to the multiple-fit values of Table IX on the development data; valid only for this configuration")


def references(source):
    with source.open() as stream:
        rows = list(csv.DictReader(line for line in stream if not line.startswith("#")))
    result = {}
    for method in METHODS:
        output = []
        for row in rows:
            if row["q"] not in QUANTITIES:
                continue
            q = QUANTITIES[row["q"]]
            if not row[method] or not row["measured"]:
                raise ValueError(f"missing {method} {q} at Mach {row['mach']}")
            pe = float(row["probable_error_pct"] or 0)
            # xcp's sigma is absolute in calibres; other families are relative.
            sigma = pe / 100 * (abs(float(row["measured"])) if q == "xcp" else 1)
            output.append(dict(zip(COLUMNS, (
                row["mach"], q, row["measured"], f"{sigma:.9f}" if sigma else "", "",
                "cal" if q == "xcp" else "", row[method],
                "0" if method == "rans" and row["rans_valid"] == "invalid" else "1",
                "DREV-TM-9703 Table IX multiple-fit; summary_vs_measured.csv", "5.5" if q == "cma" else ""))))
        result[method] = sorted(output, key=lambda r: (float(r["mach"]), r["quantity"]))
    return result


def write(source=DATA / "summary_vs_measured.csv", destination=DATA / "calibration"):
    for method, rows in references(source).items():
        folder = destination / method
        folder.mkdir(parents=True, exist_ok=True)
        with (folder / "reference.csv").open("w", newline="") as stream:
            stream.write(f"# scope: {scope(method)}\n")
            writer = csv.DictWriter(stream, fieldnames=COLUMNS, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scope", choices=METHODS)
    args = parser.parse_args()
    if args.scope:
        print(scope(args.scope))
    else:
        write()
