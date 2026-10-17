# SPDX-License-Identifier: GPL-3.0-or-later
"""Writes research_crosscheck.csv: the grid triplets of the IY-TR-2026-01 results that have a computed order,
with the outputs of the research implementation (research/IY-TR-2026-01/nasa_vv/gci.py, Celik et al. 2008) at the
precision of a double, and the values the CSV files print.

The result files print the order with 8 significant digits and the inputs with 7 to 10, so the product's
`gci::estimate` cannot be compared with the printed order to better than the printed precision. It is compared with
the output of `grid_convergence` evaluated here on the same printed inputs (full precision, 1e-9 relative), and with
the printed values at their printed precision.

Run from anywhere:  python3 -I make_research_crosscheck.py
gci.py is loaded by its file path (the package __init__ is not run); nothing is written but the CSV.
"""
import csv
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
RES = os.path.join(ROOT, "research", "IY-TR-2026-01", "nasa_vv")
SOURCES = ["layer0_gci.csv", "layer1_gci.csv", "gci_existing.csv", "gci_sample_euler.csv", "gci_basic_finner_rans.csv"]

spec = importlib.util.spec_from_file_location("research_gci", os.path.join(RES, "gci.py"))
gci = importlib.util.module_from_spec(spec)
sys.modules["research_gci"] = gci
spec.loader.exec_module(gci)

FIELDS = [
    "id", "source", "study", "condition", "quantity", "h_basis", "r21", "r32", "f1", "f2", "f3",
    "p", "extrapolated", "e_ext21", "gci_fine", "gci_coarse", "asymptotic_ratio",
    "fs_roy", "p_roy", "gci_roy",
    "printed_order", "printed_extrapolated", "printed_gci_fine_pct", "printed_gci_coarse_pct", "printed_asymptotic_ratio",
    "true_error_pct", "gci_bounds_error",
]


def conservative(p_hat, e_a, r21, p_formal=2.0):
    """The rule of Oberkampf and Roy (2010, chapter 8, discretization error) and Roy and Oberkampf (2011), written from the formula, independently of
    the Rust code: Fs 1.25 with the observed order when it is within 10 % of the formal order, else Fs 3 with the order clamped
    to [0.5, p_formal]. Returns (Fs, p, GCI as a fraction of |f1|)."""
    if abs(p_hat - p_formal) <= 0.1 * p_formal * (1.0 + 1e-12):
        fs, p = 1.25, p_hat
    else:
        fs, p = 3.0, min(max(0.5, p_hat), p_formal)
    return fs, p, fs * e_a / (r21 ** p - 1.0)


def rows():
    n = 0
    for name in SOURCES:
        with open(os.path.join(RES, "results", name), newline="") as fh:
            lines = [ln for ln in fh if not ln.startswith("#")]
        for r in csv.DictReader(lines):
            if not r["order"]:
                continue
            r21, r32 = float(r["r21"]), float(r["r32"])
            f1, f2, f3 = float(r["f1"]), float(r["f2"]), float(r["f3"])
            g = gci.grid_convergence(f1, f2, f3, 1.0, r21, r21 * r32)
            if g.order is None:
                raise SystemExit(f"{name}: {r['condition']} {r['quantity']}: the research code gives no order ({g.note})")
            n += 1
            fs_roy, p_roy, gci_roy = conservative(g.order, abs(f2 - f1) / abs(f1), r21)
            yield {
                "id": f"{n:03d}",
                "source": name,
                "study": r["study"],
                "condition": r["condition"].replace(",", ";"),
                "quantity": r["quantity"],
                "h_basis": r["h_basis"].replace(",", ";"),
                "r21": repr(r21), "r32": repr(r32),
                "f1": repr(f1), "f2": repr(f2), "f3": repr(f3),
                "p": repr(g.order),
                "extrapolated": repr(g.extrapolated),
                "e_ext21": repr(g.e_ext_fine),
                "gci_fine": repr(g.gci_fine),
                "gci_coarse": repr(g.gci_coarse),
                "asymptotic_ratio": repr(g.asymptotic_ratio),
                "fs_roy": repr(fs_roy), "p_roy": repr(p_roy), "gci_roy": repr(gci_roy),
                "printed_order": r["order"],
                "printed_extrapolated": r["extrapolated"],
                "printed_gci_fine_pct": r["gci_fine_pct"],
                "printed_gci_coarse_pct": r["gci_coarse_pct"],
                "printed_asymptotic_ratio": r["asymptotic_ratio"],
                "true_error_pct": r.get("true_error_pct", ""),
                "gci_bounds_error": r.get("gci_bounds_error", ""),
            }


def main():
    out = os.path.join(HERE, "research_crosscheck.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        count = 0
        for row in rows():
            w.writerow(row)
            count += 1
    print(f"{count} triplets -> {out}")


if __name__ == "__main__":
    main()
