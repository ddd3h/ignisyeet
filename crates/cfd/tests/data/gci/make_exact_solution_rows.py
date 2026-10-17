# SPDX-License-Identifier: GPL-3.0-or-later
"""Writes exact_solution_rows.csv: the grid triplets of IY-TR-2026-01 for which an exact solution is known, with that solution.

Groups:

* layer0: the Euler wedge, cone and Prandtl-Meyer expansion and the laminar plate on three nested structured grids
  (results/layer0_gci.csv). The exact values of the inviscid rows are computed here by nasa_vv/exact.py (loaded by its file
  path) and checked against the true error the result file prints; the plate rows (Blasius, with the edge velocity of the
  grid solution for the "scaled" rows) take the exact value from the printed true error and the sign of the finest-grid error
  that the report prints (the finest-grid value is above the exact one for Cf, delta*/u_e and theta/u_e, below it for delta*
  and theta).
* layer1: the 10 degree cone-cylinder through the product (results/layer1_gci.csv, 3-D unstructured, Euler). The exact value is
  the Taylor-Maccoll Cp. Two bases as in the result file: the nodes (r = (n1/n2)^(1/3)) and the wall size (r = 1.4). The finest
  level of that family did not converge (2.44 orders): its rows are not a clean test of the discretisation estimator.
* dalembert: the axial force of the sample rocket at alpha 0 and M 0.3 (results/gci_sample_euler.csv), exactly 0 for
  inviscid subsonic flow.

Run:  python3 -I make_exact_solution_rows.py     (nothing is written but the CSV)
"""
import csv
import importlib.util
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", ".."))
RES = os.path.join(ROOT, "research", "IY-TR-2026-01", "nasa_vv")

spec = importlib.util.spec_from_file_location("research_exact", os.path.join(RES, "exact.py"))
exact = importlib.util.module_from_spec(spec)
sys.modules["research_exact"] = exact
spec.loader.exec_module(exact)


def read(name):
    with open(os.path.join(RES, "results", name), newline="") as fh:
        return list(csv.DictReader([ln for ln in fh if not ln.startswith("#")]))


wedge = exact.oblique_shock(2.5, 15.0)
cone = exact.taylor_maccoll(2.35, 10.0)
pm = exact.prandtl_meyer_expansion(2.5, 15.0)
INVISCID = {
    ("wedge M=2.5", "wall_p_ratio"): wedge.p2_p1,
    ("wedge M=2.5", "shock_angle_deg"): wedge.beta_deg,
    ("cone M=2.35", "wall_cp"): cone.cp,
    ("cone M=2.35", "wall_mach"): cone.mach_surface,
    ("cone_sym_axis M=2.35", "wall_cp"): cone.cp,
    ("cone_sym_axis M=2.35", "wall_mach"): cone.mach_surface,
    ("pm15 M=2.5", "wall_p_ratio"): pm.p2_p1,
    ("pm15 M=2.5", "wall_mach"): pm.mach2,
}
# sign of (finest-grid value - exact value) for the plate rows, from the signed errors the report prints
PLATE_SIGN = {"cf_x0.5": +1, "delta_star_eta": -1, "theta_eta": -1, "delta_star_eta_ue": +1, "theta_eta_ue": +1}

FIELDS = ["id", "group", "condition", "quantity", "basis", "r21", "r32", "f1", "f2", "f3", "exact", "tr_true_error_pct"]
out = []


def add(group, condition, quantity, basis, r21, r32, f, ex, te=""):
    out.append(
        {
            "id": f"{len(out) + 1:03d}", "group": group, "condition": condition.replace(",", ";"), "quantity": quantity,
            "basis": basis.replace(",", ";"), "r21": repr(r21), "r32": repr(r32),
            "f1": repr(f[0]), "f2": repr(f[1]), "f3": repr(f[2]), "exact": repr(ex), "tr_true_error_pct": te,
        }
    )


for r in read("layer0_gci.csv"):
    f = [float(r["f1"]), float(r["f2"]), float(r["f3"])]
    key = (r["condition"], r["quantity"])
    te = r["true_error_pct"]
    if key in INVISCID:
        ex = INVISCID[key]
        if te:
            mine = 100.0 * abs(f[0] - ex) / abs(ex)
            assert abs(mine - float(te)) <= 2e-3 * float(te) + 1e-9, (key, mine, te)
    else:
        ex = f[0] / (1.0 + PLATE_SIGN[r["quantity"]] * float(te) / 100.0)
    add("layer0", r["condition"], r["quantity"], r["h_basis"], float(r["r21"]), float(r["r32"]), f, ex, te)

for r in read("layer1_gci.csv"):
    f = [float(r["f1"]), float(r["f2"]), float(r["f3"])]
    n1, n2, n3 = (float(r[k]) for k in ("n1", "n2", "n3"))
    if r["h_basis"].startswith("nodes"):
        r21, r32 = (n1 / n2) ** (1.0 / 3.0), (n2 / n3) ** (1.0 / 3.0)
    else:
        r21 = r32 = 1.4
    add("layer1", r["condition"], r["quantity"], r["h_basis"], r21, r32, f, cone.cp)

for r in read("gci_sample_euler.csv"):
    if r["quantity"] == "ca_alpha0" and r["condition"].startswith("M=0.3"):
        f = [float(r["f1"]), float(r["f2"]), float(r["f3"])]
        add("dalembert", r["condition"], r["quantity"], r["h_basis"], float(r["r21"]), float(r["r32"]), f, 0.0)

with open(os.path.join(HERE, "exact_solution_rows.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
    w.writeheader()
    w.writerows(out)
print(len(out), "rows")
