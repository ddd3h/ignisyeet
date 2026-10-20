#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""CFD base force of the Basic Finner without and with the near-wake box against the model base (a cross-check between
models; doc/data/cfd/base_crosscheck.csv, figure cfd_base_crosscheck of make_plots.py).

  base_crosscheck.py RUN_A_OUT RUN_C_OUT --out doc/data/cfd/base_crosscheck.csv

RUN_A_OUT and RUN_C_OUT are the output directories (output.dir) of two `ignisyeet aero` runs of the same RANS table of the
Basic Finner (examples/basic_finner/basic_finner.toml with aero.method = "cfd", aero.cfd.model = "rans" and the product
defaults: CAD wall, half domain, wall_size 1.5 mm, yplus 1, fin-tip edges refined, Roe with the Venkatakrishnan limiter,
non-dimensional formulation, mirror angle treatment), run A without and run C with aero.cfd.wake_refinement = true, both at
the same Mach numbers. Read from each: cfd_report.json (axial_breakdown, mach_meshes, base_crosscheck of run C),
cfd_cases.csv (status, rans_verdict and convergence of the cases at alpha 0 and +-1, raw CN and nose moment at +-1) and
aero_table.json (build, numerics and wall size of its provenance). The header of the CSV describes each run from these records
(build, numerics, angles, ranks, the tip-edge and near-wake refinement of its meshes, the gmsh retries of the tip edges).

Per Mach number, at alpha 0:
  model_base   the model base of the table: barrowman_base + fin_te_base_increment of the axial_breakdown of run A; the
               script stops when it differs from model_base of the base_crosscheck record of run C (relative 1e-9)
  cfd_base     CFx(base) of the alpha-0 case (cfd_base_ca of the axial_breakdown); the record of run C must agree (1e-8)
  status       "converged" when status, rans_verdict and convergence of the alpha-0 case are all "converged", else the
               convergence class of the case (a stalled value is the average over the last two windows, not a steady value)
  wall_ca      CFx(wall) of the alpha-0 case (cfd_wall_ca)
  cn1, mom1    odd part of the raw CN and nose moment of the cases at alpha +1 and -1: (f(+1) - f(-1)) / 2
  status_pm1   the worse of the two cases at +-1 (as status)
  cells, nodes the mesh of the Mach number (mach_meshes)
  h_ref_mm, h_cap_mm, disk_cp_wake, love_lo, love_hi, love_extrapolated, gate_*: run C, from the wake record of its mesh
               and from its base_crosscheck record
Suffix _wake: run C. *_change_pct: run C against run A in %. rel_model*_pct: cfd_base / model_base - 1 in %.
"""
import argparse
import csv
import json
import os
import sys


def rows(path):
    with open(path) as f:
        return list(csv.DictReader(l for l in f if not l.startswith("#")))


def load(out):
    with open(os.path.join(out, "cfd_report.json")) as f:
        rep = json.load(f)
    with open(os.path.join(out, "aero_table.json")) as f:
        prov = json.load(f)["provenance"]
    cases = [c for c in rows(os.path.join(out, "cfd_cases.csv")) if c["status"] != "combined"]
    return rep, prov, cases


def case(cases, mach, alpha):
    c = [x for x in cases if abs(float(x["mach"]) - mach) < 1e-9 and abs(float(x["alpha_deg"]) - alpha) < 1e-9 and float(x["beta_deg"]) == 0.0]
    if len(c) != 1:
        sys.exit(f"{len(c)} cases at M {mach} alpha {alpha}")
    return c[0]


def state(c):
    return "converged" if (c["status"], c["rans_verdict"], c["convergence"]) == ("converged",) * 3 else c["convergence"]


def worse(a, b):
    return a if a != "converged" else b


def odd(cases, mach, key):
    return 0.5 * (float(case(cases, mach, 1.0)[key]) - float(case(cases, mach, -1.0)[key]))


def pct(new, old):
    return 100.0 * (new / old - 1.0)


def describe(name, rep, prov, cases):
    """One header line of a run, from its records: build, numerics, mesh, angles, ranks, tip-edge and near-wake refinement."""
    c, m = prov["cfd"], prov["cfd"]["mesh"]
    alphas = sorted({abs(float(x["alpha_deg"])) for x in cases})
    angles = ", ".join("0" if a == 0 else f"+-{a:g}" for a in alphas)
    tips = []
    for mm in rep["mach_meshes"]:
        t = mm["stats"].get("tip_refinement") or {}
        if t.get("status") == "applied" and t["size"] != t["requested_size"]:
            tips.append(f"M {mm['mach']:g} {t['size'] / t['requested_size'] - 1.0:+.0e}")
    sizes = sorted({(mm["stats"].get("tip_refinement") or {}).get("requested_size") for mm in rep["mach_meshes"]} - {None})
    tip = ("fin-tip edges " + "/".join(f"{1e3 * s:g}" for s in sizes) + " mm") if sizes else "fin-tip edges not refined"
    if tips:
        tip += " (made on a gmsh retry with the edge size changed by " + ", ".join(tips) + " relative: the wall mesh differs slightly there)"
    wake = {(mm["stats"].get("wake_refinement") or {}).get("status", "none") for mm in rep["mach_meshes"]}
    return (f"{name}: IgnisYeet commit {prov['ignisyeet_commit']} (the table records version {prov['ignisyeet_version']}), {c['solver_version'].split(',')[0]}, "
            f"{c['model']} {c['turbulence_model']}, surface {c['surface']}, domain {rep['domain']}, wall_size {1e3 * m['wall_size']:g} mm, scheme {c['scheme']}, "
            f"limiter {c['limiter']}, non-dimensional {str(c['nondimensional']).lower()}, alpha_mode {rep['alpha_mode']}, alpha {angles} deg, "
            f"{rep['ranks_per_case']} ranks per case, near-wake box {'/'.join(sorted(wake))}, {tip}.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_a")
    ap.add_argument("run_c")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rep_a, prov_a, cases_a = load(a.run_a)
    rep_c, prov_c, cases_c = load(a.run_c)
    rec = {p["mach"]: p for p in rep_c["base_crosscheck"]["per_mach"]}
    ab_a = {x["mach"]: x for x in rep_a["axial_breakdown"] if x["alpha_deg"] == 0.0}
    ab_c = {x["mach"]: x for x in rep_c["axial_breakdown"] if x["alpha_deg"] == 0.0}
    mm_a = {m["mach"]: m for m in rep_a["mach_meshes"]}
    mm_c = {m["mach"]: m for m in rep_c["mach_meshes"]}
    machs = sorted(rec)
    if sorted(ab_a) != machs or sorted(ab_c) != machs:
        sys.exit("the runs do not have the same Mach numbers")
    out, ratio = [], set()
    for m in machs:
        r, x, y = rec[m], ab_a[m], ab_c[m]
        model = x["barrowman_base"] + x["fin_te_base_increment"]
        ratio.add(round(model * m / 0.25, 5))
        if abs(model / r["model_base"] - 1.0) > 1e-9:
            sys.exit(f"M {m}: model base {model} of run A differs from {r['model_base']} of the record of run C")
        if abs(y["cfd_base_ca"] / r["cfd_base"] - 1.0) > 1e-8:
            sys.exit(f"M {m}: CFD base {y['cfd_base_ca']} of run C differs from {r['cfd_base']} of its record")
        st_a, st_c = state(case(cases_a, m, 0.0)), state(case(cases_c, m, 0.0))
        gates = {g["name"]: g["verdict"] for g in r["gates"]}
        if (gates["converged"] == "pass") != (st_c == "converged"):
            sys.exit(f"M {m}: gate converged {gates['converged']} against the alpha-0 case {st_c}")
        wk = mm_c[m]["stats"]["wake_refinement"]
        cn_a, cn_c = odd(cases_a, m, "cn_raw"), odd(cases_c, m, "cn_raw")
        mo_a, mo_c = odd(cases_a, m, "nose_moment_raw"), odd(cases_c, m, "nose_moment_raw")
        pm_a = worse(state(case(cases_a, m, 1.0)), state(case(cases_a, m, -1.0)))
        pm_c = worse(state(case(cases_c, m, 1.0)), state(case(cases_c, m, -1.0)))
        na, nc = mm_a[m], mm_c[m]
        out.append([
            f"{m:g}", f"{model:.5f}",
            f"{x['cfd_base_ca']:.5f}", st_a, f"{y['cfd_base_ca']:.5f}", st_c, f"{pct(y['cfd_base_ca'], x['cfd_base_ca']):.2f}",
            f"{pct(x['cfd_base_ca'], model):.1f}", f"{100.0 * r['relative_difference']:.1f}",
            f"{x['cfd_wall_ca']:.5f}", f"{y['cfd_wall_ca']:.5f}", f"{pct(y['cfd_wall_ca'], x['cfd_wall_ca']):.2f}",
            f"{cn_a:.6f}", f"{cn_c:.6f}", f"{pct(cn_c, cn_a):.2f}", f"{mo_a:.6f}", f"{mo_c:.6f}", f"{pct(mo_c, mo_a):.2f}", pm_a, pm_c,
            str(na["cells"]), str(nc["cells"]), f"{pct(nc['cells'], na['cells']):.1f}",
            str(na["nodes"]), str(nc["nodes"]), f"{pct(nc['nodes'], na['nodes']):.1f}",
            f"{1e3 * wk['h_ref']:.3f}", f"{1e3 * wk['cap']:.3f}",
            f"{r['disk_cp']:.4f}", f"{r['love_band'][0]:g}", f"{r['love_band'][1]:g}", str(bool(r.get("love_band_extrapolated", False))).lower(),
            gates["converged"], gates["wake_refined"], gates["love_band"], gates["grid_sensitivity"], gates["closure_sensitivity"],
        ])
    head = ["mach", "model_base", "cfd_base", "status", "cfd_base_wake", "status_wake", "base_change_pct", "rel_model_pct", "rel_model_wake_pct",
            "wall_ca", "wall_ca_wake", "wall_ca_change_pct", "cn1", "cn1_wake", "cn1_change_pct", "mom1", "mom1_wake", "mom1_change_pct",
            "status_pm1", "status_pm1_wake", "cells", "cells_wake", "cells_change_pct", "nodes", "nodes_wake", "nodes_change_pct",
            "h_ref_mm", "h_cap_mm", "disk_cp_wake", "love_lo", "love_hi", "love_extrapolated",
            "gate_converged", "gate_wake_refined", "gate_love_band", "gate_grid_sensitivity", "gate_closure_sensitivity"]
    ratio = sorted(ratio)
    stalled_a = [r[0] for r in out if r[3] != "converged"]
    stalled_c = [r[0] for r in out if r[5] != "converged"]
    note = [
        "CFD base force CFx(base) of the Basic Finner at angle of attack 0 against the model base of the table (the default rans_base = \"model\"):",
        "a cross-check between models, two single runs, no grid or closure sensitivity evaluated (doc/scripts/base_crosscheck.py; columns in its docstring).",
        describe("Run A (no suffix)", rep_a, prov_a, cases_a),
        describe("Run C (suffix _wake, aero.cfd.wake_refinement = true: box 2.5 d behind the base plane, radius 1.5 d, cap h_ref / 1.5, h_ref estimated "
                 "from the size rule of the mesh without the box)", rep_c, prov_c, cases_c),
        "status: converged, or the convergence class of the alpha-0 case; a value that is not converged is the average over the last two windows, not a "
        f"steady value. Not converged at alpha 0: run A M {', '.join(stalled_a) or 'none'}; run C M {', '.join(stalled_c) or 'none'}.",
        "model_base: 0.25 / M x " + "/".join(f"{x:.5f}" for x in ratio) + " (base area plus the trailing-edge faces over the reference area, from the "
        "extracted geometry), the same in both runs.",
    ]
    with open(a.out, "w", newline="") as f:
        for line in note:
            f.write("# " + line + "\n")
        w = csv.writer(f, lineterminator="\n")
        w.writerow(head)
        w.writerows(out)


if __name__ == "__main__":
    main()
