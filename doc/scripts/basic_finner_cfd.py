# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Collect the CFD runs of the Basic Finner and compare them with the measured data.

Usage:
  python doc/scripts/basic_finner_cfd.py <spec.json>

spec.json:
  {"rev": "<IgnisYeet version / commit of the barrowman and panel tables>",
   "barrowman": "<ignisyeet out dir, aero.method = barrowman>",      # aero_drag.csv: friction and base terms
   "panel": "<ignisyeet out dir, aero.method = panel>",
   "euler": {"fairing": {"dir": "<out dir>", "code": {"1.077": "<rev>", "default": "<rev>"}},
             "flat": {"dir": "<out dir>", "code": {"default": "<rev>"}}},   # full Mach x alpha matrix; code: IgnisYeet
                                                                            # revision per Mach number (column ignisyeet)
   "euler_stored": "<cfd_euler.csv>",                                # instead of "euler": the case values (cn, ca_pressure,
                                                                     # xcp_cal, cna, ...) of a stored cfd_euler.csv; the
                                                                     # model terms and cx0 are formed from "barrowman"
   "euler_primary": "fairing",                                       # the base treatment used in the summary
   "euler_note": "<text>",                                           # run provenance, header of cfd_euler.csv
   "mesh": [{"label": "L1", "base_treatment": "fairing", "wall_size": 0.0021, "fin_size": 0.00047, "dir": "..."}, ...],
   "mesh_rev": "<rev>",                                              # optional; header of mesh_check.csv
   "roll": "<out dir with roll_damping = true>",                     # optional; merged cfd_report.json
   "euler_summary_stored": "<summary_vs_measured.csv>",              # with "euler_stored": the euler CNa, Cma, xcp and Clp
                                                                     # (instead of "roll") of a summary written from the runs
   "roll_note": "<text>",                                            # roll-run settings, header of the summary
   "rans": "<out dir, model = rans>",                                # optional; cfd_cases.csv, cfd_report.json
   "rans_eval": "<csv of doc/scripts/basic_finner_evaluate.py>",     # with "rans": the protocol values of the summary
   "rans_rev": "<text>"}                                             # IgnisYeet revision and settings of the RANS run

Writes into doc/data/validation/basic_finner/: cfd_euler.csv, mesh_check.csv (when "mesh" is given), cfd_rans.csv (when
"rans" is given) and summary_vs_measured.csv.

Definitions (d = 30 mm, S = pi d^2 / 4, moment reference x_cg = 0.165 m = 5.50 cal):
  Euler    CNa  CN(alpha = 2 deg) / (2 deg in rad) of the CFD case (CNa_4deg from alpha = 4 deg in cfd_euler.csv)
           xcp  x_cp / d at alpha = 2 deg (cal from the nose tip)
           Cma  -CNa (x_cp - x_cg) / d
           CX0  ca_cfd(alpha = 0) (pressure on the wall: nose, body, fins; base excluded)
                + friction + base of the Barrowman build-up (aero_drag.csv, linear in Mach) + the base drag of the flush fin
                trailing edges (base_cd(M) n b t_te / S, t_te the trailing-edge thickness), as the CFD table does
           Clp  the CFD roll-damping pair (cfd_report.json, per p d/(2V))
  RANS     the values of the evaluation protocol (protocol.json, doc/scripts/basic_finner_evaluate.py): CNa and Cma the
           secant at the effective yaw of the group of the odd cubic through the cases at +-1, +-2, +-4 deg; xcp = 5.50 -
           Cma / CNa; CX0 the wall axial force (pressure and friction) at alpha 0 + the model base and flush fin
           trailing-edge terms; the measured value of the protocol (rans_measured: Cma + Cma3 sin^2 alpha_eff where Cma3 is
           fitted); rans_valid = invalid when a case behind the value is not converged.
           rans_base_cfd: CX0 with the pressure integrated on the base instead of the model base terms (an unqualified
           cross-check of the base force, not a table value of the product default).
diff_pct = (model - measured) / |measured| x 100.
"""

import csv
import json
import math
import re
import sys
from pathlib import Path

import numpy as np

D = 0.030
XCG = 0.165
HERE = Path(__file__).resolve().parents[1] / "data" / "validation" / "basic_finner"
A2 = math.radians(2.0)
A4 = math.radians(4.0)


def read_csv(path):
    return list(csv.DictReader(line for line in open(path) if not line.startswith("#")))


def measured():
    out = {}
    for r in read_csv(HERE / "measured.csv"):
        if r["table"] in ("IX", "IX (derived)") and r["quantity"] in ("CNa", "Cma", "xcp", "CX0", "Clp"):
            out[(r["quantity"], float(r["mach"]))] = (float(r["value"]), r["probable_error_pct"])
    return out


def drag_terms(barrowman):
    t = np.genfromtxt(Path(barrowman) / "aero_drag.csv", delimiter=",", names=True)
    return lambda m: (float(np.interp(m, t["mach"], t["friction"])), float(np.interp(m, t["mach"], t["base"])))


def fin_te_base(barrowman):
    """Barrowman square trailing-edge base drag of the fins flush with the base: base_cd(M) n b t_te / S_ref with the
    extracted trailing-edge thickness (the width of the aft-facing face; the term IgnisYeet adds to the Euler and
    rans_base = model tables on STEP surfaces). A geometry.json without te_thickness gives the thickness."""
    g = json.load(open(Path(barrowman) / "geometry.json"))
    f = g["fins"]
    k = f["count"] * f["span"] * f.get("te_thickness", f["thickness"]) / g["ref_area"]
    return lambda m: (0.12 + 0.13 * m * m if m < 1 else 0.25 / m) * k


def cases(out):
    rows = read_csv(Path(out) / "cfd_cases.csv")
    rep = json.load(open(Path(out) / "cfd_report.json"))
    return rows, rep


def per_mach(rows):
    by = {}
    for r in rows:
        if float(r.get("roll_hat") or 0) != 0 or float(r.get("beta_deg") or 0) != 0:
            continue
        if r["status"] == "failed":
            continue
        by.setdefault(float(r["mach"]), {})[float(r["alpha_deg"])] = r
    return by


def derived(by_alpha, ca0_extra):
    """CNa, xcp (cal), Cma, CX0 at one Mach from the cases at alpha 0, 2 (and 4) deg; None when a case is missing."""
    if 2.0 not in by_alpha or 0.0 not in by_alpha:
        return None
    c2 = by_alpha[2.0]
    cn2 = float(c2["cn_raw"])
    xcp = float(c2["xcp_raw_m"])
    cna = cn2 / A2
    return {
        "CNa": cna,
        "xcp": xcp / D,
        "Cma": -cna * (xcp - XCG) / D,
        "CX0": float(by_alpha[0.0]["ca_cfd"]) + ca0_extra,
    }


def fmt(v, n=5):
    return "" if v is None else f"{v:.{n}g}"


def write(path, header, cols, rows):
    with open(path, "w", newline="") as fh:
        fh.write(header.rstrip("\n") + "\n")
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


EULER_COLS = ["base_treatment", "mach", "alpha_deg", "status", "iterations", "residual_last", "cn", "ca_pressure", "xcp_cal",
              "cna", "friction_model", "base_model", "fin_te_base_model", "cx0", "cells", "wall_seconds", "ignisyeet"]


def euler_from_runs(spec, terms, te_term):
    euler_rows, euler_derived = [], {}
    for bt, ent in spec["euler"].items():
        out, code = ent["dir"], ent["code"]
        rows, rep = cases(out)
        cells = rep.get("mesh_cells")
        for r in rows:
            m = float(r["mach"])
            fr, ba = terms(m)
            te = te_term(m)
            a = float(r["alpha_deg"])
            if r["status"] == "failed":
                euler_rows.append([bt, f"{m:g}", f"{a:g}", "failed"] + [""] * 11 + [code.get(f"{m:g}", code["default"])])
                continue
            cn = float(r["cn_raw"])
            euler_rows.append([bt, f"{m:g}", f"{a:g}", r["status"], r["iterations"], r["residual_last"], fmt(cn),
                               fmt(float(r["ca_cfd"])), fmt(float(r["xcp_raw_m"]) / D) if a > 0 else "",
                               fmt(cn / math.radians(a)) if a > 0 else "", fmt(fr), fmt(ba), fmt(te),
                               fmt(float(r["ca_cfd"]) + fr + ba + te) if a == 0 else "", cells, r["wall_seconds"],
                               code.get(f"{m:g}", code["default"])])
        for m, by in per_mach(rows).items():
            fr, ba = terms(m)
            euler_derived[(bt, m)] = derived(by, fr + ba + te_term(m))
    return euler_rows, euler_derived


def euler_from_stored(path, terms, te_term):
    """The case values of a stored cfd_euler.csv with the model terms and cx0 formed from the given Barrowman run."""
    euler_rows, by = [], {}
    for r in read_csv(path):
        m, a, bt = float(r["mach"]), float(r["alpha_deg"]), r["base_treatment"]
        if r["status"] == "failed":
            # a failed row may have been written one field short, its revision then sits in the column before ignisyeet
            rev = r.get("ignisyeet") or next((v for v in reversed(list(r.values())) if isinstance(v, str)
                                               and re.fullmatch(r"[0-9a-f]{7,40}", v)), "")
            euler_rows.append([bt, r["mach"], r["alpha_deg"], "failed"] + [""] * 12 + [rev])
            continue
        fr, ba = terms(m)
        te = te_term(m)
        cx0 = float(r["ca_pressure"]) + fr + ba + te if a == 0 else None
        euler_rows.append([bt, r["mach"], r["alpha_deg"], r["status"], r["iterations"], r["residual_last"], r["cn"],
                           r["ca_pressure"], r["xcp_cal"], r["cna"], fmt(fr), fmt(ba), fmt(te), fmt(cx0), r["cells"],
                           r["wall_seconds"], r["ignisyeet"]])
        by.setdefault((bt, m), {})[a] = (r, cx0)
    euler_derived = {}
    for key, al in by.items():
        if 2.0 not in al or 0.0 not in al:
            euler_derived[key] = None
            continue
        r2 = al[2.0][0]
        cna, xcp = float(r2["cn"]) / A2, float(r2["xcp_cal"])
        euler_derived[key] = {"CNa": cna, "xcp": xcp, "Cma": -cna * (xcp * D - XCG) / D, "CX0": al[0.0][1]}
    return euler_rows, euler_derived


def rans_case_rows(out):
    """One row per solved case of a RANS run (mirror runs: both signs of the angle), with its convergence record and the
    axial breakdown of cfd_report.json; nodes and cells of the mesh of its Mach number."""
    rows, rep = cases(out)
    brk = {(float(b["mach"]), float(b["alpha_deg"])): b for b in rep.get("axial_breakdown", [])}
    mesh = {float(e["mach"]): e for e in rep.get("mach_meshes", [])}
    out_rows = []
    for r in rows:
        if r["status"] == "combined":
            continue
        m, a = float(r["mach"]), float(r["alpha_deg"])
        b = brk.get((m, a), {})
        g = mesh.get(m, {})
        nodes, cells = g.get("nodes", rep.get("mesh_nodes")), g.get("cells", rep.get("mesh_cells"))
        if r["status"] == "failed":
            out_rows.append([f"{m:g}", f"{a:g}", r["status"]] + [""] * 14 + [nodes, cells, r.get("wall_seconds", "")])
            continue
        out_rows.append([f"{m:g}", f"{a:g}", r["status"], r.get("rans_verdict", ""), r.get("convergence", ""),
                         r.get("warm_start", ""), r["iterations"], fmt(float(r["residual_drop"]), 3) if r.get("residual_drop") else "",
                         fmt(float(r["cn_raw"])), fmt(float(r["nose_moment_raw"])), fmt(float(r["xcp_raw_m"]) / D) if a != 0 else "",
                         fmt(b.get("cfd_wall_ca")), fmt(b.get("cfd_base_ca")), fmt(b.get("roughness_increment")),
                         fmt(b.get("barrowman_friction")), fmt(b.get("barrowman_base")), fmt(b.get("fin_te_base_increment")),
                         nodes, cells, r["wall_seconds"]])
    return out_rows, rep, brk


def rans_protocol(path, brk):
    """Protocol values of the evaluation csv: {(q, mach): (model, measured, error_pct, valid)}; CX0_base_cfd from the
    axial breakdown at alpha 0 (wall + base pressure + roughness increment)."""
    vals = {}
    for r in read_csv(path):
        q = r["coefficient"]
        if q not in ("CNa", "Cma", "xcp", "CX0") or not r["model"]:
            continue
        m = float(r["mach"])
        vals[(q, m)] = (float(r["model"]), float(r["measured"]), float(r["error_pct"]),
                        "invalid" if r["within_1pct"] == "invalid" else "valid")
        if q == "CX0":
            b = brk.get((m, 0.0))
            if b is not None:
                vals[("CX0_base_cfd", m)] = b["cfd_wall_ca"] + (b.get("roughness_increment") or 0.0) + b["cfd_base_ca"]
    return vals


def main():
    spec = json.load(open(sys.argv[1]))
    rev = spec["rev"]
    terms = drag_terms(spec["barrowman"])
    te_term = fin_te_base(spec["barrowman"])
    meas = measured()
    # Euler values of a stored summary that rest on the CFD case values alone (CNa, Cma, xcp at the full precision of the
    # runs, Clp of the roll-damping runs): carried with their differences; CX0 is formed again (it holds the model terms).
    carried = {}
    if spec.get("euler_summary_stored"):
        for r in read_csv(spec["euler_summary_stored"]):
            if r["q"] in ("CNa", "Cma", "xcp", "Clp") and r["euler"]:
                carried[(r["q"], float(r["mach"]))] = (float(r["euler"]), r["euler_pct"])

    # ---- Euler matrix -------------------------------------------------------------------------------------------
    if spec.get("euler_stored"):
        euler_rows, euler_derived = euler_from_stored(spec["euler_stored"], terms, te_term)
        source = (f"case values (status to cna, cells, wall_seconds, ignisyeet): {spec['euler_note']}; friction_model, "
                  f"base_model, fin_te_base_model and cx0: formed by doc/scripts/basic_finner_cfd.py from the Barrowman "
                  f"table of IgnisYeet {rev} (aero_drag.csv, linear in Mach; te_thickness of its geometry.json)")
    else:
        euler_rows, euler_derived = euler_from_runs(spec, terms, te_term)
        source = f"{spec['euler_note']}; generated by doc/scripts/basic_finner_cfd.py"
    write(HERE / "cfd_euler.csv",
          f"# Basic Finner, SU2 Euler ({source}; examples/basic_finner/basic_finner.toml with aero.method = cfd, "
          f"surface = step, wall_size 1.5 mm, fin_size auto (0.34 mm = extracted fin thickness / 4), quarter mesh, "
          f"alpha_mode mirror; base_treatment flat and fairing). "
          f"cn, ca_pressure: CFD wall integrals (base excluded; the base marker holds the body base and the fin trailing-edge "
          f"faces flush with it); xcp in cal from the nose tip; cna = cn / alpha; "
          f"friction_model, base_model: Barrowman build-up terms added by the CFD table; "
          f"fin_te_base_model: base drag of the flush fin trailing edges (base_cd(M) n b t_te / S, t_te = extracted trailing-edge thickness); "
          f"cx0 = ca_pressure + friction_model + base_model + fin_te_base_model at alpha 0.",
          EULER_COLS, euler_rows)

    # ---- mesh check ---------------------------------------------------------------------------------------------
    if spec.get("mesh"):
        mesh_rows = []
        for lv in spec["mesh"]:
            rows, rep = cases(lv["dir"])
            for r in rows:
                a = float(r["alpha_deg"])
                if abs(float(r["mach"]) - 2.375) > 1e-9:
                    continue
                mesh_rows.append([lv["label"], lv["base_treatment"], f"{lv['wall_size'] * 1000:.3g}", f"{lv['fin_size'] * 1000:.3g}",
                                  rep.get("mesh_cells"), f"{float(r['mach']):g}", f"{a:g}", r["status"], fmt(float(r["cn_raw"])),
                                  fmt(float(r["ca_cfd"])), fmt(float(r["xcp_raw_m"]) / D) if a > 0 else "", r["wall_seconds"]])
        write(HERE / "mesh_check.csv",
              f"# Basic Finner, SU2 Euler mesh check at Mach 2.375 (IgnisYeet {spec['mesh_rev']}, as cfd_euler.csv; wall_size and fin_size "
              f"refined together by a factor 1.4 per level). cn, ca_pressure: CFD wall integrals (base excluded); xcp in cal. "
              f"Generated by doc/scripts/basic_finner_cfd.py.",
              ["level", "base_treatment", "wall_size_mm", "fin_size_mm", "cells", "mach", "alpha_deg", "status", "cn",
               "ca_pressure", "xcp_cal", "wall_seconds"], mesh_rows)

    # ---- roll damping -------------------------------------------------------------------------------------------
    clp = {}
    if spec.get("roll"):
        rep = json.load(open(Path(spec["roll"]) / "cfd_report.json"))
        for e in rep.get("clp", []):
            if e.get("cfd") is not None:
                clp[float(e["mach"])] = float(e["cfd"])

    # ---- RANS ---------------------------------------------------------------------------------------------------
    rans = {}
    if spec.get("rans"):
        rrows, rep, brk = rans_case_rows(spec["rans"])
        used = ", ".join(f"{k} {rep[k]}" for k in ("scheme", "limiter", "nondimensional", "alpha_mode", "ranks_per_case") if k in rep)
        write(HERE / "cfd_rans.csv",
              f"# Basic Finner, SU2 RANS Spalart-Allmaras ({spec['rans_rev']}; {used}). One row per solved case. "
              f"Generated by doc/scripts/basic_finner_cfd.py from cfd_cases.csv and cfd_report.json of the run. "
              f"status, rans_verdict, convergence, warm_start, iterations, residual_drop: the case record (a case is not converged "
              f"when status is not converged, rans_verdict is stalled or limit_cycle, or convergence is not converged); cn, nose_moment: "
              f"raw CFD coefficients of the case; xcp_cal in cal from the nose tip; ca_wall = wall axial force (pressure + friction, "
              f"fin edges); ca_base_cfd = pressure on the base; ca_roughness = Barrowman rough-minus-smooth friction increment added to "
              f"the smooth-wall RANS value; friction_model, base_model, fin_te_base_model = Barrowman terms (axial_breakdown of "
              f"cfd_report.json); nodes, cells: the mesh of the Mach number.",
              ["mach", "alpha_deg", "status", "rans_verdict", "convergence", "warm_start", "iterations", "residual_drop", "cn",
               "nose_moment", "xcp_cal", "ca_wall", "ca_base_cfd", "ca_roughness", "friction_model", "base_model",
               "fin_te_base_model", "nodes", "cells", "wall_seconds"], rrows)
        rans = rans_protocol(spec["rans_eval"], brk)

    # ---- summary ------------------------------------------------------------------------------------------------
    def table_vals(out):
        t = np.genfromtxt(Path(out) / "aero_table.csv", delimiter=",", names=True)
        t = t[t["alpha_deg"] == 0]
        t = t[np.argsort(t["mach"])]

        def at(m):
            f = lambda c: float(np.interp(m, t["mach"], t[c]))  # noqa: E731
            cna, xcp = f("cna"), f("xcp")
            return {"CNa": cna, "xcp": xcp / D, "Cma": -cna * (xcp - XCG) / D, "CX0": f("ca_off"), "Clp": f("clp")}
        return at

    bm, pn = table_vals(spec["barrowman"]), table_vals(spec["panel"])
    prim = spec["euler_primary"]
    srows = []

    def pct(v, mv):
        return "" if v is None else f"{(v - mv) / abs(mv) * 100:.1f}"

    for (q, m), (mv, pe) in sorted(meas.items(), key=lambda k: (["CNa", "Cma", "xcp", "CX0", "Clp"].index(k[0][0]), k[0][1])):
        row = [q, f"{m:g}", f"{mv:g}", pe]
        e = euler_derived.get((prim, m))
        vals = {"barrowman": bm(m)[q], "panel": pn(m)[q], "euler": clp.get(m) if q == "Clp" else (e or {}).get(q)}
        for k in ("barrowman", "panel"):
            row += [fmt(vals[k], 4), pct(vals[k], mv)]
        if (q, m) in carried:
            row += [fmt(carried[(q, m)][0], 4), carried[(q, m)][1]]
        else:
            row += [fmt(vals["euler"], 4), pct(vals["euler"], mv)]
        r = rans.get((q, m))
        if r is None:
            row += [""] * 5
        else:
            row += [fmt(r[0], 4), fmt(r[1], 5), f"{r[2]:.1f}", r[3], fmt(rans.get(("CX0_base_cfd", m)), 4) if q == "CX0" else ""]
        bc = rans.get(("CX0_base_cfd", m)) if q == "CX0" else None
        row += [pct(bc, mv)]
        srows.append(row)
    write(HERE / "summary_vs_measured.csv",
          f"# Basic Finner: model vs DREV-TM-9703 Table IX. Generated by doc/scripts/basic_finner_cfd.py. barrowman, panel: "
          f"aero.method = barrowman / panel of IgnisYeet {rev} with the fins extracted from the STL (barrowman_panel_vs_measured.csv); "
          f"euler: cfd_euler.csv with base_treatment = {prim} at the 2 deg secant (Clp: {spec['roll_note']}); "
          f"rans: the protocol values of {Path(spec['rans_eval']).name if spec.get('rans_eval') else 'no RANS run'} (cfd_rans.csv: "
          f"secant at the effective yaw of the group, the measured value of the protocol in rans_measured, rans_pct against it, "
          f"rans_valid = invalid when a case behind the value is not converged); rans_base_cfd: CX0 with the pressure integrated on the "
          f"base instead of the model base terms (unqualified cross-check, rans_base_cfd_pct against measured). "
          f"*_pct = (model - measured) / |measured| x 100; probable_error_pct as tabulated (blank: held fixed or derived).",
          ["q", "mach", "measured", "probable_error_pct", "barrowman", "barrowman_pct", "panel", "panel_pct", "euler",
           "euler_pct", "rans", "rans_measured", "rans_pct", "rans_valid", "rans_base_cfd", "rans_base_cfd_pct"], srows)


if __name__ == "__main__":
    main()
