# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Score an IgnisYeet result for the Basic Finner against DREV-TM-9703 Table IX.

Usage:
  python doc/scripts/basic_finner_evaluate.py <input> [--out eval.csv] [options]

<input> is one of
  aero_table.csv          an IgnisYeet aero table of any method, with aero_table.json beside it (or --sidecar): CN and the
                          centre of pressure at the table's angle grid; CX0 = ca_off at alpha = 0
  cfd_cases.csv           the per-case results of a CFD run: CN, nose moment, CA. CX0_cfd = ca_cfd at alpha = 0; the model terms that
                          complete CX0 come from the axial_breakdown of cfd_report.json beside it (--report; RANS) or from the
                          ca_off of the aero_table.csv beside it (--table; Euler). The form of the file is read from its rows
                          and named in the output header: the raw cases of a mirror run (+alpha and -alpha, no combined rows;
                          the odd part CN = (cn_raw(+a) - cn_raw(-a)) / 2, the nose moment likewise and the even part
                          CA = (ca(+a) + ca(-a)) / 2 are formed here), the product's own combined rows (used as they stand), or
                          cases at positive angles only (single or offset mode)
  cfd_euler.csv           the stored Euler summary of doc/data/validation/basic_finner/ (--base-treatment fairing | flat)

Every reference value, rule and the dev / held-out split is in protocol.json beside measured.csv; this script holds none of them.
The model coefficients at the effective yaw of each Table IX group, the measured side, the probable-error rules and the flags
are defined there. Only the dev Mach numbers are reported. A held-out Mach number prints "sealed"; it is reported only with
--unseal-held-out --reason "<text>", which first appends a line (UTC time, reason, sha256 of the input, protocol version) to
heldout_unseal_log.csv beside protocol.json. The protocol and the log are not options: they are the committed files.

An input whose Mach numbers differ from a group Mach by more than 1e-3 (for example the rounded 1.08, 1.29, ... of the toml) is
refused with exit code 2; nothing is interpolated in Mach.

Output: a readable table on stdout and, with --out, a CSV with one row per Mach number and quantity
(columns mach, alpha_eff_deg, coefficient, unit, model, measured, error_pct, pe_pct, pe_source, within_1pct, flags, detail).
error_pct = 100 (model - measured) / |measured|.
within_1pct is yes or no, or invalid for a value that rests on a case that is not converged (the error is printed, the
point is not counted). A mirror run's +alpha and -alpha cases both enter that rule.
"""

import argparse
import csv
import datetime
import hashlib
import json
import math
import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1] / "data" / "validation" / "basic_finner"
PROTOCOL = HERE / "protocol.json"
UNSEAL_LOG = HERE / "heldout_unseal_log.csv"
EPS = 1e-9
COLUMNS = ["mach", "alpha_eff_deg", "coefficient", "unit", "model", "measured", "error_pct", "pe_pct", "pe_source",
           "within_1pct", "flags", "detail"]
RESOLUTION_FLAG = "below_data_resolution_for_1pct"


class Refused(Exception):
    """The input or the protocol cannot be scored; main() reports it and exits with code 2."""


# ---- protocol -------------------------------------------------------------------------------------------------------


def load_protocol(path=PROTOCOL):
    try:
        p = json.load(open(path))
    except (OSError, ValueError) as e:
        raise Refused(f"cannot read the protocol {path}: {e}")
    groups = {}
    for g in p["groups"]:
        m = g["mach"]
        if m in groups:
            raise Refused(f"protocol {path}: group Mach {m} is listed twice")
        if abs(g["alpha_eff_deg"] - round(math.sqrt(g["dbsq_deg2"]), p["effective_yaw"]["decimals"])) > EPS:
            raise Refused(f"protocol {path}: alpha_eff_deg of Mach {m} is not sqrt(dbsq_deg2) rounded to three decimals")
        groups[m] = g
    dev, held = p["split"]["dev_machs"], p["split"]["held_out_machs"]
    if sorted(dev + held) != sorted(groups) or set(dev) & set(held) or sorted(p["mach"]["group_machs"]) != sorted(groups):
        raise Refused(f"protocol {path}: dev_machs and held_out_machs must partition the group Mach numbers")
    for m, g in groups.items():
        if g["split"] != ("dev" if m in dev else "held_out"):
            raise Refused(f"protocol {path}: the split of Mach {m} disagrees with split.dev_machs")
    r = p["reference_quantities"]
    if abs(r["area_m2"] - math.pi * r["diameter_m"] ** 2 / 4) > 1e-9 * r["area_m2"]:
        raise Refused(f"protocol {path}: area_m2 is not pi d^2 / 4")
    if abs(r["moment_reference_m"] - r["moment_reference_cal"] * r["diameter_m"]) > 1e-12:
        raise Refused(f"protocol {path}: moment_reference_m is not moment_reference_cal * diameter_m")
    p["_groups"] = groups
    return p


# ---- model data -----------------------------------------------------------------------------------------------------


@dataclass
class Angle:
    """CN and Cm (about the protocol reference point, protocol normalisation) at one positive angle."""

    alpha_deg: float
    cn: float
    cm: float
    flags: tuple = ()
    detail: str = ""
    ca: float = None        # the axial coefficient of the same value (the even part in mirror mode); not used by the scoring


@dataclass
class Cx0:
    total: float = None
    cfd: float = None
    empirical: float = None
    flags: tuple = ()
    detail: str = ""


@dataclass
class MachData:
    node: float
    angles: list = field(default_factory=list)
    cx0: Cx0 = None
    notes: list = field(default_factory=list)


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def num(s):
    s = (s or "").strip()
    return float(s) if s else None


class Source:
    """What the evaluator needs from an input: the Mach nodes near the group Machs and the data at a node."""

    kind = ""
    hint = ""

    def __init__(self, path, P):
        self.path = Path(path)
        self.P = P
        self.sha256 = sha256(self.path)
        self.notes = []
        self.global_flags = ()
        r = P["reference_quantities"]
        self.s_ref, self.x_ref, self.d_ref = r["area_m2"], r["moment_reference_m"], r["diameter_m"]
        self.x_ref_cal = r["moment_reference_cal"]
        self.ok_status = set(P["inputs"]["converged_status"])
        self.verdicts = set(P["inputs"]["not_converged_verdicts"])
        self.conv_col = P["inputs"]["convergence_column"]
        self.near = P["mach"]["near_window"]
        self.companions = []

    def companion_hashes(self):
        """name:sha256 of the files read beside the input (sidecar, report, table of the run)."""
        return " ".join(f"{c.name}:{sha256(c)}" for c in self.companions)

    def relevant(self, mach):
        return any(abs(mach - g) <= self.near + EPS for g in self.P["_groups"])

    def machs(self):
        raise NotImplementedError

    def data(self, node):
        raise NotImplementedError


def area_scale(sidecar_area, s_ref):
    """CN and CX of a table on the area S_t become CN and CX on the protocol area: factor S_t / S."""
    return sidecar_area / s_ref


class AeroTableSource(Source):
    kind = "aero_table"
    hint = "regenerate the table on a Mach grid that contains the group Mach numbers, e.g. {opts} (every group Mach number is a multiple of 0.001)"

    def __init__(self, path, P, sidecar=None):
        super().__init__(path, P)
        sc = Path(sidecar) if sidecar else self.path.with_suffix(".json")
        try:
            meta = json.load(open(sc))
        except (OSError, ValueError):
            raise Refused(f"{path}: the sidecar {sc} is needed (reference area, moment reference); give it with --sidecar")
        if meta.get("moment_ref") != "nose_tip":
            raise Refused(f"{sc}: moment_ref {meta.get('moment_ref')!r} is not supported, the table moments must be about the nose tip")
        if meta.get("kind", "axisymmetric") != "axisymmetric":
            raise Refused(f"{sc}: only axisymmetric tables are scored (kind {meta.get('kind')!r})")
        self.companions.append(sc)
        self.k = area_scale(meta["ref_area"], self.s_ref)
        self.notes.append(f"table reference area {meta['ref_area']:.8g} m^2, rescaled by {self.k:.6g} to the protocol area")
        rows = read_csv(self.path)
        for need in ("mach", "alpha_deg", "cn", "ca_off", "xcp"):
            if not rows or need not in rows[0]:
                raise Refused(f"{path}: column {need!r} is missing")
        if "beta_deg" in rows[0]:
            raise Refused(f"{path}: a general (sideslip) table is not scored")
        self.by_mach = {}
        for r in rows:
            m = float(r["mach"])
            if self.relevant(m):
                self.by_mach.setdefault(m, []).append(r)
        siblings = [self.path.with_name(n) for n in ("cfd_report.json", "cfd_cases.csv")]
        if any(s.exists() for s in siblings):
            self.global_flags = ("cfd_table_interpolated",)
            self.notes.append("a CFD run: the table is interpolated between the solved cases, score cfd_cases.csv instead")

    def machs(self):
        return sorted(self.by_mach)

    def data(self, node):
        md = MachData(node)
        for r in self.by_mach[node]:
            a = float(r["alpha_deg"])
            if a == 0:
                md.cx0 = Cx0(total=float(r["ca_off"]) * self.k)
            elif a > 0:
                cn = float(r["cn"]) * self.k
                md.angles.append(Angle(a, cn, -cn * (float(r["xcp"]) - self.x_ref) / self.d_ref))
        md.angles.sort(key=lambda x: x.alpha_deg)
        return md


class CfdCasesSource(Source):
    kind = "cfd_cases"
    hint = "run the CFD at the exact group Mach numbers: --set 'aero.cfd.machs=[{machs}]'"

    def __init__(self, path, P, report=None, table=None, sidecar=None):
        super().__init__(path, P)
        d = self.path.parent
        sc = Path(sidecar) if sidecar else d / "aero_table.json"
        self.k = 1.0
        if sc.exists():
            self.companions.append(sc)
            self.k = area_scale(json.load(open(sc))["ref_area"], self.s_ref)
            self.notes.append(f"CFD reference area from {sc.name}, rescaled by {self.k:.6g} to the protocol area")
        else:
            self.notes.append("no aero_table.json beside the cases: the CFD reference area is assumed to be the protocol area")
        rep = Path(report) if report else d / "cfd_report.json"
        info = json.load(open(rep)) if rep.exists() else {}
        if rep.exists():
            self.companions.append(rep)
        self.breakdown = info.get("axial_breakdown", [])
        self.alpha_mode = info.get("alpha_mode")
        tab = Path(table) if table else d / "aero_table.csv"
        self.table = {}
        if tab.exists():
            self.companions.append(tab)
            for r in read_csv(tab):
                # a general table (cx_off, beta) has no ca_off: CX0 then comes from the axial_breakdown of the report
                if "ca_off" in r and float(r["alpha_deg"]) == 0 and self.relevant(float(r["mach"])):
                    self.table[float(r["mach"])] = float(r["ca_off"]) * self.k
        self.by_mach = {}
        for r in read_csv(self.path):
            if (num(r.get("beta_deg")) or 0.0) != 0.0 or (num(r.get("roll_hat")) or 0.0) != 0.0:
                continue
            m = float(r["mach"])
            if self.relevant(m):
                self.by_mach.setdefault(m, []).append(r)
        self.form = self.detect_form()
        self.notes.extend(self.form_notes())

    def detect_form(self):
        """The form of the file, from its rows: combined (the odd / even rows of the product, status combined), mirror_raw (the raw
        cases of both signs of the angle and no combined row) or one_sided (cases at positive angles only: single or offset mode)."""
        cases = [r for rows in self.by_mach.values() for r in rows]
        if any(r["status"] == "combined" for r in cases):
            return "combined"
        if any(float(r["alpha_deg"]) < 0 for r in cases):
            return "mirror_raw"
        return "one_sided"

    def form_notes(self):
        """The input form read, for the header of the output; a report that disagrees with the rows is noted, the rows decide."""
        said = f"the report says alpha_mode {self.alpha_mode}"
        if self.form == "combined":
            notes = ["input form: the odd / even rows of the run (status combined) are in the file and are used as they stand"]
        elif self.form == "mirror_raw":
            notes = ["input form: raw cases of both signs of the angle without combined rows; the odd part of CN and of the nose moment "
                     "(value(+a) - value(-a)) / 2 and the even part of CA are formed here, at the 9 significant digits the product prints for its combined rows"]
            if self.alpha_mode not in (None, "mirror"):
                notes.append(f"{said}, the file holds cases of both signs of the angle: read as a mirror run")
        else:
            notes = ["input form: cases at positive angles only (the table columns of the run, or the raw columns in single mode)"]
            if self.alpha_mode == "mirror":
                notes.append(f"{said}, the file has no case at a negative angle and no combined row")
        return notes

    def odd_even_parts(self, rows, alpha):
        """CN odd part, nose-moment odd part and CA even part (in the units of the file) of the raw cases at
        +alpha and -alpha, as the mirror mode of the product combines them. With one partner without a value the other one is used with the
        alpha = 0 case as the offset estimate (zero when that has no value either). None when neither partner has a value. The parts are
        rounded to the 9 significant digits that the product prints for its combined rows, so that the raw and the combined form of one
        run give the same numbers. Returns (cn, moment, ca, note)."""

        def raw(sign):
            for r in rows:
                if r["status"] != "combined" and abs(float(r["alpha_deg"]) - sign * alpha) <= EPS:
                    cn, mom, ca = (num(r[c]) for c in ("cn_raw", "nose_moment_raw", "ca_cfd"))
                    return None if cn is None or mom is None else (cn, mom, ca)
            return None

        plus, minus = raw(1), raw(-1)
        zero = next((v for v in [raw(0)] if v), (0.0, 0.0, None))
        note = ""
        if plus and minus:
            cn, mom = 0.5 * (plus[0] - minus[0]), 0.5 * (plus[1] - minus[1])
            ca = None if plus[2] is None or minus[2] is None else 0.5 * (plus[2] + minus[2])
        elif plus or minus:
            sign, (c, m, a) = (1, plus) if plus else (-1, minus)
            cn, mom, ca = (c - zero[0], m - zero[1], a) if plus else (zero[0] - c, zero[1] - m, a)
            note = f"no value at alpha {-sign * alpha:g}: the alpha {sign * alpha:g} case is corrected by the alpha = 0 offset"
        else:
            return None
        return tuple(float(f"{x:.8e}") if x is not None else None for x in (cn, mom, ca)) + (note,)

    def machs(self):
        return sorted(self.by_mach)

    def convergence(self, rows, alpha):
        """Flags and detail of the raw cases behind the value at |alpha| (both signs in mirror mode).

        A case is converged when every label the run wrote for it says so: the status, the rans_verdict and, when the
        file has the column, the convergence class. A case that one label calls converged and another does not is
        not converged."""
        bad = []
        col = self.conv_col["name"]
        for r in rows:
            if r["status"] == "combined" or abs(abs(float(r["alpha_deg"])) - alpha) > EPS:
                continue
            why = [] if r["status"] in self.ok_status else [r["status"]]
            verdict = (r.get("rans_verdict") or "").strip()
            if verdict in self.verdicts:
                why.append(verdict)
            if col in r:
                value = (r[col] or "").strip()
                if value != self.conv_col["converged"]:
                    why.append(value or f"{col} empty")
            why = list(dict.fromkeys(why))
            if why:
                bad.append(f"{', '.join(why)} at alpha {float(r['alpha_deg']):g}")
        return (("not_converged",), "; ".join(bad)) if bad else ((), "")

    def data(self, node):
        rows = self.by_mach[node]
        md = MachData(node)
        mirror = any(float(r["alpha_deg"]) < 0 for r in rows)
        for a in sorted({abs(float(r["alpha_deg"])) for r in rows if abs(float(r["alpha_deg"])) > EPS}):
            same = [r for r in rows if abs(float(r["alpha_deg"]) - a) <= EPS]
            used = [r for r in same if r["status"] == "combined" and num(r["cn"]) is not None and num(r["nose_moment"]) is not None]
            used = used or [r for r in same if r["status"] != "combined" and num(r["cn"]) is not None and num(r["nose_moment"]) is not None]
            flags, detail = self.convergence(rows, a)
            cn_col, mom_col = "cn", "nose_moment"
            parts = None
            if not used and mirror:
                # the raw cases of both signs of the angle: the odd and even parts are formed here
                parts = self.odd_even_parts(rows, a)
            if not used and parts is None and self.alpha_mode == "single":
                # single mode applies no correction: the values of the table are the raw ones (the used columns stay empty
                # when the run ended before the table was built)
                used = [r for r in same if r["status"] != "combined" and num(r["cn_raw"]) is not None and num(r["nose_moment_raw"]) is not None]
                cn_col, mom_col = "cn_raw", "nose_moment_raw"
            if not used and parts is None:
                md.notes.append(f"no value at alpha {a:g} (cn, nose_moment empty or case failed)" + (f"; {detail}" if detail else ""))
                continue
            if parts is not None:
                cn, mom, ca = parts[0] * self.k, parts[1] * self.k, None if parts[2] is None else parts[2] * self.k
                detail = "; ".join(d for d in (detail, parts[3]) if d)
            else:
                cn, mom = num(used[0][cn_col]) * self.k, num(used[0][mom_col]) * self.k
                ca = None if num(used[0]["ca_cfd"]) is None else num(used[0]["ca_cfd"]) * self.k
            md.angles.append(Angle(a, cn, -(mom - cn * self.x_ref) / self.d_ref, flags, detail, ca))
        zero = [r for r in rows if abs(float(r["alpha_deg"])) <= EPS and r["status"] != "combined"]
        md.cx0 = self.cx0(node, zero[0] if zero else None)
        return md

    def cx0(self, node, row):
        if row is None or num(row.get("ca_cfd")) is None:
            why = "no alpha = 0 case" if row is None else f"alpha = 0 case {row['status']}"
            return Cx0(flags=("missing_data",), detail=why)
        flags, bad = self.convergence([row], 0.0)
        tail = "; " + bad if bad else ""
        tol = self.P["mach"]["tolerance"]
        ca_cfd = num(row["ca_cfd"]) * self.k
        entry = next((b for b in self.breakdown if abs(b["mach"] - node) <= tol and abs(b["alpha_deg"]) <= EPS), None)
        if entry is not None and (entry["base_from_cfd"] or entry.get("cfd_wall_ca") is not None):
            wall, base = entry.get("cfd_wall_ca"), entry.get("cfd_base_ca")
            extra = entry.get("extra_cd")
            terms = (entry["roughness_increment"] + entry["fin_edge_increment"] + (extra or 0.0)) * self.k
            note = "extra_cd in the report" if extra is not None else "no extra_cd in the report (0 for the Basic Finner)"
            if entry["base_from_cfd"]:
                if wall is not None and base is not None:
                    cfd, how = (wall + base) * self.k, "wall + base marker (CFD)"
                else:
                    # the runner writes the monitored total, which holds the base, as ca_cfd when a marker column is missing
                    cfd, how = ca_cfd, "ca_cfd (monitored total with the base; no base marker in the report)"
                emp = terms
                how += " + roughness and fin-edge terms"
            else:
                cfd, emp = wall * self.k, (entry["barrowman_base"] + entry["fin_te_base_increment"]) * self.k + terms
                how = "wall (CFD) + model base, fin trailing-edge base, roughness and fin-edge terms"
            return Cx0(total=cfd + emp, cfd=cfd, empirical=emp, flags=flags, detail=f"{how}; {note}" + tail)
        near = [m for m in self.table if abs(m - node) <= tol]
        if near:
            total = self.table[min(near, key=lambda m: abs(m - node))]
            return Cx0(total=total, cfd=ca_cfd, empirical=total - ca_cfd, flags=flags, detail="ca_off of the run's table - ca_cfd" + tail)
        return Cx0(cfd=ca_cfd, flags=flags + ("missing_data",),
                   detail="CX0 needs the model terms: cfd_report.json axial_breakdown (RANS) or an aero_table.csv with a node at this Mach (aero.mach_step)" + tail)


class EulerSummarySource(Source):
    kind = "cfd_summary"
    hint = "regenerate the summary with doc/scripts/basic_finner_cfd.py from runs at the exact group Mach numbers"

    def __init__(self, path, P, base_treatment=None):
        super().__init__(path, P)
        rows = read_csv(self.path)
        kinds = sorted({r["base_treatment"] for r in rows})
        if base_treatment is None:
            raise Refused(f"{path} holds the base treatments {kinds}: choose one with --base-treatment")
        if base_treatment not in kinds:
            raise Refused(f"{path}: no rows with base_treatment {base_treatment!r} (found {kinds})")
        self.notes.append(f"summary rows of base_treatment {base_treatment}; coefficients on the protocol area, moments in cal")
        self.by_mach = {}
        for r in rows:
            m = float(r["mach"])
            if r["base_treatment"] == base_treatment and self.relevant(m):
                self.by_mach.setdefault(m, []).append(r)

    def machs(self):
        return sorted(self.by_mach)

    def data(self, node):
        md = MachData(node)
        for r in self.by_mach[node]:
            a = float(r["alpha_deg"])
            flags = () if r["status"] in self.ok_status else ("not_converged",)
            detail = "" if not flags else f"{r['status']} at alpha {a:g}"
            if r["status"] == "failed" or num(r["cn"]) is None:
                md.notes.append(f"alpha {a:g}: {r['status']}")
                continue
            if a == 0:
                md.cx0 = Cx0(total=num(r["cx0"]), cfd=num(r["ca_pressure"]), flags=flags, detail=detail)
                if md.cx0.total is not None:
                    md.cx0.empirical = md.cx0.total - md.cx0.cfd
            elif a > 0 and num(r["xcp_cal"]) is not None:
                cn = num(r["cn"])
                md.angles.append(Angle(a, cn, -cn * (num(r["xcp_cal"]) - self.x_ref_cal), flags, detail))
        md.angles.sort(key=lambda x: x.alpha_deg)
        return md


def open_source(path, P, args):
    header = next(csv.reader(line for line in open(path) if not line.startswith("#")), [])
    if {"ca_off", "xcp", "cna"} <= set(header):
        return AeroTableSource(path, P, sidecar=args.sidecar)
    if {"ca_cfd", "cn_raw", "nose_moment"} <= set(header):
        return CfdCasesSource(path, P, report=args.report, table=args.table, sidecar=args.sidecar)
    if {"base_treatment", "ca_pressure", "xcp_cal"} <= set(header):
        return EulerSummarySource(path, P, base_treatment=args.base_treatment)
    raise Refused(f"{path}: not an aero_table.csv, cfd_cases.csv or cfd_euler.csv (header {header[:6]}...)")


# ---- Mach rule ------------------------------------------------------------------------------------------------------


def match_machs(P, source):
    """Group Mach -> input node, or None when the input has no node near it. Refuses rounded Mach numbers."""
    tol, near = P["mach"]["tolerance"], P["mach"]["near_window"]
    nodes, out, bad = source.machs(), {}, []
    for g in sorted(P["_groups"]):
        close = [m for m in nodes if abs(m - g) <= tol + EPS]
        if close:
            out[g] = min(close, key=lambda m: abs(m - g))
            continue
        out[g] = None
        around = [m for m in nodes if abs(m - g) <= near + EPS]
        if around:
            nearest = min(around, key=lambda m: abs(m - g))
            bad.append(f"group Mach {g:g}: nearest input Mach {nearest:g} differs by {abs(nearest - g):.4g} (tolerance {tol:g})")
    if bad:
        machs = ", ".join(f"{m:g}" for m in P["mach"]["group_machs"])
        dev = ", ".join(f"{m:g}" for m in P["split"]["dev_machs"])
        raise Refused("the input is not at the Table IX group Mach numbers:\n  " + "\n  ".join(bad) + "\n  to fix: "
                      + source.hint.format(machs=machs, opts=" ".join(f"--set {o}" for o in P["mach"]["table_set_options"])) + f"\n  group Mach numbers: [{machs}]; dev: [{dev}]")
    return out


# ---- model side -----------------------------------------------------------------------------------------------------


@dataclass
class Secant:
    cn: float
    cm: float
    alphas: list
    flags: tuple
    detail: str


def odd_cubic_secant(alphas_rad, values, alpha_eff_rad):
    """Value / alpha at alpha_eff of v = a alpha + b alpha^3 through the origin and the points (one point: the secant)."""
    x, y = np.asarray(alphas_rad, float), np.asarray(values, float)
    if len(x) == 1:
        a, b = y[0] / x[0], 0.0
    else:
        a, b = np.linalg.lstsq(np.column_stack([x, x**3]), y, rcond=None)[0]
    return float(a + b * alpha_eff_rad**2)


def model_secants(P, md, alpha_eff_deg):
    """Odd cubic fits of CN and Cm over the positive angles of the window; None when there is no angle in it."""
    fit_max = P["model_fit"]["fit_alpha_max_deg"]
    used = [a for a in md.angles if 0 < a.alpha_deg <= fit_max + EPS]
    if not used:
        return None
    rad = [math.radians(a.alpha_deg) for a in used]
    ae = math.radians(alpha_eff_deg)
    flags = []
    if len(used) == 1:
        flags.append("one_alpha_secant")
    if alpha_eff_deg > used[-1].alpha_deg + EPS:
        flags.append("extrapolated_alpha")
    if alpha_eff_deg < used[0].alpha_deg - EPS:
        flags.append("below_lowest_alpha")
    for a in used:
        flags.extend(f for f in a.flags if f not in flags)
    detail = "odd cubic through alpha = " + ", ".join(f"{a.alpha_deg:g}" for a in used) + " deg" if len(used) > 1 else \
        f"secant at alpha = {used[0].alpha_deg:g} deg"
    extra = "; ".join(a.detail for a in used if a.detail)
    return Secant(odd_cubic_secant(rad, [a.cn for a in used], ae), odd_cubic_secant(rad, [a.cm for a in used], ae),
                  [a.alpha_deg for a in used], tuple(flags), detail + ("; " + extra if extra else ""))


# ---- measured side --------------------------------------------------------------------------------------------------


def measured_values(P, g):
    """CNa, Cma (+ Cma3 sin^2 alpha_eff), xcp, CX0 of a Table IX group with their probable errors [%]."""
    m, ae = g["measured"], math.radians(g["alpha_eff_deg"])
    cna = m["CNa"]["value"]
    cma = m["Cma"]["value"] + m["Cma3"]["value"] * math.sin(ae) ** 2
    xcp = P["reference_quantities"]["moment_reference_cal"] - cma / cna
    pe = {"CNa": m["CNa"]["pe_pct"], "Cma": m["Cma"]["pe_pct"], "CX0": m["CX0"]["pe_pct"]}
    if pe["CNa"] is None or pe["Cma"] is None:
        pe["xcp"] = None
    else:
        pe["xcp"] = 100 * abs(cma / cna) * math.hypot(pe["CNa"] / 100, pe["Cma"] / 100) / abs(xcp)
    src = {"CNa": "printed", "Cma": "printed", "CX0": "printed", "xcp": "propagated"}
    for q in ("CNa", "Cma", "CX0"):
        src[q] = "none" if pe[q] is None else ("printed_zero" if pe[q] == 0 else "printed")
    if pe["xcp"] is None:
        src["xcp"] = "none"
    return {"CNa": cna, "Cma": cma, "xcp": xcp, "CX0": m["CX0"]["value"]}, pe, src


# ---- evaluation -----------------------------------------------------------------------------------------------------


@dataclass
class Row:
    mach: float
    alpha_eff_deg: float
    coefficient: str
    unit: str
    model: float = None
    measured: float = None
    error_pct: float = None
    pe_pct: float = None
    pe_source: str = ""
    within_1pct: str = ""
    flags: tuple = ()
    detail: str = ""


def evaluate_groups(P, source, machs, node_of=None):
    """Rows for the given group Mach numbers (the caller decides which are allowed to be shown)."""
    node_of = node_of or match_machs(P, source)
    rows = []
    target = P["target_pct"]
    fit_max = P["model_fit"]["fit_alpha_max_deg"]
    xref = P["reference_quantities"]["moment_reference_cal"]
    for mach in machs:
        g = P["_groups"][mach]
        meas, pe, pe_src = measured_values(P, g)
        node = node_of[mach]
        md = source.data(node) if node is not None else None
        fit = model_secants(P, md, g["alpha_eff_deg"]) if md is not None else None
        c = md.cx0 if md is not None else None
        model = {}
        if fit is not None and fit.cn != 0:
            model.update({"CNa": fit.cn, "Cma": fit.cm, "xcp": xref - fit.cm / fit.cn})
        if c is not None:
            model["CX0"] = c.total
        for q in ("CNa", "Cma", "xcp", "CX0"):
            flags, detail = list(source.global_flags), []
            if q == "CX0":
                if c is not None:
                    flags += c.flags
                    detail.append(c.detail)
                elif md is not None:
                    detail.append("no alpha = 0 case")
            else:
                if fit is not None:
                    flags += fit.flags
                    detail.append(fit.detail)
                elif md is not None and not md.notes:
                    detail.append(f"no positive angle up to {fit_max:g} deg")
                if md is not None:
                    detail += md.notes
            if node is None:
                detail.append("no input node near this Mach")
            v = model.get(q)
            if v is None:
                flags.append("missing_data")
            if pe[q] is None:
                flags.append("no_pe")
            elif pe[q] > target:
                flags.append(RESOLUTION_FLAG)
            err = None if v is None else 100 * (v - meas[q]) / abs(meas[q])
            rows.append(Row(mach, g["alpha_eff_deg"], q, P["coefficients"][q]["unit"], v, meas[q], err, pe[q], pe_src[q],
                            "" if err is None else ("invalid" if "not_converged" in flags else "yes" if abs(err) <= target else "no"),
                            tuple(dict.fromkeys(flags)), "; ".join(d for d in detail if d)))
        if c is not None:
            kept = tuple(dict.fromkeys(list(source.global_flags) + [f for f in c.flags if f != "missing_data"]))
            for name, v in (("CX0_cfd", c.cfd), ("CX0_empirical", c.empirical)):
                if v is not None:
                    rows.append(Row(mach, g["alpha_eff_deg"], name, "-", v, flags=kept, detail="part of CX0, not compared"))
    return rows


def sealed_rows(P, machs):
    return [Row(m, P["_groups"][m]["alpha_eff_deg"], "*", "", flags=("sealed",), detail="held-out Mach number") for m in machs]


# ---- output ---------------------------------------------------------------------------------------------------------


def fmt(v, spec):
    return "" if v is None else format(v, spec)


def csv_row(r):
    return [f"{r.mach:g}", f"{r.alpha_eff_deg:g}", r.coefficient, r.unit, fmt(r.model, ".8g"), fmt(r.measured, ".8g"),
            fmt(r.error_pct, ".4f"), fmt(r.pe_pct, ".4g"), r.pe_source, r.within_1pct, " ".join(r.flags), r.detail]


def write_csv(path, header, rows):
    with open(path, "w", newline="") as fh:
        fh.write(header.rstrip("\n") + "\n")
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(csv_row(r) for r in rows)


def readable(P, rows, notes):
    label = P["probable_error"]["resolution_label"]
    target = P["target_pct"]
    zero = f"<{P['probable_error']['printed_zero_below_pct']:g} (0)"

    def flagtext(fl):
        return ", ".join(label if f == RESOLUTION_FLAG else f for f in fl)

    def pe(r):
        if r.coefficient.startswith("CX0_") or r.coefficient == "*":
            return ""
        if r.pe_pct is None:
            return "no PE"
        return {"printed_zero": zero, "propagated": f"{r.pe_pct:.2f} (prop.)"}.get(r.pe_source, f"{r.pe_pct:g}")

    head = ["Mach", "a_eff", "coef", "model", "measured", "err %", "PE %", f"<={target:g} %", "flags"]
    table = [head]
    for r in rows:
        if r.coefficient == "*":
            table.append([f"{r.mach:g}", f"{r.alpha_eff_deg:.3f}", "all", "sealed", "", "", "", "", ""])
            continue
        table.append([f"{r.mach:g}", f"{r.alpha_eff_deg:.3f}", r.coefficient, fmt(r.model, ".5g"), fmt(r.measured, ".5g"),
                      fmt(r.error_pct, "+.2f"), pe(r), r.within_1pct, flagtext(r.flags)])
    w = [max(len(row[i]) for row in table) for i in range(len(head))]
    left = (0, 2, 8)
    lines = ["  ".join(c.ljust(w[i]) if i in left else c.rjust(w[i]) for i, c in enumerate(row)).rstrip() for row in table]
    lines.insert(1, "  ".join("-" * x for x in w))
    present = []
    for r in rows:
        present.extend(f for f in r.flags if f not in present)
    legend = [f"  {label if f == RESOLUTION_FLAG else f}: {P['flags'][f]}" for f in present if f in P["flags"]]
    scored = [r for r in rows if r.error_pct is not None and r.within_1pct != "invalid"]
    invalid = sum(1 for r in rows if r.within_1pct == "invalid")
    summary = f"{sum(1 for r in scored if r.within_1pct == 'yes')} of {len(scored)} compared points within {target:g} %"
    if invalid:
        summary += f"; {invalid} further points are invalid (a case behind the value is not converged) and not counted"
    out = [f"Protocol {P['protocol']} version {P['version']}"] + [f"  {n}" for n in notes] + [""] + lines + ["", summary, P["probable_error"]["xcp_label"]]
    if legend:
        out += ["flags:"] + legend
    notable = {"missing_data", "not_converged", "one_alpha_secant", "extrapolated_alpha", "below_lowest_alpha", "cfd_table_interpolated"}
    detail = [f"  {r.mach:g} {r.coefficient}: {r.detail}" for r in rows if r.detail and notable & set(r.flags) and not r.coefficient.startswith("CX0_")]
    return "\n".join(out + (["details:"] + detail if detail else []))


def log_unseal(path, P, reason, input_path, digest, companions=""):
    cols = P["split"]["unseal"]["log_columns"]
    path = Path(path)
    fresh = not path.exists() or path.stat().st_size == 0
    now = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    values = {"utc_time": now, "reason": " ".join(reason.split()), "input_sha256": digest, "input_file": str(input_path),
              "companion_sha256": companions, "protocol_version": P["version"]}
    with open(path, "a", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        if fresh:
            w.writerow(cols)
        w.writerow([values[c] for c in cols])


# ---- command line ---------------------------------------------------------------------------------------------------


def parse_args(argv):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0], formatter_class=argparse.RawDescriptionHelpFormatter,
                                 epilog="Rules, reference values and the dev / held-out split: protocol.json (fixed, not an option).")
    ap.add_argument("input", help="aero_table.csv, cfd_cases.csv or cfd_euler.csv")
    ap.add_argument("--out", help="write the rows as CSV")
    ap.add_argument("--sidecar", help="aero_table.json (default: beside the input)")
    ap.add_argument("--report", help="cfd_report.json for the RANS axial breakdown (default: beside cfd_cases.csv)")
    ap.add_argument("--table", help="aero_table.csv of the CFD run for the model terms of CX0 (default: beside cfd_cases.csv)")
    ap.add_argument("--base-treatment", help="rows of cfd_euler.csv to score (fairing or flat)")
    ap.add_argument("--unseal-held-out", action="store_true", help="also report the held-out Mach numbers (logged)")
    ap.add_argument("--reason", help="why the held-out Mach numbers are looked at (required with --unseal-held-out)")
    ap.add_argument("--quiet", action="store_true", help="do not print the table")
    return ap.parse_args(argv)


def run(argv):
    args = parse_args(argv)
    P = load_protocol(PROTOCOL)
    if args.unseal_held_out and not (args.reason or "").strip():
        raise Refused("--unseal-held-out needs a non-empty --reason")
    if args.reason and not args.unseal_held_out:
        raise Refused("--reason is only used with --unseal-held-out")
    if not Path(args.input).is_file():
        raise Refused(f"{args.input}: no such file")
    source = open_source(args.input, P, args)
    node_of = match_machs(P, source)
    dev, held = list(P["split"]["dev_machs"]), list(P["split"]["held_out_machs"])
    if args.unseal_held_out:
        log_unseal(UNSEAL_LOG, P, args.reason, args.input, source.sha256, source.companion_hashes())
        shown, sealed = sorted(dev + held), []
    else:
        shown, sealed = sorted(dev), sorted(held)
    rows = evaluate_groups(P, source, shown, node_of) + sealed_rows(P, sealed)
    rows.sort(key=lambda r: (r.mach, r.coefficient != "*"))
    notes = [f"input {Path(args.input).name} ({source.kind}) sha256 {source.sha256[:16]}"] + source.notes
    notes.append("held-out Machs " + (f"UNSEALED (logged in {UNSEAL_LOG.name}): {args.reason}" if args.unseal_held_out
                                      else "sealed: " + ", ".join(f"{m:g}" for m in sealed)))
    if args.out:
        header = (f"# Basic Finner evaluation, protocol {P['version']} (doc/data/validation/basic_finner/protocol.json sha256 {sha256(PROTOCOL)}), input "
                  f"{Path(args.input).name} {source.kind} sha256 {source.sha256}; "
                  + ("all Mach numbers (held-out unsealed)" if args.unseal_held_out else "dev Mach numbers only (held-out sealed)")
                  + "; " + "; ".join(source.notes)
                  + (f"; companions {source.companion_hashes()}" if source.companions else "")
                  + f". {P['probable_error']['xcp_label']}. Generated by doc/scripts/basic_finner_evaluate.py; error_pct = 100 (model - measured) / |measured|.")
        write_csv(args.out, header, rows)
    if not args.quiet:
        print(readable(P, rows, notes))
    return 0


def main(argv=None):
    try:
        return run(sys.argv[1:] if argv is None else argv)
    except Refused as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
