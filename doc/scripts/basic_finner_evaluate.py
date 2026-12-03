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
--unseal-held-out --reason "<text>", which appends a line (UTC time, reason, sha256 of the input, protocol version) to
heldout_unseal_log.csv beside protocol.json before the first held-out value is written or printed; the line is appended only after the
input has been accepted and the whole output has been computed, so a refused input or a failed computation spends no unseal. The protocol
and the log are not options: they are the committed files.

An input whose Mach numbers differ from a group Mach by more than 1e-3 (for example the rounded 1.08, 1.29, ... of the toml) is
refused with exit code 2; nothing is interpolated in Mach.

Output: a readable table on stdout and, with --out, a CSV with one row per Mach number and quantity
(columns mach, alpha_eff_deg, coefficient, unit, model, measured, error_pct, pe_pct, pe_source, within_1pct, flags, detail).
error_pct = 100 (model - measured) / |measured|.
within_1pct is yes or no, or invalid for a value that rests on a case that is not converged (the error is printed, the
point is not counted). A mirror run's +alpha and -alpha cases both enter that rule.

Information only (--no-info leaves it out): after the protocol columns the CSV carries columns info_* and the text output an
"information" block. They were read after the measurement was opened, are not part of protocol 1.1.0 and are never used for a pass or a
fail or for the count above; the protocol columns do not depend on them. They hold the amplitude dependence of CNa and Cma (tangent and
a band around alpha_eff, no value beyond the largest computed angle), CNa against the mean of the fitted single-shot values of the
group (single_fits.csv), the propagated uncertainty of xcp with the covariance of CNa and Cma unknown, and a prospective acceptance
status (pass, fail, not_demonstrated). Their rules are in info_rules.json beside protocol.json. The information pass is isolated: a bad rules
or single-fits file, or an error inside it, is reported as the line "information pass failed: <reason>" (text and CSV header), the protocol
output is printed as usual and the exit code is that of the protocol.
"""

import argparse
import csv
import datetime
import hashlib
import io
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

    def header_notes(self):
        """The notes of the output header: those of the input and, for the cases file, the form read at each Mach number."""
        return list(self.notes)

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
        cases = [r for rows in self.by_mach.values() for r in rows]
        self.counts = (len(cases), sum(r["status"] == "combined" for r in cases), sum(float(r["alpha_deg"]) < 0 for r in cases))
        self.paths = {}        # Mach node -> {path name: set of angles}: the path actually taken for each angle that data() read

    FORMS = {
        "combined": "the odd / even rows of the run (status combined), used as they stand",
        "case_columns": "the cn and nose_moment columns of the cases (single or offset mode)",
        "raw_columns": "the raw columns cn_raw and nose_moment_raw of the cases (single mode)",
        "mirror_raw": "the raw cases of both signs of the angle; the odd part of CN and of the nose moment (value(+a) - value(-a)) / 2 and the "
                      "even part of CA are formed here, at the 9 significant digits the product prints for its combined rows",
    }

    def header_notes(self):
        """The notes of the input and the form read, decided per Mach number from the path taken for each angle (a Mach number that
        read data() has no entry before). The counts describe the file. A report that disagrees with the paths taken is noted."""
        notes = list(self.notes)
        total, combined, negative = self.counts
        notes.append(f"the file has {total} rows near the group Mach numbers: {combined} combined rows and {negative} cases at a negative angle")
        for name, text in self.FORMS.items():
            machs = sorted(m for m, taken in self.paths.items() if name in taken)
            if machs:
                notes.append(f"input form read at Mach {', '.join(f'{m:g}' for m in machs)}: {text}")
        taken = {name for p in self.paths.values() for name in p}
        mirror_read = bool(taken & {"combined", "mirror_raw"})
        if mirror_read and self.alpha_mode not in (None, "mirror"):
            notes.append(f"the report says alpha_mode {self.alpha_mode}, the rows read are those of a mirror run: read as a mirror run")
        elif self.alpha_mode == "mirror" and taken and not mirror_read:
            notes.append("the report says alpha_mode mirror, but no combined row and no case of both signs of the angle was read")
        return notes

    def odd_even_parts(self, rows, alpha):
        """CN odd part, nose-moment odd part and CA even part (in the units of the file) of the raw cases at +alpha and -alpha, as the
        mirror mode of the product combines them, rounded to the 9 significant digits that the product prints for its combined rows (so
        that the raw and the combined form of one run give the same numbers). With one partner without a value the other one is used,
        corrected by the alpha = 0 case as the offset when that has a value (else without a correction). A partner with no row at all
        is a case that was never run: the point carries not_converged. None when neither partner has a value.
        Returns (cn, moment, ca, notes, flags)."""

        def present(sign):
            return any(r["status"] != "combined" and abs(float(r["alpha_deg"]) - sign * alpha) <= EPS for r in rows)

        def raw(sign):
            for r in rows:
                if r["status"] != "combined" and abs(float(r["alpha_deg"]) - sign * alpha) <= EPS:
                    cn, mom, ca = (num(r[c]) for c in ("cn_raw", "nose_moment_raw", "ca_cfd"))
                    return None if cn is None or mom is None else (cn, mom, ca)
            return None

        plus, minus, zero = raw(1), raw(-1), raw(0)
        notes, flags = [], ()
        for sign, value in ((1, plus), (-1, minus)):
            if not present(sign):
                notes.append(f"no case at alpha {sign * alpha:g}")
                flags = ("not_converged",)
            elif value is None:
                notes.append(f"no value at alpha {sign * alpha:g}")
        if plus and minus:
            cn, mom = 0.5 * (plus[0] - minus[0]), 0.5 * (plus[1] - minus[1])
            ca = None if plus[2] is None or minus[2] is None else 0.5 * (plus[2] + minus[2])
        elif plus or minus:
            sign, (c, m, a) = (1, plus) if plus else (-1, minus)
            offset = (zero[0], zero[1]) if zero else (0.0, 0.0)
            cn, mom, ca = (c - offset[0], m - offset[1], a) if plus else (offset[0] - c, offset[1] - m, a)
            notes.append(f"the alpha {sign * alpha:g} case alone is " + ("corrected by the alpha = 0 offset" if zero
                                                                         else "used without an offset correction (no alpha = 0 value)"))
        else:
            return None
        return tuple(float(f"{x:.8e}") if x is not None else None for x in (cn, mom, ca)) + ("; ".join(notes), flags)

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
            path = "combined" if used else "case_columns"
            used = used or [r for r in same if r["status"] != "combined" and num(r["cn"]) is not None and num(r["nose_moment"]) is not None]
            flags, detail = self.convergence(rows, a)
            cn_col, mom_col = "cn", "nose_moment"
            parts = None
            if not used and mirror:
                # the raw cases of both signs of the angle: the odd and even parts are formed here
                parts = self.odd_even_parts(rows, a)
                path = "mirror_raw"
            if not used and parts is None and self.alpha_mode == "single":
                # single mode applies no correction: the values of the table are the raw ones (the used columns stay empty
                # when the run ended before the table was built)
                used = [r for r in same if r["status"] != "combined" and num(r["cn_raw"]) is not None and num(r["nose_moment_raw"]) is not None]
                cn_col, mom_col = "cn_raw", "nose_moment_raw"
                path = "raw_columns"
            if not used and parts is None:
                md.notes.append(f"no value at alpha {a:g} (cn, nose_moment empty or case failed)" + (f"; {detail}" if detail else ""))
                continue
            self.paths.setdefault(node, {}).setdefault(path, set()).add(a)
            if parts is not None:
                cn, mom, ca = parts[0] * self.k, parts[1] * self.k, None if parts[2] is None else parts[2] * self.k
                detail = "; ".join(d for d in (detail, parts[3]) if d)
                flags = tuple(dict.fromkeys(flags + parts[4]))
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


# ---- information only -----------------------------------------------------------------------------------------------
# Everything in this section was read after the measurement was opened. It takes the finished protocol rows and the input again and
# returns its own cells (Info); it changes no Row, and no protocol column or count is computed from it.

INFO_RULES = HERE / "info_rules.json"
AMP_LABELS = ("a0", "lo", "hi")
INFO_COLUMNS = ["info_a0_value", "info_a0_err_pct", "info_lo_value", "info_lo_err_pct", "info_hi_value", "info_hi_err_pct",
                "info_single_mean", "info_single_n", "info_single_mach", "info_single_err_pct",
                "info_xcp_u_indep_cal", "info_xcp_u_indep_pct_arm", "info_xcp_u_worst_cal", "info_xcp_u_worst_pct_arm",
                "info_xcp_u_worst_ub_cal", "info_xcp_u_worst_ub_pct_arm",
                "info_status", "info_status_reason", "info_notes"]


@dataclass
class Info:
    """The information cells of one compared row; None, an empty dict or "" where a cell does not apply."""

    amp: dict = field(default_factory=dict)     # CNa, Cma rows: label (a0, lo, hi) -> (CFD value, error_pct against the measured value at that yaw)
    single: dict = None                         # CNa rows: mean, n, mach (mean Mach of the fitted shots), error_pct; None without a mean
    xcp_u: tuple = None                         # xcp rows: (independent, worst case, arm, worst case with a printed 0 as its upper bound) [cal]
    status: str = ""
    reason: str = ""
    notes: tuple = ()


# the keys that the information pass reads, by section: name -> kind (number, positive number, integer >= 1, text, list of numbers)
INFO_KEYS = {
    "amplitude": {"lo_factor": "positive", "hi_factor": "positive"},
    "single_fits": {"file": "text", "group_machs": "numbers", "min_fitted_shots": "count", "not_defined_reasons": "texts"},
    "status": {"values": "texts", "tolerance_pct": "positive", "xcp_tolerance_fraction": "positive", "max_uncertainty_fraction_of_tolerance": "positive",
               "pe_expansion_factor": "positive", "printed_zero_pe_pct": "positive", "xcp_propagation": "text"},
}


def info_key_problem(value, kind):
    """None when `value` is of the kind, else what is wrong with it."""
    number = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)  # noqa: E731
    if kind == "positive":
        return None if number(value) and value > 0 else "a positive number is needed"
    if kind == "count":
        return None if isinstance(value, int) and not isinstance(value, bool) and value >= 1 else "an integer of at least 1 is needed"
    if kind == "text":
        return None if isinstance(value, str) and value else "a non-empty text is needed"
    if kind == "numbers":
        return None if isinstance(value, list) and value and all(number(v) for v in value) else "a non-empty list of numbers is needed"
    if kind == "texts":
        return (None if isinstance(value, (list, dict)) and value and all(isinstance(v, str) and v for v in (value.values() if isinstance(value, dict) else value))
                else "a non-empty list or object of texts is needed")
    raise ValueError(kind)


def load_info_rules(path=None):
    """The rules of the information columns. A missing file, a file that is not JSON, a missing section or key and a value of the wrong
    kind are refused with a message that names them."""
    path = Path(path) if path else INFO_RULES
    try:
        rules = json.load(open(path))
    except (OSError, ValueError) as e:
        raise Refused(f"cannot read the information rules {path}: {e}")
    problems = []
    if not isinstance(rules, dict):
        problems.append("the top level is not an object")
    else:
        for section, keys in INFO_KEYS.items():
            if not isinstance(rules.get(section), dict):
                problems.append(f"section {section!r} is missing")
                continue
            for key, kind in keys.items():
                if key not in rules[section]:
                    problems.append(f"{section}.{key} is missing")
                elif (why := info_key_problem(rules[section][key], kind)) is not None:
                    problems.append(f"{section}.{key}: {why}")
        if not problems and rules["status"]["xcp_propagation"] != "worst_case":
            problems.append("status.xcp_propagation: only worst_case is implemented")
    if problems:
        raise Refused(f"the information rules {path} are not usable: " + "; ".join(problems))
    return rules


def load_single_fits(P, rules, path=None):
    """The fitted and held single-shot CNa of Table VIII by Table IX group. The shots of a group must be those of protocol.json."""
    path = Path(path) if path else INFO_RULES.parent / rules["single_fits"]["file"]
    try:
        rows = read_csv(path)
        by = {}
        for r in rows:
            if num(r["group_mach"]) is not None:
                by.setdefault(float(r["group_mach"]), []).append({"shot": r["shot"], "mach": float(r["mach"]), "cna": float(r["cna"]),
                                                                  "held": r["held_fixed"] == "1"})
    except OSError as e:
        raise Refused(f"cannot read the single fits {path}: {e}")
    except (KeyError, ValueError, TypeError) as e:
        raise Refused(f"the single fits {path} are not usable: column or value {e}")
    for m, g in P["_groups"].items():
        if sorted(s["shot"] for s in by.get(m, [])) != sorted(g["shots"]):
            raise Refused(f"{path}: the shots of group Mach {m:g} are not those of protocol.json")
    return by


def odd_cubic_coefficients(alphas_rad, values):
    """(a, b) of v = a alpha + b alpha^3 through the origin and the points: the same fit as odd_cubic_secant."""
    x, y = np.asarray(alphas_rad, float), np.asarray(values, float)
    a, b = np.linalg.lstsq(np.column_stack([x, x**3]), y, rcond=None)[0]
    return float(a), float(b)


def measured_at(g, q, alpha_deg):
    """The measured CNa, or Cma + Cma3 sin^2(alpha), at the yaw alpha_deg (alpha = 0: the printed Cma, the zero-yaw tangent)."""
    m = g["measured"]
    return m["CNa"]["value"] if q == "CNa" else m["Cma"]["value"] + m["Cma3"]["value"] * math.sin(math.radians(alpha_deg)) ** 2


def amplitude(P, rules, md, g):
    """({q: {label: (CFD value, error_pct)}}, notes): CNa and Cma at alpha_eff = 0 (the tangent), 0.7 alpha_eff and 1.4 alpha_eff from the
    odd cubic of the protocol fit window, each against the measured value at the same yaw. A yaw above the largest computed angle
    is not extrapolated and has no value."""
    if md is None:
        return {}, []
    fit_max = P["model_fit"]["fit_alpha_max_deg"]
    used = [a for a in md.angles if 0 < a.alpha_deg <= fit_max + EPS]
    if len(used) < 2:
        return {}, ["fewer than two computed angles: no amplitude dependence"]
    rad = [math.radians(a.alpha_deg) for a in used]
    coef = {"CNa": odd_cubic_coefficients(rad, [a.cn for a in used]), "Cma": odd_cubic_coefficients(rad, [a.cm for a in used])}
    top, ae = used[-1].alpha_deg, g["alpha_eff_deg"]
    where = {"a0": 0.0, "lo": rules["amplitude"]["lo_factor"] * ae, "hi": rules["amplitude"]["hi_factor"] * ae}
    out, notes = {"CNa": {}, "Cma": {}}, []
    for label, alpha in where.items():
        if alpha > top + EPS:
            notes.append(f"{label}: {alpha:.3f} deg is above the largest computed angle {top:g} deg, not extrapolated")
            continue
        for q, (a, b) in coef.items():
            v, ref = a + b * math.radians(alpha) ** 2, measured_at(g, q, alpha)
            out[q][label] = (v, 100 * (v - ref) / abs(ref))
    return out, notes


def single_fit_mean(rules, fits, mach):
    """(dict(mean, n, mach, held), "") or (None, reason): the mean of the fitted single-shot CNa of the group, held-fixed values excluded.
    Only the groups listed in the rules have a single-fit reference."""
    shots = fits.get(mach, [])
    fitted = [s for s in shots if not s["held"]]
    need = rules["single_fits"]["min_fitted_shots"]
    if len(fitted) < need:
        return None, f"no mean: {len(fitted)} fitted single fit(s) in the group, {need} needed"
    if mach not in rules["single_fits"]["group_machs"]:
        reasons = rules["single_fits"]["not_defined_reasons"]
        reasons = reasons if isinstance(reasons, dict) else {}
        return None, "no mean: " + reasons.get(f"{mach:g}", "no single-fit reference is defined for this group (info_rules.json)")
    return {"mean": sum(s["cna"] for s in fitted) / len(fitted), "n": len(fitted), "held": len(shots) - len(fitted),
            "mach": sum(s["mach"] for s in fitted) / len(fitted)}, ""


def xcp_uncertainty(cna, cma, pe_cna_pct, pe_cma_pct):
    """(independent, worst case) uncertainty of xcp = x_ref - B/A [cal], A = CNa, B = Cma, from u_A = |A| PE_A / 100 and u_B = |B| PE_B / 100:
    u_x^2 = u_B^2/A^2 + B^2 u_A^2/A^4 - 2 B/A^3 Cov(A, B). Independent: Cov = 0. Worst case: the Cov, |Cov| <= u_A u_B, that maximises
    u_x, which gives u_x = u_B/|A| + |B| u_A/A^2."""
    ua, ub = abs(cna) * pe_cna_pct / 100, abs(cma) * pe_cma_pct / 100
    return math.hypot(ub / cna, cma * ua / cna**2), ub / abs(cna) + abs(cma) * ua / cna**2


def acceptance_status(error, tolerance, u_meas, u_num, valid, max_fraction=0.5, unit=""):
    """(status, reason): pass when |error| + U <= tolerance, fail when not, with U the quadrature sum of the measurement part and the
    numerical part, U <= max_fraction * tolerance. not_demonstrated when a required case is not converged or the value is missing, when
    an uncertainty is unknown (None) or when U is above its limit. error, tolerance and the uncertainties are in the same unit."""
    limit, why = max_fraction * tolerance, []
    if not valid:
        why.append("unconverged required case or no model value")
    if u_meas is None:
        why.append("no probable error")
    if u_num is None:
        why.append("no numerical uncertainty")
    if u_meas is not None:
        total = math.hypot(u_meas, u_num or 0.0)
        if total > limit + EPS:
            why.append(f"{'measurement U' if u_num is None else 'U'} {total:.3g}{unit} > {limit:.3g}{unit}")
    if why:
        return "not_demonstrated", "; ".join(why)
    total = math.hypot(u_meas, u_num)
    ok = abs(error) + total <= tolerance + EPS
    return ("pass" if ok else "fail"), f"|e| {abs(error):.3g}{unit} + U {total:.3g}{unit} {'<=' if ok else '>'} {tolerance:.3g}{unit}"


def information_pass(P, rules, fits, source, machs, node_of, rows, numerical=None):
    """{(mach, coefficient): Info} of the CNa, Cma, xcp and CX0 rows of the given group Mach numbers. `rows` (the finished protocol
    rows), `source` and the protocol are only read. numerical: {(mach, coefficient): U} of a numerical uncertainty the input provides, at the
    same coverage (the expanded U, k = 2) as the measurement part (percent of the measured value; xcp in cal). No input form of the evaluator
    carries a numerical uncertainty, so with the evaluator's own inputs the statuses are never pass."""
    numerical = numerical or {}
    by = {(r.mach, r.coefficient): r for r in rows}
    st = rules["status"]
    factor, zero_pe = st["pe_expansion_factor"], st["printed_zero_pe_pct"]
    upper = lambda pe: None if pe is None else (pe if pe > 0 else zero_pe)  # noqa: E731
    out = {}
    for mach in machs:
        g = P["_groups"][mach]
        meas, pe, _ = measured_values(P, g)
        node = node_of[mach]
        md = source.data(node) if node is not None else None
        amp, amp_notes = amplitude(P, rules, md, g)
        mean, mean_note = single_fit_mean(rules, fits, mach)
        for q in ("CNa", "Cma", "xcp", "CX0"):
            r = by[(mach, q)]
            info = Info(notes=tuple(f for f in r.flags if f == "not_converged"))
            if q in ("CNa", "Cma"):
                info.amp = amp.get(q, {})
                info.notes += tuple(amp_notes)
            if q == "CNa":
                if mean is not None:
                    info.single = dict(mean, error_pct=None if r.model is None else 100 * (r.model - mean["mean"]) / abs(mean["mean"]))
                else:
                    info.notes += (mean_note,)
            valid = r.model is not None and "not_converged" not in r.flags
            if q == "xcp":
                if pe["CNa"] is not None and pe["Cma"] is not None:
                    bound = xcp_uncertainty(meas["CNa"], meas["Cma"], upper(pe["CNa"]), upper(pe["Cma"]))[1]
                    arm = abs(meas["xcp"] - P["reference_quantities"]["moment_reference_cal"])
                    info.xcp_u = xcp_uncertainty(meas["CNa"], meas["Cma"], pe["CNa"], pe["Cma"]) + (arm, bound)
                    u_meas = factor * bound
                else:
                    u_meas = None
                error, tol, unit = (None if r.model is None else r.model - r.measured), st["xcp_tolerance_fraction"] * abs(r.measured), " cal"
            else:
                u_meas = None if pe[q] is None else factor * upper(pe[q])
                error, tol, unit = r.error_pct, st["tolerance_pct"], " %"
            info.status, info.reason = acceptance_status(error, tol, u_meas, numerical.get((mach, q)), valid,
                                                         st["max_uncertainty_fraction_of_tolerance"], unit)
            out[(mach, q)] = info
    return out


def info_cells(info):
    """The strings of INFO_COLUMNS for one row (all empty without an Info)."""
    if info is None:
        return [""] * len(INFO_COLUMNS)
    cells = []
    for label in AMP_LABELS:
        v = info.amp.get(label)
        cells += [fmt(v and v[0], ".8g"), fmt(v and v[1], ".4f")]
    s = info.single
    cells += [fmt(s and s["mean"], ".8g"), fmt(s and s["n"], "d"), fmt(s and s["mach"], ".4f"), fmt(s and s["error_pct"], ".4f")]
    u = info.xcp_u
    cells += [fmt(u and u[0], ".4g"), fmt(u and 100 * u[0] / u[2], ".3g"), fmt(u and u[1], ".4g"), fmt(u and 100 * u[1] / u[2], ".3g"),
              fmt(u and u[3], ".4g"), fmt(u and 100 * u[3] / u[2], ".3g")]
    return cells + [info.status, info.reason, "; ".join(info.notes)]


def info_header(P, rules, fits_path):
    """The comment line that describes the information columns in the CSV."""
    st, amp = rules["status"], rules["amplitude"]
    return (f"# information columns (info_*): read after the measurement was opened, not part of protocol {P['version']}, never used for a pass or a fail "
            f"or for the count of points within {P['target_pct']:g} %. info_a0 / info_lo / info_hi: CNa or Cma (value, error_pct) of the same odd cubic at "
            f"alpha_eff = 0 (tangent), {amp['lo_factor']:g} alpha_eff and {amp['hi_factor']:g} alpha_eff against the measured value at that yaw "
            f"(Cma + Cma3 sin^2 alpha; the printed Cma at 0), empty above the largest computed angle: the CFD runs reach "
            f"{P['model_fit']['fit_alpha_max_deg']:g} deg and nothing beyond is extrapolated. info_single_mean / _n / _mach / _err_pct: the mean of the fitted single-shot CNa of the "
            f"group, the number of those shots, their mean Mach number and the error of CNa against the mean (Table VIII, held-fixed values excluded, at least {rules['single_fits']['min_fitted_shots']} fitted shots, defined for the groups "
            f"{', '.join(f'{m:g}' for m in rules['single_fits']['group_machs'])}; single_fits.csv sha256 {sha256(fits_path)}). "
            f"info_xcp_u_*: uncertainty of the measured xcp propagated from the probable errors of CNa and Cma (probable-error level, a printed 0 used as 0), "
            f"independent and worst-case correlation, in cal and in percent of the arm |xcp - {P['reference_quantities']['moment_reference_cal']:g}|, "
            f"and the worst case with a printed 0 taken as {rules['status']['printed_zero_pe_pct']:g} % (_worst_ub). "
            f"info_status: prospective acceptance (pass, fail, not_demonstrated): |e| + U <= {st['tolerance_pct']:g} % (xcp: {st['xcp_tolerance_fraction']:g} |xcp_measured| cal) "
            f"with U at most {st['max_uncertainty_fraction_of_tolerance']:g} of that. The report does not define its probable error; this evaluation takes it as the "
            f"half-width of the 50 % interval (0.6745 sigma of a normal distribution) and U = {st['pe_expansion_factor']:g} x PE, where {st['pe_expansion_factor']:g} = 2 / 0.6745, "
            f"i.e. 2 sigma, 95.45 % coverage for a normal distribution. Printed values are used as printed, except that a printed 0 (below {st['printed_zero_pe_pct']:g} %) "
            f"enters at its upper bound {st['printed_zero_pe_pct']:g} %; a printed 1 enters as 1 % although it stands for 0.5 to 1.5 %, so only the printed 0 is a bound. "
            f"xcp uses the worst-case correlation. U is the quadrature sum with the numerical uncertainty of the input; no input form of the evaluator carries one, "
            f"so no status is pass. Rules: info_rules.json sha256 {sha256(INFO_RULES)}")


def grid(table, left=()):
    """Aligned text lines of a list of rows (the first one is the header)."""
    w = [max(len(row[i]) for row in table) for i in range(len(table[0]))]
    lines = ["  ".join(c.ljust(w[i]) if i in left else c.rjust(w[i]) for i, c in enumerate(row)).rstrip() for row in table]
    lines.insert(1, "  ".join("-" * x for x in w))
    return lines


def information_text(P, rules, rows, info):
    """The 'information' block of the text output (lines), for the Mach numbers whose rows are shown."""
    by = {(r.mach, r.coefficient): r for r in rows if r.coefficient != "*"}
    machs = sorted({m for m, _ in by})
    if not machs:
        return []
    st, amp_rules = rules["status"], rules["amplitude"]
    top = P["model_fit"]["fit_alpha_max_deg"]
    cell = lambda v: "n/a" if v is None else f"{v[0]:.5g} ({v[1]:+.2f})"  # noqa: E731
    out = [f"information (read after the measurement was opened; not part of protocol {P['version']}; never used for pass/fail or for the count above)"]

    out += ["", f"amplitude dependence: CNa and Cma of the odd cubic at alpha_eff = 0 (tangent), {amp_rules['lo_factor']:g}, 1 and {amp_rules['hi_factor']:g} alpha_eff, with the error [%] against the",
            f"  measured value at the same yaw. The CFD runs reach {top:g} deg; no value above the largest computed angle is extrapolated (n/a)."]
    table = [["Mach", "a_eff", "coef", "tangent", f"{amp_rules['lo_factor']:g} a_eff", "a_eff (primary)", f"{amp_rules['hi_factor']:g} a_eff"]]
    for m in machs:
        for q in ("CNa", "Cma"):
            i, r = info[(m, q)], by[(m, q)]
            table.append([f"{m:g}", f"{r.alpha_eff_deg:.3f}", q, cell(i.amp.get("a0")), cell(i.amp.get("lo")),
                          "n/a" if r.model is None else f"{r.model:.5g} ({r.error_pct:+.2f})", cell(i.amp.get("hi"))])
    out += ["  " + line for line in grid(table, left=(0, 2))]
    for m in machs:
        g = P["_groups"][m]
        if g["measured"]["Cma3"]["value"] != 0 and "a0" in info[(m, "Cma")].amp:
            tangent, primary = info[(m, "Cma")].amp["a0"][1], by[(m, "Cma")].error_pct
            out.append(f"  Cma at Mach {m:g}: Cma3 is fitted, so the printed Cma ({g['measured']['Cma']['value']:g}) is the zero-yaw tangent; tangent against tangent "
                       f"{tangent:+.2f} %, the primary comparison (secant against Cma + Cma3 sin^2 alpha_eff) {primary:+.2f} %, difference {tangent - primary:+.2f} points")

    out += ["", f"CNa against the mean of the fitted single-shot values of the group (DREV-TM-9703 Table VIII, single_fits.csv; held-fixed values excluded, at least",
            f"  {rules['single_fits']['min_fitted_shots']} fitted shots; defined for the groups {', '.join(f'{m:g}' for m in rules['single_fits']['group_machs'])}); the shots are at their own Mach",
            "  numbers, the mean Mach number of the fitted shots is given."]
    table = [["Mach", "CNa", "multi-fit", "err %", "single mean", "n", "held", "shot Mach", "err %"]]
    for m in machs:
        r, s = by[(m, "CNa")], info[(m, "CNa")].single
        table.append([f"{m:g}", fmt(r.model, ".5g"), f"{r.measured:.5g}", fmt(r.error_pct, "+.2f"),
                      "n/a" if s is None else f"{s['mean']:.5g}", "" if s is None else str(s["n"]), "" if s is None else str(s["held"]),
                      "" if s is None else f"{s['mach']:.3f}", "n/a" if s is None else fmt(s["error_pct"], "+.2f")])
    out += ["  " + line for line in grid(table)]
    for m in machs:
        out += [f"  Mach {m:g}: {n}" for n in info[(m, "CNa")].notes if n.startswith("no mean")]

    out += ["", "xcp uncertainty of the measured value, propagated from the probable errors of CNa and Cma at the probable-error level (50 % half-width), with the",
            "  covariance unknown: independent, and the worst-case correlation |Cov| = u_A u_B. Printed probable errors are used as printed (a printed 0 as 0, which leaves no",
            f"  covariance term); the last pair takes a printed 0 as {st['printed_zero_pe_pct']:g} %. In cal and in percent of the arm |xcp - 5.50| to the moment reference."]
    table = [["Mach", "xcp meas", "arm cal", "indep cal", "% arm", "worst cal", "% arm", "worst, 0 as bound", "% arm"]]
    for m in machs:
        u, r = info[(m, "xcp")].xcp_u, by[(m, "xcp")]
        table.append([f"{m:g}", f"{r.measured:.5g}"] + (["n/a"] * 7 if u is None else
                      [f"{u[2]:.4g}", f"{u[0]:.4g}", f"{100 * u[0] / u[2]:.3g}", f"{u[1]:.4g}", f"{100 * u[1] / u[2]:.3g}", f"{u[3]:.4g}", f"{100 * u[3] / u[2]:.3g}"]))
    out += ["  " + line for line in grid(table)]

    out += ["", f"prospective acceptance (announced rule, not part of protocol {P['version']}): |e| + U <= {st['tolerance_pct']:g} % (xcp: {st['xcp_tolerance_fraction']:g} |xcp_measured| cal) with U at most",
            f"  {st['max_uncertainty_fraction_of_tolerance']:g} of that. The report does not define its probable error; here it is the half-width of the 50 % interval (0.6745 sigma) and",
            f"  U = {st['pe_expansion_factor']:g} x PE ({st['pe_expansion_factor']:g} = 2 / 0.6745: 2 sigma, 95.45 % coverage for a normal distribution). A printed 0 enters at its upper bound {st['printed_zero_pe_pct']:g} %,",
            "  a printed 1 enters as 1 % although it stands for 0.5 to 1.5 %, so only the printed 0 is a bound. xcp uses the worst-case correlation. No input form",
            "  of the evaluator carries a numerical uncertainty, so no status is pass; an unknown or too large U, an unconverged required case or a missing value gives",
            "  not_demonstrated."]
    table = [["Mach", "coef", "status", "reason"]]
    for m in machs:
        for q in ("CNa", "Cma", "xcp", "CX0"):
            table.append([f"{m:g}", q, info[(m, q)].status, info[(m, q)].reason])
    out += ["  " + line for line in grid(table, left=(0, 1, 2, 3))]
    return out


# ---- output ---------------------------------------------------------------------------------------------------------


def fmt(v, spec):
    return "" if v is None else format(v, spec)


def csv_row(r):
    return [f"{r.mach:g}", f"{r.alpha_eff_deg:g}", r.coefficient, r.unit, fmt(r.model, ".8g"), fmt(r.measured, ".8g"),
            fmt(r.error_pct, ".4f"), fmt(r.pe_pct, ".4g"), r.pe_source, r.within_1pct, " ".join(r.flags), r.detail]


def csv_text(header, rows, info=None, info_comment=""):
    """The text of the output CSV: the header comment, the comment line `info_comment` if there is one, the column row and the rows. With
    `info` ({(mach, coefficient): Info}) the information columns follow the protocol columns."""
    out = io.StringIO()
    out.write(header.rstrip("\n") + "\n")
    if info_comment:
        out.write(info_comment.rstrip("\n") + "\n")
    w = csv.writer(out, lineterminator="\n")
    w.writerow(COLUMNS + (INFO_COLUMNS if info is not None else []))
    w.writerows(csv_row(r) + (info_cells(info.get((r.mach, r.coefficient))) if info is not None else []) for r in rows)
    return out.getvalue()


def write_csv(path, header, rows, info=None, info_comment=""):
    text = csv_text(header, rows, info, info_comment)
    with open(path, "w", newline="") as fh:
        fh.write(text)


def information_layer(P, source, shown, node_of, rows):
    """(info, csv comment, text lines, failure) of the information pass for the shown rows. The pass is isolated: a bad rules or single-fits
    file, or an error inside it, becomes the failure text "information pass failed: <reason>" and never reaches the protocol output."""
    try:
        rules = load_info_rules()
        fits = load_single_fits(P, rules)
        info = information_pass(P, rules, fits, source, shown, node_of, rows)
        return info, info_header(P, rules, INFO_RULES.parent / rules["single_fits"]["file"]), information_text(P, rules, rows, info), ""
    except Refused as e:
        return None, "", [], f"information pass failed: {e}"
    except Exception as e:  # noqa: BLE001 - whatever goes wrong in the information pass must not take the protocol result with it
        return None, "", [], f"information pass failed: {type(e).__name__}: {e}"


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
    ap.add_argument("--no-info", action="store_true", help="leave out the information-only columns and block (protocol columns only)")
    ap.add_argument("--quiet", action="store_true", help="do not print the table")
    return ap.parse_args(argv)


def run(argv):
    """Order of the steps, which keeps the unseal log safe: (1) every refusal (options, input, protocol, Mach rule, output directory) comes
    first and logs nothing; (2) everything is computed and formatted in memory, the held-out values included, and written nowhere; (3) only then
    the unseal line is appended, before the first held-out value is written or printed; (4) the output is written. An input that is refused, or a
    computation that fails, therefore never spends an unseal; a held-out value never leaves the process without its log line."""
    args = parse_args(argv)
    P = load_protocol(PROTOCOL)
    if args.unseal_held_out and not (args.reason or "").strip():
        raise Refused("--unseal-held-out needs a non-empty --reason")
    if args.reason and not args.unseal_held_out:
        raise Refused("--reason is only used with --unseal-held-out")
    if not Path(args.input).is_file():
        raise Refused(f"{args.input}: no such file")
    if args.out and not Path(args.out).resolve().parent.is_dir():
        raise Refused(f"{args.out}: the directory of the output file does not exist")
    source = open_source(args.input, P, args)
    node_of = match_machs(P, source)
    dev, held = list(P["split"]["dev_machs"]), list(P["split"]["held_out_machs"])
    shown, sealed = (sorted(dev + held), []) if args.unseal_held_out else (sorted(dev), sorted(held))
    rows = evaluate_groups(P, source, shown, node_of) + sealed_rows(P, sealed)
    rows.sort(key=lambda r: (r.mach, r.coefficient != "*"))
    info, info_comment, info_lines, failure = (None, "", [], "") if args.no_info else information_layer(P, source, shown, node_of, rows)
    notes = [f"input {Path(args.input).name} ({source.kind}) sha256 {source.sha256[:16]}"] + source.header_notes()
    notes.append("held-out Machs " + (f"UNSEALED (logged in {UNSEAL_LOG.name}): {args.reason}" if args.unseal_held_out
                                      else "sealed: " + ", ".join(f"{m:g}" for m in sealed)))
    text = readable(P, rows, notes) + ("\n\n" + "\n".join(info_lines) if info_lines else "") + (f"\n\n{failure}" if failure else "")
    csv_out = None
    if args.out:
        header = (f"# Basic Finner evaluation, protocol {P['version']} (doc/data/validation/basic_finner/protocol.json sha256 {sha256(PROTOCOL)}), input "
                  f"{Path(args.input).name} {source.kind} sha256 {source.sha256}; "
                  + ("all Mach numbers (held-out unsealed)" if args.unseal_held_out else "dev Mach numbers only (held-out sealed)")
                  + "; " + "; ".join(source.header_notes())
                  + (f"; companions {source.companion_hashes()}" if source.companions else "")
                  + f". {P['probable_error']['xcp_label']}. Generated by doc/scripts/basic_finner_evaluate.py; error_pct = 100 (model - measured) / |measured|.")
        csv_out = csv_text(header, rows, info, f"# {failure}" if failure else info_comment)
    if args.unseal_held_out:
        log_unseal(UNSEAL_LOG, P, args.reason, args.input, source.sha256, source.companion_hashes())
    if csv_out is not None:
        with open(args.out, "w", newline="") as fh:
            fh.write(csv_out)
    if not args.quiet:
        print(text)
    return 0


def main(argv=None):
    try:
        return run(sys.argv[1:] if argv is None else argv)
    except Refused as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
