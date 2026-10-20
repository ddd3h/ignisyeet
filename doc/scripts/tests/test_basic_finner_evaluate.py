# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Tests of doc/scripts/basic_finner_evaluate.py on synthetic tables (no CFD, no measured model data).

Run from the repository root:
  uv run --with pytest --with numpy pytest doc/scripts/tests/test_basic_finner_evaluate.py
"""

import csv
import hashlib
import io
import json
import math
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

SCRIPTS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPTS))
import basic_finner_evaluate as ev  # noqa: E402

P = ev.load_protocol()
ALL = sorted(P["_groups"])
DEV = P["split"]["dev_machs"]
HELD = P["split"]["held_out_machs"]
XREF = P["reference_quantities"]["moment_reference_m"]
D = P["reference_quantities"]["diameter_m"]
S = P["reference_quantities"]["area_m2"]
HEADER = "mach,alpha_deg,cn,ca_on,ca_off,xcp,cna,damp_s0,damp_s1,damp_s2,cl_delta,clp,lag_l0,lag_l1,cl4,cnpa,cmpa"


@pytest.fixture(autouse=True)
def log(tmp_path, monkeypatch):
    """The unseal log of these tests is a file of the test directory; the committed heldout_unseal_log.csv stays untouched."""
    committed = ev.UNSEAL_LOG
    snapshot = committed.read_bytes() if committed.exists() else None
    path = tmp_path / "unseal_log.csv"
    monkeypatch.setattr(ev, "UNSEAL_LOG", path)
    yield path
    assert (committed.read_bytes() if committed.exists() else None) == snapshot


# ---- synthetic inputs ------------------------------------------------------------------------------------------------


def write_table(d, machs, alphas, cn, cm, ca, ref_area=S, extra_files=()):
    """aero_table.csv + sidecar with cn(mach, alpha_rad), cm(mach, alpha_rad) about 5.50 cal, ca(mach)."""
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    lines = [HEADER]
    for m in machs:
        for a in [0.0] + list(alphas):
            if a == 0:
                c, xcp, k = 0.0, XREF, ca(m)
            else:
                c = cn(m, math.radians(a))
                xcp = XREF - cm(m, math.radians(a)) * D / c
                k = ca(m)
            lines.append(",".join(repr(float(v)) for v in [m, a, c, k, k, xcp, 0.0] + [0.0] * 10))
    (d / "aero_table.csv").write_text("\n".join(lines) + "\n")
    meta = {"format_version": 4, "kind": "axisymmetric", "ref_area": ref_area, "ref_diameter": D, "length": 0.3,
            "machs": list(machs), "alphas_deg": [0.0] + list(alphas), "moment_ref": "nose_tip"}
    (d / "aero_table.json").write_text(json.dumps(meta))
    for name in extra_files:
        (d / name).write_text("{}")
    return d / "aero_table.csv"


def measured(m):
    meas, pe, src = ev.measured_values(P, P["_groups"][m])
    return meas


def exact_table(d, machs=ALL, alphas=(1.0, 2.0, 3.0, 4.0), ref_area=S):
    """A model that equals the measurement: CN = CNa alpha, Cm = Cma_meas alpha, CX0 as measured."""
    return write_table(d, machs, alphas, lambda m, a: measured(m)["CNa"] * a * S / ref_area,
                       lambda m, a: measured(m)["Cma"] * a * S / ref_area, lambda m: measured(m)["CX0"] * S / ref_area, ref_area=ref_area)


def literal_table(d, machs, alphas, cn_per_rad, xcp_m, ca0=0.4):
    """aero_table.csv with literal CN = cn_per_rad * alpha and a constant xcp [m]; no formula of the evaluator is used."""
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    lines = [HEADER]
    for m in machs:
        for a in [0.0] + list(alphas):
            cn = cn_per_rad * math.radians(a)
            lines.append(",".join(repr(float(v)) for v in [m, a, cn, ca0, ca0, xcp_m, 0.0] + [0.0] * 10))
    (d / "aero_table.csv").write_text("\n".join(lines) + "\n")
    (d / "aero_table.json").write_text(json.dumps({"format_version": 4, "kind": "axisymmetric", "ref_area": S, "ref_diameter": D,
                                                   "moment_ref": "nose_tip"}))
    return d / "aero_table.csv"


def by_key(rows):
    return {(r.mach, r.coefficient): r for r in rows}


def read_out(path):
    return list(csv.DictReader(line for line in open(path) if not line.startswith("#")))


def run_cli(*args):
    return ev.main([str(a) for a in args])


# ---- the protocol ----------------------------------------------------------------------------------------------------


def test_protocol_holds_the_decided_values():
    assert [g["alpha_eff_deg"] for g in P["groups"]] == [0.949, 1.225, 0.837, 1.000, 1.378, 1.140, 3.178, 3.194]
    assert [g["dbsq_deg2"] for g in P["groups"]] == [0.9, 1.5, 0.7, 1.0, 1.9, 1.3, 10.1, 10.2]
    assert [g["mach"] for g in P["groups"]] == [1.077, 1.293, 1.832, 2.375, 2.718, 3.147, 3.734, 4.300]
    assert DEV == [1.293, 2.375, 3.734] and HELD == [1.077, 1.832, 2.718, 3.147, 4.300]
    assert (D, XREF, P["reference_quantities"]["moment_reference_cal"]) == (0.030, 0.165, 5.50)
    assert P["mach"]["tolerance"] == 1e-3 and P["target_pct"] == 1.0
    assert P["model_fit"]["fit_alpha_max_deg"] == 4.0 and P["version"]


def test_protocol_measured_values_are_the_table_ix_rows_of_measured_csv():
    rows = [r for r in read_out(ev.HERE / "measured.csv") if r["table"] == "IX"]
    for g in P["groups"]:
        for q in ("CNa", "Cma", "CX0", "Cma3"):
            r = [x for x in rows if x["quantity"] == q and abs(float(x["mach"]) - g["mach"]) < 1e-9]
            m = g["measured"][q]
            if not r:
                assert q == "Cma3" and m["value"] == 0.0 and m["held_fixed"]
                continue
            assert m["value"] == float(r[0]["value"])
            assert m["pe_pct"] == (float(r[0]["probable_error_pct"]) if r[0]["probable_error_pct"] else None)
            assert bool(m.get("held_fixed")) == (r[0]["held_fixed"] == "1")
        assert g["alpha_eff_deg"] == round(math.sqrt(g["dbsq_deg2"]), 3)


def test_inconsistent_protocol_is_refused(tmp_path):
    bad = json.load(open(ev.PROTOCOL))
    bad["groups"][0]["alpha_eff_deg"] = 1.0
    f = tmp_path / "bad.json"
    f.write_text(json.dumps(bad))
    with pytest.raises(ev.Refused):
        ev.load_protocol(f)
    bad = json.load(open(ev.PROTOCOL))
    bad["split"]["held_out_machs"] = bad["split"]["held_out_machs"][1:]
    f.write_text(json.dumps(bad))
    with pytest.raises(ev.Refused):
        ev.load_protocol(f)


# ---- a model equal to the measurement --------------------------------------------------------------------------------


def test_model_equal_to_the_measurement_gives_zero_percent(tmp_path):
    src = ev.AeroTableSource(exact_table(tmp_path), P)
    rows = ev.evaluate_groups(P, src, ALL)
    compared = [r for r in rows if r.error_pct is not None]
    assert len(compared) == 4 * len(ALL)
    for r in compared:
        assert abs(r.error_pct) < 1e-9, (r.mach, r.coefficient, r.error_pct)
        assert r.within_1pct == "yes"
    # the measured xcp of every group is 5.50 - Cma_meas / CNa_meas
    for r in rows:
        if r.coefficient == "xcp":
            g = P["_groups"][r.mach]["measured"]
            assert r.measured == pytest.approx(5.50 - measured(r.mach)["Cma"] / g["CNa"]["value"], abs=1e-12)


def test_command_line_reports_zero_percent_at_the_dev_machs(tmp_path, capsys):
    t = exact_table(tmp_path / "t")
    out = tmp_path / "eval.csv"
    assert run_cli(t, "--out", out) == 0
    rows = read_out(out)
    assert {float(r["mach"]) for r in rows} == set(ALL)
    for r in rows:
        if float(r["mach"]) in DEV:
            assert r["error_pct"] != "" and abs(float(r["error_pct"])) < 1e-6
    assert "12 of 12 compared points within 1 %" in capsys.readouterr().out


def test_xcp_probable_error_note_is_printed_and_written(tmp_path, capsys):
    out = tmp_path / "eval.csv"
    assert run_cli(exact_table(tmp_path / "t"), "--out", out) == 0
    note = "xcp PE: propagated from the PE of CNa and Cma, errors assumed independent"
    assert note in capsys.readouterr().out
    assert note in out.read_text().splitlines()[0]


# ---- literal values -------------------------------------------------------------------------------------------------


def test_hand_case_cn_10_alpha_with_xcp_0_24_m(tmp_path):
    # Cm = -CN (xcp - 0.165 m) / 0.030 m = -10 alpha 0.075 / 0.030 = -25 alpha; xcp = 5.50 + 25 / 10 = 8.0 cal
    rows = by_key(ev.evaluate_groups(P, ev.AeroTableSource(literal_table(tmp_path, DEV, (2.0, 4.0), 10.0, 0.24), P), DEV))
    for m in DEV:
        assert rows[(m, "CNa")].model == pytest.approx(10.0, abs=1e-9)
        assert rows[(m, "Cma")].model == pytest.approx(-25.0, abs=1e-9)
        assert rows[(m, "xcp")].model == pytest.approx(8.0, abs=1e-9)
        assert rows[(m, "CX0")].model == pytest.approx(0.4, abs=1e-12)
    # at 1.293 the measured CNa is 18.27, Cma -50.968, xcp 8.2897: the model is 45.3 % low in CNa
    assert rows[(1.293, "CNa")].error_pct == pytest.approx(100 * (10.0 - 18.27) / 18.27, abs=1e-9)
    assert rows[(1.293, "Cma")].error_pct == pytest.approx(100 * (-25.0 + 50.968) / 50.968, abs=1e-9)


def test_cm_sign_a_centre_of_pressure_aft_of_the_reference_is_stable(tmp_path):
    aft = by_key(ev.evaluate_groups(P, ev.AeroTableSource(literal_table(tmp_path / "aft", DEV, (2.0, 4.0), 10.0, 0.24), P), [2.375]))
    fwd = by_key(ev.evaluate_groups(P, ev.AeroTableSource(literal_table(tmp_path / "fwd", DEV, (2.0, 4.0), 10.0, 0.10), P), [2.375]))
    assert aft[(2.375, "Cma")].model < 0 < fwd[(2.375, "Cma")].model      # aft xcp: restoring moment; forward xcp: destabilising
    assert fwd[(2.375, "Cma")].model == pytest.approx(10.0 * 0.065 / 0.030, abs=1e-9)   # +21.6667
    assert fwd[(2.375, "xcp")].model == pytest.approx(5.5 - 21.6667 / 10.0, abs=1e-4)   # 3.3333 cal: forward of the reference
    assert aft[(2.375, "xcp")].model > 5.5 > fwd[(2.375, "xcp")].model


def test_a_model_1_1_times_the_measurement_is_10_percent_high_in_cna_and_low_in_cma(tmp_path):
    t = write_table(tmp_path, DEV, (1.0, 2.0, 3.0, 4.0), lambda m, a: 1.1 * measured(m)["CNa"] * a, lambda m, a: 1.1 * measured(m)["Cma"] * a,
                    lambda m: 1.1 * measured(m)["CX0"])
    rows = by_key(ev.evaluate_groups(P, ev.AeroTableSource(t, P), DEV))
    assert rows[(1.293, "CNa")].model == pytest.approx(20.097, abs=1e-9) and rows[(1.293, "Cma")].model == pytest.approx(-56.0648, abs=1e-9)
    for m in DEV:
        assert rows[(m, "CNa")].error_pct == pytest.approx(10.0, abs=1e-9)
        assert rows[(m, "Cma")].error_pct == pytest.approx(-10.0, abs=1e-9)   # the more negative Cma is 10 % low: divide by |meas|
        assert rows[(m, "CX0")].error_pct == pytest.approx(10.0, abs=1e-9)
        assert rows[(m, "xcp")].error_pct == pytest.approx(0.0, abs=1e-9)
        assert [rows[(m, q)].within_1pct for q in ("CNa", "Cma", "CX0", "xcp")] == ["no", "no", "no", "yes"]


# ---- the cubic fit ---------------------------------------------------------------------------------------------------


def angles_of(fn_cn, fn_cm, alphas):
    return [ev.Angle(a, fn_cn(math.radians(a)), fn_cm(math.radians(a))) for a in alphas]


def test_cubic_fit_secant_matches_the_analytic_value():
    a_n, b_n, a_m, b_m = 9.5, -210.0, -21.0, 640.0
    cn = lambda x: a_n * x + b_n * x**3  # noqa: E731
    cm = lambda x: a_m * x + b_m * x**3  # noqa: E731
    for g in P["groups"]:
        ae = g["alpha_eff_deg"]
        x = math.radians(ae)
        for alphas in ([2.0, 4.0], [1.0, 2.0, 3.0, 4.0], [1.0, 4.0]):
            md = ev.MachData(g["mach"], angles_of(cn, cm, alphas))
            fit = ev.model_secants(P, md, ae)
            assert fit.cn == pytest.approx(a_n + b_n * x**2, rel=1e-12)
            assert fit.cm == pytest.approx(a_m + b_m * x**2, rel=1e-12)
            assert "one_alpha_secant" not in fit.flags


def test_cubic_fit_is_least_squares_for_more_than_two_angles():
    # CN = a alpha + c alpha^2 (not odd): the least-squares odd cubic through four angles is not the two-angle one
    cn = lambda x: 9.5 * x + 3.0 * x**2  # noqa: E731
    alphas = [1.0, 2.0, 3.0, 4.0]
    x = [math.radians(a) for a in alphas]
    import numpy as np

    coef = np.linalg.lstsq(np.column_stack([x, np.power(x, 3)]), [cn(v) for v in x], rcond=None)[0]
    fit = ev.model_secants(P, ev.MachData(2.375, angles_of(cn, cn, alphas)), 1.0)
    assert fit.cn == pytest.approx(coef[0] + coef[1] * math.radians(1.0) ** 2, rel=1e-12)


def test_single_angle_gives_the_flagged_secant():
    cn = lambda x: 9.5 * x - 210.0 * x**3  # noqa: E731
    fit = ev.model_secants(P, ev.MachData(1.293, angles_of(cn, cn, [2.0])), 1.225)
    assert fit.cn == pytest.approx(cn(math.radians(2.0)) / math.radians(2.0), rel=1e-12)
    assert "one_alpha_secant" in fit.flags and "below_lowest_alpha" in fit.flags
    fit = ev.model_secants(P, ev.MachData(3.734, angles_of(cn, cn, [2.0])), 3.178)
    assert "one_alpha_secant" in fit.flags and "extrapolated_alpha" in fit.flags


def test_angles_above_the_fit_window_are_not_used():
    cn = lambda x: 9.5 * x - 210.0 * x**3  # noqa: E731
    md = ev.MachData(2.375, angles_of(cn, cn, [2.0, 4.0, 10.0, 30.0, 90.0]))
    fit = ev.model_secants(P, md, 1.0)
    assert fit.alphas == [2.0, 4.0]
    assert ev.model_secants(P, ev.MachData(2.375, angles_of(cn, cn, [10.0, 30.0])), 1.0) is None


def test_alpha_eff_between_the_origin_and_the_lowest_angle_is_flagged_not_extrapolated():
    cn = lambda x: 9.5 * x  # noqa: E731
    fit = ev.model_secants(P, ev.MachData(1.293, angles_of(cn, cn, [2.0, 4.0])), 1.225)
    assert fit.flags == ("below_lowest_alpha",)


# ---- the measured side -----------------------------------------------------------------------------------------------


def test_cma3_is_applied_only_at_mach_3_734_and_4_3():
    nonzero = [g["mach"] for g in P["groups"] if g["measured"]["Cma3"]["value"] != 0]
    assert nonzero == [3.734, 4.300]
    for g in P["groups"]:
        m = g["measured"]
        cma = ev.measured_values(P, g)[0]["Cma"]
        if g["mach"] in nonzero:
            ae = math.radians(g["alpha_eff_deg"])
            assert cma == pytest.approx(m["Cma"]["value"] + m["Cma3"]["value"] * math.sin(ae) ** 2, rel=1e-14)
            assert cma != m["Cma"]["value"]
        else:
            assert cma == m["Cma"]["value"]
    assert measured(3.734)["Cma"] == pytest.approx(-9.8109, abs=5e-5)
    assert measured(4.300)["Cma"] == pytest.approx(-8.1427, abs=5e-5)


def test_measured_cna_and_cx0_are_as_tabulated_and_xcp_is_derived():
    m = measured(3.734)
    assert (m["CNa"], m["CX0"]) == (8.32, 0.309)
    assert m["xcp"] == pytest.approx(5.50 + 9.8109 / 8.32, abs=1e-4)


# ---- probable errors -------------------------------------------------------------------------------------------------


def test_probable_error_rules(tmp_path):
    rows = by_key(ev.evaluate_groups(P, ev.AeroTableSource(exact_table(tmp_path), P), ALL))
    res = ev.RESOLUTION_FLAG
    assert res in rows[(1.293, "CNa")].flags and rows[(1.293, "CNa")].pe_pct == 3
    assert res not in rows[(3.734, "CNa")].flags and rows[(3.734, "CNa")].pe_pct == 1
    assert res in rows[(2.375, "CNa")].flags
    assert rows[(2.375, "Cma")].pe_source == "printed_zero" and res not in rows[(2.375, "Cma")].flags
    assert "no_pe" in rows[(2.375, "CX0")].flags and res not in rows[(2.375, "CX0")].flags
    assert rows[(2.375, "CX0")].pe_pct is None
    assert "no_pe" not in rows[(1.293, "CX0")].flags and rows[(1.293, "CX0")].pe_pct == 0
    # xcp: propagated from the CNa and Cma probable errors, independent
    r = rows[(1.293, "xcp")]
    g = P["_groups"][1.293]["measured"]
    expect = 100 * abs(g["Cma"]["value"] / g["CNa"]["value"]) * 0.03 / (5.5 + 50.968 / 18.27)
    assert r.pe_pct == pytest.approx(expect, rel=1e-12) and r.pe_source == "propagated"
    assert r.pe_pct == pytest.approx(1.0096, abs=1e-4) and res in r.flags
    assert rows[(2.375, "xcp")].pe_pct == pytest.approx(0.4925, abs=1e-3) and res not in rows[(2.375, "xcp")].flags


# ---- data split ------------------------------------------------------------------------------------------------------


def test_held_out_rows_are_sealed_by_default(tmp_path, capsys):
    t = write_table(tmp_path / "t", ALL, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    out = tmp_path / "eval.csv"
    assert run_cli(t, "--out", out) == 0
    text, shown = out.read_text(), capsys.readouterr().out
    rows = read_out(out)
    for m in HELD:
        mine = [r for r in rows if float(r["mach"]) == m]
        assert len(mine) == 1 and mine[0]["flags"] == "sealed"
        assert all(mine[0][c] == "" for c in ("model", "measured", "error_pct", "pe_pct"))
    for m in DEV:
        assert {r["coefficient"] for r in rows if float(r["mach"]) == m} == {"CNa", "Cma", "xcp", "CX0"}
    assert "sealed" in shown and "UNSEALED" not in shown and "UNSEALED" not in text
    # no measured value of a held-out Mach appears anywhere in the output
    tokens = set(re.split(r"[\s,]+", text + " " + shown))
    for m in HELD:
        for q in ("CNa", "Cma", "CX0"):
            assert f"{P['_groups'][m]['measured'][q]['value']:g}" not in tokens, (m, q)


def test_held_out_data_in_the_input_do_not_reach_the_output(tmp_path, capsys):
    t = write_table(tmp_path / "t", ALL, (2.0, 4.0), lambda m, a: 777.25 * a if m in HELD else 7.0 * a,
                    lambda m, a: -11.0 * a, lambda m: 0.987654 if m in HELD else 0.4)
    out = tmp_path / "eval.csv"
    assert run_cli(t, "--out", out) == 0
    for blob in (out.read_text(), capsys.readouterr().out):
        assert "777.25" not in blob and "0.987654" not in blob


def test_unseal_flag_writes_the_log_and_shows_the_held_out_rows(tmp_path, capsys, log):
    t = write_table(tmp_path / "t", ALL, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    out = tmp_path / "eval.csv"
    assert run_cli(t, "--out", out, "--unseal-held-out", "--reason", "configuration frozen, v1") == 0
    rows = read_out(log)
    assert len(rows) == 1
    assert list(rows[0]) == P["split"]["unseal"]["log_columns"]
    assert rows[0]["reason"] == "configuration frozen, v1"
    assert rows[0]["input_sha256"] == hashlib.sha256(t.read_bytes()).hexdigest()
    assert rows[0]["protocol_version"] == P["version"] and rows[0]["input_file"] == str(t)
    assert rows[0]["utc_time"].endswith("Z") and len(rows[0]["utc_time"]) == 20
    shown = read_out(out)
    assert {float(r["mach"]) for r in shown if r["flags"] != "sealed"} == set(ALL)
    assert not any(r["flags"] == "sealed" for r in shown)
    assert "UNSEALED" in capsys.readouterr().out
    # a second look is a second line
    assert run_cli(t, "--quiet", "--unseal-held-out", "--reason", "again") == 0
    assert [r["reason"] for r in read_out(log)] == ["configuration frozen, v1", "again"]
    assert log.read_text().splitlines()[0] == ",".join(P["split"]["unseal"]["log_columns"])


def test_unseal_needs_a_reason_and_logs_nothing_without_one(tmp_path, log):
    t = exact_table(tmp_path / "t")
    assert run_cli(t, "--unseal-held-out") == 2
    assert run_cli(t, "--unseal-held-out", "--reason", "   ") == 2
    assert run_cli(t, "--reason", "why") == 2
    assert not log.exists()


def test_the_protocol_and_the_log_cannot_be_chosen_on_the_command_line(tmp_path, log):
    t = exact_table(tmp_path / "t")
    for opt in ("--log", "--protocol"):
        with pytest.raises(SystemExit) as e:
            run_cli(t, "--unseal-held-out", "--reason", "x", opt, tmp_path / "other")
        assert e.value.code == 2
    assert not log.exists()


def test_a_refused_input_is_not_logged(tmp_path, log):
    machs = [1.08, 1.29, 1.83, 2.38, 2.72, 3.15, 3.73, 4.30]
    t = write_table(tmp_path / "t", machs, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    assert run_cli(t, "--unseal-held-out", "--reason", "x") == 2
    assert not log.exists()


# ---- the Mach rule ---------------------------------------------------------------------------------------------------


def test_rounded_mach_numbers_are_refused_with_the_values_to_set(tmp_path, capsys):
    machs = [1.08, 1.29, 1.83, 2.38, 2.72, 3.15, 3.73, 4.30]
    t = write_table(tmp_path / "t", machs, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    out = tmp_path / "eval.csv"
    assert run_cli(t, "--out", out) == 2
    err = capsys.readouterr().err
    assert err.startswith("refused:") and "1.077" in err and "1.08" in err and "mach_step=0.001" in err and "1.293" in err
    assert not out.exists()


def test_a_default_step_grid_is_refused(tmp_path, capsys):
    machs = [round(0.02 * i, 2) for i in range(40, 226)]  # the 0.02 step of the toml: 0.8 ... 4.5
    t = write_table(tmp_path / "t", machs, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    assert run_cli(t) == 2
    assert "differs by" in capsys.readouterr().err


def test_mach_tolerance_is_1e_3(tmp_path):
    ok = [1.2935 if m == 1.293 else m for m in ALL]
    t = write_table(tmp_path / "ok", ok, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    assert run_cli(t, "--quiet") == 0
    bad = [1.2945 if m == 1.293 else m for m in ALL]
    t = write_table(tmp_path / "bad", bad, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    assert run_cli(t, "--quiet") == 2


def test_group_machs_without_any_input_node_are_missing_not_refused(tmp_path):
    t = write_table(tmp_path / "t", [0.5, 0.8, 1.293], (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    rows = by_key(ev.evaluate_groups(P, ev.AeroTableSource(t, P), DEV))
    assert rows[(1.293, "CNa")].model is not None
    for m in (2.375, 3.734):
        for q in ("CNa", "Cma", "xcp", "CX0"):
            assert "missing_data" in rows[(m, q)].flags and rows[(m, q)].model is None and rows[(m, q)].error_pct is None
            assert rows[(m, q)].measured is not None


def test_a_table_needs_its_sidecar_and_nose_tip_moments(tmp_path):
    t = exact_table(tmp_path / "t")
    meta = json.load(open(t.with_suffix(".json")))
    meta["moment_ref"] = "cg"
    t.with_suffix(".json").write_text(json.dumps(meta))
    assert run_cli(t, "--quiet") == 2
    t.with_suffix(".json").unlink()
    assert run_cli(t, "--quiet") == 2


# ---- reference quantities --------------------------------------------------------------------------------------------


def test_a_table_on_another_reference_area_is_rescaled(tmp_path):
    rows = ev.evaluate_groups(P, ev.AeroTableSource(exact_table(tmp_path, ref_area=1.013 * S), P), ALL)
    for r in rows:
        if r.error_pct is not None:
            assert abs(r.error_pct) < 1e-8, (r.mach, r.coefficient)


# ---- CFD inputs ------------------------------------------------------------------------------------------------------

CASE_COLS = ("mach,alpha_deg,status,iterations,residual_first,residual_last,cn_raw,ca_cfd,nose_moment_raw,xcp_raw_m,cn,nose_moment,xcp_m,"
             "wall_seconds,warm_start,beta_deg,roll_hat,cx,cy,cz,cl,cm,cn_yaw,residual_reference,residual_drop,rans_verdict").split(",")


def case_row(**kw):
    r = dict.fromkeys(CASE_COLS, "")
    r.update({"iterations": 100, "beta_deg": 0, "roll_hat": 0})
    r.update({k: v for k, v in kw.items()})
    return [r[c] for c in CASE_COLS]


def write_cases(d, rows, report=None, table=None, convergence=None):
    """cfd_cases.csv; `convergence` (optional) maps a row to the value of an appended column `convergence`."""
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    with open(d / "cfd_cases.csv", "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(CASE_COLS + (["convergence"] if convergence else []))
        w.writerows(r + ([convergence(r)] if convergence else []) for r in rows)
    if report is not None:
        (d / "cfd_report.json").write_text(json.dumps(report))
    (d / "aero_table.json").write_text(json.dumps({"ref_area": S, "moment_ref": "nose_tip", "kind": "axisymmetric"}))
    return d / "cfd_cases.csv"


def mirror_rows(m, cn_a, cm_a, ca0, statuses=None):
    """Mirror-mode rows of one Mach: raw 0, +-2, +-4 and the combined rows at 2 and 4; cn/cm are functions of alpha (rad)."""
    statuses = statuses or {}
    rows = [case_row(mach=m, alpha_deg=0, status=statuses.get(0, "converged"), cn_raw=1e-5, ca_cfd=ca0, nose_moment_raw=1e-6)]
    for a in (2, 4):
        for sgn in (1, -1):
            cn = sgn * cn_a(math.radians(a)) + 3e-5  # a common offset cancels in the odd part
            mom = (XREF * sgn * cn_a(math.radians(a)) - sgn * cm_a(math.radians(a)) * D) + 1e-6
            rows.append(case_row(mach=m, alpha_deg=sgn * a, status=statuses.get(sgn * a, "converged"), cn_raw=cn, ca_cfd=ca0, nose_moment_raw=mom))
        cn = cn_a(math.radians(a))
        rows.append(case_row(mach=m, alpha_deg=a, status="combined", ca_cfd=ca0, cn=cn, nose_moment=XREF * cn - cm_a(math.radians(a)) * D))
    return rows


def test_cfd_cases_in_mirror_mode_use_the_combined_rows(tmp_path):
    rows = []
    for m in DEV:
        g = measured(m)
        rows += mirror_rows(m, lambda x, g=g: g["CNa"] * x, lambda x, g=g: g["Cma"] * x, 0.2)
    src = ev.CfdCasesSource(write_cases(tmp_path, rows, {"alpha_mode": "mirror"}), P)
    got = by_key(ev.evaluate_groups(P, src, DEV))
    for m in DEV:
        for q in ("CNa", "Cma", "xcp"):
            assert abs(got[(m, q)].error_pct) < 1e-8 and got[(m, q)].flags.count("not_converged") == 0
        # no table or breakdown: only the CFD part of CX0
        assert got[(m, "CX0")].model is None and "missing_data" in got[(m, "CX0")].flags
        assert got[(m, "CX0_cfd")].model == pytest.approx(0.2)


def test_cases_that_are_not_converged_mark_the_values_that_use_them(tmp_path):
    g = measured(2.375)
    rows = mirror_rows(2.375, lambda x: g["CNa"] * x, lambda x: g["Cma"] * x, 0.2, {-2: "accepted", 0: "unconverged"})
    rows += mirror_rows(1.293, lambda x: 12 * x, lambda x: -30 * x, 0.2, {4: "failed"})
    src = ev.CfdCasesSource(write_cases(tmp_path, rows, {"alpha_mode": "mirror"}), P)
    got = by_key(ev.evaluate_groups(P, src, [1.293, 2.375]))
    assert "not_converged" in got[(2.375, "CNa")].flags and "accepted at alpha -2" in got[(2.375, "CNa")].detail
    assert "not_converged" in got[(2.375, "CX0_cfd")].flags and "unconverged at alpha 0" in got[(2.375, "CX0")].detail
    assert "not_converged" in got[(1.293, "CNa")].flags and "failed at alpha 4" in got[(1.293, "CNa")].detail


def test_a_failed_case_gives_no_value_and_a_one_angle_secant(tmp_path):
    cn = lambda x: 12.0 * x - 100.0 * x**3  # noqa: E731
    cm = lambda x: -30.0 * x  # noqa: E731
    rows = []
    for r in mirror_rows(1.293, cn, cm, 0.2):
        if float(r[1]) in (4.0, -4.0):  # the whole alpha = 4 deg column failed
            r = case_row(mach=1.293, alpha_deg=r[1], status="failed", iterations=0)
        rows.append(r)
    rows = [r for r in rows if not (r[2] == "combined" and float(r[1]) == 4.0)]
    got = by_key(ev.evaluate_groups(P, ev.CfdCasesSource(write_cases(tmp_path, rows, {"alpha_mode": "mirror"}), P), [1.293]))
    assert "one_alpha_secant" in got[(1.293, "CNa")].flags and "not_converged" not in got[(1.293, "CNa")].flags
    assert "no value at alpha 4" in got[(1.293, "CNa")].detail
    assert got[(1.293, "CNa")].model == pytest.approx(cn(math.radians(2.0)) / math.radians(2.0), rel=1e-12)


def test_single_mode_uses_the_raw_columns_until_the_table_is_built(tmp_path):
    cn = lambda x: 12.0 * x  # noqa: E731
    rows = [case_row(mach=1.293, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.2, nose_moment_raw=0.0, rans_verdict="converged")]
    for a in (2, 4):
        c = cn(math.radians(a))
        rows.append(case_row(mach=1.293, alpha_deg=a, status="converged", cn_raw=c, ca_cfd=0.2, nose_moment_raw=XREF * c + 30 * math.radians(a) * D,
                             rans_verdict="converged"))
    src = ev.CfdCasesSource(write_cases(tmp_path / "single", rows, {"alpha_mode": "single"}), P)
    got = by_key(ev.evaluate_groups(P, src, [1.293]))
    assert got[(1.293, "CNa")].model == pytest.approx(12.0) and got[(1.293, "Cma")].model == pytest.approx(-30.0)
    # without the report the empty columns cannot be replaced by the raw ones
    src = ev.CfdCasesSource(write_cases(tmp_path / "unknown", rows), P)
    got = by_key(ev.evaluate_groups(P, src, [1.293]))
    assert "missing_data" in got[(1.293, "CNa")].flags


def test_a_stalled_rans_verdict_marks_the_values(tmp_path):
    cn = lambda x: 12.0 * x  # noqa: E731
    rows = [case_row(mach=1.293, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.2, nose_moment_raw=0.0, rans_verdict="converged")]
    for a in (2, 4):
        c = cn(math.radians(a))
        rows.append(case_row(mach=1.293, alpha_deg=a, status="accepted", cn_raw=c, ca_cfd=0.2, nose_moment_raw=XREF * c, rans_verdict="stalled"))
    got = by_key(ev.evaluate_groups(P, ev.CfdCasesSource(write_cases(tmp_path, rows, {"alpha_mode": "single"}), P), [1.293]))
    assert "not_converged" in got[(1.293, "CNa")].flags and "stalled" in got[(1.293, "CNa")].detail


def breakdown(m, base_cfd):
    return {"mach": m, "alpha_deg": 0.0, "cfd_wall_ca": 0.30, "cfd_base_ca": 0.55, "barrowman_friction": 0.12, "barrowman_base": 0.19,
            "roughness_increment": 0.004, "fin_edge_increment": 0.0, "fin_te_base_increment": 0.04, "base_from_cfd": base_cfd}


def test_rans_cx0_parts_come_from_the_axial_breakdown(tmp_path):
    rows = [case_row(mach=2.375, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.30, nose_moment_raw=0.0)]
    for base_cfd, (cfd, emp) in ((False, (0.30, 0.19 + 0.04 + 0.004)), (True, (0.85, 0.004))):
        src = ev.CfdCasesSource(write_cases(tmp_path / str(base_cfd), rows, {"alpha_mode": "single", "axial_breakdown": [breakdown(2.375, base_cfd)]}), P)
        c = src.data(2.375).cx0
        assert (c.cfd, c.empirical, c.total) == (pytest.approx(cfd), pytest.approx(emp), pytest.approx(cfd + emp))
        got = by_key(ev.evaluate_groups(P, src, [2.375]))
        assert got[(2.375, "CX0")].model == pytest.approx(cfd + emp)
        assert got[(2.375, "CX0_cfd")].model == pytest.approx(cfd) and got[(2.375, "CX0_empirical")].model == pytest.approx(emp)


def test_a_general_table_beside_the_cases_is_not_read_for_ca_off(tmp_path):
    """A general table (cx_off, beta_deg) has no ca_off: the cases and the axial breakdown still give CX0."""
    rows = [case_row(mach=2.375, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.30, nose_moment_raw=0.0)]
    cases = write_cases(tmp_path, rows, {"alpha_mode": "single", "axial_breakdown": [breakdown(2.375, False)]})
    (tmp_path / "aero_table.csv").write_text("mach,alpha_deg,beta_deg,cx_on,cx_off,cy,cz,cl,cm,cn\n2.375,0,0,-0.4,-0.4,0,0,0,0,0\n")
    src = ev.CfdCasesSource(cases, P)
    assert src.table == {}
    c = src.data(2.375).cx0
    assert c.total == pytest.approx(0.30 + 0.19 + 0.04 + 0.004)


def test_rans_base_from_cfd_without_a_base_marker_takes_the_monitored_total(tmp_path):
    # the runner writes wall + base (or, without the base column, the monitored total that holds the base) as ca_cfd
    rows = [case_row(mach=2.375, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.85, nose_moment_raw=0.0)]
    for wall in (0.30, None):
        entry = dict(breakdown(2.375, True), cfd_base_ca=None, cfd_wall_ca=wall)
        src = ev.CfdCasesSource(write_cases(tmp_path / str(wall), rows, {"alpha_mode": "single", "axial_breakdown": [entry]}), P)
        c = src.data(2.375).cx0
        assert c.cfd == pytest.approx(0.85) and c.empirical == pytest.approx(0.004) and c.total == pytest.approx(0.854), wall
        assert "monitored total" in c.detail and "missing_data" not in c.flags
    # with both markers the CFD part is wall + base
    src = ev.CfdCasesSource(write_cases(tmp_path / "both", rows, {"alpha_mode": "single", "axial_breakdown": [breakdown(2.375, True)]}), P)
    assert src.data(2.375).cx0.cfd == pytest.approx(0.85)
    # base from the model but no wall column cannot happen in a runner report: the table route is used instead
    entry = dict(breakdown(2.375, False), cfd_wall_ca=None)
    src = ev.CfdCasesSource(write_cases(tmp_path / "nowall", rows, {"alpha_mode": "single", "axial_breakdown": [entry]}), P)
    assert "missing_data" in src.data(2.375).cx0.flags


def test_rans_extra_cd_is_added_when_the_report_has_it_and_noted_when_not(tmp_path):
    rows = [case_row(mach=2.375, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.85, nose_moment_raw=0.0)]
    for base_cfd, emp in ((False, 0.19 + 0.04 + 0.004), (True, 0.004)):
        plain = ev.CfdCasesSource(write_cases(tmp_path / f"p{base_cfd}", rows, {"alpha_mode": "single", "axial_breakdown": [breakdown(2.375, base_cfd)]}), P)
        c = plain.data(2.375).cx0
        assert c.empirical == pytest.approx(emp) and "no extra_cd in the report" in c.detail
        entry = dict(breakdown(2.375, base_cfd), extra_cd=0.01)
        withx = ev.CfdCasesSource(write_cases(tmp_path / f"x{base_cfd}", rows, {"alpha_mode": "single", "axial_breakdown": [entry]}), P)
        c = withx.data(2.375).cx0
        assert c.empirical == pytest.approx(emp + 0.01) and "extra_cd in the report" in c.detail and "no extra_cd" not in c.detail


def test_cfd_cases_hand_case_nose_moment_gives_the_stable_sign(tmp_path):
    # CN = 10 alpha and nose moment = CN 0.24 m: Cma = -25, xcp 8.0 cal (single mode, raw columns)
    rows = [case_row(mach=1.293, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.2, nose_moment_raw=0.0)]
    for a in (2, 4):
        cn = 10.0 * math.radians(a)
        rows.append(case_row(mach=1.293, alpha_deg=a, status="converged", cn_raw=cn, ca_cfd=0.2, nose_moment_raw=0.24 * cn))
    got = by_key(ev.evaluate_groups(P, ev.CfdCasesSource(write_cases(tmp_path, rows, {"alpha_mode": "single"}), P), [1.293]))
    assert got[(1.293, "CNa")].model == pytest.approx(10.0) and got[(1.293, "Cma")].model == pytest.approx(-25.0)
    assert got[(1.293, "xcp")].model == pytest.approx(8.0)


def test_euler_cx0_empirical_part_is_the_table_minus_the_cfd_part(tmp_path):
    rows = [case_row(mach=2.375, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.13, nose_moment_raw=0.0)]
    cases = write_cases(tmp_path, rows, {"alpha_mode": "single", "axial_breakdown": []})
    write_table(tmp_path, [2.375, 3.0], (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.35)
    got = by_key(ev.evaluate_groups(P, ev.CfdCasesSource(cases, P), [2.375]))
    assert got[(2.375, "CX0")].model == pytest.approx(0.35)
    assert got[(2.375, "CX0_cfd")].model == pytest.approx(0.13) and got[(2.375, "CX0_empirical")].model == pytest.approx(0.22)
    # a table of a rounded grid next to the cases gives no CX0 total, the cases themselves are not refused
    write_table(tmp_path, [2.38], (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.35)
    got = by_key(ev.evaluate_groups(P, ev.CfdCasesSource(cases, P), [2.375]))
    assert got[(2.375, "CX0")].model is None and "missing_data" in got[(2.375, "CX0")].flags
    assert got[(2.375, "CX0_cfd")].model == pytest.approx(0.13)


def test_cfd_cases_with_rounded_machs_are_refused(tmp_path, capsys):
    rows = mirror_rows(1.29, lambda x: 12 * x, lambda x: -30 * x, 0.2)
    assert run_cli(write_cases(tmp_path, rows, {"alpha_mode": "mirror"}), "--quiet") == 2
    assert "aero.cfd.machs" in capsys.readouterr().err


def test_sideslip_and_roll_cases_are_not_used(tmp_path):
    rows = mirror_rows(1.293, lambda x: 12 * x, lambda x: -30 * x, 0.2)
    rows.append(case_row(mach=1.293, alpha_deg=0, status="failed", roll_hat=0.01, ca_cfd=9.0, cn_raw=9.0))
    got = by_key(ev.evaluate_groups(P, ev.CfdCasesSource(write_cases(tmp_path, rows, {"alpha_mode": "mirror"}), P), [1.293]))
    assert got[(1.293, "CX0_cfd")].model == pytest.approx(0.2) and "not_converged" not in got[(1.293, "CX0_cfd")].flags


def test_cfd_table_beside_a_cfd_report_is_flagged(tmp_path):
    t = exact_table(tmp_path)
    (tmp_path / "cfd_report.json").write_text("{}")
    rows = ev.evaluate_groups(P, ev.AeroTableSource(t, P), DEV)
    assert all("cfd_table_interpolated" in r.flags for r in rows)


def single_rows(status="converged", verdict=""):
    rows = [case_row(mach=1.293, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.2, nose_moment_raw=0.0)]
    for a in (2, 4):
        c = 12.0 * math.radians(a)
        rows.append(case_row(mach=1.293, alpha_deg=a, status=status, cn_raw=c, ca_cfd=0.2, nose_moment_raw=XREF * c, rans_verdict=verdict))
    return rows


def test_convergence_column_decides_when_present(tmp_path):
    rep = {"alpha_mode": "single"}
    for value in ("unfinished", "stalled", "limit_cycle", "diverged", "unknown", ""):
        rows = single_rows()
        src = ev.CfdCasesSource(write_cases(tmp_path / (value or "empty"), rows, rep, convergence=lambda r, v=value: "converged" if r[1] == 0 else v), P)
        got = by_key(ev.evaluate_groups(P, src, [1.293]))
        assert "not_converged" in got[(1.293, "CNa")].flags, value
        assert (value or "convergence empty") in got[(1.293, "CNa")].detail
        assert "not_converged" not in got[(1.293, "CX0_cfd")].flags     # the alpha = 0 case is converged
    # every label has to say converged: the column calls the case converged, the status or the verdict does not
    for status, verdict in (("unconverged", ""), ("accepted", "stalled"), ("converged", "stalled")):
        rows = single_rows(status=status, verdict=verdict)
        src = ev.CfdCasesSource(write_cases(tmp_path / f"col-{status}-{verdict}", rows, rep, convergence=lambda r: "converged"), P)
        got = by_key(ev.evaluate_groups(P, src, [1.293]))[(1.293, "CNa")]
        assert "not_converged" in got.flags and (verdict or status) in got.detail, (status, verdict)
    # all labels converged: the value stands
    src = ev.CfdCasesSource(write_cases(tmp_path / "col-ok", single_rows(), rep, convergence=lambda r: "converged"), P)
    assert "not_converged" not in by_key(ev.evaluate_groups(P, src, [1.293]))[(1.293, "CNa")].flags
    # without the column the status and the verdict decide
    src = ev.CfdCasesSource(write_cases(tmp_path / "nocol", single_rows(status="accepted", verdict="stalled"), rep), P)
    assert "not_converged" in by_key(ev.evaluate_groups(P, src, [1.293]))[(1.293, "CNa")].flags
    # the values of the column are those of the protocol
    assert P["inputs"]["convergence_column"]["values"] == ["converged", "unfinished", "stalled", "limit_cycle", "diverged", "unknown"]


def edited_protocol(tmp_path, monkeypatch, edit):
    p = json.load(open(ev.PROTOCOL))
    edit(p)
    f = tmp_path / "protocol.json"
    f.write_text(json.dumps(p))
    monkeypatch.setattr(ev, "PROTOCOL", f)
    return ev.load_protocol(f)


def test_target_and_not_converged_verdicts_are_read_from_the_protocol(tmp_path, monkeypatch):
    t = write_table(tmp_path / "t", DEV, (1.0, 2.0, 3.0, 4.0), lambda m, a: 1.1 * measured(m)["CNa"] * a, lambda m, a: 1.1 * measured(m)["Cma"] * a,
                    lambda m: 1.1 * measured(m)["CX0"])
    P2 = edited_protocol(tmp_path, monkeypatch, lambda p: p.update(target_pct=12.0))
    rows = by_key(ev.evaluate_groups(P2, ev.AeroTableSource(t, P2), DEV))
    assert all(rows[(1.293, q)].within_1pct == "yes" for q in ("CNa", "Cma", "xcp", "CX0"))      # 10 % <= 12 %
    assert ev.RESOLUTION_FLAG not in rows[(1.293, "CNa")].flags                                    # PE 3 % is not above 12 %
    # a 2.5 % limit: the PE of 3 % is above it, the error of 10 % is too
    P3 = edited_protocol(tmp_path, monkeypatch, lambda p: p.update(target_pct=2.5))
    rows = by_key(ev.evaluate_groups(P3, ev.AeroTableSource(t, P3), DEV))
    assert ev.RESOLUTION_FLAG in rows[(1.293, "CNa")].flags and rows[(1.293, "CNa")].within_1pct == "no"
    # verdicts: only limit_cycle counts when the list says so
    P4 = edited_protocol(tmp_path, monkeypatch, lambda p: p["inputs"].update(not_converged_verdicts=["limit_cycle"]))
    src = ev.CfdCasesSource(write_cases(tmp_path / "c", single_rows(verdict="stalled"), {"alpha_mode": "single"}), P4)
    assert "not_converged" not in by_key(ev.evaluate_groups(P4, src, [1.293]))[(1.293, "CNa")].flags
    src = ev.CfdCasesSource(write_cases(tmp_path / "c2", single_rows(verdict="limit_cycle"), {"alpha_mode": "single"}), P4)
    assert "not_converged" in by_key(ev.evaluate_groups(P4, src, [1.293]))[(1.293, "CNa")].flags


def test_unseal_logs_the_companion_files_of_a_cfd_run(tmp_path, log):
    rows = []
    for m in ALL:
        rows.append(case_row(mach=m, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.2, nose_moment_raw=0.0))
        for a in (2, 4):
            c = 12.0 * math.radians(a)
            rows.append(case_row(mach=m, alpha_deg=a, status="converged", cn_raw=c, ca_cfd=0.2, nose_moment_raw=XREF * c))
    cases = write_cases(tmp_path / "run", rows, {"alpha_mode": "single", "axial_breakdown": [breakdown(m, False) for m in ALL]})
    write_table(tmp_path / "run", ALL, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.35)
    assert run_cli(cases, "--quiet", "--unseal-held-out", "--reason", "frozen") == 0
    row = read_out(log)[0]
    assert row["input_sha256"] == hashlib.sha256(cases.read_bytes()).hexdigest()
    companions = dict(c.split(":") for c in row["companion_sha256"].split())
    assert set(companions) == {"cfd_report.json", "aero_table.json", "aero_table.csv"}
    for name, digest in companions.items():
        assert digest == hashlib.sha256((cases.parent / name).read_bytes()).hexdigest()
    # a table input logs its sidecar, a summary input nothing
    t = exact_table(tmp_path / "t")
    assert run_cli(t, "--quiet", "--unseal-held-out", "--reason", "again") == 0
    assert read_out(log)[1]["companion_sha256"] == f"aero_table.json:{hashlib.sha256(t.with_suffix('.json').read_bytes()).hexdigest()}"


EULER_COLS = ("base_treatment,mach,alpha_deg,status,iterations,residual_last,cn,ca_pressure,xcp_cal,cna,friction_model,base_model,"
              "fin_te_base_model,cx0,cells,wall_seconds,ignisyeet").split(",")


def test_stored_euler_summary_is_read_per_base_treatment(tmp_path):
    f = tmp_path / "cfd_euler.csv"
    with open(f, "w", newline="") as fh:
        fh.write("# header line\n")
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(EULER_COLS)
        for bt, k in (("fairing", 1.0), ("flat", 2.0)):
            for a in (0, 2, 4):
                cn = 0.0 if a == 0 else 12.0 * k * math.radians(a)
                xcp = "" if a == 0 else repr(5.5 + 30.0 / (12.0 * 1.0) + 0 * k)
                w.writerow([bt, 1.293, a, "converged", 100, -9, cn, 0.18, xcp, "", 0.12, 0.2, 0.04, 0.54 if a == 0 else "", 1, 1, "x"])
    assert run_cli(f, "--quiet") == 2  # base treatment not chosen
    src = ev.EulerSummarySource(f, P, base_treatment="fairing")
    got = by_key(ev.evaluate_groups(P, src, [1.293]))
    assert got[(1.293, "CNa")].model == pytest.approx(12.0)
    # xcp 8.0 cal for CN = 12 alpha: Cm = -CN (xcp - 5.50) = -30 alpha
    assert got[(1.293, "Cma")].model == pytest.approx(-30.0) and got[(1.293, "xcp")].model == pytest.approx(8.0)
    assert got[(1.293, "CX0")].model == pytest.approx(0.54)
    assert got[(1.293, "CX0_cfd")].model == pytest.approx(0.18) and got[(1.293, "CX0_empirical")].model == pytest.approx(0.36)
    assert run_cli(f, "--quiet", "--base-treatment", "none") == 2


def test_unknown_input_is_refused(tmp_path):
    f = tmp_path / "other.csv"
    f.write_text("a,b\n1,2\n")
    assert run_cli(f, "--quiet") == 2
    assert run_cli(tmp_path / "missing.csv", "--quiet") == 2


def test_script_runs_from_the_command_line(tmp_path):
    t = exact_table(tmp_path / "t")
    out = tmp_path / "eval.csv"
    r = subprocess.run([sys.executable, str(SCRIPTS / "basic_finner_evaluate.py"), str(t), "--out", str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "sealed" in r.stdout and "Mach" in r.stdout
    assert out.read_text().splitlines()[0].startswith("# Basic Finner evaluation")


def test_a_value_on_a_case_that_is_not_converged_is_invalid_and_not_counted(tmp_path, capsys):
    rep = {"alpha_mode": "single"}
    t = write_cases(tmp_path / "inv", single_rows(), rep, convergence=lambda r: "converged" if r[1] != 4 else "stalled")
    rows = ev.evaluate_groups(P, ev.CfdCasesSource(t, P), [1.293])
    got = by_key(rows)
    for q in ("CNa", "Cma", "xcp"):
        assert "not_converged" in got[(1.293, q)].flags and got[(1.293, q)].within_1pct == "invalid", q
        assert got[(1.293, q)].error_pct is not None          # the error stays visible
    assert got[(1.293, "CX0_cfd")].within_1pct == "" and "not_converged" not in got[(1.293, "CX0_cfd")].flags
    text = ev.readable(P, rows, [])
    summary = next(line for line in text.splitlines() if "compared points within" in line)
    assert summary.startswith("0 of 0 compared points within") and "3 further points are invalid" in summary and "not counted" in summary


# ---- mirror runs: the raw cfd_cases.csv of the product ---------------------------------------------------------------

FIXTURE = Path(__file__).resolve().parent / "fixtures" / "basic_finner_mirror"
NO_OPTIONS = SimpleNamespace(report=None, table=None, sidecar=None, base_treatment=None)
# The scored rows of Mach 2.375 and 3.734 of a RANS mirror run (frozen setting, product default alpha_mode mirror): the fixture holds the
# raw cases of those two Mach numbers as the product wrote them (cfd_cases_raw.csv), the same plus the odd / even rows (cfd_cases_combined.csv),
# and the parts of cfd_report.json and aero_table.json that the scoring reads. At 3.734 the alpha = 0 and 4 deg cases are not converged.
PINNED = [
    '2.375,1,CNa,1/rad,9.5767392,10.52,-8.9664,2,printed,no,below_data_resolution_for_1pct,"odd cubic through alpha = 1, 2, 4 deg"',
    '2.375,1,Cma,1/rad,-17.769321,-18.904,6.0023,0,printed_zero,no,,"odd cubic through alpha = 1, 2, 4 deg"',
    '2.375,1,xcp,cal from the nose tip,7.3554667,7.2969582,0.8018,0.4925,propagated,yes,,"odd cubic through alpha = 1, 2, 4 deg"',
    '2.375,1,CX0,-,0.38805795,0.484,-19.8227,,none,no,no_pe,"wall (CFD) + model base, fin trailing-edge base, roughness and fin-edge terms; '
    'no extra_cd in the report (0 for the Basic Finner)"',
    '2.375,1,CX0_cfd,-,0.23990181,,,,,,,"part of CX0, not compared"',
    '2.375,1,CX0_empirical,-,0.14815614,,,,,,,"part of CX0, not compared"',
    '3.734,3.178,CNa,1/rad,7.7220533,8.32,-7.1869,1,printed,invalid,not_converged,'
    '"odd cubic through alpha = 1, 2, 4 deg; unconverged, stalled, unfinished at alpha 4"',
    '3.734,3.178,Cma,1/rad,-8.8772205,-9.8109109,9.5169,0,printed_zero,invalid,not_converged,'
    '"odd cubic through alpha = 1, 2, 4 deg; unconverged, stalled, unfinished at alpha 4"',
    '3.734,3.178,xcp,cal from the nose tip,6.6495933,6.679196,-0.4432,0.1765,propagated,invalid,not_converged,'
    '"odd cubic through alpha = 1, 2, 4 deg; unconverged, stalled, unfinished at alpha 4"',
    '3.734,3.178,CX0,-,0.28599377,0.309,-7.4454,0,printed_zero,invalid,not_converged,"wall (CFD) + model base, fin trailing-edge base, roughness and '
    'fin-edge terms; no extra_cd in the report (0 for the Basic Finner); unconverged, stalled at alpha 0"',
    '3.734,3.178,CX0_cfd,-,0.19175949,,,,,,not_converged,"part of CX0, not compared"',
    '3.734,3.178,CX0_empirical,-,0.094234286,,,,,,not_converged,"part of CX0, not compared"',
]


def fixture_run(tmp_path, form):
    """The fixture of one form ('raw' or 'combined') as a run directory; returns its cfd_cases.csv."""
    d = tmp_path / form
    d.mkdir()
    shutil.copy(FIXTURE / f"cfd_cases_{form}.csv", d / "cfd_cases.csv")
    for name in ("cfd_report.json", "aero_table.json"):
        shutil.copy(FIXTURE / name, d / name)
    return d / "cfd_cases.csv"


def primary_lines(path):
    """The data lines of a written evaluation CSV without its comment lines and column header, cut to the protocol columns."""
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerows(r[: len(ev.COLUMNS)] for r in list(csv.reader(line for line in open(path) if not line.startswith("#")))[1:])
    return out.getvalue().splitlines()


@pytest.mark.parametrize("form", ["raw", "combined"])
def test_the_scored_rows_of_a_mirror_run_come_out_string_for_string_from_either_form(tmp_path, form):
    src = ev.open_source(fixture_run(tmp_path, form), P, NO_OPTIONS)
    ev.write_csv(tmp_path / "o.csv", "# t", ev.evaluate_groups(P, src, [2.375, 3.734]))
    assert primary_lines(tmp_path / "o.csv") == PINNED


def test_the_input_form_is_read_from_the_rows_and_named(tmp_path):
    raw = ev.open_source(fixture_run(tmp_path, "raw"), P, NO_OPTIONS)
    comb = ev.open_source(fixture_run(tmp_path, "combined"), P, NO_OPTIONS)
    assert (raw.form, comb.form) == ("mirror_raw", "combined")
    assert any("raw cases of both signs of the angle without combined rows" in n for n in raw.notes)
    assert any("odd / even rows of the run (status combined)" in n for n in comb.notes)
    # a report that says otherwise is noted, the rows decide
    report = tmp_path / "raw" / "cfd_report.json"
    rep = json.load(open(report))
    rep["alpha_mode"] = "single"
    report.write_text(json.dumps(rep))
    again = ev.open_source(tmp_path / "raw" / "cfd_cases.csv", P, NO_OPTIONS)
    assert again.form == "mirror_raw" and any("report says alpha_mode single" in n for n in again.notes)
    # cases at positive angles only
    one = ev.CfdCasesSource(write_cases(tmp_path / "one", single_rows(), {"alpha_mode": "single"}), P)
    assert one.form == "one_sided" and any("positive angles only" in n for n in one.notes)
    rep["alpha_mode"] = "mirror"
    mirror_say = write_cases(tmp_path / "say", single_rows(), rep)
    assert any("no case at a negative angle" in n for n in ev.CfdCasesSource(mirror_say, P).notes)


def test_the_header_of_the_output_names_the_form_read(tmp_path, capsys):
    out = tmp_path / "eval.csv"
    assert run_cli(fixture_run(tmp_path, "raw"), "--out", out) == 0
    assert "raw cases of both signs of the angle without combined rows" in out.read_text().splitlines()[0]
    assert "raw cases of both signs of the angle" in capsys.readouterr().out
    assert [ln for ln in primary_lines(out) if ln.startswith(("2.375,", "3.734,"))] == PINNED


def test_raw_and_combined_forms_give_identical_angles(tmp_path):
    raw = ev.open_source(fixture_run(tmp_path, "raw"), P, NO_OPTIONS)
    comb = ev.open_source(fixture_run(tmp_path, "combined"), P, NO_OPTIONS)
    for m in (2.375, 3.734):
        a, b = raw.data(m).angles, comb.data(m).angles
        assert [(x.alpha_deg, x.cn, x.cm, x.ca, x.flags, x.detail) for x in a] == [(x.alpha_deg, x.cn, x.cm, x.ca, x.flags, x.detail) for x in b]
        assert [x.alpha_deg for x in a] == [1.0, 2.0, 4.0]


def test_the_odd_part_of_the_raw_cases_gives_the_slope_the_product_reports(tmp_path):
    """cfd_report.json carries cna_pitch, the tangent of the odd cubic through the odd CN at 1 and 2 deg that the product forms itself."""
    src = ev.open_source(fixture_run(tmp_path, "raw"), P, NO_OPTIONS)
    rep = json.load(open(tmp_path / "raw" / "cfd_report.json"))
    assert len(rep["diagnostics"]) == 2
    for d in rep["diagnostics"]:
        two = [a for a in src.data(d["mach"]).angles if a.alpha_deg in (1.0, 2.0)]
        x = np.radians([a.alpha_deg for a in two])
        tangent = np.linalg.lstsq(np.column_stack([x, x**3]), [a.cn / src.k for a in two], rcond=None)[0][0]
        assert tangent == pytest.approx(d["cna_pitch"], rel=3e-5)


def hand_rows(status=None, drop=()):
    """Raw mirror rows of Mach 2.375 with a known odd part: CN odd 0.29 and 0.61, nose moment odd 0.0715 and 0.15, CA even 0.23 and 0.25 at 2 and
    4 deg, on a common offset (CN 0.01, nose moment 0.001) that the odd part removes. `drop` lists the angles whose case failed."""
    status = status or {}
    rows = [case_row(mach=2.375, alpha_deg=0, status=status.get(0, "converged"), cn_raw=0.01, ca_cfd=0.2, nose_moment_raw=0.001)]
    for a, cn, mom, ca_odd, ca_diff in ((2, 0.29, 0.0715, 0.23, 0.01), (4, 0.61, 0.15, 0.25, 0.01)):
        for sgn in (1, -1):
            if sgn * a in drop:
                rows.append(case_row(mach=2.375, alpha_deg=sgn * a, status="failed", iterations=0))
            else:
                rows.append(case_row(mach=2.375, alpha_deg=sgn * a, status=status.get(sgn * a, "converged"), cn_raw=sgn * cn + 0.01,
                                     ca_cfd=ca_odd + sgn * ca_diff, nose_moment_raw=sgn * mom + 0.001))
    return rows


def test_odd_and_even_parts_of_the_raw_cases_by_hand(tmp_path):
    src = ev.CfdCasesSource(write_cases(tmp_path, hand_rows(), {"alpha_mode": "mirror"}), P)
    two, four = src.data(2.375).angles
    # CN odd = (0.30 - (-0.28)) / 2; nose moment odd = (0.0725 - (-0.0705)) / 2 = 0.0715; Cm = -(M - CN 0.165 m) / 0.030 m; xcp = M / CN
    assert (two.alpha_deg, two.cn, two.ca) == (2.0, pytest.approx(0.29), pytest.approx(0.23))
    assert two.cm == pytest.approx(-(0.0715 - 0.29 * 0.165) / 0.030, abs=1e-12)
    assert XREF - two.cm * D / two.cn == pytest.approx(0.0715 / 0.29, abs=1e-12)
    assert (four.cn, four.ca) == (pytest.approx(0.61), pytest.approx(0.25))
    assert XREF - four.cm * D / four.cn == pytest.approx(0.15 / 0.61, abs=1e-12)
    assert two.flags == () and two.detail == ""


def test_the_odd_part_is_rounded_to_the_digits_the_product_prints(tmp_path):
    rows = [case_row(mach=2.375, alpha_deg=0, status="converged", cn_raw=0.0, ca_cfd=0.2, nose_moment_raw=0.0)]
    rows += [case_row(mach=2.375, alpha_deg=2, status="converged", cn_raw=0.123456789012, ca_cfd=0.2, nose_moment_raw=0.01),
             case_row(mach=2.375, alpha_deg=-2, status="converged", cn_raw=-0.1, ca_cfd=0.2, nose_moment_raw=-0.01)]
    angle = ev.CfdCasesSource(write_cases(tmp_path, rows, {"alpha_mode": "mirror"}), P).data(2.375).angles[0]
    assert angle.cn == 0.111728395          # (0.123456789012 + 0.1) / 2 = 0.111728394506, printed with 9 significant digits


def test_a_mirror_point_is_valid_only_if_both_signs_are_converged(tmp_path):
    for sign in (1, -1):
        for label, status, verdict in (("accepted", "accepted", ""), ("unconverged", "unconverged", ""), ("stalled", "converged", "stalled")):
            rows = hand_rows({sign * 2: status})
            for r in rows:
                if float(r[1]) == sign * 2:
                    r[CASE_COLS.index("rans_verdict")] = verdict
            src = ev.CfdCasesSource(write_cases(tmp_path / f"{sign}{label}", rows, {"alpha_mode": "mirror"}), P)
            got = by_key(ev.evaluate_groups(P, src, [2.375]))
            assert "not_converged" in got[(2.375, "CNa")].flags and got[(2.375, "CNa")].within_1pct == "invalid", (sign, label)
            assert f"at alpha {sign * 2}" in got[(2.375, "CNa")].detail
    ok = by_key(ev.evaluate_groups(P, ev.CfdCasesSource(write_cases(tmp_path / "ok", hand_rows(), {"alpha_mode": "mirror"}), P), [2.375]))
    assert "not_converged" not in ok[(2.375, "CNa")].flags and ok[(2.375, "CNa")].within_1pct != "invalid"


def test_a_missing_partner_is_replaced_by_the_zero_angle_offset_as_the_product_does(tmp_path):
    for dropped, kept in ((4, -4), (-4, 4)):
        src = ev.CfdCasesSource(write_cases(tmp_path / f"d{dropped}", hand_rows(drop=(dropped,)), {"alpha_mode": "mirror"}), P)
        angle = src.data(2.375).angles[1]
        # kept +4: CN = 0.61 + 0.01 - 0.01 (the alpha = 0 offset); kept -4: CN = 0.01 - (-0.61 + 0.01); the same for the moment
        assert angle.alpha_deg == 4.0 and angle.cn == pytest.approx(0.61) and XREF - angle.cm * D / angle.cn == pytest.approx(0.15 / 0.61, abs=1e-12)
        assert angle.ca == pytest.approx(0.25 + (0.01 if kept == 4 else -0.01))     # the CA of the case that has a value
        assert "not_converged" in angle.flags and f"failed at alpha {dropped}" in angle.detail
        assert f"no value at alpha {dropped}: the alpha {kept} case is corrected by the alpha = 0 offset" in angle.detail
    # neither sign has a value: no point
    both = ev.CfdCasesSource(write_cases(tmp_path / "both", hand_rows(drop=(4, -4)), {"alpha_mode": "mirror"}), P)
    assert [a.alpha_deg for a in both.data(2.375).angles] == [2.0] and "no value at alpha 4" in " ".join(both.data(2.375).notes)
