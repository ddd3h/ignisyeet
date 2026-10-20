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


def taken(src, machs=(2.375, 3.734)):
    """The input path taken for each angle at each Mach number, after the Mach numbers were evaluated."""
    ev.evaluate_groups(P, src, list(machs))
    return {m: {k: sorted(v) for k, v in src.paths[m].items()} for m in machs}


def test_the_input_form_is_decided_per_mach_from_the_path_taken_and_named(tmp_path):
    raw = ev.open_source(fixture_run(tmp_path, "raw"), P, NO_OPTIONS)
    comb = ev.open_source(fixture_run(tmp_path, "combined"), P, NO_OPTIONS)
    assert raw.paths == {} and not any("input form read" in n for n in raw.header_notes())          # nothing is read before the data is asked for
    assert taken(raw) == {m: {"mirror_raw": [1.0, 2.0, 4.0]} for m in (2.375, 3.734)}
    assert taken(comb) == {m: {"combined": [1.0, 2.0, 4.0]} for m in (2.375, 3.734)}
    assert any("input form read at Mach 2.375, 3.734: the raw cases of both signs of the angle" in n for n in raw.header_notes())
    assert any("input form read at Mach 2.375, 3.734: the odd / even rows of the run (status combined)" in n for n in comb.header_notes())
    assert not any("raw cases of both signs" in n for n in comb.header_notes())
    # the file summary is a count: 14 raw cases at 7 angles per Mach, 6 combined rows, 6 cases at a negative angle
    assert any("the file has 20 rows near the group Mach numbers: 6 combined rows and 6 cases at a negative angle" in n for n in comb.header_notes())
    assert any("the file has 14 rows near the group Mach numbers: 0 combined rows and 6 cases at a negative angle" in n for n in raw.header_notes())
    # a report that says otherwise is noted, the rows decide
    report = tmp_path / "raw" / "cfd_report.json"
    rep = json.load(open(report))
    rep["alpha_mode"] = "single"
    report.write_text(json.dumps(rep))
    again = ev.open_source(tmp_path / "raw" / "cfd_cases.csv", P, NO_OPTIONS)
    taken(again)
    assert any("report says alpha_mode single, the rows read are those of a mirror run" in n for n in again.header_notes())


def test_a_single_mode_input_with_a_negative_angle_case_is_not_read_as_a_mirror_run(tmp_path):
    """Single mode with an angle sweep that has a -alpha case: cn and nose_moment hold the values the table uses, the case at -2 deg is not used."""
    rows = [case_row(mach=2.375, alpha_deg=0, status="converged", cn_raw=0.0, cn=0.0, ca_cfd=0.2, nose_moment_raw=0.0, nose_moment=0.0)]
    for a in (-2, 2, 4):
        c = 12.0 * math.radians(a)
        rows.append(case_row(mach=2.375, alpha_deg=a, status="converged", cn_raw=c, cn=c, ca_cfd=0.2, nose_moment_raw=XREF * c + 30 * math.radians(a) * D,
                             nose_moment=XREF * c + 30 * math.radians(a) * D))
    src = ev.CfdCasesSource(write_cases(tmp_path, rows, {"alpha_mode": "single"}), P)
    got = by_key(ev.evaluate_groups(P, src, [2.375]))
    assert src.paths == {2.375: {"case_columns": {2.0, 4.0}}}
    notes = " | ".join(src.header_notes())
    assert "input form read at Mach 2.375: the cn and nose_moment columns of the cases" in notes and "mirror" not in notes.replace("alpha_mode", "")
    assert got[(2.375, "CNa")].model == pytest.approx(12.0) and got[(2.375, "Cma")].model == pytest.approx(-30.0)


def test_the_form_follows_the_path_when_only_some_mach_numbers_have_combined_rows(tmp_path):
    d = tmp_path / "mixed"
    d.mkdir()
    lines = (FIXTURE / "cfd_cases_combined.csv").read_text().splitlines()
    (d / "cfd_cases.csv").write_text("\n".join(ln for ln in lines if not (ln.startswith("3.734,") and ",combined," in ln)) + "\n")
    for name in ("cfd_report.json", "aero_table.json"):
        shutil.copy(FIXTURE / name, d / name)
    src = ev.open_source(d / "cfd_cases.csv", P, NO_OPTIONS)
    assert taken(src) == {2.375: {"combined": [1.0, 2.0, 4.0]}, 3.734: {"mirror_raw": [1.0, 2.0, 4.0]}}
    notes = src.header_notes()
    assert any("input form read at Mach 2.375: the odd / even rows" in n for n in notes) and any("input form read at Mach 3.734: the raw cases of both signs" in n for n in notes)
    ev.write_csv(tmp_path / "o.csv", "# t", ev.evaluate_groups(P, src, [2.375, 3.734]))
    assert primary_lines(tmp_path / "o.csv") == PINNED                  # both paths give the same scored rows
    # a report that says alpha_mode mirror for cases at positive angles only is noted
    one_sided = [case_row(mach=1.293, alpha_deg=a, status="converged", cn=12.0 * math.radians(a), cn_raw=12.0 * math.radians(a), ca_cfd=0.2,
                          nose_moment=XREF * 12.0 * math.radians(a), nose_moment_raw=XREF * 12.0 * math.radians(a)) for a in (0, 2, 4)]
    one = ev.CfdCasesSource(write_cases(tmp_path / "say", one_sided, {"alpha_mode": "mirror"}), P)
    ev.evaluate_groups(P, one, [1.293])
    assert one.paths == {1.293: {"case_columns": {2.0, 4.0}}}
    assert any("alpha_mode mirror, but no combined row and no case of both signs" in n for n in one.header_notes())


def test_the_header_of_the_output_names_the_form_read(tmp_path, capsys):
    out = tmp_path / "eval.csv"
    assert run_cli(fixture_run(tmp_path, "raw"), "--out", out) == 0
    assert "input form read at Mach 2.375, 3.734: the raw cases of both signs of the angle" in out.read_text().splitlines()[0]
    assert "input form read at Mach 2.375, 3.734: the raw cases of both signs of the angle" in capsys.readouterr().out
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
        assert f"no value at alpha {dropped}; the alpha {kept} case alone is corrected by the alpha = 0 offset" in angle.detail
    # neither sign has a value: no point
    both = ev.CfdCasesSource(write_cases(tmp_path / "both", hand_rows(drop=(4, -4)), {"alpha_mode": "mirror"}), P)
    assert [a.alpha_deg for a in both.data(2.375).angles] == [2.0] and "no value at alpha 4" in " ".join(both.data(2.375).notes)


def without_rows(rows, *alphas):
    """The rows without the cases at the given angles: cases that were never run, not failed ones."""
    return [r for r in rows if float(r[1]) not in alphas]


def test_an_absent_partner_is_a_missing_case_and_the_point_is_not_converged(tmp_path):
    for absent, kept in ((-4, 4), (4, -4)):
        src = ev.CfdCasesSource(write_cases(tmp_path / f"a{absent}", without_rows(hand_rows(), absent), {"alpha_mode": "mirror"}), P)
        angle = src.data(2.375).angles[1]
        assert angle.alpha_deg == 4.0 and angle.cn == pytest.approx(0.61)                   # the offset of the alpha = 0 case (0.01) is removed
        assert "not_converged" in angle.flags and f"no case at alpha {absent}" in angle.detail
        assert f"the alpha {kept} case alone is corrected by the alpha = 0 offset" in angle.detail
        got = by_key(ev.evaluate_groups(P, src, [2.375]))
        assert all(got[(2.375, q)].within_1pct == "invalid" and "not_converged" in got[(2.375, q)].flags for q in ("CNa", "Cma", "xcp"))
        assert f"no case at alpha {absent}" in got[(2.375, "CNa")].detail
        assert [a.alpha_deg for a in src.data(2.375).angles] == [2.0, 4.0] and src.data(2.375).angles[0].flags == ()       # the 2 deg point is intact


def test_without_an_alpha_zero_value_the_lone_case_is_not_claimed_to_be_corrected(tmp_path):
    no_zero = without_rows(hand_rows(), 0, -4)
    for label, rows in (("absent", no_zero), ("failed", [case_row(mach=2.375, alpha_deg=0, status="failed", iterations=0)] + no_zero)):
        src = ev.CfdCasesSource(write_cases(tmp_path / label, rows, {"alpha_mode": "mirror"}), P)
        angle = next(a for a in src.data(2.375).angles if a.alpha_deg == 4.0)
        assert angle.cn == pytest.approx(0.62) and angle.ca == pytest.approx(0.26)         # the raw values of the +4 deg case: no offset removed
        assert "used without an offset correction (no alpha = 0 value)" in angle.detail and "corrected by the alpha = 0 offset" not in angle.detail
        assert "not_converged" in angle.flags and "no case at alpha -4" in angle.detail


def test_a_partner_without_a_row_and_a_partner_that_failed_both_mark_the_point(tmp_path):
    failed = ev.CfdCasesSource(write_cases(tmp_path / "f", hand_rows(drop=(-4,)), {"alpha_mode": "mirror"}), P).data(2.375).angles[1]
    absent = ev.CfdCasesSource(write_cases(tmp_path / "a", without_rows(hand_rows(), -4), {"alpha_mode": "mirror"}), P).data(2.375).angles[1]
    assert "not_converged" in failed.flags and "not_converged" in absent.flags
    assert "failed at alpha -4" in failed.detail and "no case at alpha -4" in absent.detail and "no case at" not in failed.detail
    assert (failed.cn, failed.cm, failed.ca) == (absent.cn, absent.cm, absent.ca)


# ---- information-only columns ----------------------------------------------------------------------------------------

RULES = ev.load_info_rules()
FITS = ev.load_single_fits(P, RULES)
N_INFO = len(ev.INFO_COLUMNS)


def info_for(source, machs, proto=P, numerical=None):
    """(protocol rows, information cells) of a source for the given group Mach numbers."""
    node_of = ev.match_machs(proto, source)
    rows = ev.evaluate_groups(proto, source, machs, node_of)
    return rows, ev.information_pass(proto, RULES, FITS, source, machs, node_of, rows, numerical)


def cubic_table(d, machs=DEV, alphas=(2.0, 4.0), a_n=9.5, b_n=-60.0, a_m=-20.0, b_m=100.0):
    """A table whose CN and Cm (about 5.50 cal) are the exact odd cubics a alpha + b alpha^3 (alpha in rad)."""
    return write_table(d, machs, alphas, lambda m, x: a_n * x + b_n * x**3, lambda m, x: a_m * x + b_m * x**3, lambda m: 0.4)


def test_information_rules_hold_the_decided_values():
    assert (RULES["amplitude"]["lo_factor"], RULES["amplitude"]["hi_factor"]) == (0.7, 1.4)
    st = RULES["status"]
    assert (st["pe_expansion_factor"], st["tolerance_pct"], st["xcp_tolerance_fraction"], st["max_uncertainty_fraction_of_tolerance"]) == (2.9652, 1.0, 0.01, 0.5)
    assert "pe_to_95_factor" not in st and st["pe_expansion_factor"] == pytest.approx(2 / 0.6745, abs=1e-4)          # 2 sigma of a PE of 0.6745 sigma
    assert "2 sigma, 95.45 % coverage" in st["pe_meaning"] and "does not define its probable error" in st["pe_meaning"]
    assert st["printed_zero_pe_pct"] == 0.5 and "a printed 1 enters as 1 %" in st["printed_value_asymmetry"]
    assert st["values"] == ["pass", "fail", "not_demonstrated"] and st["xcp_propagation"] == "worst_case"
    assert RULES["single_fits"]["min_fitted_shots"] == 2 and RULES["single_fits"]["group_machs"] == [2.375, 2.718, 3.147, 3.734, 4.3]
    assert P["version"] == "1.1.0" and not any("info" in k for k in json.load(open(ev.PROTOCOL)))      # the protocol itself is untouched


# Table VIII (DREV-TM-9703, PDF p. 44-47), CNa of the 25 single fits: (shot, Mach, CNa, probable error [%], held fixed), read from the page images
SINGLE_FITS = [
    ("DA95022010", "1.056", "18.73", "7", "0"), ("DA95022219", "1.058", "18.02", "3", "0"), ("DA95022230", "1.116", "18.50", "", "1"),
    ("DA95030613", "1.254", "18.81", "5", "0"), ("DA95022009", "1.332", "16.29", "7", "0"), ("DA95030622", "1.377", "16.37", "3", "0"),
    ("DA95021318", "1.799", "11.29", "7", "0"), ("DA95021529", "1.846", "11.80", "", "1"), ("DA95021308", "1.850", "11.80", "", "1"),
    ("DA95021328", "2.348", "10.37", "10", "0"), ("DA95020907", "2.364", "10.17", "6", "0"), ("DA95021317", "2.414", "9.92", "3", "0"),
    ("DA95020927", "2.663", "8.95", "4", "0"), ("DA95020906", "2.741", "8.92", "3", "0"), ("DA95020916", "2.749", "9.00", "", "1"),
    ("DA95030603", "2.969", "8.00", "", "1"), ("DA95022205", "2.970", "8.72", "3", "0"), ("DA95022215", "3.312", "8.41", "2", "0"),
    ("DA95022726", "3.338", "8.19", "6", "0"), ("DA95022702", "3.682", "8.13", "1", "0"), ("DA95030121", "3.745", "8.45", "1", "0"),
    ("DA95022712", "3.775", "7.92", "1", "0"), ("DA95031523", "4.127", "7.65", "2", "0"), ("DA95030101", "4.425", "8.97", "1", "0"),
    ("DA95030111", "4.473", "7.76", "1", "0"),
]


def test_single_fits_file_holds_the_table_viii_values_row_by_row():
    rows = read_out(ev.HERE / "single_fits.csv")
    assert len(rows) == len(SINGLE_FITS) == 25
    for got, want in zip(rows, SINGLE_FITS):
        assert (got["shot"], got["mach"], got["cna"], got["probable_error_pct"], got["held_fixed"]) == want, want[0]


def test_single_fits_file_is_complete_and_consistent_with_the_protocol():
    rows = read_out(ev.HERE / "single_fits.csv")
    assert len(rows) == 25 and len({r["shot"] for r in rows}) == 25
    assert {r["pdf_page"] for r in rows} == {"44", "45", "46", "47"} and {r["table"] for r in rows} == {"VIII"}
    assert {int(r["cant_deg"]) for r in rows} == {0, 2, 4}
    held = sorted(r["shot"] for r in rows if r["held_fixed"] == "1")
    assert held == sorted(["DA95022230", "DA95021529", "DA95021308", "DA95020916", "DA95030603"])
    assert all((r["probable_error_pct"] == "") == (r["held_fixed"] == "1") for r in rows)       # a held CNa has no probable error
    for g in P["groups"]:
        mine = [r for r in rows if r["group_mach"] and float(r["group_mach"]) == g["mach"]]
        assert sorted(r["shot"] for r in mine) == sorted(g["shots"])
        # the group Mach number of Table IX is the mean of the shot Mach numbers (to the rounding of the printed values)
        assert sum(float(r["mach"]) for r in mine) / len(mine) == pytest.approx(g["mach"], abs=5e-4)
    assert [r["shot"] for r in rows if not r["group_mach"]] == ["DA95030622", "DA95030101"]
    # three values the report prints (PDF p. 45): the three fitted CNa of Mach 2.375
    assert [r["cna"] for r in rows if r["group_mach"] == "2.375"] == ["10.37", "10.17", "9.92"]
    assert ev.load_single_fits(P, RULES).keys() == set(ALL)


def test_a_single_fits_file_with_other_shots_than_the_protocol_is_refused(tmp_path):
    bad = tmp_path / "single_fits.csv"
    bad.write_text((ev.HERE / "single_fits.csv").read_text().replace("DA95021328", "DA95029999"))
    with pytest.raises(ev.Refused):
        ev.load_single_fits(P, RULES, bad)


def test_single_fit_mean_excludes_the_held_fixed_values():
    fits = {2.375: [{"shot": "a", "mach": 2.3, "cna": 10.0, "held": False}, {"shot": "b", "mach": 2.4, "cna": 12.0, "held": False},
                    {"shot": "c", "mach": 2.5, "cna": 20.0, "held": True}]}
    got, why = ev.single_fit_mean(RULES, fits, 2.375)
    assert (got["mean"], got["n"], got["held"], got["mach"], why) == (11.0, 2, 1, pytest.approx(2.35), "")          # 20.0 is not in the mean
    fits[2.375][0]["held"] = True                                    # one fitted shot left: no mean
    got, why = ev.single_fit_mean(RULES, fits, 2.375)
    assert got is None and "1 fitted single fit(s)" in why
    assert ev.single_fit_mean(RULES, {}, 2.375)[0] is None
    # the report's numbers (PDF p. 45, 46): M 2.375 three fitted shots, M 2.718 two fitted and one held, M 3.147 three fitted and one held
    assert ev.single_fit_mean(RULES, FITS, 2.375)[0]["mean"] == pytest.approx((10.37 + 10.17 + 9.92) / 3)
    m2718 = ev.single_fit_mean(RULES, FITS, 2.718)[0]
    assert m2718["mean"] == pytest.approx((8.95 + 8.92) / 2) and (m2718["n"], m2718["held"]) == (2, 1)
    m3147 = ev.single_fit_mean(RULES, FITS, 3.147)[0]
    assert m3147["mean"] == pytest.approx((8.72 + 8.41 + 8.19) / 3) and (m3147["n"], m3147["held"]) == (3, 1)
    got, why = ev.single_fit_mean(RULES, FITS, 1.832)
    assert got is None and "1 fitted single fit(s)" in why                # one fitted single fit only (11.29)
    # Mach 1.077 and 1.293 have two fitted single fits each, but no single-fit reference is defined for them: the reason is a physical one
    for mach in (1.077, 1.293):
        got, why = ev.single_fit_mean(RULES, FITS, mach)
        assert got is None and why == "no mean: " + RULES["single_fits"]["not_defined_reasons"][f"{mach:g}"]
    assert "group Mach number 1.077 is held up by the held-fixed shot at M 1.116" in ev.single_fit_mean(RULES, FITS, 1.077)[1]
    assert "span M 1.254 to 1.332 with CNa 18.81 and 16.29, a 14 % spread" in ev.single_fit_mean(RULES, FITS, 1.293)[1]
    # a group that is neither listed nor given a reason gets the plain statement
    bare = {"single_fits": dict(RULES["single_fits"], not_defined_reasons={"x": "y"})}
    assert ev.single_fit_mean(bare, FITS, 1.293)[1] == "no mean: no single-fit reference is defined for this group (info_rules.json)"
    wide = {"single_fits": dict(RULES["single_fits"], group_machs=[1.077])}
    assert ev.single_fit_mean(wide, FITS, 1.077)[0]["mean"] == pytest.approx((18.73 + 18.02) / 2)    # 18.50 is held: not in the mean


def test_a_dev_group_without_a_defined_single_fit_reference_prints_n_a(tmp_path, capsys):
    out = tmp_path / "eval.csv"
    assert run_cli(cubic_table(tmp_path / "t"), "--out", out) == 0
    shown = capsys.readouterr().out
    cna = {r["mach"]: r for r in csv.DictReader(l for l in open(out) if not l.startswith("#")) if r["coefficient"] == "CNa"}
    assert cna["1.293"]["info_single_mean"] == "" and "the two fitted single fits span M 1.254 to 1.332" in cna["1.293"]["info_notes"]
    assert cna["2.375"]["info_single_mean"] != "" and cna["3.734"]["info_single_mean"] != ""
    assert "Mach 1.293: no mean: the two fitted single fits span M 1.254 to 1.332 with CNa 18.81 and 16.29, a 14 % spread" in shown
    assert "defined for the groups 2.375, 2.718, 3.147, 3.734, 4.3" in shown and "defined for the groups 2.375, 2.718, 3.147, 3.734, 4.3" in out.read_text()


def test_cna_against_the_single_fit_mean_by_hand(tmp_path):
    t = cubic_table(tmp_path)
    rows, info = info_for(ev.AeroTableSource(t, P), [2.375])
    s = info[(2.375, "CNa")].single
    mean = (10.37 + 10.17 + 9.92) / 3
    model = 9.5 - 60 * math.radians(1.0) ** 2              # CN / alpha at alpha_eff = 1 deg of the exact cubic
    assert s["mean"] == pytest.approx(mean) and s["n"] == 3 and s["mach"] == pytest.approx((2.348 + 2.364 + 2.414) / 3)
    assert s["error_pct"] == pytest.approx(100 * (model - mean) / mean)
    assert by_key(rows)[(2.375, "CNa")].model == pytest.approx(model, abs=1e-12)
    assert info[(2.375, "Cma")].single is None and info[(2.375, "xcp")].single is None


def test_amplitude_dependence_by_hand(tmp_path):
    t = cubic_table(tmp_path, machs=[2.375, 3.734])
    rows, info = info_for(ev.AeroTableSource(t, P), [2.375, 3.734])
    rad = math.radians
    for mach, ae in ((2.375, 1.0), (3.734, 3.178)):
        g = P["_groups"][mach]["measured"]
        for q, a, b in (("CNa", 9.5, -60.0), ("Cma", -20.0, 100.0)):
            ref = lambda alpha: g["CNa"]["value"] if q == "CNa" else g["Cma"]["value"] + g["Cma3"]["value"] * math.sin(rad(alpha)) ** 2   # noqa: E731
            amp = info[(mach, q)].amp
            expect = {"a0": 0.0, "lo": 0.7 * ae, "hi": 1.4 * ae}
            for label, alpha in expect.items():
                if alpha > 4.0:
                    assert label not in amp and label == "hi" and mach == 3.734          # 1.4 x 3.178 = 4.449 deg is above the largest computed angle
                    continue
                value = a + b * rad(alpha) ** 2                                         # the secant of the exact cubic; the tangent at alpha = 0
                assert amp[label][0] == pytest.approx(value, abs=1e-10)
                assert amp[label][1] == pytest.approx(100 * (value - ref(alpha)) / abs(ref(alpha)), abs=1e-9)
            # the primary value is the same cubic at alpha_eff
            assert by_key(rows)[(mach, q)].model == pytest.approx(a + b * rad(ae) ** 2, abs=1e-10)
    assert any("not extrapolated" in n for n in info[(3.734, "CNa")].notes) and not info[(2.375, "CNa")].notes
    # where Cma3 is fitted the tangent is compared with the printed Cma (-9.533), not with Cma + Cma3 sin^2(alpha_eff)
    assert info[(3.734, "Cma")].amp["a0"][1] == pytest.approx(100 * (-20.0 + 9.533) / 9.533, abs=1e-9)


def test_one_computed_angle_gives_no_amplitude_dependence(tmp_path):
    rows, info = info_for(ev.AeroTableSource(cubic_table(tmp_path, machs=[2.375], alphas=(2.0,)), P), [2.375])
    assert info[(2.375, "CNa")].amp == {} and any("fewer than two computed angles" in n for n in info[(2.375, "CNa")].notes)
    assert info[(2.375, "xcp")].xcp_u is not None                   # the measured xcp uncertainty does not need the model


def test_amplitude_band_is_not_extrapolated_beyond_the_largest_computed_angle(tmp_path):
    # angles up to 1.2 deg only: alpha_eff = 1.0 gives 1.4 deg and 0.7 deg; the largest computed angle is 1.2 deg
    rows, info = info_for(ev.AeroTableSource(cubic_table(tmp_path, machs=[2.375], alphas=(0.5, 1.2)), P), [2.375])
    amp = info[(2.375, "CNa")].amp
    assert set(amp) == {"a0", "lo"} and amp["lo"][0] == pytest.approx(9.5 - 60 * math.radians(0.7) ** 2, abs=1e-8)


def test_xcp_uncertainty_worst_case_bound():
    a, b, pa, pb = 18.27, -50.968, 3.0, 2.0
    ua, ub = abs(a) * pa / 100, abs(b) * pb / 100
    indep, worst = ev.xcp_uncertainty(a, b, pa, pb)

    def u2(cov):
        return ub**2 / a**2 + b**2 * ua**2 / a**4 - 2 * b / a**3 * cov

    assert indep == pytest.approx(math.sqrt(u2(0.0)), rel=1e-14)
    assert worst == pytest.approx(ub / abs(a) + abs(b) * ua / a**2, rel=1e-14)
    # the bound is the maximum of u_x over the covariances |Cov| <= u_A u_B, reached at the extreme correlation
    scan = [math.sqrt(u2(c)) for c in np.linspace(-ua * ub, ua * ub, 2001)]
    assert max(scan) == pytest.approx(worst, rel=1e-12) and min(scan) < indep < worst
    # A positive, B negative: the covariance that raises u_x is positive
    assert math.sqrt(u2(ua * ub)) == pytest.approx(worst, rel=1e-12)
    # without a probable error of Cma there is no covariance term
    i0, w0 = ev.xcp_uncertainty(a, b, pa, 0.0)
    assert i0 == pytest.approx(w0) == pytest.approx(abs(b) * ua / a**2)
    assert ev.xcp_uncertainty(a, b, 0.0, 0.0) == (0.0, 0.0)


def test_xcp_uncertainty_columns_tie_to_the_primary_probable_error(tmp_path):
    rows, info = info_for(ev.AeroTableSource(exact_table(tmp_path, machs=ALL), P), ALL)
    by = by_key(rows)
    for m in ALL:
        r, u = by[(m, "xcp")], info[(m, "xcp")].xcp_u
        arm = abs(r.measured - 5.50)
        assert u[2] == pytest.approx(arm) and arm == pytest.approx(abs(measured(m)["Cma"] / measured(m)["CNa"]))
        assert 100 * u[0] / abs(r.measured) == pytest.approx(r.pe_pct, rel=1e-12)           # the independent value is the primary propagated PE
        assert u[1] >= u[0] - 1e-15 and u[3] >= u[1] - 1e-15                                  # worst case >= independent; 0 -> 0.5 % raises it
    # printed 0 for Cma: no covariance term at the printed level, so the worst case equals the independent value
    assert info[(2.375, "xcp")].xcp_u[0] == pytest.approx(info[(2.375, "xcp")].xcp_u[1], rel=1e-14)
    # M 2.375: CNa 10.52 (PE 2 %), Cma -18.904: arm 1.7969 cal; u = |B| u_A / A^2 = 18.904 x 0.2104 / 10.52^2 = 0.035940 cal = 2 % of the arm
    u = info[(2.375, "xcp")].xcp_u
    assert u[0] == pytest.approx(18.904 * 0.2104 / 10.52**2, rel=1e-12) and 100 * u[0] / u[2] == pytest.approx(2.0, rel=1e-12)
    # with the printed 0 of Cma taken as 0.5 %: u_B = 0.09452, worst = u_B / A + |B| u_A / A^2
    assert u[3] == pytest.approx(0.09452 / 10.52 + 18.904 * 0.2104 / 10.52**2, rel=1e-12)


def test_acceptance_status_rule():
    st = ev.acceptance_status
    assert st(0.2, 1.0, 0.3, 0.2, True)[0] == "pass"                            # 0.2 + hypot(0.3, 0.2) = 0.56 <= 1, U = 0.36 <= 0.5
    assert st(0.8, 1.0, 0.3, 0.2, True)[0] == "fail"                            # 0.8 + 0.36 > 1
    assert st(-0.8, 1.0, 0.3, 0.2, True)[0] == "fail" and st(-0.2, 1.0, 0.3, 0.2, True)[0] == "pass"
    assert st(0.5, 1.0, 0.5, 0.0, True)[0] == "pass"                            # U = 0.5 is allowed, 0.5 + 0.5 = 1 is allowed
    assert st(0.0, 1.0, 0.5, 0.01, True)[0] == "not_demonstrated"               # U just above 0.5
    assert st(0.0, 1.0, 0.6, 0.0, True)[0] == "not_demonstrated"                # too large a measurement uncertainty
    assert st(0.0, 1.0, 0.1, 0.6, True)[0] == "not_demonstrated"                # too large a numerical uncertainty
    # an unknown uncertainty gives not_demonstrated even for a huge error and for a tiny one
    for err in (0.0, 20.0):
        assert st(err, 1.0, None, 0.1, True)[0] == "not_demonstrated" and "no probable error" in st(err, 1.0, None, 0.1, True)[1]
        assert st(err, 1.0, 0.1, None, True)[0] == "not_demonstrated" and "no numerical uncertainty" in st(err, 1.0, 0.1, None, True)[1]
    assert st(0.0, 1.0, 0.1, 0.1, False)[0] == "not_demonstrated" and "unconverged" in st(0.0, 1.0, 0.1, 0.1, False)[1]
    assert st(None, 1.0, 0.1, 0.1, False)[0] == "not_demonstrated"              # no model value, no error
    # xcp: the same rule in cal, tolerance 0.01 |xcp| = 0.0829 cal at Mach 1.293, U at most 0.04145
    assert st(0.03, 0.0829, 0.02, 0.01, True, unit=" cal")[0] == "pass"
    assert st(0.07, 0.0829, 0.02, 0.01, True, unit=" cal")[0] == "fail"
    assert st(0.0, 0.0829, 0.05, 0.0, True, unit=" cal")[0] == "not_demonstrated"


def test_no_status_is_pass_without_a_numerical_uncertainty(tmp_path):
    rows, info = info_for(ev.AeroTableSource(exact_table(tmp_path, machs=ALL), P), ALL)
    assert {i.status for i in info.values()} == {"not_demonstrated"} and len(info) == 4 * len(ALL)
    # the printed measurement uncertainty alone is too large at every group: CNa 1-4 % (x 2.9652), a printed 0 as 0.5 % (x 2.9652 = 1.48 %)
    assert "U 1.48 % > 0.5 %" in info[(1.293, "Cma")].reason and "no numerical uncertainty" in info[(1.293, "Cma")].reason
    assert "no probable error" in info[(2.375, "CX0")].reason and "no probable error" not in info[(1.293, "CX0")].reason
    assert "U 2.97 % > 0.5 %" in info[(3.734, "CNa")].reason            # 2.9652 x 1 %
    assert "cal >" in info[(1.293, "xcp")].reason and "0.0414 cal" in info[(1.293, "xcp")].reason         # limit = 0.5 x 0.01 x 8.2897


def test_pass_and_fail_are_reachable_with_small_uncertainties_and_a_numerical_one(tmp_path, monkeypatch):
    def small_pe(p):
        for g in p["groups"]:
            for q in ("CNa", "Cma", "CX0"):
                if g["measured"][q]["pe_pct"] is not None:
                    g["measured"][q]["pe_pct"] = 0.1

    P2 = edited_protocol(tmp_path, monkeypatch, small_pe)
    numerical = {(m, q): 0.2 for m in DEV for q in ("CNa", "Cma", "CX0")} | {(m, "xcp"): 0.01 for m in DEV}
    rows, info = info_for(ev.AeroTableSource(exact_table(tmp_path / "exact", machs=DEV), P2), DEV, P2, numerical)
    for m in DEV:
        for q in ("CNa", "Cma", "CX0", "xcp"):
            want = "not_demonstrated" if (q == "CX0" and m == 2.375) else "pass"            # CX0 of 2.375 has no probable error
            assert info[(m, q)].status == want, (m, q, info[(m, q)].reason)
    # U = hypot(2.9652 x 0.1, 0.2) = 0.358 %, |e| 0 + 0.358 <= 1: the reason says so
    assert info[(1.293, "CNa")].reason.startswith("|e| ") and info[(1.293, "CNa")].reason.endswith(" % + U 0.358 % <= 1 %")
    # a model 0.7 % high in CNa fails with this U (0.7 + 0.358 > 1) and passes without a numerical part (0.7 + 0.2965 <= 1)
    off = write_table(tmp_path / "off", DEV, (1.0, 2.0, 3.0, 4.0), lambda m, a: 1.007 * measured(m)["CNa"] * a, lambda m, a: measured(m)["Cma"] * a,
                      lambda m: measured(m)["CX0"])
    rows, info = info_for(ev.AeroTableSource(off, P2), DEV, P2, numerical)
    assert info[(1.293, "CNa")].status == "fail" and info[(1.293, "Cma")].status == "pass"
    rows, info = info_for(ev.AeroTableSource(off, P2), DEV, P2, {k: 0.0 for k in numerical})
    assert info[(1.293, "CNa")].status == "pass"


def test_a_case_that_is_not_converged_is_not_demonstrated_in_the_information_columns(tmp_path):
    src = ev.open_source(fixture_run(tmp_path, "raw"), P, NO_OPTIONS)
    rows, info = info_for(src, [2.375, 3.734])
    assert info[(3.734, "CNa")].status == "not_demonstrated" and "unconverged required case" in info[(3.734, "CNa")].reason
    assert "not_converged" in info[(3.734, "CNa")].notes and "not_converged" not in info[(2.375, "CNa")].notes
    assert "unconverged required case" not in info[(2.375, "CNa")].reason


def test_information_numbers_of_the_mirror_run(tmp_path):
    """The numbers of the information block of the fixture run (M 2.375 and 3.734 of the frozen RANS setting, mirror mode)."""
    rows, info = info_for(ev.open_source(fixture_run(tmp_path, "raw"), P, NO_OPTIONS), [2.375, 3.734])
    c = info[(2.375, "CNa")]
    assert c.amp["a0"][1] == pytest.approx(-9.07, abs=0.005) and c.single["mean"] == pytest.approx(10.1533, abs=5e-5)
    assert c.single["error_pct"] == pytest.approx(-5.68, abs=0.005) and c.amp["hi"][1] == pytest.approx(-8.87, abs=0.005)
    m = info[(3.734, "Cma")]
    assert m.amp["a0"][1] == pytest.approx(8.67, abs=0.005) and by_key(rows)[(3.734, "Cma")].error_pct == pytest.approx(9.52, abs=0.005)
    assert m.amp["a0"][1] - by_key(rows)[(3.734, "Cma")].error_pct == pytest.approx(-0.85, abs=0.005)       # tangent to tangent against the secant comparison
    assert "hi" not in m.amp and info[(3.734, "CNa")].single["mean"] == pytest.approx(8.1667, abs=5e-5)


def test_primary_rows_do_not_change_when_the_information_is_computed(tmp_path):
    import copy

    src = ev.open_source(fixture_run(tmp_path, "raw"), P, NO_OPTIONS)
    node_of = ev.match_machs(P, src)
    rows = ev.evaluate_groups(P, src, [2.375, 3.734], node_of)
    before = copy.deepcopy(rows)
    ev.information_pass(P, RULES, FITS, src, [2.375, 3.734], node_of, rows)
    assert rows == before
    # the same protocol rows without any information code in the way
    ev.write_csv(tmp_path / "plain.csv", "# t", rows)
    assert primary_lines(tmp_path / "plain.csv") == PINNED


def test_command_line_with_and_without_information_has_the_same_protocol_output(tmp_path, capsys):
    run = fixture_run(tmp_path, "raw")
    with_info, without = tmp_path / "with.csv", tmp_path / "without.csv"
    assert run_cli(run, "--out", with_info) == 0
    out_with = capsys.readouterr().out
    assert run_cli(run, "--out", without, "--no-info") == 0
    out_without = capsys.readouterr().out
    assert primary_lines(with_info) == primary_lines(without)
    assert [ln for ln in primary_lines(without) if ln.startswith(("2.375,", "3.734,"))] == PINNED
    # the text of the protocol comes first and unchanged; the information block follows it
    head, _, block = out_with.partition("\ninformation (")
    assert head.rstrip("\n") == out_without.rstrip("\n") and block
    assert "information (" not in out_without and not any(c.startswith("info_") for c in next(csv.reader(l for l in open(without) if not l.startswith("#"))))
    # the count of the protocol is the same line in both
    assert [ln for ln in out_with.splitlines() if "compared points within" in ln] == [ln for ln in out_without.splitlines() if "compared points within" in ln]
    # the CSV: protocol columns first, the information columns after them
    header = next(csv.reader(l for l in open(with_info) if not l.startswith("#")))
    assert header == ev.COLUMNS + ev.INFO_COLUMNS
    lines = with_info.read_text().splitlines()
    assert lines[0].startswith("# Basic Finner evaluation") and lines[1].startswith("# information columns (info_*)")
    cna = next(r for r in csv.DictReader(l for l in open(with_info) if not l.startswith("#")) if r["mach"] == "2.375" and r["coefficient"] == "CNa")
    assert (cna["info_single_n"], cna["info_single_mach"], cna["info_status"]) == ("3", "2.3753", "not_demonstrated")
    assert float(cna["info_a0_err_pct"]) == pytest.approx(-9.07, abs=0.005) and float(cna["info_single_mean"]) == pytest.approx(10.1533, abs=5e-5)


def test_information_is_labelled_as_read_after_the_measurement_was_opened(tmp_path, capsys):
    out = tmp_path / "eval.csv"
    assert run_cli(fixture_run(tmp_path, "raw"), "--out", out) == 0
    shown = capsys.readouterr().out
    comment = out.read_text().splitlines()[1]
    for text in (comment, shown):
        assert "read after the measurement was opened" in text and "not part of protocol 1.1.0" in text
        assert "never used for" in text and "2.9652" in text and "50 %" in text
        assert "reach 4 deg" in text and "extrapolated" in text
    assert "no status is pass" in comment and "worst-case" in comment and "single_fits.csv sha256" in comment
    assert hashlib.sha256((ev.HERE / "single_fits.csv").read_bytes()).hexdigest() in comment
    assert hashlib.sha256(ev.INFO_RULES.read_bytes()).hexdigest() in comment
    for block in ("amplitude dependence", "CNa against the mean of the fitted single-shot values", "xcp uncertainty of the measured value",
                  "prospective acceptance"):
        assert block in shown
    assert shown.rstrip().splitlines()[-1].split()[1] in ("CNa", "Cma", "xcp", "CX0")        # the status table ends the output


def test_information_columns_of_sealed_rows_are_empty_and_held_out_numbers_do_not_leak(tmp_path, capsys):
    t = cubic_table(tmp_path / "t", machs=ALL)
    out = tmp_path / "eval.csv"
    assert run_cli(t, "--out", out) == 0
    shown = capsys.readouterr().out
    rows = list(csv.DictReader(l for l in open(out) if not l.startswith("#")))
    for r in rows:
        if float(r["mach"]) in HELD:
            assert r["flags"] == "sealed" and all(r[c] == "" for c in ev.INFO_COLUMNS)
        elif r["coefficient"] in ("CNa", "Cma", "xcp", "CX0"):
            assert r["info_status"] != ""
    # the single-fit means of the held-out groups (18.375, 11.29, 8.935, 8.44, 7.705) and their Mach numbers appear nowhere
    tokens = set(re.split(r"[\s,()]+", out.read_text() + " " + shown))
    for leak in ("18.375", "8.935", "8.44", "7.705", "3.207", "2.702", "1.057"):
        assert leak not in tokens, leak
    assert not any(line.startswith(("1.077 ", "1.832 ", "2.718 ", "3.147 ", "4.3 ")) for line in shown.split("information (")[1].splitlines())
    # unsealed, the information appears for every group
    assert run_cli(t, "--out", out, "--unseal-held-out", "--reason", "information test") == 0
    rows = list(csv.DictReader(l for l in open(out) if not l.startswith("#")))
    assert {float(r["mach"]) for r in rows if r["info_status"]} == set(ALL)


def test_the_reasons_for_the_groups_without_a_single_fit_reference_are_the_data():
    """The numbers quoted in the reasons are those of single_fits.csv: the Mach numbers and CNa of the fitted shots, the spread, the held shot."""
    reasons = RULES["single_fits"]["not_defined_reasons"]
    assert set(reasons) == {"1.077", "1.293"} and not set(reasons) & {f"{m:g}" for m in RULES["single_fits"]["group_machs"]}
    for mach in (1.077, 1.293):
        shots = FITS[mach]
        fitted, held = [x for x in shots if not x["held"]], [x for x in shots if x["held"]]
        assert len(fitted) == 2          # two fitted shots, so the minimum of fitted shots is not what keeps the mean out
        text = reasons[f"{mach:g}"]
        lo, hi = min(x["mach"] for x in fitted), max(x["mach"] for x in fitted)
        if mach == 1.293:
            cna = sorted(x["cna"] for x in fitted)
            assert f"span M {lo:g} to {hi:g} with CNa {cna[1]:g} and {cna[0]:g}" in text
            assert round(100 * (cna[1] - cna[0]) / (sum(cna) / 2)) == 14 and "14 % spread" in text
        else:
            assert (lo, hi) == (1.056, 1.058) and len(held) == 1 and held[0]["mach"] == 1.116
            assert f"M {lo:g} and {hi:g}" in text and f"held-fixed shot at M {held[0]['mach']:g}" in text and f"group Mach number {mach:g}" in text


def test_the_information_rules_are_validated_and_refused_with_the_key_named(tmp_path):
    good = json.load(open(ev.INFO_RULES))

    def written(mutate, name="r.json"):
        r = json.loads(json.dumps(good))
        mutate(r)
        f = tmp_path / name
        f.write_text(json.dumps(r))
        return f

    assert ev.load_info_rules(written(lambda r: None)) == good
    cases = [
        (lambda r: r["status"].pop("pe_expansion_factor"), "status.pe_expansion_factor is missing"),
        (lambda r: r.pop("amplitude"), "section 'amplitude' is missing"),
        (lambda r: r["amplitude"].update(hi_factor="1.4"), "amplitude.hi_factor: a positive number is needed"),
        (lambda r: r["status"].update(tolerance_pct=0), "status.tolerance_pct: a positive number is needed"),
        (lambda r: r["single_fits"].update(min_fitted_shots=0), "single_fits.min_fitted_shots: an integer of at least 1 is needed"),
        (lambda r: r["single_fits"].update(group_machs=[]), "single_fits.group_machs: a non-empty list of numbers is needed"),
        (lambda r: r["single_fits"].pop("not_defined_reasons"), "single_fits.not_defined_reasons is missing"),
        (lambda r: r["status"].update(xcp_propagation="independent"), "only worst_case is implemented"),
    ]
    for mutate, message in cases:
        with pytest.raises(ev.Refused) as e:
            ev.load_info_rules(written(mutate))
        assert message in str(e.value) and "are not usable" in str(e.value), message
    broken = tmp_path / "broken.json"
    broken.write_text("{")
    for bad in (broken, tmp_path / "missing.json"):
        with pytest.raises(ev.Refused, match="cannot read the information rules"):
            ev.load_info_rules(bad)
    top = tmp_path / "list.json"
    top.write_text("[]")
    with pytest.raises(ev.Refused, match="the top level is not an object"):
        ev.load_info_rules(top)


def test_a_malformed_single_fits_file_is_refused_not_a_traceback(tmp_path):
    text = (ev.HERE / "single_fits.csv").read_text()
    for name, content in (("no_column.csv", text.replace("cna,", "CNA,", 1)), ("not_a_number.csv", text.replace("18.73", "x18.73"))):
        f = tmp_path / name
        f.write_text(content)
        with pytest.raises(ev.Refused, match="are not usable"):
            ev.load_single_fits(P, RULES, f)
    with pytest.raises(ev.Refused, match="cannot read the single fits"):
        ev.load_single_fits(P, RULES, tmp_path / "missing.csv")


# ---- the information pass cannot take the protocol output with it; the order of the unseal log ---------------------------


def failed_information_run(tmp_path, capsys):
    """Runs the raw fixture with the information pass broken by the caller and returns (the failure text, the CSV comment line, the CSV path);
    the protocol part of the text and the CSV is checked to be that of a run with --no-info."""
    out = tmp_path / "eval.csv"
    assert run_cli(fixture_run(tmp_path, "raw"), "--out", out) == 0                  # the exit code is that of the protocol
    stdout = capsys.readouterr().out
    reference = tmp_path / "ref.csv"
    assert run_cli(tmp_path / "raw" / "cfd_cases.csv", "--out", reference, "--no-info") == 0
    ref_out = capsys.readouterr().out
    assert primary_lines(out) == primary_lines(reference)
    assert [ln for ln in primary_lines(out) if ln.startswith(("2.375,", "3.734,"))] == PINNED
    head, _, failure = stdout.partition("\n\ninformation pass failed: ")
    assert head.rstrip("\n") == ref_out.rstrip("\n") and "information (" not in stdout
    lines = out.read_text().splitlines()
    assert next(csv.reader(l for l in open(out) if not l.startswith("#"))) == ev.COLUMNS            # no information columns
    return failure.strip(), lines[1], out


def test_a_bad_information_rules_file_leaves_the_protocol_output_and_reports_the_failure(tmp_path, capsys, monkeypatch):
    bad = tmp_path / "info_rules.json"
    r = json.load(open(ev.INFO_RULES))
    r["status"].pop("pe_expansion_factor")
    bad.write_text(json.dumps(r))
    monkeypatch.setattr(ev, "INFO_RULES", bad)
    failure, comment, _ = failed_information_run(tmp_path, capsys)
    assert "status.pe_expansion_factor is missing" in failure and comment == "# information pass failed: " + failure


def test_an_error_inside_the_information_pass_leaves_the_protocol_output_and_reports_it(tmp_path, capsys, monkeypatch):
    def boom(*args, **kwargs):
        raise RuntimeError("boom")

    monkeypatch.setattr(ev, "information_pass", boom)
    failure, comment, _ = failed_information_run(tmp_path, capsys)
    assert failure == "RuntimeError: boom" and comment == "# information pass failed: RuntimeError: boom"


def test_a_missing_rules_file_is_a_reported_failure_not_a_refusal(tmp_path, capsys, monkeypatch):
    monkeypatch.setattr(ev, "INFO_RULES", tmp_path / "nowhere" / "info_rules.json")
    failure, _, _ = failed_information_run(tmp_path, capsys)
    assert "cannot read the information rules" in failure


def test_the_protocol_refusals_are_unchanged_by_the_information_pass(tmp_path, capsys):
    machs = [1.08, 1.29, 1.83, 2.38, 2.72, 3.15, 3.73, 4.30]
    t = write_table(tmp_path / "t", machs, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    assert run_cli(t, "--quiet") == 2 and "refused:" in capsys.readouterr().err


def test_the_unseal_line_is_written_after_the_output_is_computed_and_before_it_leaves_the_process(tmp_path, capsys, monkeypatch, log):
    out = tmp_path / "eval.csv"
    seen = {}
    real = ev.log_unseal

    def spy(*args, **kwargs):
        seen["out_exists"], seen["printed"] = out.exists(), capsys.readouterr().out
        return real(*args, **kwargs)

    monkeypatch.setattr(ev, "log_unseal", spy)
    t = write_table(tmp_path / "t", ALL, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    assert run_cli(t, "--out", out, "--unseal-held-out", "--reason", "order test") == 0
    assert seen == {"out_exists": False, "printed": ""}                  # nothing held-out was written or printed before the line
    assert out.exists() and len(read_out(log)) == 1 and "UNSEALED" in capsys.readouterr().out


def test_a_failed_computation_or_an_unusable_output_path_spends_no_unseal(tmp_path, monkeypatch, log):
    t = write_table(tmp_path / "t", ALL, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    assert run_cli(t, "--out", tmp_path / "no" / "such" / "dir" / "eval.csv", "--unseal-held-out", "--reason", "x") == 2
    assert not log.exists()

    def boom(*args, **kwargs):
        raise RuntimeError("the computation failed")

    monkeypatch.setattr(ev, "evaluate_groups", boom)
    with pytest.raises(RuntimeError):
        run_cli(t, "--quiet", "--unseal-held-out", "--reason", "x")
    assert not log.exists()


def test_a_failure_of_the_information_pass_still_logs_the_unseal_and_prints_the_protocol(tmp_path, capsys, monkeypatch, log):
    def boom(*args, **kwargs):
        raise ValueError("bad")

    monkeypatch.setattr(ev, "information_pass", boom)
    t = write_table(tmp_path / "t", ALL, (2.0, 4.0), lambda m, a: 7.0 * a, lambda m, a: -11.0 * a, lambda m: 0.4)
    assert run_cli(t, "--unseal-held-out", "--reason", "info failure") == 0
    shown = capsys.readouterr().out
    assert len(read_out(log)) == 1 and "information pass failed: ValueError: bad" in shown and "UNSEALED" in shown


def test_the_header_states_the_coverage_of_the_expansion_factor_and_the_printed_value_rule(tmp_path, capsys):
    out = tmp_path / "eval.csv"
    assert run_cli(fixture_run(tmp_path, "raw"), "--out", out) == 0
    shown = capsys.readouterr().out
    comment = out.read_text().splitlines()[1]
    for text in (comment, shown):
        assert "does not define its probable error" in text and "half-width of the 50 % interval" in text
        assert "2.9652 = 2 / 0.6745" in text and "95.45 % coverage for a normal distribution" in text
        assert "a printed 1 enters as 1 % although it stands for 0.5 to 1.5 %, so only the printed 0 is a bound" in " ".join(text.split())
        flat = " ".join(text.split()).lower()
        assert "upper bound 0.5 %" in flat and "no input form of the evaluator carries" in flat and "today" not in flat
