# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
import importlib.util
from pathlib import Path

SPEC = importlib.util.spec_from_file_location("calibration", Path(__file__).parents[1] / "basic_finner_calibration.py")
calibration = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(calibration)


def test_reference_values_units_weights_and_exclusions():
    refs = calibration.references(calibration.DATA / "summary_vs_measured.csv")
    assert all(len(rows) == 32 for rows in refs.values())
    for method, rows in refs.items():
        assert all(r["unit"] == "cal" for r in rows if r["quantity"] == "xcp")
        assert all(r["ref_point_cal"] == "5.5" for r in rows if r["quantity"] == "cma")
        cna = next(r for r in rows if r["quantity"] == "cna")
        assert cna["sigma_rel"] == "0.020000000"
        assert cna["value"] == "18.47"
        assert sum(r["use"] == "0" for r in rows) == (13 if method == "rans" else 0)
    last = next(r for r in refs["rans"] if r["quantity"] == "cma" and r["mach"] == "4.3")
    assert last["value"] == "-7.853"  # Table IX, not amplitude-adjusted -8.1427


def test_deterministic_and_committed_references(tmp_path):
    calibration.write(destination=tmp_path)
    first = {m: (tmp_path / m / "reference.csv").read_bytes() for m in calibration.METHODS}
    calibration.write(destination=tmp_path)
    for method, data in first.items():
        assert data == (tmp_path / method / "reference.csv").read_bytes()
        assert data == (calibration.DATA / "calibration" / method / "reference.csv").read_bytes()
