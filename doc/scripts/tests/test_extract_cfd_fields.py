# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Tests of the freestream values in doc/scripts/extract_cfd_fields.py on a synthetic state (no CFD).

A restart file holds the conservative variables in the units of the run and SU2 reads it unscaled, so a RANS run with
``aero.cfd.nondimensional`` (REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE) must give the same Mach number and Cp field
as the SI run of the same flow.

Run from the repository root:
  uv run --project python python -m unittest discover -s doc/scripts/tests -p "test_extract_cfd_fields.py"
"""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import extract_cfd_fields as ex  # noqa: E402

GAMMA, R, T_INF, P_INF, M_INF = 1.4, 287.058, 216.65, 26436.0, 2.375


def cfgs():
    si = {
        "GAMMA_VALUE": str(GAMMA), "GAS_CONSTANT": str(R), "MACH_NUMBER": str(M_INF),
        "FREESTREAM_PRESSURE": str(P_INF), "FREESTREAM_TEMPERATURE": str(T_INF), "REF_DIMENSIONALIZATION": "DIMENSIONAL",
    }
    return si, {**si, "REF_DIMENSIONALIZATION": "FREESTREAM_PRESS_EQ_ONE"}


def states():
    """The same flow in SI units and in the non-dimensional variables (p, rho, T = 1 in the freestream)."""
    rho_inf = P_INF / (R * T_INF)
    u_inf = M_INF * np.sqrt(GAMMA * R * T_INF)
    p = P_INF * np.array([1.0, 2.2, 5.0, 0.4])
    rho = rho_inf * np.array([1.0, 1.7, 3.0, 0.6])
    u = u_inf * np.array([1.0, 0.7, 0.2, 1.3])
    w = 0.1 * u
    energy = p / (GAMMA - 1.0) + 0.5 * rho * (u**2 + w**2)
    si = {"Density": rho, "Momentum_x": rho * u, "Momentum_y": 0.0 * rho, "Momentum_z": rho * w, "Energy": energy}
    p_ref, rho_ref = P_INF, rho_inf
    v_ref = np.sqrt(p_ref / rho_ref)
    nd = {"Density": rho / rho_ref, "Momentum_x": rho * u / (rho_ref * v_ref), "Momentum_y": 0.0 * rho,
          "Momentum_z": rho * w / (rho_ref * v_ref), "Energy": energy / p_ref}
    return si, nd


class FreestreamInRunUnits(unittest.TestCase):
    def test_dimensional_gives_si_values_and_nondimensional_gives_one_and_m_sqrt_gamma(self):
        si, nd = cfgs()
        p, u = ex.freestream_in_run_units(si)
        self.assertAlmostEqual(p, P_INF)
        self.assertAlmostEqual(u, M_INF * np.sqrt(GAMMA * R * T_INF))
        p, u = ex.freestream_in_run_units(nd)
        self.assertEqual(p, 1.0)
        self.assertAlmostEqual(u, M_INF * np.sqrt(GAMMA))
        # No key: the file of a run that never wrote it is dimensional.
        bare = {k: v for k, v in si.items() if k != "REF_DIMENSIONALIZATION"}
        self.assertAlmostEqual(ex.freestream_in_run_units(bare)[0], P_INF)

    def test_an_unknown_formulation_is_refused(self):
        si, _ = cfgs()
        with self.assertRaises(SystemExit):
            ex.freestream_in_run_units({**si, "REF_DIMENSIONALIZATION": "FREESTREAM_VEL_EQ_ONE"})

    def test_mach_and_cp_agree_between_the_formulations(self):
        (cfg_si, cfg_nd), (sol_si, sol_nd) = cfgs(), states()
        m_si, cp_si = ex.mach_cp(sol_si, cfg_si)
        m_nd, cp_nd = ex.mach_cp(sol_nd, cfg_nd)
        np.testing.assert_allclose(m_nd, m_si, rtol=1e-12)
        np.testing.assert_allclose(cp_nd, cp_si, rtol=1e-12, atol=1e-12)
        # Read with the freestream pressure of the other units, the field is wrong: the scales are not interchangeable.
        _, cp_wrong = ex.mach_cp(sol_nd, cfg_si)
        self.assertFalse(np.allclose(cp_wrong, cp_si))

    def test_the_speed_ratio_of_the_wall_normal_profile_agrees(self):
        (cfg_si, cfg_nd), (sol_si, sol_nd) = cfgs(), states()
        def speed(sol, cfg):
            mom = np.sqrt(sol["Momentum_x"] ** 2 + sol["Momentum_y"] ** 2 + sol["Momentum_z"] ** 2)
            return mom / sol["Density"] / ex.freestream_in_run_units(cfg)[1]
        np.testing.assert_allclose(speed(sol_nd, cfg_nd), speed(sol_si, cfg_si), rtol=1e-12)


if __name__ == "__main__":
    unittest.main()
