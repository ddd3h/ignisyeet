# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""A made-up airflow around the sample rocket, for the animation of the top page (rocket_scene.py).

This is an illustration, not a CFD result. The rocket is treated as a slender body of revolution
(nose, tube, and a long closing "wake" behind the base, so that the lines close in behind it) in an
incompressible, inviscid stream: its shape is a line of point sources whose strengths follow the change
of the cross-section area (slender-body theory), and the streamlines are traced in the meridian plane.

Axis coordinate a: metres from the nose tip towards the tail, the air comes from a < 0 and moves to a > 0.

A rocket this slender hardly disturbs the air, so the lines would look straight. The flow is therefore computed
for a body STRETCH times as thick and the radial coordinate is divided by STRETCH when the lines are returned:
the lines bend around the real rocket as much as around a stubby one.

Behind the base the lines also swirl about the axis (a made-up trailing vortex), which is what makes the wake
of the picture look like a CFD plot. The azimuth of every line is returned as the angle phi (radians) it
has turned since its start.
"""

import numpy as np

LENGTH = 1.5        # m, nose tip to base
NOSE_LEN = 0.30     # m
R_BODY = 0.05       # m
WAKE = 0.9          # m, length of the closing tail behind the base
STRETCH = 9.0       # thickness of the body in the flow computation, relative to the drawn rocket
GAMMA = 0.075       # strength of the swirl behind the base
CORE = 0.08         # m, core radius of the swirl


def radius(a):
    """Radius of the body (and of its closing tail) at axis coordinate a."""
    a = np.asarray(a, dtype=float)
    nose = R_BODY * np.sqrt(np.clip(1.0 - ((NOSE_LEN - a) / NOSE_LEN) ** 2, 0.0, 1.0))
    tail = R_BODY * np.sqrt(np.clip(1.0 - ((a - LENGTH) / WAKE) ** 2, 0.0, 1.0))
    r = np.where(a < NOSE_LEN, nose, np.where(a < LENGTH, R_BODY, tail))
    return np.where((a < 0.0) | (a > LENGTH + WAKE), 0.0, r)


_H = 0.01
_XI = np.arange(-_H, LENGTH + WAKE + _H, _H) + _H / 2.0
_M = np.pi * STRETCH**2 * (radius(_XI + _H / 2.0) ** 2 - radius(_XI - _H / 2.0) ** 2)    # source strengths for U = 1
_EPS2 = (0.012 * STRETCH) ** 2


def velocity(a, r):
    """(axial, radial) velocity at (a, r), for a free stream of 1. a and r are arrays of the same shape."""
    da = a[..., None] - _XI
    rr = r[..., None]
    k = _M / (4.0 * np.pi * (da * da + rr * rr + _EPS2) ** 1.5)
    return 1.0 + np.sum(k * da, axis=-1), np.sum(k * rr, axis=-1)


def streamlines(r0, a_start=-1.9, a_end=LENGTH + WAKE + 1.7, ds=0.01):
    """Trace one line per start radius r0 (m, at a_start, drawn radius) with RK4 in arc length.

    Returns arrays of shape (len(r0), n): a, r, speed (relative to the stream), tau (travel time,
    in units of metres of free stream), so that a pattern moving with tau moves faster where the air is faster,
    and phi (turn about the axis, radians).
    """
    r0 = np.asarray(r0, dtype=float) * STRETCH
    n = int(round((a_end - a_start) / ds))
    a = np.empty((r0.size, n))
    r = np.empty_like(a)
    spd = np.empty_like(a)
    tau = np.zeros_like(a)
    pa, pr = np.full(r0.size, a_start), r0.copy()

    def direction(x, y):
        u, v = velocity(x, y)
        s = np.hypot(u, v)
        return u / s, v / s, s

    for i in range(n):
        k1a, k1r, s1 = direction(pa, pr)
        a[:, i], r[:, i], spd[:, i] = pa, pr, s1
        if i:
            tau[:, i] = tau[:, i - 1] + ds / s1
        k2a, k2r, _ = direction(pa + 0.5 * ds * k1a, pr + 0.5 * ds * k1r)
        k3a, k3r, _ = direction(pa + 0.5 * ds * k2a, pr + 0.5 * ds * k2r)
        k4a, k4r, _ = direction(pa + ds * k3a, pr + ds * k3r)
        pa = pa + ds * (k1a + 2 * k2a + 2 * k3a + k4a) / 6.0
        pr = np.maximum(pr + ds * (k1r + 2 * k2r + 2 * k3r + k4r) / 6.0, 0.0)
    r = r / STRETCH
    ramp_in = np.clip((a - (LENGTH - 0.1)) / 0.5, 0.0, 1.0)
    ramp_out = np.clip((a - (LENGTH + 1.0)) / 1.0, 0.0, 1.0)
    ramp = (ramp_in * ramp_in * (3.0 - 2.0 * ramp_in)) * (1.0 - ramp_out * ramp_out * (3.0 - 2.0 * ramp_out))
    dphi = GAMMA * ramp / ((r * r + CORE * CORE) * spd) * ds
    return a, r, spd, tau, np.cumsum(dphi, axis=1)
