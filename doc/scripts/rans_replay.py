#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay of the RANS stop decision of crates/cfd (runner::rans_verdict and runner::rans_stop_candidate; History::
rans_coefficients_stable, History::rans_trend_settled, History::residual_horizon, history::trend_horizon) on a final-stage
history.csv of a pitch-plane case without sideslip or roll.

The decision at `n` rows of the history (window `w`, reference peaks of the cold start `ref_rho`, `ref_nu`):

  Converged  the density residual drop is 3 orders and the SA residual drop 2 orders, each measured from the reference raised to
             the peaks of the n rows down to the largest of the last 20 rows; the coefficients are flat over the last `w` rows
             (half-window drift and inter-quartile range of CFx, CFz <= 0.5 % of the force scale + 1e-5; centre of pressure
             -CMy/CFz within 0.002 body lengths, or CMy within tol * L/d near CFz = 0); and the change still to come,
             |LSQ slope| * horizon, is within the same tolerances. The horizon is the time constant 1 / (r ln 10) of the slowest
             density or SA residual that still falls (more than 0.2 orders between the median of the last window and of the window
             before; r = minus the slope of the last window, else that fall per row), and when none falls, two windows, less
             when the time constant of the slowest decaying residual is shorter.
  Stalled    the median density residual of the last window is 0.5 orders or more below the reference and at most 0.2 orders
             below the median of the window before, and the coefficients are flat and settled over the last 2 `w` rows.

The runner stops a case at the first row count at which the decision is Converged and the classification of the history
(convergence.rs) is `converged`, or Stalled and the classification is neither `diverged` nor `unknown`. The classification is
not replayed here.

The reference peaks are those of the cold start over every row of its history, iteration 0 included (History::residual_peak and
History::nu_peak).

CFz and CMy of the 2-D plate histories are identically zero, so the decision rests on CFx = CD alone and the length ratio plays
no part.

As a module: `stops(head, rows, ref_rho, ref_nu, length_ratio, window=200, min_iter=400)` returns (row count, "converged" or
"stalled") of the first row count at which the decision holds, checked from `min_iter` rows on, or (None, None).
"""
import math

import numpy as np

FORCE_DRIFT = 0.005
XCP_DRIFT = 0.002
RHO_DROP, NU_DROP = 3.0, 2.0
RESIDUAL_ROWS = 20
STALL_RHO_DROP, STALL_PROGRESS = 0.5, 0.2
HORIZON_WINDOWS = 2.0
LN10 = math.log(10.0)


def _stats(v):
    """(mean, drift between the half-window means, inter-quartile range); infinite spread for non-finite values."""
    v = np.asarray(v)
    if len(v) == 0 or not np.all(np.isfinite(v)):
        return float("nan"), float("inf"), float("inf")
    h = len(v) // 2
    s = np.sort(v)
    return v.mean(), abs(v[h:].mean() - v[:h].mean()), s[3 * len(s) // 4] - s[len(s) // 4]


def _slope(v):
    v = np.asarray(v)
    n = len(v)
    if n < 2:
        return 0.0
    x = np.arange(n) - (n - 1) / 2.0
    return float((x * (v - v.mean())).sum() / (x * x).sum())


def _median(v):
    """Upper median of the finite values (None for none)."""
    s = np.sort(np.asarray(v)[np.isfinite(v)])
    return float(s[len(s) // 2]) if len(s) else None


def falling_rate(slope, progress, window, falling=STALL_PROGRESS):
    """Decay rate (orders per iteration) of a residual that still falls, None if it does not."""
    if not progress > falling:
        return None
    return -slope if slope < 0.0 else progress / max(window, 1)


def trend_horizon(falling, decay, window, windows=HORIZON_WINDOWS):
    """Iterations a coefficient trend is extrapolated over (history::trend_horizon)."""
    tau = lambda r: 1.0 / (r * LN10)
    rates = [r for r in falling if math.isfinite(r) and r > 0.0]
    if rates:
        return tau(min(rates))
    cap = windows * window
    slowest = min([r if math.isfinite(r) else -math.inf for r in decay], default=math.inf)
    return min(tau(slowest), cap) if math.isfinite(slowest) and slowest > 0.0 else cap


class _History:
    """The columns of a history that the decision reads (the first existing name of each, as History::col does)."""

    def __init__(self, head, rows):
        a = np.asarray(rows, dtype=float)
        col = lambda *names: next((a[:, head.index(n)] for n in names if n in head), None)
        self.rho, self.nu = col("rms[Rho]", "Res_Flow[0]", "rms[P]"), col("rms[nu]", "rms[Nu_Tilde]", "rms[nu_tilde]")
        self.fx, self.fz, self.my = col("CFx", "CD"), col("CFz", "CL"), col("CMy")
        self.n = len(a)
        self.peak_rho = np.maximum.accumulate(np.where(np.isfinite(self.rho), self.rho, -np.inf))
        self.peak_nu = np.maximum.accumulate(np.where(np.isfinite(self.nu), self.nu, -np.inf))


def residual_horizon(h, n, window):
    w = min(window, n // 2)
    falling, decay = [], []
    for c in (h.rho, h.nu):
        if c is None or w < 2:
            continue
        v = c[n - 2 * w:n]
        before, last = v[:w], v[w:]
        s = _slope(last)
        decay.append(-s)
        b, l = _median(before), _median(last)
        if b is not None and l is not None:
            r = falling_rate(s, b - l, w)
            if r is not None:
                falling.append(r)
    return trend_horizon(falling, decay, window)


def _coefficients(h, n, window):
    return h.fx[n - window:n], h.fz[n - window:n], (h.my[n - window:n] if h.my is not None else None)


def coefficients_flat(h, n, window, length_ratio):
    """History::rans_coefficients_stable."""
    if n < max(window, 4):
        return False
    fx, fz, my = _coefficients(h, n, window)
    sx, sz = _stats(fx), _stats(fz)
    scale = max(0.0, abs(sx[0]), abs(sz[0]))
    tol = FORCE_DRIFT * scale + 1e-5
    ok = lambda s, t: s[1] <= t and s[2] <= t
    stable = ok(sx, tol) and ok(sz, tol)
    if my is not None:
        if abs(sz[0]) > 20.0 * tol:
            stable = stable and ok(_stats(-my / fz), XCP_DRIFT * length_ratio)
        else:
            stable = stable and ok(_stats(my), tol * length_ratio)
    return stable


def coefficients_settled(h, n, window, length_ratio):
    """History::rans_trend_settled: the change still to come within the same tolerances."""
    if n < max(window, 4):
        return False
    tau = residual_horizon(h, n, window)
    fx, fz, my = _coefficients(h, n, window)
    scale = max(0.0, abs(fx.mean()), abs(fz.mean()))
    tol = FORCE_DRIFT * scale + 1e-5
    change = lambda v: abs(_slope(v) * tau)
    ok = change(fx) <= tol and change(fz) <= tol
    if my is not None:
        if abs(fz.mean()) > 20.0 * tol:
            ok = ok and change(-my / fz) <= XCP_DRIFT * length_ratio
        else:
            ok = ok and change(my) <= tol * length_ratio
    return ok


def _stalled(h, n, ref_rho, window, length_ratio):
    if window < 2 or n < 2 * window:
        return False
    now, before = _median(h.rho[n - window:n]), _median(h.rho[n - 2 * window:n - window])
    if now is None or before is None:
        return False
    drop, progress = max(ref_rho, h.peak_rho[n - 1]) - now, before - now
    if drop < STALL_RHO_DROP or progress > STALL_PROGRESS:
        return False
    return coefficients_flat(h, n, 2 * window, length_ratio) and coefficients_settled(h, n, 2 * window, length_ratio)


def verdict(h, n, ref_rho, ref_nu, window, length_ratio):
    """'converged', 'stalled' or None (any other verdict: a limit cycle or rejected) of the first n rows (runner::rans_verdict)."""
    rho = max(ref_rho, h.peak_rho[n - 1]) - h.rho[max(0, n - RESIDUAL_ROWS):n].max()
    nu = max(ref_nu, h.peak_nu[n - 1]) - h.nu[max(0, n - RESIDUAL_ROWS):n].max()
    if rho >= RHO_DROP and nu >= NU_DROP and coefficients_flat(h, n, window, length_ratio) and coefficients_settled(h, n, window, length_ratio):
        return "converged"
    if _stalled(h, n, ref_rho, window, length_ratio):
        return "stalled"
    return None


def stops(head, rows, ref_rho, ref_nu, length_ratio, window=200, min_iter=400):
    h = _History(head, rows)
    for n in range(max(min_iter, 2), h.n + 1):
        v = verdict(h, n, ref_rho, ref_nu, window, length_ratio)
        if v:
            return n, v
    return None, None
