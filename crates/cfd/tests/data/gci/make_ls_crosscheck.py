# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Writes ls_crosscheck.csv: inputs and results of the least-squares uncertainty of Eca and Hoekstra (2014) by a separate
transcription of the paper, for the cross-check in tests/gci_least_squares.rs.

L. Eca and M. Hoekstra, J. Comput. Phys. 262 (2014) 104-130, doi:10.1016/j.jcp.2014.01.006: the fits of Appendix B written
as printed (closed forms with sum w_i = 1, so the unweighted fit uses w_i = 1/n_g, which has the same minimiser as w_i = 1),
the selection, the safety factor and the uncertainty of Appendix A. It shares no code with the Rust implementation. The order
of the power-law fit is found differently: the sum of squares on a grid of step 1e-4 in -10 .. 10 (orders closer to zero than
1e-4 left out), then the vertex of the parabola through the best grid point and its neighbours. A minimum on the outer edge of
the grid is no order (the Rust side does the same: an implementation choice, not the paper's).

Run: python3 make_ls_crosscheck.py > ls_crosscheck.csv   (numpy only)
"""

import math
import sys

import numpy as np

P_MAX = 10.0
STEP = 1e-4
TOL = 1e-7  # an order within this relative distance of 0.5 or 2 counts as inside the range


def weights(h, weighted):
    if weighted:
        inv = 1.0 / h
        return inv / inv.sum()
    return np.full(len(h), 1.0 / len(h))


def power_closed_form(phi, h, w, p):
    """phi_0 and alpha of Appendix B.2 at the order p (sum w = 1)."""
    hp = h**p
    num = (w * phi * hp).sum() - (w * phi).sum() * (w * hp).sum()
    den = (w * hp**2).sum() - (w * hp).sum() * (w * hp).sum()
    alpha = num / den
    phi0 = (w * phi).sum() - alpha * (w * hp).sum()
    return phi0, alpha


def power_fit(phi, h, weighted):
    w = weights(h, weighted)
    neg = -np.arange(P_MAX, STEP / 2, -STEP)
    pos = np.arange(STEP, P_MAX + STEP / 2, STEP)
    grid = np.concatenate([neg, pos])
    hp = h[None, :] ** grid[:, None]
    sw_hp = (w * hp).sum(axis=1)
    sw_phi = (w * phi).sum()
    num = (w * phi * hp).sum(axis=1) - sw_phi * sw_hp
    den = (w * hp**2).sum(axis=1) - sw_hp * sw_hp
    with np.errstate(divide="ignore", invalid="ignore"):
        alpha = num / den
        phi0 = sw_phi - alpha * sw_hp
        s = (w * (phi - phi0[:, None] - alpha[:, None] * hp) ** 2).sum(axis=1)
    s[~np.isfinite(s)] = np.inf
    k = int(np.argmin(s))
    at_bound = k == 0 or k == len(grid) - 1
    p = grid[k]
    if 0 < k < len(grid) - 1 and np.sign(grid[k - 1]) == np.sign(grid[k + 1]):
        # vertex of the parabola through the three points
        x0, x1, x2 = grid[k - 1], grid[k], grid[k + 1]
        y0, y1, y2 = s[k - 1], s[k], s[k + 1]
        d = (y0 - 2 * y1 + y2)
        if d > 0:
            p = x1 + 0.5 * STEP * (y0 - y2) / d
    phi0_, alpha_ = power_closed_form(phi, h, w, p)
    n = len(h)
    nw = n * w
    sigma = math.sqrt((nw * (phi - (phi0_ + alpha_ * h**p)) ** 2).sum() / (n - 3))
    return {"kind": "power_law", "weighted": weighted, "phi0": phi0_, "a": alpha_, "a2": 0.0, "p": p, "sigma": sigma, "at_bound": at_bound}


def fixed_fit(kind, phi, h, weighted):
    w = weights(h, weighted)
    n = len(h)
    if kind == "first_order":
        cols = [np.ones(n), h]
        k = 2
    elif kind == "second_order":
        cols = [np.ones(n), h**2]
        k = 2
    else:
        cols = [np.ones(n), h, h**2]
        k = 3
    # the matrices of Appendix B.3 to B.5: entries sum w_i c_r c_c, right-hand side sum w_i phi_i c_r
    a = np.array([[(w * cr * cc).sum() for cc in cols] for cr in cols])
    b = np.array([(w * phi * cr).sum() for cr in cols])
    x = np.linalg.solve(a, b)
    fitted = sum(x[j] * cols[j] for j in range(k))
    sigma = math.sqrt((n * w * (phi - fitted) ** 2).sum() / (n - k))
    return {
        "kind": kind,
        "weighted": weighted,
        "phi0": x[0],
        "a": x[1],
        "a2": x[2] if k == 3 else 0.0,
        "p": {"first_order": 1.0, "second_order": 2.0}.get(kind),
        "sigma": sigma,
        "at_bound": False,
    }


def delta(f, h):
    if f["kind"] == "power_law":
        return f["a"] * h ** f["p"]
    if f["kind"] == "first_order":
        return f["a"] * h
    if f["kind"] == "second_order":
        return f["a"] * h**2
    return f["a"] * h + f["a2"] * h**2


def name(f):
    return f["kind"] + ("_weighted" if f["weighted"] else "")


def procedure(values, sizes):
    phi = np.asarray(values, dtype=float)
    h = np.asarray(sizes, dtype=float)
    h = h / h[0]
    n = len(phi)
    data_range = (phi.max() - phi.min()) / (n - 1)
    re = [power_fit(phi, h, False), power_fit(phi, h, True)]
    with_order = [f for f in re if not f["at_bound"] and f["p"] > 0]
    in_range = [f for f in with_order if 0.5 * (1 - TOL) <= f["p"] <= 2.0 * (1 + TOL)]

    def smallest(fits):
        return min(fits, key=lambda f: f["sigma"])  # min() keeps the first of equal ones

    singles = [fixed_fit(k, phi, h, wt) for k in ("first_order", "second_order") for wt in (False, True)]
    six = singles + [fixed_fit("first_and_second_order", phi, h, wt) for wt in (False, True)]
    if in_range:
        branch, cands = "power_law", in_range
        p = smallest(in_range)["p"]
    elif with_order:
        p = smallest(with_order)["p"]
        branch, cands = ("order_above_range", singles) if p > 2.0 else ("order_below_range", six)
    else:
        branch, cands, p = "anomalous", six, None
    sel = smallest(cands)
    sigma = sel["sigma"]
    good = sigma < data_range
    fs = 1.25 if (good and p is not None and 0.5 * (1 - TOL) <= p < 2.1) else 3.0
    e = abs(delta(sel, h[0]))
    scatter = abs(phi[0] - (sel["phi0"] + delta(sel, h[0])))
    u = fs * e + sigma + scatter if good else 3.0 * sigma / data_range * (e + sigma + scatter)
    sorted_sigma = sorted(c["sigma"] for c in cands)
    margin = (sorted_sigma[1] - sorted_sigma[0]) / max(sorted_sigma[1], 1e-300) if len(sorted_sigma) > 1 else 1.0
    return {
        "branch": branch,
        "p": p,
        "fit": name(sel),
        "fit_margin": margin,
        "sigma": sigma,
        "phi0": sel["phi0"],
        "data_range": data_range,
        "fs": fs,
        "u": u,
        "p_re": re[0]["p"] if not re[0]["at_bound"] else None,
        "p_re_w": re[1]["p"] if not re[1]["at_bound"] else None,
    }


class Lcg:
    """64-bit linear congruential generator (Knuth's MMIX constants), uniform in [0, 1)."""

    def __init__(self, seed):
        self.x = seed & 0xFFFFFFFFFFFFFFFF

    def next(self):
        self.x = (6364136223846793005 * self.x + 1442695040888963407) & 0xFFFFFFFFFFFFFFFF
        return (self.x >> 11) / float(1 << 53)


def cases():
    out = []

    def sizes(n, r, h1=0.2):
        return [h1 * r**i for i in range(n)]

    for p in (1.0, 1.5, 2.0):
        for n in (4, 6):
            for r in (1.3, 2.0):
                h = sizes(n, r)
                out.append((f"exact_p{p}_n{n}_r{r}", [5.0 + 2.0 * x**p for x in h], h))
    h = sizes(5, 1.4)
    out.append(("exact_p3", [1.0 - 0.5 * x**3 for x in h], h))
    out.append(("exact_p0.3", [1.0 + 0.5 * x**0.3 for x in h], h))
    out.append(("diverging", [1.0 + 0.05 / x for x in h], h))
    for c1, c2 in ((1.0, -0.5), (0.2, 1.0), (-1.0, 3.0)):
        for n in (4, 5):
            h = sizes(n, 1.3)
            out.append((f"mixed_{c1}_{c2}_n{n}", [2.0 + c1 * x + c2 * x * x for x in h], h))
    rng = Lcg(20140106)
    for n in (4, 5, 6):
        h = sizes(n, 1.3)
        for k in range(10):
            vals = []
            for x in h:
                err = 0.4 * x * x
                vals.append(3.0 + err * (1.0 + 0.03 * (2.0 * rng.next() - 1.0)))
            out.append((f"noisy_n{n}_{k}", vals, h))
    for n in (4, 5, 6):
        for r in (1.3, 1.5):
            h = sizes(n, r)
            out.append((f"oscillatory_n{n}_r{r}", [1.0 + 0.3 * (-1) ** i * x * x for i, x in enumerate(h)], h))
    out.append(("poor_fit", [1.0, 1.3, 0.8, 1.25], sizes(4, 1.3)))
    # a 10 deg cone at M 2.35, Euler, unstructured meshes of size factors 0.453, 0.59, 0.768, 1.0: h from the cell counts
    cells = [2070060, 956362, 446964, 209052]
    flat = [1652798, 759944, 354544, 165662]
    hc = [(cells[0] / c) ** (1 / 3) for c in cells]
    hf = [(flat[0] / c) ** (1 / 3) for c in flat]
    out.append(("cone_cp_0.2_0.9", [0.09626, 0.09601, 0.09556, 0.09492], hc))
    out.append(("cone_cp_0.4_0.9", [0.09642, 0.09630, 0.09603, 0.09552], hc))
    out.append(("cone_flat_base_ca", [0.096111, 0.095718, 0.095164, 0.094389], hf))
    return out


def fmt(x):
    if x is None:
        return ""
    if isinstance(x, str):
        return x
    return repr(float(x))


def main():
    w = sys.stdout
    w.write("id,values,sizes,branch,p,fit,fit_margin,sigma,phi0,data_range,fs,u\n")
    for cid, vals, h in cases():
        r = procedure(vals, h)
        w.write(
            ",".join(
                [
                    cid,
                    " ".join(repr(float(v)) for v in vals),
                    " ".join(repr(float(x)) for x in h),
                    r["branch"],
                    fmt(r["p"]),
                    r["fit"],
                    fmt(r["fit_margin"]),
                    fmt(r["sigma"]),
                    fmt(r["phi0"]),
                    fmt(r["data_range"]),
                    fmt(r["fs"]),
                    fmt(r["u"]),
                ]
            )
            + "\n"
        )


if __name__ == "__main__":
    main()
