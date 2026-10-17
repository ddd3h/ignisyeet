// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Provenance and per-node quality of a CFD table: which nodes are computed, interpolated, empirical or extrapolated,
//! and how well the cases behind them converged.
//!
//! The record is built from what the table builders consumed ([`crate::table`], [`crate::general`]), not from the raw
//! case list: a Mach column without a usable angle, a failed case and the mirror images of the general builder all change
//! which cases a node depends on.
//!
//! # Origin of a node
//!
//! For a node of the table grid (Mach `M`, angle of attack `a`, and sideslip `b` for a general table):
//!
//! * **extrapolated**: `M` is outside the Mach range of the usable columns. The table holds the value of the edge column
//!   there (the CFD data is never extrapolated in Mach).
//! * **empirical**: `M` is inside the range, but the angle is above the highest computed angle of one of the two Mach
//!   columns around `M` (a general table: outside the rectangle of computed angles). The builders continue the CFD value
//!   of the edge with the shape of the Barrowman model there (`table::beyond_solved`, the offset-matched model of the
//!   general builder).
//! * **computed**: `M` and the angle are those of a CFD case (a mirror image counts: it is the same flow).
//! * **interpolated**: everything else, between computed nodes. A case that failed and was bridged is a hole in the
//!   case matrix, not a node of its own: the nodes around it are interpolated across the hole.
//!
//! # Convergence status of a node: measured, not assumed
//!
//! The values of a node depend on more cases than the corners of the cell around it. The slope at zero angle of a Mach
//! column comes from its two lowest computed angles and sets the normal-force slope, the centre of pressure and the
//! damping sums at every angle of that Mach number; the monotone cubics (PCHIP) along the angle and across Mach reach the
//! neighbouring cases; the alpha mode combines mirror pairs and subtracts the zero-angle case; the general builder
//! completes the cases by the mirror symmetries. Instead of following these rules, [`dependence`] measures the
//! dependence through the real table builder: it changes the coefficients of one case a little, builds the table again,
//! and marks every node whose values change. The status of a node is the worst status of the cases that change it.
//! A node that no case changes has no status.
//!
//! The roll pairs (`roll_damping`) enter the roll damping `clp` only; they are not cases of the table's coefficients and
//! are not part of the dependence.

use crate::config::ShapeSymmetry;
use crate::convergence::Status;
use crate::forces::{BodyCoeffs, BodyCoeffs6};
use crate::general::SolvedPoint6;
use crate::table::SolvedPoint;
use aero::quality::{CaseCounts, ComputedHull, Convergence, NodeQuality, Origin, QualityMap};
use aero::AeroTable;
use std::collections::BTreeSet;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Tolerance of node and case positions (the grid is built as `lo + (hi - lo) i / n`).
const EPS: f64 = 1e-9;

/// Size of the change of a case in [`dependence`]: every coefficient of the case grows by `STEP (1 + |value|)`.
const STEP: f64 = 1e-2;

/// A node counts as changed when one of its stored values differs by more than `CHANGED (1 + |value|)`. The builders are
/// deterministic, so a node that no case reaches is identical to the bit; the tolerance only has to lie above the
/// rounding of a value that is recomputed. A case that reaches a node with a weight of 1e-10 (the far tail of the
/// cubics across Mach) still changes it by more than this.
const CHANGED: f64 = 1e-12;

/// The convergence status of the CFD stage as the status of the table record.
pub fn convergence_of(s: Status) -> Convergence {
    match s {
        Status::Converged => Convergence::Converged,
        Status::Unfinished => Convergence::Unfinished,
        Status::Stalled => Convergence::Stalled,
        Status::LimitCycle => Convergence::LimitCycle,
        Status::Diverged => Convergence::Diverged,
        Status::Unknown => Convergence::Unknown,
    }
}

/// A case of the matrix (without the roll pairs) as the runner left it.
#[derive(Debug, Clone, Copy)]
pub struct RawCase {
    pub mach: f64,
    pub alpha_deg: f64,
    pub beta_deg: f64,
    /// The case produced coefficients (a failed case did not).
    pub has_result: bool,
    pub status: Convergence,
}

impl RawCase {
    /// The rank of the status for [`dependence`]; 0 for a case without coefficients (it cannot change anything).
    pub fn rank(&self) -> u8 {
        if self.has_result {
            self.status.rank()
        } else {
            0
        }
    }
}

/// The cases of the matrix as the table builders see them: the roll cases (alpha = beta = 0 at a roll rate) leave the
/// table's coefficients alone and are left out.
pub fn raw_cases(results: &[crate::runner::CaseOutcome]) -> Vec<RawCase> {
    results
        .iter()
        .filter(|r| !r.spec.is_roll())
        .map(|r| RawCase {
            mach: r.spec.mach,
            alpha_deg: r.spec.alpha_deg,
            beta_deg: r.spec.beta_deg,
            has_result: r.result.is_some(),
            status: convergence_of(r.convergence().status),
        })
        .collect()
}

/// Number of cases per status (failed cases are classified from the history they left, and counted as `failed` too).
pub fn case_counts(cases: impl IntoIterator<Item = (bool, Convergence)>) -> CaseCounts {
    let mut c = CaseCounts::default();
    for (failed, s) in cases {
        c.add(s);
        if failed {
            c.failed += 1;
        }
    }
    c
}

// ---------------------------------------------------------------- dependence

/// A case with every coefficient moved by `sign` [`STEP`] (`sign` is +1 or -1).
pub fn perturb_point(p: &SolvedPoint, sign: f64) -> SolvedPoint {
    let d = |v: f64| v + sign * STEP * (1.0 + v.abs());
    SolvedPoint { coeffs: p.coeffs.map(|c| BodyCoeffs { cn: d(c.cn), ca: d(c.ca), mom: d(c.mom) }), ..*p }
}

/// [`perturb_point`] for a six-component case.
pub fn perturb_point6(p: &SolvedPoint6, sign: f64) -> SolvedPoint6 {
    let d = |v: f64| v + sign * STEP * (1.0 + v.abs());
    SolvedPoint6 { coeffs: p.coeffs.map(|c| BodyCoeffs6 { cx: d(c.cx), cy: d(c.cy), cz: d(c.cz), cl: d(c.cl), cm: d(c.cm), cn: d(c.cn) }), ..*p }
}

fn differs_by(a: &[f64], b: &[f64], tol: f64) -> bool {
    a.len() != b.len() || a.iter().zip(b).any(|(x, y)| (x - y).abs().is_nan() || (x - y).abs() > tol * (1.0 + x.abs()))
}

fn differs(a: &[f64], b: &[f64]) -> bool {
    differs_by(a, b, CHANGED)
}

/// The status rank of every node of `base`: the highest rank among the cases whose change changes the node (0: no case).
///
/// `points` are the cases as the builder takes them (before the alpha mode and the mirror completion, which are part of
/// `build`), `ranks[k]` the status rank of case `k` ([`RawCase::rank`], 0: no coefficients). For every case with
/// coefficients the case is moved up and down (`perturb(case, +1)` and `perturb(case, -1)`: a clamp such as the
/// non-negative axial force is flat on one side), `build` makes the table again, and the nodes whose stored values differ
/// from `base` get the rank of the case. A build that fails cannot be judged: all nodes get the rank then. The builds run
/// on all available cores.
///
/// Cost: two table builds per case with coefficients (see the tests and the report of the task for the time on the
/// default matrix); the CFD run itself takes hours.
pub fn dependence<P: Clone + Send + Sync>(
    base: &AeroTable,
    points: &[P],
    ranks: &[u8],
    perturb: &(dyn Fn(&P, f64) -> P + Sync),
    build: &(dyn Fn(&[P]) -> Option<AeroTable> + Sync),
) -> Vec<u8> {
    let n = base.rows();
    let todo: Vec<(usize, f64)> = (0..points.len().min(ranks.len())).filter(|&k| ranks[k] > 0).flat_map(|k| [(k, 1.0), (k, -1.0)]).collect();
    let threads = std::thread::available_parallelism().map_or(1, |t| t.get()).min(todo.len()).max(1);
    let next = AtomicUsize::new(0);
    let worst_rank = Convergence::Diverged.rank();
    let parts: Vec<Vec<u8>> = std::thread::scope(|sc| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                sc.spawn(|| {
                    let mut out = vec![0u8; n];
                    while let Some(&(k, sign)) = todo.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let mut pts = points.to_vec();
                        pts[k] = perturb(&points[k], sign);
                        match build(&pts) {
                            Some(t) if t.rows() == n => {
                                for (node, r) in out.iter_mut().enumerate() {
                                    if differs(base.node_values(node), t.node_values(node)) {
                                        *r = (*r).max(ranks[k]);
                                    }
                                }
                            }
                            _ => out.iter_mut().for_each(|r| *r = (*r).max(ranks[k])),
                        }
                    }
                    out
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap_or_else(|_| vec![worst_rank; n])).collect()
    });
    let mut out = vec![0u8; n];
    for p in parts {
        for (o, r) in out.iter_mut().zip(p) {
            *o = (*o).max(r);
        }
    }
    out
}

fn status_of_rank(r: u8) -> Option<Convergence> {
    Convergence::from_rank(r)
}

/// The Mach columns around `mach`: `(lower, upper, exactly_on_one, outside)`.
fn mach_bracket(machs: &[f64], mach: f64) -> (usize, usize, bool, bool) {
    let n = machs.len();
    if mach < machs[0] - EPS {
        return (0, 0, false, true);
    }
    if mach > machs[n - 1] + EPS {
        return (n - 1, n - 1, false, true);
    }
    let hi = machs.partition_point(|&m| m < mach - EPS).min(n - 1);
    if (machs[hi] - mach).abs() <= EPS {
        return (hi, hi, true, false);
    }
    (hi.saturating_sub(1), hi, false, false)
}

// ---------------------------------------------------------------- axisymmetric

/// One usable Mach column: the angles of attack the builder interpolates along.
#[derive(Debug, Clone, PartialEq)]
pub struct Column {
    pub mach: f64,
    /// Ascending angle of attack \[deg\] of the points with coefficients (negative angles of the `single` and `offset`
    /// alpha modes included).
    pub alphas: Vec<f64>,
}

impl Column {
    /// Highest computed angle of attack.
    fn alpha_max(&self) -> f64 {
        self.alphas.last().copied().unwrap_or(0.0)
    }
}

/// The usable columns of an axisymmetric table from the points the builder consumed (`points`, after the alpha mode).
/// `usable_machs` are the Mach numbers of the columns the builder used (`TableFill::slopes`).
pub fn axisym_columns(points: &[SolvedPoint], usable_machs: &[f64]) -> Vec<Column> {
    let mut cols: Vec<Column> = Vec::new();
    for &m in usable_machs {
        let mut alphas: Vec<f64> = points.iter().filter(|p| p.mach == m && p.coeffs.is_some()).map(|p| p.alpha_deg).collect();
        alphas.sort_by(|p, q| p.partial_cmp(q).unwrap_or(std::cmp::Ordering::Equal));
        if alphas.iter().any(|&a| a > 0.0) {
            cols.push(Column { mach: m, alphas });
        }
    }
    cols.sort_by(|a, b| a.mach.partial_cmp(&b.mach).unwrap_or(std::cmp::Ordering::Equal));
    cols
}

/// The quality map and the computed hull of an axisymmetric table on the grid `machs` x `alphas` (degrees).
/// `status` holds the status rank of every node ([`dependence`]).
pub fn axisym_map(machs: &[f64], alphas: &[f64], cols: &[Column], status: &[u8]) -> (QualityMap, ComputedHull) {
    if cols.is_empty() {
        return (QualityMap::uniform(Origin::Model, machs.len() * alphas.len()), ComputedHull::default());
    }
    let cm: Vec<f64> = cols.iter().map(|c| c.mach).collect();
    let mut nodes = Vec::with_capacity(machs.len() * alphas.len());
    for (i, &m) in machs.iter().enumerate() {
        let (lo, hi, on, outside) = mach_bracket(&cm, m);
        for (j, &a) in alphas.iter().enumerate() {
            let beyond = [&cols[lo], &cols[hi]].iter().any(|c| a > c.alpha_max() + EPS);
            let origin = if outside {
                Origin::Extrapolated
            } else if beyond {
                Origin::Empirical
            } else if on && cols[lo].alphas.iter().any(|&p| (p - a).abs() <= EPS) {
                Origin::Computed
            } else {
                Origin::Interpolated
            };
            nodes.push(NodeQuality::new(origin, status.get(i * alphas.len() + j).copied().and_then(status_of_rank)));
        }
    }
    let hull =
        ComputedHull { mach: Some([cm[0], cm[cm.len() - 1]]), alpha_deg: Some([0.0, cols.iter().map(Column::alpha_max).fold(0.0, f64::max)]), beta_deg: None };
    (QualityMap::from_nodes(nodes), hull)
}

// ---------------------------------------------------------------- general

fn key(a: f64, b: f64) -> (i64, i64) {
    ((a * 1e6).round() as i64, (b * 1e6).round() as i64)
}

/// One usable Mach column of a general table: the completed (alpha, beta) points the builder interpolates.
#[derive(Debug, Clone)]
pub struct GColumn {
    pub mach: f64,
    /// Bounding rectangle of the completed points `[alpha_min, alpha_max, beta_min, beta_max]` \[deg\].
    region: [f64; 4],
    keys: BTreeSet<(i64, i64)>,
}

/// The usable columns of a general table. `usable_machs` are the Mach numbers of the columns the builder used
/// (`GeneralFill::slopes`); the completion by the mirror symmetries follows `crate::general`.
pub fn general_columns(raw: &[RawCase], usable_machs: &[f64], shape: ShapeSymmetry) -> Vec<GColumn> {
    let (mz, my) = match shape {
        ShapeSymmetry::Axisymmetric => (true, true),
        ShapeSymmetry::PitchPlane => (false, true),
        _ => (false, false),
    };
    let mut out = Vec::new();
    for &m in usable_machs {
        let mut keys = BTreeSet::new();
        for c in raw.iter().filter(|c| c.has_result && c.mach == m) {
            keys.insert(key(c.alpha_deg, c.beta_deg));
            if mz {
                keys.insert(key(-c.alpha_deg, c.beta_deg));
            }
            if my {
                keys.insert(key(c.alpha_deg, -c.beta_deg));
            }
            if mz && my {
                keys.insert(key(-c.alpha_deg, -c.beta_deg));
            }
        }
        if keys.is_empty() {
            continue;
        }
        let mut region = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        for &(a, b) in &keys {
            let (ad, bd) = (a as f64 * 1e-6, b as f64 * 1e-6);
            region = [region[0].min(ad), region[1].max(ad), region[2].min(bd), region[3].max(bd)];
        }
        out.push(GColumn { mach: m, region, keys });
    }
    out.sort_by(|a, b| a.mach.partial_cmp(&b.mach).unwrap_or(std::cmp::Ordering::Equal));
    out
}

/// The quality map and the computed hull of a general table on the grid `machs` x `alphas` x `betas` (degrees).
/// `status` holds the status rank of every node ([`dependence`]).
pub fn general_map(machs: &[f64], alphas: &[f64], betas: &[f64], cols: &[GColumn], status: &[u8]) -> (QualityMap, ComputedHull) {
    if cols.is_empty() {
        return (QualityMap::uniform(Origin::Model, machs.len() * alphas.len() * betas.len()), ComputedHull::default());
    }
    let cm: Vec<f64> = cols.iter().map(|c| c.mach).collect();
    let mut nodes = Vec::with_capacity(machs.len() * alphas.len() * betas.len());
    for (i, &m) in machs.iter().enumerate() {
        let (lo, hi, on, outside) = mach_bracket(&cm, m);
        for (j, &a) in alphas.iter().enumerate() {
            for (k, &b) in betas.iter().enumerate() {
                let beyond = [&cols[lo], &cols[hi]].iter().any(|c| {
                    let r = c.region;
                    (a - a.clamp(r[0], r[1])).abs() > EPS || (b - b.clamp(r[2], r[3])).abs() > EPS
                });
                let origin = if outside {
                    Origin::Extrapolated
                } else if beyond {
                    Origin::Empirical
                } else if on && cols[lo].keys.contains(&key(a, b)) {
                    Origin::Computed
                } else {
                    Origin::Interpolated
                };
                let node = (i * alphas.len() + j) * betas.len() + k;
                nodes.push(NodeQuality::new(origin, status.get(node).copied().and_then(status_of_rank)));
            }
        }
    }
    let span = |f: fn(&GColumn) -> [f64; 2]| {
        let lo = cols.iter().map(|c| f(c)[0]).fold(f64::INFINITY, f64::min);
        let hi = cols.iter().map(|c| f(c)[1]).fold(f64::NEG_INFINITY, f64::max);
        [lo, hi]
    };
    let hull = ComputedHull {
        mach: Some([cm[0], cm[cm.len() - 1]]),
        alpha_deg: Some(span(|c| [c.region[0], c.region[1]])),
        beta_deg: Some(span(|c| [c.region[2], c.region[3]])),
    };
    (QualityMap::from_nodes(nodes), hull)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{AlphaMode, FlowModel};
    use aero::{AeroModel, AeroOptions, Extrapolation};
    use geom::sample::SampleRocket;
    use geom::{extract, ExtractOptions};

    fn model(mach_max: f64, mach_step: f64) -> AeroModel {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        AeroModel::new(g, AeroOptions { mach_max, mach_step, alpha_max_deg: 24.0, alpha_step_deg: 2.0, ..Default::default() })
    }

    /// Analytic axisymmetric case (CN odd in alpha, the centre of pressure moving with Mach).
    fn coeffs(m: f64, a: f64) -> BodyCoeffs {
        let cn = (2.0 + 0.3 * m) * (2.0 * a.to_radians()).sin();
        BodyCoeffs { cn, ca: 0.2 + 0.1 * m + 0.002 * a * a, mom: cn * (1.0 + 0.05 * m) }
    }

    fn matrix(machs: &[f64], alphas: &[f64], has_result: impl Fn(f64, f64) -> bool) -> Vec<SolvedPoint> {
        machs
            .iter()
            .flat_map(|&m| alphas.iter().map(move |&a| (m, a)))
            .map(|(m, a)| SolvedPoint { mach: m, alpha_deg: a, coeffs: has_result(m, a).then(|| coeffs(m, a)) })
            .collect()
    }

    /// Builds the table of `pts` as the CFD stage does (alpha mode, then the builder).
    fn build_axisym(pts: &[SolvedPoint], model: &AeroModel, mode: AlphaMode) -> Option<(AeroTable, Vec<SolvedPoint>, Vec<f64>)> {
        let (p, _) = crate::table::apply_alpha_mode(pts, mode);
        let (t, fill) = crate::table::build_from_points(&p, model, FlowModel::Euler, "h".into(), Extrapolation::Linear).ok()?;
        Some((t, p, fill.slopes.iter().map(|s| s.0).collect()))
    }

    /// Status ranks of the nodes with the status `ranks` per case, measured through the builder.
    fn measure(pts: &[SolvedPoint], ranks: &[u8], model: &AeroModel, mode: AlphaMode) -> Vec<u8> {
        let (base, _, _) = build_axisym(pts, model, mode).unwrap();
        let build = |p: &[SolvedPoint]| build_axisym(p, model, mode).map(|r| r.0);
        dependence(&base, pts, ranks, &perturb_point, &build)
    }

    fn at(q: &QualityMap, machs: &[f64], alphas: &[f64], m: f64, a: f64) -> NodeQuality {
        let i = machs.iter().position(|&x| (x - m).abs() < 1e-9).unwrap();
        let j = alphas.iter().position(|&x| (x - a).abs() < 1e-9).unwrap();
        q.node(i * alphas.len() + j).unwrap()
    }

    const MACHS: [f64; 3] = [0.5, 1.0, 2.0];
    const ALPHAS: [f64; 4] = [0.0, 4.0, 8.0, 12.0];

    /// Tolerance of the independent check: a node counts as changed by a case when it moves by this much (relative),
    /// well above the tolerance of [`dependence`] itself, so that the map may only be wider than the check, not narrower.
    const CHECK: f64 = 1e-9;

    #[test]
    fn a_synthetic_case_set_with_a_hole_and_an_unconverged_point() {
        // Cases Mach 0.5, 1.0, 2.0 x alpha 0, 4, 8, 12. The case (1.0, 8) is stalled, (2.0, 4) failed (a hole).
        let m = model(2.5, 0.25);
        let pts = matrix(&MACHS, &ALPHAS, |m, a| (m, a) != (2.0, 4.0));
        let ranks: Vec<u8> = pts
            .iter()
            .map(|p| {
                if p.coeffs.is_none() {
                    0
                } else if (p.mach, p.alpha_deg) == (1.0, 8.0) {
                    Convergence::Stalled.rank()
                } else {
                    Convergence::Converged.rank()
                }
            })
            .collect();
        let (t, p, usable) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        assert_eq!(usable, MACHS);
        let cols = axisym_columns(&p, &usable);
        assert_eq!(cols[2].alphas, [0.0, 8.0, 12.0], "the failed case is a hole");
        let status = measure(&pts, &ranks, &m, AlphaMode::Single);
        let (machs, alphas) = (&t.meta.machs, &t.meta.alphas_deg);
        let (q, hull) = axisym_map(machs, alphas, &cols, &status);
        assert_eq!(q.len(), machs.len() * alphas.len());
        let n = |mach, a| at(&q, machs, alphas, mach, a);
        let (conv, stalled) = (Some(Convergence::Converged), Some(Convergence::Stalled));
        // The stalled case: computed, with its own status.
        assert_eq!(n(1.0, 8.0), NodeQuality::new(Origin::Computed, stalled));
        // The slope at zero angle of the Mach 1.0 column comes from its two lowest positive angles (4 and 8 deg) and sets
        // the normal-force slope and the damping at every angle: even the zero-angle node depends on the stalled case.
        assert_eq!(n(1.0, 0.0), NodeQuality::new(Origin::Computed, stalled));
        assert_eq!(n(1.0, 12.0), NodeQuality::new(Origin::Computed, stalled));
        // The cubics reach across Mach: the nodes between 0.5 and 2.0 depend on it, and so does the interpolation at 0.75.
        assert_eq!(n(1.5, 2.0), NodeQuality::new(Origin::Interpolated, stalled));
        assert_eq!(n(0.75, 6.0), NodeQuality::new(Origin::Interpolated, stalled));
        // A node on a column of its own depends on that column only.
        assert_eq!(n(0.5, 4.0), NodeQuality::new(Origin::Computed, conv));
        assert_eq!(n(2.0, 12.0), NodeQuality::new(Origin::Computed, conv));
        // The failed case is a hole: its node is interpolated across it.
        assert_eq!(n(2.0, 4.0).origin, Origin::Interpolated);
        // Above the highest computed angle the model continues the CFD value of the edge.
        assert_eq!(n(0.5, 14.0), NodeQuality::new(Origin::Empirical, conv));
        // Outside the computed Mach range the table holds the edge column.
        assert_eq!(n(0.0, 0.0), NodeQuality::new(Origin::Extrapolated, conv));
        assert_eq!(n(2.5, 4.0), NodeQuality::new(Origin::Extrapolated, conv));
        assert_eq!((hull.mach, hull.alpha_deg, hull.beta_deg), (Some([0.5, 2.0]), Some([0.0, 12.0]), None));
    }

    /// A case perturbed differently from [`dependence`] (another direction and size), for the independent check.
    fn nudge(p: &SolvedPoint) -> SolvedPoint {
        SolvedPoint { coeffs: p.coeffs.map(|c| BodyCoeffs { cn: c.cn * 1.05 + 0.01, ca: c.ca * 1.05 + 0.01, mom: c.mom * 1.12 + 0.01 }), ..*p }
    }

    /// Every node that changes when one case changes is flagged with that case's status: the check that the map
    /// under-reported (the corners of the cell) is gone. The perturbation here differs from the one that makes the map.
    fn no_changed_node_is_missed(pts: &[SolvedPoint], model: &AeroModel, mode: AlphaMode) {
        let (base, _, _) = build_axisym(pts, model, mode).unwrap();
        let n = base.rows();
        let (mut changed_total, mut missed_total, mut over_total) = (0, 0, 0);
        for k in (0..pts.len()).filter(|&k| pts[k].coeffs.is_some()) {
            // Only case k is unconverged: the ranks of the map say which nodes it reaches.
            let ranks: Vec<u8> = pts
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    if p.coeffs.is_none() {
                        0
                    } else if i == k {
                        Convergence::Stalled.rank()
                    } else {
                        Convergence::Converged.rank()
                    }
                })
                .collect();
            let flagged = measure(pts, &ranks, model, mode);
            let mut moved = pts.to_vec();
            moved[k] = nudge(&pts[k]);
            let (t1, _, _) = build_axisym(&moved, model, mode).unwrap();
            for (i, f) in flagged.iter().enumerate().take(n) {
                let changed = differs_by(base.node_values(i), t1.node_values(i), CHECK);
                let is_flagged = *f == Convergence::Stalled.rank();
                changed_total += usize::from(changed);
                missed_total += usize::from(changed && !is_flagged);
                over_total += usize::from(!changed && is_flagged);
            }
        }
        assert!(changed_total > 0);
        assert_eq!(missed_total, 0, "{mode:?}: nodes changed by a case without being flagged by it ({changed_total} changes)");
        eprintln!("STATS {mode:?}: changed {changed_total} missed {missed_total} over {over_total}");
        assert!(over_total * 10 <= changed_total, "{mode:?}: {over_total} nodes flagged without a change against {changed_total} changes");
    }

    #[test]
    fn no_node_that_a_case_changes_goes_unflagged_axisymmetric() {
        let m = model(3.0, 0.25);
        let machs = [0.5, 1.0, 1.5, 2.0, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        no_changed_node_is_missed(&matrix(&machs, &alphas, |_, _| true), &m, AlphaMode::Single);
        no_changed_node_is_missed(&matrix(&machs, &alphas, |m, a| (m, a) != (1.5, 4.0)), &m, AlphaMode::Single);
        // Mirror and offset modes: the pairs and the zero-angle case are part of the dependence.
        let both: Vec<f64> = [-8.0, -4.0, 0.0, 4.0, 8.0, 12.0].to_vec();
        no_changed_node_is_missed(&matrix(&[0.5, 1.0, 2.0], &both, |_, a| a != -8.0), &m, AlphaMode::Mirror);
        no_changed_node_is_missed(&matrix(&[0.5, 1.0, 2.0], &both, |_, _| true), &m, AlphaMode::Offset);
    }

    #[test]
    fn the_cell_corners_were_not_enough() {
        // The case that the corner rule missed: the stalled case at (1.0, 8) changes the zero-angle node of its column.
        let m = model(2.5, 0.25);
        let pts = matrix(&MACHS, &ALPHAS, |_, _| true);
        let k = pts.iter().position(|p| (p.mach, p.alpha_deg) == (1.0, 8.0)).unwrap();
        let ranks: Vec<u8> = (0..pts.len()).map(|i| if i == k { Convergence::Stalled.rank() } else { 0 }).collect();
        let status = measure(&pts, &ranks, &m, AlphaMode::Single);
        let (t, _, _) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        let na = t.meta.alphas_deg.len();
        let i = t.meta.machs.iter().position(|&x| x == 1.0).unwrap();
        assert_eq!(status[i * na], Convergence::Stalled.rank());
        let flagged = status.iter().filter(|&&r| r > 0).count();
        assert!(flagged > 3 * na, "the case reaches many more nodes than its own: {flagged}");
    }

    #[test]
    fn the_table_builder_and_the_quality_map_agree_on_the_columns() {
        let m = model(2.5, 0.25);
        // Mach 1.0 has no angle above zero (all failed): its column is not usable.
        let pts = matrix(&MACHS, &ALPHAS, |m, a| !(m == 1.0 && a > 0.0));
        let (t, p, usable) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        assert_eq!(usable, [0.5, 2.0]);
        let cols = axisym_columns(&p, &usable);
        assert_eq!(cols.iter().map(|c| c.mach).collect::<Vec<_>>(), usable);
        let ranks: Vec<u8> = pts.iter().map(|p| if p.coeffs.is_some() { 1 } else { 0 }).collect();
        let status = measure(&pts, &ranks, &m, AlphaMode::Single);
        let (q, hull) = axisym_map(&t.meta.machs, &t.meta.alphas_deg, &cols, &status);
        assert_eq!(q.len(), t.rows());
        assert_eq!(hull.mach, Some([0.5, 2.0]));
        // The table is built for Mach 1.0 from the neighbours: interpolated, not computed, though a case was run there.
        let (machs, alphas) = (&t.meta.machs, &t.meta.alphas_deg);
        assert_eq!(at(&q, machs, alphas, 1.0, 4.0).origin, Origin::Interpolated);
        assert_eq!(at(&q, machs, alphas, 0.5, 4.0).origin, Origin::Computed);
        assert_eq!(at(&q, machs, alphas, 0.75, 4.0).origin, Origin::Interpolated);
    }

    /// Time of [`dependence`] on the default case matrix (10 Mach numbers x 6 angles) and the default table grid
    /// (Mach 0 to 3 in steps of 0.02, alpha 0 to 90 deg in steps of 1 deg): `cargo test --release -p cfd -- --ignored
    /// dependence_timing --nocapture`.
    #[test]
    #[ignore = "a timing, not a check"]
    fn dependence_timing_on_the_default_matrix() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions::default());
        let machs = [0.3, 0.6, 0.8, 0.95, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        let pts = matrix(&machs, &alphas, |_, _| true);
        let ranks = vec![Convergence::Converged.rank(); pts.len()];
        let t0 = std::time::Instant::now();
        let (base, _, _) = build_axisym(&pts, &m, AlphaMode::Mirror).unwrap();
        let t_build = t0.elapsed();
        let t1 = std::time::Instant::now();
        let build = |p: &[SolvedPoint]| build_axisym(p, &m, AlphaMode::Mirror).map(|r| r.0);
        let st = dependence(&base, &pts, &ranks, &perturb_point, &build);
        eprintln!(
            "TIMING one build {t_build:.2?}; dependence of {} cases on {} nodes: {:.2?} on {} threads",
            pts.len(),
            base.rows(),
            t1.elapsed(),
            std::thread::available_parallelism().map_or(1, |t| t.get())
        );
        assert!(st.iter().all(|&r| r > 0));
    }

    /// Time of [`dependence`] for a general table: 8 Mach numbers x 5 angles of attack x 3 sideslip angles on the default
    /// general grid (Mach step 0.1 to 3, alpha -180 to 180, beta -90 to 90): `cargo test --release -p cfd -- --ignored
    /// dependence_timing --nocapture`.
    #[test]
    #[ignore = "a timing, not a check"]
    fn dependence_timing_of_a_general_table() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 1.1, 1.6, 2.0, 2.5, 3.0];
        let pts = matrix6(&machs, &[0.0, 2.0, 4.0, 8.0, 12.0], &[0.0, 4.0, 8.0], |_, _, _| true);
        let ranks = vec![Convergence::Converged.rank(); pts.len()];
        let build = |p: &[SolvedPoint6]| {
            let inp = crate::general::GeneralInput {
                points: p,
                roll: &[],
                model: &m,
                flow: FlowModel::Rans,
                source_hash: String::new(),
                extrapolation: Extrapolation::Linear,
                shape: ShapeSymmetry::Axisymmetric,
                average: true,
                offset: false,
                mach_step: 0.1,
                fin_cant_ref_deg: 0.0,
                fin_edges_in_cfd: false,
                base_from_cfd: true,
            };
            crate::general::build_general(&inp).ok().map(|r| r.0)
        };
        let t0 = std::time::Instant::now();
        let base = build(&pts).unwrap();
        let t_build = t0.elapsed();
        let t1 = std::time::Instant::now();
        let st = dependence(&base, &pts, &ranks, &perturb_point6, &build);
        eprintln!(
            "TIMING one build {t_build:.2?}; dependence of {} cases on {} nodes: {:.2?} on {} threads",
            pts.len(),
            base.rows(),
            t1.elapsed(),
            std::thread::available_parallelism().map_or(1, |t| t.get())
        );
        assert!(st.iter().any(|&r| r > 0));
    }

    #[test]
    fn a_failed_build_flags_every_node() {
        let m = model(2.5, 0.25);
        let pts = matrix(&MACHS, &ALPHAS, |_, _| true);
        let (base, _, _) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        let ranks = vec![Convergence::Unfinished.rank(); pts.len()];
        let st = dependence(&base, &pts, &ranks, &perturb_point, &|_: &[SolvedPoint]| None);
        assert!(st.iter().all(|&r| r == Convergence::Unfinished.rank()));
        // No case with coefficients: nothing to judge.
        let st = dependence(&base, &pts, &vec![0u8; pts.len()], &perturb_point, &|_: &[SolvedPoint]| None);
        assert!(st.iter().all(|&r| r == 0));
    }

    /// Analytic six-component case of a doubly symmetric body.
    fn coeffs6(m: f64, a: f64, b: f64) -> BodyCoeffs6 {
        let (ar, br) = (a.to_radians(), b.to_radians());
        let lat = (ar.sin().powi(2) + br.sin().powi(2)).sqrt();
        let cn = (2.0 + 0.3 * m) * lat;
        let (ey, ez) = if lat > 1e-12 { (br.sin() / lat, ar.sin() / lat) } else { (0.0, 0.0) };
        let (cy, cz) = (-cn * ey, -cn * ez);
        let xcp = 1.0 + 0.05 * m;
        BodyCoeffs6 { cx: -(0.2 + 0.1 * m + 0.002 * (a * a + b * b)), cy, cz, cl: 0.0, cm: xcp * cz / 0.1, cn: -xcp * cy / 0.1 }
    }

    fn matrix6(machs: &[f64], alphas: &[f64], betas: &[f64], has_result: impl Fn(f64, f64, f64) -> bool) -> Vec<SolvedPoint6> {
        let mut v = Vec::new();
        for &m in machs {
            for &a in alphas {
                for &b in betas {
                    v.push(SolvedPoint6 { mach: m, alpha_deg: a, beta_deg: b, coeffs: has_result(m, a, b).then(|| coeffs6(m, a, b)) });
                }
            }
        }
        v
    }

    fn build_general_table(pts: &[SolvedPoint6], model: &AeroModel, shape: ShapeSymmetry, average: bool, offset: bool) -> Option<(AeroTable, Vec<f64>)> {
        let inp = crate::general::GeneralInput {
            points: pts,
            roll: &[],
            model,
            flow: FlowModel::Rans,
            source_hash: "h".into(),
            extrapolation: Extrapolation::Linear,
            shape,
            average,
            offset,
            mach_step: 0.25,
            fin_cant_ref_deg: 0.0,
            fin_edges_in_cfd: false,
            base_from_cfd: true,
        };
        let (t, fill) = crate::general::build_general(&inp).map_err(|e| eprintln!("{e:#}")).ok()?;
        Some((t, fill.slopes.iter().map(|s| s.mach).collect()))
    }

    fn nudge6(p: &SolvedPoint6) -> SolvedPoint6 {
        SolvedPoint6 {
            coeffs: p.coeffs.map(|c| BodyCoeffs6 {
                cx: c.cx * 1.05 - 0.01,
                cy: c.cy * 1.05 + 0.01,
                cz: c.cz * 1.05 + 0.01,
                cl: c.cl + 0.01,
                cm: c.cm * 1.12 + 0.01,
                cn: c.cn * 1.12 + 0.01,
            }),
            ..*p
        }
    }

    #[test]
    fn no_node_that_a_case_changes_goes_unflagged_general() {
        let m = model(2.0, 0.5);
        let (machs, betas) = ([0.5, 1.0, 2.0], [0.0, 4.0]);
        for (shape, average, offset) in
            [(ShapeSymmetry::Axisymmetric, true, false), (ShapeSymmetry::PitchPlane, false, true), (ShapeSymmetry::None, true, false)]
        {
            // Without the z mirror symmetry the slope at zero angle needs both signs of the angle of attack.
            let alphas: &[f64] = if shape == ShapeSymmetry::Axisymmetric { &[0.0, 4.0, 8.0] } else { &[-8.0, -4.0, 0.0, 4.0, 8.0] };
            let pts = matrix6(&machs, alphas, &betas, |m, a, b| (m, a, b) != (1.0, 4.0, 4.0));
            let (base, _) = build_general_table(&pts, &m, shape, average, offset).unwrap();
            let n = base.rows();
            let build = |p: &[SolvedPoint6]| build_general_table(p, &m, shape, average, offset).map(|r| r.0);
            let (mut changed_total, mut missed, mut over) = (0usize, 0usize, 0usize);
            for k in (0..pts.len()).filter(|&k| pts[k].coeffs.is_some()) {
                let ranks: Vec<u8> = pts
                    .iter()
                    .enumerate()
                    .map(|(i, p)| {
                        if p.coeffs.is_none() {
                            0
                        } else if i == k {
                            Convergence::Stalled.rank()
                        } else {
                            Convergence::Converged.rank()
                        }
                    })
                    .collect();
                let flagged = dependence(&base, &pts, &ranks, &perturb_point6, &build);
                let mut moved = pts.clone();
                moved[k] = nudge6(&pts[k]);
                let (t1, _) = build_general_table(&moved, &m, shape, average, offset).unwrap();
                for (i, f) in flagged.iter().enumerate().take(n) {
                    let changed = differs_by(base.node_values(i), t1.node_values(i), CHECK);
                    let is_flagged = *f == Convergence::Stalled.rank();
                    changed_total += usize::from(changed);
                    missed += usize::from(changed && !is_flagged);
                    over += usize::from(!changed && is_flagged);
                }
            }
            assert!(changed_total > 0);
            assert_eq!(missed, 0, "{shape:?}: nodes changed by a case without being flagged by it ({changed_total} changes)");
            eprintln!("STATS {shape:?}: changed {changed_total} missed {missed} over {over}");
            assert!(over * 10 <= changed_total, "{shape:?}: {over} nodes flagged without a change against {changed_total} changes");
        }
    }

    #[test]
    fn general_map_regions_images_and_extrapolation() {
        // A doubly symmetric shape: cases at alpha 0, 4 and beta 0, 4 at Mach 0.5 and 1.0; the case (1.0, 4, 4) is unfinished.
        let m = model(2.0, 0.5);
        let (machs, alphas, betas) = ([0.5, 1.0], [0.0, 4.0], [0.0, 4.0]);
        let pts = matrix6(&machs, &alphas, &betas, |_, _, _| true);
        let raw: Vec<RawCase> = pts
            .iter()
            .map(|p| RawCase {
                mach: p.mach,
                alpha_deg: p.alpha_deg,
                beta_deg: p.beta_deg,
                has_result: true,
                status: if (p.mach, p.alpha_deg, p.beta_deg) == (1.0, 4.0, 4.0) { Convergence::Unfinished } else { Convergence::Converged },
            })
            .collect();
        let (t, usable) = build_general_table(&pts, &m, ShapeSymmetry::Axisymmetric, true, false).unwrap();
        let cols = general_columns(&raw, &usable, ShapeSymmetry::Axisymmetric);
        assert_eq!(cols.len(), 2);
        let ranks: Vec<u8> = raw.iter().map(RawCase::rank).collect();
        let build = |p: &[SolvedPoint6]| build_general_table(p, &m, ShapeSymmetry::Axisymmetric, true, false).map(|r| r.0);
        let status = dependence(&t, &pts, &ranks, &perturb_point6, &build);
        let (q, hull) = general_map(&t.meta.machs, &t.meta.alphas_deg, &t.meta.betas_deg, &cols, &status);
        assert_eq!(q.len(), t.rows());
        let (nm, na, nb) = (t.meta.machs.len(), t.meta.alphas_deg.len(), t.meta.betas_deg.len());
        assert_eq!(nm * na * nb, t.rows());
        let n = |mach: f64, a: f64, b: f64| {
            let i = t.meta.machs.iter().position(|&x| (x - mach).abs() < 1e-9).unwrap();
            let j = t.meta.alphas_deg.iter().position(|&x| (x - a).abs() < 1e-9).unwrap();
            let k = t.meta.betas_deg.iter().position(|&x| (x - b).abs() < 1e-9).unwrap();
            q.node((i * na + j) * nb + k).unwrap()
        };
        // The mirror images of the solved points are computed too (the same flow).
        assert_eq!(n(0.5, -4.0, -4.0).origin, Origin::Computed);
        assert_eq!(n(1.0, -4.0, 4.0).origin, Origin::Computed);
        assert_eq!(n(1.0, -4.0, 4.0).convergence, Some(Convergence::Unfinished), "the image of the unfinished case");
        // Outside the rectangle of computed angles: the model fill, anchored at the edge.
        assert_eq!(n(0.5, 8.0, 0.0).origin, Origin::Empirical);
        assert_eq!(n(0.5, 30.0, 30.0).origin, Origin::Empirical);
        // Outside the computed Mach range, the edge column is held.
        assert_eq!(n(0.0, 0.0, 0.0).origin, Origin::Extrapolated);
        assert_eq!(n(2.0, 0.0, 0.0).origin, Origin::Extrapolated);
        assert_eq!(n(0.75, 0.0, 0.0).origin, Origin::Interpolated);
        assert_eq!((hull.mach, hull.alpha_deg, hull.beta_deg), (Some([0.5, 1.0]), Some([-4.0, 4.0]), Some([-4.0, 4.0])));
    }

    fn outcome(mach: f64, alpha: f64, roll_hat: f64, status: Option<Status>) -> crate::runner::CaseOutcome {
        use crate::case::{CaseResult, CaseSpec};
        use crate::convergence::Classification;
        let result = status.map(|s| {
            let mut r: CaseResult = serde_json::from_value(serde_json::json!({
                "input_hash": "h", "mach": mach, "alpha_deg": alpha, "coeffs": {"cn": 0.1, "ca": 0.3, "mom": 0.1},
                "iterations": 100, "converged": true, "residual_first": -1.0, "residual_last": -8.0, "wall_seconds": 1.0
            }))
            .unwrap();
            r.convergence = Classification { status: s, ..Default::default() };
            r
        });
        let assessment = Classification { status: Status::Diverged, ..Default::default() };
        crate::runner::CaseOutcome {
            spec: CaseSpec { mach, alpha_deg: alpha, beta_deg: 0.0, roll_hat },
            result,
            error: None,
            cached: false,
            warm: false,
            assessment,
        }
    }

    #[test]
    fn raw_cases_take_the_status_of_the_result_or_of_the_failed_run_and_leave_out_the_roll_pairs() {
        let results = vec![
            outcome(0.5, 0.0, 0.0, Some(Status::Converged)),
            outcome(0.5, 4.0, 0.0, Some(Status::LimitCycle)),
            outcome(0.5, 8.0, 0.0, None),
            outcome(0.5, 0.0, 0.01, Some(Status::Converged)),
        ];
        let raw = raw_cases(&results);
        assert_eq!(raw.len(), 3, "the roll case is not a case of the table");
        assert_eq!((raw[0].has_result, raw[0].status), (true, Convergence::Converged));
        assert_eq!((raw[1].has_result, raw[1].status), (true, Convergence::LimitCycle));
        assert_eq!((raw[2].has_result, raw[2].status), (false, Convergence::Diverged), "a failed case carries the classification of the history it left");
        assert_eq!(raw.iter().map(RawCase::rank).collect::<Vec<_>>(), [1, 5, 0], "a case without coefficients cannot change a node");
        let counts = case_counts(results.iter().map(|r| (r.result.is_none(), convergence_of(r.convergence().status))));
        assert_eq!((counts.total, counts.failed, counts.converged, counts.limit_cycle, counts.diverged), (4, 1, 2, 1, 1));
    }

    #[test]
    fn case_counts_follow_the_statuses() {
        let c = case_counts([(false, Convergence::Converged), (false, Convergence::Stalled), (true, Convergence::Unknown), (true, Convergence::Diverged)]);
        assert_eq!((c.total, c.failed, c.converged, c.stalled, c.unknown, c.diverged, c.unconverged()), (4, 2, 1, 1, 1, 1, 2));
    }
}
