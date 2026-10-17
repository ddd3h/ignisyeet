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
//! dependence through the real table builder: it changes each coefficient of one case, builds the table again, and marks the
//! nodes that move by at least [`INFLUENCE_THRESHOLD`] of the case's change (the influences of the coefficients added,
//! over several sizes of the change: the builders are not linear). The status of a node is the worst status of the cases
//! it depends on. A node that no case reaches has no status.
//!
//! The roll pairs (`roll_damping`) enter the roll damping `clp` only; they are not cases of the table's coefficients and
//! are not part of the dependence.

use crate::config::ShapeSymmetry;
use crate::convergence::Status;
use crate::general::SolvedPoint6;
use crate::table::SolvedPoint;
use aero::quality::{CaseCounts, ComputedHull, Convergence, NodeQuality, Origin, QualityMap, INFLUENCE_THRESHOLD};
use aero::AeroTable;
use std::collections::BTreeSet;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Tolerance of node and case positions (the grid is built as `lo + (hi - lo) i / n`).
const EPS: f64 = 1e-9;

/// The relative changes of a case that [`dependence`] tries (each up and down): the steps of the cubic limiter and of the
/// slope fallback of the builders fall at different sizes, so an error of 3 % reaches nodes that one of 1 % does not.
const STEPS: [f64; 5] = [0.01, 0.02, 0.05, 0.10, 0.20];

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

/// The coefficients of a case of an axisymmetric table (`cn`, `ca`, the nose moment) and of a general table (`cx`, `cy`,
/// `cz`, `cl`, `cm`, `cn`).
pub const POINT_COMPONENTS: usize = 3;
pub const POINT6_COMPONENTS: usize = 6;

/// A case with coefficient `comp` moved by the relative step `rel` (`rel (1 + |value|)`; negative: down).
pub fn perturb_point(p: &SolvedPoint, comp: usize, rel: f64) -> SolvedPoint {
    let d = |v: f64| v + rel * (1.0 + v.abs());
    let mut c = p.coeffs;
    if let Some(c) = c.as_mut() {
        match comp {
            0 => c.cn = d(c.cn),
            1 => c.ca = d(c.ca),
            _ => c.mom = d(c.mom),
        }
    }
    SolvedPoint { coeffs: c, ..*p }
}

/// [`perturb_point`] for a six-component case.
pub fn perturb_point6(p: &SolvedPoint6, comp: usize, rel: f64) -> SolvedPoint6 {
    let d = |v: f64| v + rel * (1.0 + v.abs());
    let mut c = p.coeffs;
    if let Some(c) = c.as_mut() {
        match comp {
            0 => c.cx = d(c.cx),
            1 => c.cy = d(c.cy),
            2 => c.cz = d(c.cz),
            3 => c.cl = d(c.cl),
            4 => c.cm = d(c.cm),
            _ => c.cn = d(c.cn),
        }
    }
    SolvedPoint6 { coeffs: c, ..*p }
}

/// The largest relative change `|a - b| / (1 + |a|)` of the stored values of a node (infinite when a value is not a number).
pub fn node_change(a: &[f64], b: &[f64]) -> f64 {
    if a.len() != b.len() {
        return f64::INFINITY;
    }
    a.iter().zip(b).map(|(x, y)| (x - y).abs() / (1.0 + x.abs())).fold(0.0, |m, c| if c.is_nan() { f64::INFINITY } else { m.max(c) })
}

/// The status rank of every node of `base`: the highest rank among the cases the node depends on (0: no case).
///
/// The influence of a case on a node is the largest relative change of the node's stored values divided by the relative
/// change of the case that caused it. The coefficients of a case can each be off in their own direction (the centre of
/// pressure, a ratio of two of them, moves only when they differ), so each coefficient is changed alone and the
/// influences add up: the worst case of the errors of one case. For each coefficient the largest influence over the
/// steps in [`STEPS`] (1 to 20 %, up and down) counts: the builders are not linear (the monotone cubics limit their
/// slopes, the slope at zero angle falls back to a secant, the axial force is clamped at zero), so a small step does not
/// tell where a large error reaches, the union over the steps does. A node depends on the case when the influence reaches
/// [`INFLUENCE_THRESHOLD`].
///
/// `points` are the cases as the builder takes them (before the alpha mode and the mirror completion, which are part of
/// `build`), `ranks[k]` the status rank of case `k` ([`RawCase::rank`], 0: no coefficients), `components` the number of
/// coefficients of a case and `perturb(case, coefficient, rel)` the case with one coefficient moved. A build that fails
/// cannot be judged: all nodes get the rank then. The cases run on all available cores.
///
/// Cost: `10 x components` table builds per case with coefficients (see the timing tests); the CFD run itself takes hours.
pub fn dependence<P: Clone + Send + Sync>(
    base: &AeroTable,
    points: &[P],
    ranks: &[u8],
    components: usize,
    perturb: &(dyn Fn(&P, usize, f64) -> P + Sync),
    build: &(dyn Fn(&[P]) -> Option<AeroTable> + Sync),
) -> Vec<u8> {
    /// What is known of one case while its coefficients are being judged.
    struct Slot {
        /// The sum over the coefficients judged so far of the largest influence on every node (empty until the first).
        influence: Vec<f64>,
        left: usize,
        failed: bool,
    }
    let n = base.rows();
    let cases: Vec<usize> = (0..points.len().min(ranks.len())).filter(|&k| ranks[k] > 0).collect();
    // One task per coefficient of every case, taken in order, so that few cases still keep every core busy.
    let tasks: Vec<(usize, usize)> = cases.iter().flat_map(|&k| (0..components).map(move |c| (k, c))).collect();
    let slots: Vec<std::sync::Mutex<Slot>> =
        (0..points.len()).map(|_| std::sync::Mutex::new(Slot { influence: Vec::new(), left: components, failed: false })).collect();
    let threads = std::thread::available_parallelism().map_or(1, |t| t.get()).min(tasks.len()).max(1);
    let next = AtomicUsize::new(0);
    let worst_rank = Convergence::Diverged.rank();
    let parts: Vec<Vec<u8>> = std::thread::scope(|sc| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                sc.spawn(|| {
                    let mut out = vec![0u8; n];
                    while let Some(&(k, comp)) = tasks.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let mut best = vec![0.0f64; n];
                        let mut failed = false;
                        for rel in STEPS.iter().flat_map(|&s| [s, -s]) {
                            let mut pts = points.to_vec();
                            pts[k] = perturb(&points[k], comp, rel);
                            match build(&pts) {
                                Some(t) if t.rows() == n => {
                                    for (node, b) in best.iter_mut().enumerate() {
                                        *b = b.max(node_change(base.node_values(node), t.node_values(node)) / rel.abs());
                                    }
                                }
                                _ => failed = true,
                            }
                        }
                        let mut slot = slots[k].lock().unwrap_or_else(|e| e.into_inner());
                        if slot.influence.is_empty() {
                            slot.influence = vec![0.0; n];
                        }
                        slot.influence.iter_mut().zip(&best).for_each(|(i, b)| *i += b);
                        slot.failed |= failed;
                        slot.left -= 1;
                        if slot.left == 0 {
                            // The last coefficient of the case: its nodes get its rank, and the sums are released.
                            let influence = std::mem::take(&mut slot.influence);
                            for (node, r) in out.iter_mut().enumerate() {
                                if slot.failed || influence[node] >= INFLUENCE_THRESHOLD {
                                    *r = (*r).max(ranks[k]);
                                }
                            }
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
    use crate::forces::{BodyCoeffs, BodyCoeffs6};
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
        dependence(&base, pts, ranks, POINT_COMPONENTS, &perturb_point, &build)
    }

    fn at(q: &QualityMap, machs: &[f64], alphas: &[f64], m: f64, a: f64) -> NodeQuality {
        let i = machs.iter().position(|&x| (x - m).abs() < 1e-9).unwrap();
        let j = alphas.iter().position(|&x| (x - a).abs() < 1e-9).unwrap();
        q.node(i * alphas.len() + j).unwrap()
    }

    const MACHS: [f64; 3] = [0.5, 1.0, 2.0];
    const ALPHAS: [f64; 4] = [0.0, 4.0, 8.0, 12.0];

    /// The relative size of the changes of an independent check ([`nudge`], [`nudge6`] move a coefficient by at most this).
    const NUDGE: f64 = 0.12;

    /// The nodes that a change of a case by the relative size `rel` moves noticeably: by at least the influence threshold
    /// of the change. The check of the map: the map must flag every one of them.
    fn influenced(base: &AeroTable, moved: &AeroTable, rel: f64) -> Vec<bool> {
        (0..base.rows()).map(|i| node_change(base.node_values(i), moved.node_values(i)) >= INFLUENCE_THRESHOLD * rel).collect()
    }

    /// A deterministic generator of numbers in [0, 1) for the random errors of the checks.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
        }

        /// A signed relative error of 0.5 to 15.5 %.
        fn error(&mut self) -> f64 {
            (if self.next() < 0.5 { -1.0 } else { 1.0 }) * (0.005 + 0.15 * self.next())
        }
    }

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

    /// A transonic-looking field that is not monotone: a bump in CNa and CA around Mach 1.05, the centre of pressure
    /// moving forward through it, and the normal force bending over with the angle. The builders branch on such data (the
    /// cubic limiter, the fallback of the slope at zero angle).
    fn bump(m: f64, a: f64) -> BodyCoeffs {
        let bump = (-((m - 1.05) / 0.3).powi(2)).exp();
        let cn = (2.2 + 0.5 * bump + 0.15 * m) * (2.0 * a.to_radians()).sin() * (1.0 - 0.004 * a);
        let xcp = 1.05 + 0.04 * m - 0.12 * bump;
        BodyCoeffs { cn, ca: 0.18 + 0.30 * bump + 0.05 * m + 0.0015 * a * a, mom: cn * xcp }
    }

    /// A random error of a case, as an engineer would see it from an unconverged run: every coefficient off by its own
    /// 0.5 to 15.5 % (the sign random). Returns the case and the largest relative error.
    fn random_error(p: &SolvedPoint, rng: &mut Lcg) -> (SolvedPoint, f64) {
        let c = p.coeffs.unwrap();
        let (e1, e2, e3) = (rng.error(), rng.error(), rng.error());
        let d = |v: f64, e: f64| v + e * (1.0 + v.abs());
        (SolvedPoint { coeffs: Some(BodyCoeffs { cn: d(c.cn, e1), ca: d(c.ca, e2), mom: d(c.mom, e3) }), ..*p }, e1.abs().max(e2.abs()).max(e3.abs()))
    }

    /// The map against random errors of every case of the non-monotone field: the nodes that an error moves by at least
    /// the influence threshold of its size are all flagged. (The steps of a single size, 1 % up and down, miss about 2 % of
    /// the node changes of such errors, up to 9 % of the table for one case; the steps from 1 to 20 % miss none.)
    #[test]
    fn no_error_of_a_case_reaches_a_node_the_map_misses_axisymmetric() {
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, mach_step: 0.05, alpha_max_deg: 24.0, alpha_step_deg: 2.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 0.95, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        let pts: Vec<SolvedPoint> =
            machs.iter().flat_map(|&mm| alphas.iter().map(move |&a| SolvedPoint { mach: mm, alpha_deg: a, coeffs: Some(bump(mm, a)) })).collect();
        let (base, _, _) = build_axisym(&pts, &m, AlphaMode::Single).unwrap();
        let mut rng = Lcg(777);
        let (mut trials, mut moved_total, mut missed_total, mut worst, mut flagged_sum) = (0, 0, 0, 0, 0);
        for k in 0..pts.len() {
            let ranks: Vec<u8> = (0..pts.len()).map(|i| if i == k { Convergence::Stalled.rank() } else { 0 }).collect();
            let flagged = measure(&pts, &ranks, &m, AlphaMode::Single);
            flagged_sum += flagged.iter().filter(|&&r| r == Convergence::Stalled.rank()).count();
            for _ in 0..6 {
                let mut v = pts.clone();
                let (changed, size) = random_error(&pts[k], &mut rng);
                v[k] = changed;
                let (t1, _, _) = build_axisym(&v, &m, AlphaMode::Single).unwrap();
                let moved = influenced(&base, &t1, size);
                let missed = (0..base.rows()).filter(|&i| moved[i] && flagged[i] != Convergence::Stalled.rank()).count();
                trials += 1;
                moved_total += moved.iter().filter(|&&x| x).count();
                missed_total += missed;
                worst = worst.max(missed);
            }
        }
        eprintln!(
            "ORACLE axisymmetric: {trials} trials, {moved_total} nodes moved, missed {missed_total} (worst trial {worst}), a case flags {:.1} % of the table",
            100.0 * flagged_sum as f64 / (pts.len() * base.rows()) as f64
        );
        assert!(moved_total > 0);
        assert_eq!(missed_total, 0, "nodes moved by a random error of a case without being flagged by it (worst trial {worst})");
    }

    /// The threshold, the steps and the sum over the coefficients, on a table that is built by hand from two cases of two
    /// numbers each (the change of a case adds the relative step to one of its numbers).
    #[test]
    fn a_node_depends_on_a_case_only_when_it_moves_by_the_influence_threshold_of_the_change() {
        use aero::table::TableMeta;
        use aero::AeroCoeffs;
        let meta = TableMeta { ref_area: 0.01, ref_diameter: 0.1, length: 1.5, machs: vec![0.0, 1.0], alphas_deg: vec![0.0, 5.0], ..Default::default() };
        // Four nodes with the value 1 (a change of w is an influence of w / 2: the change is divided by 1 + |value|):
        //  node 0: 0.05 x[0] of case 0                       -> influence 0.025, depends on case 0
        //  node 1: 0.005 x[0] of case 0, 0.05 x[1] of case 1 -> case 0 is below the threshold (0.0025), case 1 is not
        //  node 2: 0.2 x[0] of case 0, but only when |x[0]| >= 0.1 (a branch of a builder): found by the 10 and 20 % steps
        //  node 3: 0.012 (x[0] + x[1]) of case 0             -> 0.006 for each number, 0.012 together: depends on case 0
        let build = |x: &[[f64; 2]]| {
            Some(AeroTable::from_fn(meta.clone(), |m, a| {
                let shift = match (m as usize) * 2 + (a / 5.0) as usize {
                    0 => 0.05 * x[0][0],
                    1 => 0.005 * x[0][0] + 0.05 * x[1][1],
                    2 if x[0][0].abs() >= 0.1 => 0.2 * x[0][0],
                    3 => 0.012 * (x[0][0] + x[0][1]),
                    _ => 0.0,
                };
                AeroCoeffs { cn: 1.0 + shift, ..Default::default() }
            }))
        };
        let cases = [[0.0, 0.0], [0.0, 0.0]];
        let base = build(&cases).unwrap();
        let perturb = |p: &[f64; 2], comp: usize, rel: f64| {
            let mut q = *p;
            q[comp] += rel;
            q
        };
        let (stalled, unfinished) = (Convergence::Stalled.rank(), Convergence::Unfinished.rank());
        let st = dependence(&base, &cases, &[stalled, unfinished], 2, &perturb, &build);
        assert_eq!(st, [stalled, unfinished, stalled, stalled], "{st:?}");
        // Without the second case node 1 depends on nothing: the 0.0025 of case 0 is below the threshold.
        let st = dependence(&base, &cases, &[stalled, 0], 2, &perturb, &build);
        assert_eq!(st, [stalled, 0, stalled, stalled], "{st:?}");
    }

    /// Every node that a change of one case moves noticeably is flagged with that case's status: the check that the map
    /// under-reported (the corners of the cell) is gone. The change here differs from the ones that make the map.
    fn no_changed_node_is_missed(pts: &[SolvedPoint], model: &AeroModel, mode: AlphaMode) {
        let (base, _, _) = build_axisym(pts, model, mode).unwrap();
        let (mut changed_total, mut missed_total, mut flagged_total) = (0, 0, 0);
        for k in (0..pts.len()).filter(|&k| pts[k].coeffs.is_some()) {
            // Only case k counts (the others have rank 0): the nodes with its rank are the nodes it reaches.
            let ranks: Vec<u8> = pts
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    if p.coeffs.is_none() {
                        0
                    } else if i == k {
                        Convergence::Stalled.rank()
                    } else {
                        0
                    }
                })
                .collect();
            let flagged = measure(pts, &ranks, model, mode);
            let mut moved = pts.to_vec();
            moved[k] = nudge(&pts[k]);
            let (t1, _, _) = build_axisym(&moved, model, mode).unwrap();
            for (i, ch) in influenced(&base, &t1, NUDGE).into_iter().enumerate() {
                let is_flagged = flagged[i] == Convergence::Stalled.rank();
                changed_total += usize::from(ch);
                missed_total += usize::from(ch && !is_flagged);
                flagged_total += usize::from(is_flagged);
            }
        }
        assert!(changed_total > 0);
        assert_eq!(missed_total, 0, "{mode:?}: nodes moved by a case without being flagged by it ({changed_total} nodes moved)");
        eprintln!("STATS {mode:?}: moved {changed_total} missed {missed_total} flagged {flagged_total}");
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
        let m = AeroModel::new(g, AeroOptions { mach_max: 3.0, mach_step: 0.02, alpha_max_deg: 90.0, alpha_step_deg: 1.0, ..Default::default() });
        let machs = [0.3, 0.6, 0.8, 0.95, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0];
        let alphas = [0.0, 2.0, 4.0, 8.0, 12.0, 16.0];
        let pts = matrix(&machs, &alphas, |_, _| true);
        let ranks = vec![Convergence::Converged.rank(); pts.len()];
        let t0 = std::time::Instant::now();
        let (base, _, _) = build_axisym(&pts, &m, AlphaMode::Mirror).unwrap();
        let t_build = t0.elapsed();
        let t1 = std::time::Instant::now();
        let build = |p: &[SolvedPoint]| build_axisym(p, &m, AlphaMode::Mirror).map(|r| r.0);
        let st = dependence(&base, &pts, &ranks, POINT_COMPONENTS, &perturb_point, &build);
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
        fn input<'a>(p: &'a [SolvedPoint6], m: &'a AeroModel) -> crate::general::GeneralInput<'a> {
            crate::general::GeneralInput {
                points: p,
                roll: &[],
                model: m,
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
            }
        }
        // The model table does not depend on the cases: made once, as the CFD stage does.
        let mt = crate::general::model_table(&input(&pts, &m));
        let build = |p: &[SolvedPoint6]| crate::general::build_general_with(&input(p, &m), Some(&mt)).ok().map(|r| r.0);
        let t0 = std::time::Instant::now();
        let base = build(&pts).unwrap();
        let t_build = t0.elapsed();
        let t1 = std::time::Instant::now();
        let st = dependence(&base, &pts, &ranks, POINT6_COMPONENTS, &perturb_point6, &build);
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
        let st = dependence(&base, &pts, &ranks, POINT_COMPONENTS, &perturb_point, &|_: &[SolvedPoint]| None);
        assert!(st.iter().all(|&r| r == Convergence::Unfinished.rank()));
        // No case with coefficients: nothing to judge.
        let st = dependence(&base, &pts, &vec![0u8; pts.len()], POINT_COMPONENTS, &perturb_point, &|_: &[SolvedPoint]| None);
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
        build_general_table_step(pts, model, shape, average, offset, 0.25)
    }

    fn build_general_table_step(
        pts: &[SolvedPoint6],
        model: &AeroModel,
        shape: ShapeSymmetry,
        average: bool,
        offset: bool,
        mach_step: f64,
    ) -> Option<(AeroTable, Vec<f64>)> {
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
            mach_step,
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

    /// A random error of a six-component case: every component off by its own 0.5 to 15.5 % (the sign random). Returns the
    /// case and the largest relative error.
    fn random_error6(p: &SolvedPoint6, rng: &mut Lcg) -> (SolvedPoint6, f64) {
        let c = p.coeffs.unwrap();
        let e: [f64; 6] = std::array::from_fn(|_| rng.error());
        let d = |v: f64, e: f64| v + e * (1.0 + v.abs());
        let coeffs = BodyCoeffs6 { cx: d(c.cx, e[0]), cy: d(c.cy, e[1]), cz: d(c.cz, e[2]), cl: d(c.cl, e[3]), cm: d(c.cm, e[4]), cn: d(c.cn, e[5]) };
        (SolvedPoint6 { coeffs: Some(coeffs), ..*p }, e.iter().fold(0.0f64, |m, x| m.max(x.abs())))
    }

    /// The general map against two kinds of change of every case: a fixed one (up 5 to 12 %, with an offset) and random
    /// errors of 0.5 to 15.5 % per component. Every node that a change moves by at least the influence threshold of its
    /// size is flagged. Two shapes with their alpha modes: a doubly symmetric one (the mirror images complete the cases and
    /// are averaged) and one without symmetry (the zero-angle values are subtracted).
    #[test]
    fn no_node_that_a_case_changes_goes_unflagged_general() {
        let m = model(2.0, 0.5);
        let machs = [0.5, 1.0, 2.0];
        let mut rng = Lcg(99);
        for (shape, average, offset, alphas, betas) in [
            (ShapeSymmetry::Axisymmetric, true, false, &[0.0, 4.0, 8.0][..], &[0.0, 4.0][..]),
            (ShapeSymmetry::None, true, false, &[-8.0, -4.0, 0.0, 4.0, 8.0][..], &[0.0][..]),
        ] {
            // Without the z mirror symmetry the slope at zero angle needs both signs of the angle of attack.
            let pts = matrix6(&machs, alphas, betas, |m, a, b| (m, a, b) != (1.0, 4.0, 4.0));
            let (base, _) = build_general_table_step(&pts, &m, shape, average, offset, 0.5).unwrap();
            let build = |p: &[SolvedPoint6]| build_general_table_step(p, &m, shape, average, offset, 0.5).map(|r| r.0);
            let (mut moved_total, mut missed, mut trials) = (0usize, 0usize, 0usize);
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
                            0
                        }
                    })
                    .collect();
                let flagged = dependence(&base, &pts, &ranks, POINT6_COMPONENTS, &perturb_point6, &build);
                let mut changes = vec![(nudge6(&pts[k]), NUDGE)];
                changes.push(random_error6(&pts[k], &mut rng));
                for (changed, size) in changes {
                    let mut v = pts.clone();
                    v[k] = changed;
                    let (t1, _) = build_general_table_step(&v, &m, shape, average, offset, 0.5).unwrap();
                    let moved = influenced(&base, &t1, size);
                    moved_total += moved.iter().filter(|&&x| x).count();
                    missed += (0..base.rows()).filter(|&i| moved[i] && flagged[i] != Convergence::Stalled.rank()).count();
                    trials += 1;
                }
            }
            eprintln!("STATS {shape:?}: {trials} changes, {moved_total} nodes moved, missed {missed}");
            assert!(moved_total > 0);
            assert_eq!(missed, 0, "{shape:?}: nodes moved by a change of a case without being flagged by it ({moved_total} nodes moved)");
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
        let status = dependence(&t, &pts, &ranks, POINT6_COMPONENTS, &perturb_point6, &build);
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
