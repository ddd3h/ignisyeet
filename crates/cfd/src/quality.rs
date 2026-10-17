// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Provenance and per-node quality of a CFD table: which nodes are computed, interpolated, empirical or extrapolated,
//! and how well the cases behind them converged.
//!
//! The record is built from what the table builders consumed ([`crate::table`], [`crate::general`]), not from the raw
//! case list: a Mach column without a usable angle, a failed case and the mirror images of the general builder all change
//! which cases a node depends on.
//!
//! # What a node is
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
//! The *convergence status* of a node is the worst status of the cases at the corners of the cell of computed points
//! around it (in each of the two Mach columns around `M`; for an empirical node the cell around the edge value it is
//! anchored to; for an extrapolated node the cell of the edge column). A computed node has the status of its own case
//! (the worst of its mirror partners). When the alpha mode subtracts the `alpha = 0` case (offset mode, a mirror pair with
//! one partner missing) that case counts too.

use crate::config::{AlphaMode, ShapeSymmetry};
use crate::convergence::Status;
use crate::table::SolvedPoint;
use aero::quality::{CaseCounts, ComputedHull, Convergence, NodeQuality, Origin, QualityMap};
use std::collections::BTreeMap;

/// Tolerance of node and case positions (the grid is built as `lo + (hi - lo) i / n`).
const EPS: f64 = 1e-9;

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

fn worst(a: Option<Convergence>, b: Convergence) -> Convergence {
    a.map_or(b, |a| Convergence::worst(a, b))
}

// ---------------------------------------------------------------- axisymmetric

/// One usable Mach column: the angles of attack the builder interpolates along and the status of each.
#[derive(Debug, Clone, PartialEq)]
pub struct Column {
    pub mach: f64,
    /// Ascending angle of attack \[deg\] and the status of the case(s) behind it.
    pub pts: Vec<(f64, Convergence)>,
}

impl Column {
    /// Highest computed angle of attack.
    fn alpha_max(&self) -> f64 {
        self.pts.last().map_or(0.0, |p| p.0)
    }
}

/// The usable columns of an axisymmetric table from the points the builder consumed (`points`, after the alpha mode)
/// and the raw cases they come from. `usable_machs` are the Mach numbers of the columns the builder used
/// (`TableFill::slopes`).
pub fn axisym_columns(raw: &[RawCase], points: &[SolvedPoint], mode: AlphaMode, usable_machs: &[f64]) -> Vec<Column> {
    let find = |m: f64, a: f64| raw.iter().find(|c| c.has_result && c.mach == m && c.alpha_deg == a && c.beta_deg == 0.0).map(|c| c.status);
    let mut cols: Vec<Column> = Vec::new();
    for &m in usable_machs {
        let mut pts: Vec<(f64, Convergence)> = Vec::new();
        for p in points.iter().filter(|p| p.mach == m && p.coeffs.is_some()) {
            let a = p.alpha_deg;
            let mut st: Option<Convergence> = None;
            let mut add = |s: Option<Convergence>| {
                if let Some(s) = s {
                    st = Some(worst(st, s));
                }
            };
            add(find(m, a));
            match mode {
                AlphaMode::Single => {}
                AlphaMode::Offset => {
                    if a != 0.0 {
                        add(find(m, 0.0));
                    }
                }
                AlphaMode::Mirror => {
                    if a != 0.0 {
                        let neg = find(m, -a);
                        add(neg);
                        // With one partner missing the alpha = 0 value stands in for the offset.
                        if neg.is_none() || find(m, a).is_none() {
                            add(find(m, 0.0));
                        }
                    }
                }
            }
            pts.push((a, st.unwrap_or(Convergence::Unknown)));
        }
        pts.sort_by(|p, q| p.0.partial_cmp(&q.0).unwrap_or(std::cmp::Ordering::Equal));
        if pts.iter().any(|p| p.0 > 0.0) {
            cols.push(Column { mach: m, pts });
        }
    }
    cols.sort_by(|a, b| a.mach.partial_cmp(&b.mach).unwrap_or(std::cmp::Ordering::Equal));
    cols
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

/// Status of the cell of points around `x` in an ascending list (`x` clamped into the list's range).
fn cell_status(pts: &[(f64, Convergence)], x: f64) -> Option<Convergence> {
    if pts.is_empty() {
        return None;
    }
    let lo = pts.iter().rposition(|p| p.0 <= x + EPS).unwrap_or(0);
    let hi = pts.iter().position(|p| p.0 >= x - EPS).unwrap_or(pts.len() - 1);
    Some(Convergence::worst(pts[lo].1, pts[hi].1))
}

/// The quality map and the computed hull of an axisymmetric table on the grid `machs` x `alphas` (degrees).
pub fn axisym_map(machs: &[f64], alphas: &[f64], cols: &[Column]) -> (QualityMap, ComputedHull) {
    if cols.is_empty() {
        return (QualityMap::uniform(Origin::Model, machs.len() * alphas.len()), ComputedHull::default());
    }
    let cm: Vec<f64> = cols.iter().map(|c| c.mach).collect();
    let mut nodes = Vec::with_capacity(machs.len() * alphas.len());
    for &m in machs {
        let (lo, hi, on, outside) = mach_bracket(&cm, m);
        for &a in alphas {
            let mut status: Option<Convergence> = None;
            let mut beyond = false;
            for c in [&cols[lo], &cols[hi]] {
                let a_c = a.min(c.alpha_max());
                beyond |= a > c.alpha_max() + EPS;
                if let Some(s) = cell_status(&c.pts, a_c) {
                    status = Some(worst(status, s));
                }
            }
            let origin = if outside {
                Origin::Extrapolated
            } else if beyond {
                Origin::Empirical
            } else if on && cols[lo].pts.iter().any(|p| (p.0 - a).abs() <= EPS) {
                Origin::Computed
            } else {
                Origin::Interpolated
            };
            nodes.push(NodeQuality::new(origin, status));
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

/// One usable Mach column of a general table: the completed (alpha, beta) points the builder interpolates and their
/// status.
#[derive(Debug, Clone)]
pub struct GColumn {
    pub mach: f64,
    /// Bounding rectangle of the completed points `[alpha_min, alpha_max, beta_min, beta_max]` \[deg\].
    region: [f64; 4],
    keys: BTreeMap<(i64, i64), Convergence>,
    /// Ascending alpha and status of the points at each solved sideslip angle.
    by_beta: BTreeMap<i64, Vec<(f64, Convergence)>>,
}

/// The usable columns of a general table. `usable_machs` are the Mach numbers of the columns the builder used
/// (`GeneralFill::slopes`); the completion by the mirror symmetries follows `crate::general`.
pub fn general_columns(raw: &[RawCase], usable_machs: &[f64], shape: ShapeSymmetry, average: bool, offset: bool) -> Vec<GColumn> {
    let (mz, my) = match shape {
        ShapeSymmetry::Axisymmetric => (true, true),
        ShapeSymmetry::PitchPlane => (false, true),
        _ => (false, false),
    };
    let mut out = Vec::new();
    for &m in usable_machs {
        let pts: Vec<&RawCase> = raw.iter().filter(|c| c.has_result && c.mach == m).collect();
        if pts.is_empty() {
            continue;
        }
        let mut solved: BTreeMap<(i64, i64), Convergence> = BTreeMap::new();
        let mut images: BTreeMap<(i64, i64), Convergence> = BTreeMap::new();
        let put = |map: &mut BTreeMap<(i64, i64), Convergence>, a: f64, b: f64, s: Convergence| {
            let e = map.entry(key(a, b)).or_insert(s);
            *e = Convergence::worst(*e, s);
        };
        for c in &pts {
            put(&mut solved, c.alpha_deg, c.beta_deg, c.status);
            if mz {
                put(&mut images, -c.alpha_deg, c.beta_deg, c.status);
            }
            if my {
                put(&mut images, c.alpha_deg, -c.beta_deg, c.status);
            }
            if mz && my {
                put(&mut images, -c.alpha_deg, -c.beta_deg, c.status);
            }
        }
        let mut keys = solved.clone();
        for (k, s) in images {
            let e = keys.entry(k).or_insert(s);
            // `average`: every reflected image is averaged into the point; otherwise a solved point wins.
            if average {
                *e = Convergence::worst(*e, s);
            }
        }
        // The zero-angle asymmetry is subtracted from every point in `offset` mode (and in `average` mode for a shape
        // whose images do not cancel it).
        if offset || (average && shape != ShapeSymmetry::Axisymmetric) {
            if let Some(&z) = solved.get(&key(0.0, 0.0)) {
                for s in keys.values_mut() {
                    *s = Convergence::worst(*s, z);
                }
            }
        }
        let mut by_beta: BTreeMap<i64, Vec<(f64, Convergence)>> = BTreeMap::new();
        let mut region = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        for (&(a, b), &s) in &keys {
            let (ad, bd) = (a as f64 * 1e-6, b as f64 * 1e-6);
            by_beta.entry(b).or_default().push((ad, s));
            region = [region[0].min(ad), region[1].max(ad), region[2].min(bd), region[3].max(bd)];
        }
        for v in by_beta.values_mut() {
            v.sort_by(|p, q| p.0.partial_cmp(&q.0).unwrap_or(std::cmp::Ordering::Equal));
        }
        out.push(GColumn { mach: m, region, keys, by_beta });
    }
    out.sort_by(|a, b| a.mach.partial_cmp(&b.mach).unwrap_or(std::cmp::Ordering::Equal));
    out
}

impl GColumn {
    /// Status of the cell around the clamped position `(a, b)`: the two solved sideslip angles around `b`, and at each
    /// the two angles of attack around `a`.
    fn cell_status(&self, a: f64, b: f64) -> Option<Convergence> {
        let betas: Vec<f64> = self.by_beta.keys().map(|&k| k as f64 * 1e-6).collect();
        let lo = betas.iter().rposition(|&x| x <= b + EPS).unwrap_or(0);
        let hi = betas.iter().position(|&x| x >= b - EPS).unwrap_or(betas.len().saturating_sub(1));
        let mut st = None;
        for k in [lo, hi] {
            let Some(v) = self.by_beta.values().nth(k) else { continue };
            if let Some(s) = cell_status(v, a) {
                st = Some(worst(st, s));
            }
        }
        st
    }
}

/// The quality map and the computed hull of a general table on the grid `machs` x `alphas` x `betas` (degrees).
pub fn general_map(machs: &[f64], alphas: &[f64], betas: &[f64], cols: &[GColumn]) -> (QualityMap, ComputedHull) {
    if cols.is_empty() {
        return (QualityMap::uniform(Origin::Model, machs.len() * alphas.len() * betas.len()), ComputedHull::default());
    }
    let cm: Vec<f64> = cols.iter().map(|c| c.mach).collect();
    let mut nodes = Vec::with_capacity(machs.len() * alphas.len() * betas.len());
    for &m in machs {
        let (lo, hi, on, outside) = mach_bracket(&cm, m);
        for &a in alphas {
            for &b in betas {
                let mut status: Option<Convergence> = None;
                let mut beyond = false;
                for c in [&cols[lo], &cols[hi]] {
                    let r = c.region;
                    let (ah, bh) = (a.clamp(r[0], r[1]), b.clamp(r[2], r[3]));
                    beyond |= (a - ah).abs() > EPS || (b - bh).abs() > EPS;
                    if let Some(s) = c.cell_status(ah, bh) {
                        status = Some(worst(status, s));
                    }
                }
                let origin = if outside {
                    Origin::Extrapolated
                } else if beyond {
                    Origin::Empirical
                } else if on && cols[lo].keys.contains_key(&key(a, b)) {
                    Origin::Computed
                } else {
                    Origin::Interpolated
                };
                nodes.push(NodeQuality::new(origin, status));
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
    use crate::forces::BodyCoeffs;
    use aero::Extrapolation;

    const MACHS: [f64; 3] = [0.5, 1.0, 2.0];
    const ALPHAS: [f64; 4] = [0.0, 4.0, 8.0, 12.0];

    fn raw(statuses: impl Fn(f64, f64) -> Option<Convergence>, machs: &[f64], alphas: &[f64]) -> Vec<RawCase> {
        let mut v = Vec::new();
        for &m in machs {
            for &a in alphas {
                let s = statuses(m, a);
                v.push(RawCase { mach: m, alpha_deg: a, beta_deg: 0.0, has_result: s.is_some(), status: s.unwrap_or(Convergence::Unknown) });
            }
        }
        v
    }

    fn solved(raw: &[RawCase]) -> Vec<SolvedPoint> {
        raw.iter()
            .map(|c| SolvedPoint {
                mach: c.mach,
                alpha_deg: c.alpha_deg,
                coeffs: c.has_result.then_some(BodyCoeffs { cn: 0.1 * c.alpha_deg, ca: 0.3, mom: 0.1 * c.alpha_deg }),
            })
            .collect()
    }

    /// Table grid: Mach 0 to 2.5 step 0.25 (11 values), alpha 0 to 16 step 2 (9 values).
    fn grid() -> (Vec<f64>, Vec<f64>) {
        ((0..=10).map(|i| i as f64 * 0.25).collect(), (0..=8).map(|i| i as f64 * 2.0).collect())
    }

    fn at(q: &QualityMap, machs: &[f64], alphas: &[f64], m: f64, a: f64) -> NodeQuality {
        let i = machs.iter().position(|&x| (x - m).abs() < 1e-9).unwrap();
        let j = alphas.iter().position(|&x| (x - a).abs() < 1e-9).unwrap();
        q.node(i * alphas.len() + j).unwrap()
    }

    #[test]
    fn a_synthetic_case_set_with_a_hole_and_an_unconverged_point() {
        // Cases Mach 0.5, 1.0, 2.0 x alpha 0, 4, 8, 12. The case (1.0, 8) did not converge (stalled), (2.0, 4) failed.
        let cases = raw(
            |m, a| match (m, a) {
                (1.0, 8.0) => Some(Convergence::Stalled),
                (2.0, 4.0) => None,
                _ => Some(Convergence::Converged),
            },
            &MACHS,
            &ALPHAS,
        );
        let pts = solved(&cases);
        let cols = axisym_columns(&cases, &pts, AlphaMode::Single, &MACHS);
        assert_eq!(cols.len(), 3);
        assert_eq!(cols[2].pts.iter().map(|p| p.0).collect::<Vec<_>>(), [0.0, 8.0, 12.0], "the failed case is a hole");
        let (machs, alphas) = grid();
        let (q, hull) = axisym_map(&machs, &alphas, &cols);
        assert_eq!(q.len(), machs.len() * alphas.len());
        let n = |m, a| at(&q, &machs, &alphas, m, a);
        let conv = Some(Convergence::Converged);
        // Computed nodes keep their own status.
        assert_eq!(n(1.0, 8.0), NodeQuality::new(Origin::Computed, Some(Convergence::Stalled)));
        assert_eq!(n(0.5, 4.0), NodeQuality::new(Origin::Computed, conv));
        assert_eq!(n(2.0, 12.0), NodeQuality::new(Origin::Computed, conv));
        // The failed case is a hole: its node is interpolated across it, from the converged cases around it.
        assert_eq!(n(2.0, 4.0), NodeQuality::new(Origin::Interpolated, conv));
        // Between computed nodes: interpolated, with the worst status of the cell corners.
        assert_eq!(n(0.75, 2.0), NodeQuality::new(Origin::Interpolated, conv));
        assert_eq!(n(0.75, 6.0), NodeQuality::new(Origin::Interpolated, Some(Convergence::Stalled)), "the cell 0.5-1.0 x 4-8 holds it too");
        assert_eq!(n(0.75, 10.0), NodeQuality::new(Origin::Interpolated, Some(Convergence::Stalled)), "the cell 0.5-1.0 x 8-12 holds the stalled case");
        assert_eq!(n(1.5, 10.0), NodeQuality::new(Origin::Interpolated, Some(Convergence::Stalled)));
        assert_eq!(n(1.5, 2.0), NodeQuality::new(Origin::Interpolated, conv));
        // Above the highest computed angle: the model continues the CFD value of the edge (empirical), with its status.
        assert_eq!(n(0.5, 14.0), NodeQuality::new(Origin::Empirical, conv));
        assert_eq!(n(1.0, 16.0), NodeQuality::new(Origin::Empirical, conv));
        // Outside the computed Mach range: extrapolated (held), below and above.
        assert_eq!(n(0.0, 0.0), NodeQuality::new(Origin::Extrapolated, conv));
        assert_eq!(n(0.25, 8.0), NodeQuality::new(Origin::Extrapolated, conv));
        assert_eq!(n(2.5, 4.0), NodeQuality::new(Origin::Extrapolated, conv));
        // The hull.
        assert_eq!((hull.mach, hull.alpha_deg, hull.beta_deg), (Some([0.5, 2.0]), Some([0.0, 12.0]), None));
    }

    #[test]
    fn the_table_builder_and_the_quality_map_agree_on_the_columns() {
        use crate::forces::BodyCoeffs;
        use aero::{AeroModel, AeroOptions};
        use geom::sample::SampleRocket;
        use geom::{extract, ExtractOptions};
        let g = extract(&SampleRocket::default().mesh(), &ExtractOptions::default()).unwrap();
        let model = AeroModel::new(g, AeroOptions { mach_max: 2.5, mach_step: 0.25, alpha_max_deg: 16.0, alpha_step_deg: 2.0, ..Default::default() });
        // Mach 1.0 has no angle above zero (all failed): its column is not usable.
        let cases = raw(|m, a| if m == 1.0 && a > 0.0 { None } else { Some(Convergence::Converged) }, &MACHS, &ALPHAS);
        let pts: Vec<SolvedPoint> = cases
            .iter()
            .map(|c| SolvedPoint {
                mach: c.mach,
                alpha_deg: c.alpha_deg,
                coeffs: c.has_result.then_some(BodyCoeffs { cn: 2.0 * c.alpha_deg.to_radians(), ca: 0.3, mom: 2.0 * c.alpha_deg.to_radians() }),
            })
            .collect();
        let (table, fill) = crate::table::build_from_points(&pts, &model, crate::config::FlowModel::Euler, "h".into(), Extrapolation::Linear).unwrap();
        let usable: Vec<f64> = fill.slopes.iter().map(|s| s.0).collect();
        assert_eq!(usable, [0.5, 2.0]);
        let cols = axisym_columns(&cases, &pts, AlphaMode::Single, &usable);
        assert_eq!(cols.iter().map(|c| c.mach).collect::<Vec<_>>(), usable);
        let (q, hull) = axisym_map(&table.meta.machs, &table.meta.alphas_deg, &cols);
        assert_eq!(q.len(), table.rows());
        assert_eq!(hull.mach, Some([0.5, 2.0]));
        // The table is built for Mach 1.0 from the neighbours: interpolated, not computed, though a case was run there.
        let (machs, alphas) = (&table.meta.machs, &table.meta.alphas_deg);
        assert_eq!(at(&q, machs, alphas, 1.0, 4.0).origin, Origin::Interpolated);
        assert_eq!(at(&q, machs, alphas, 0.5, 4.0).origin, Origin::Computed);
        // The table has 0.25-spaced rows, the cases 0.5-spaced ones: Mach 0.75 is between computed columns.
        assert_eq!(at(&q, machs, alphas, 0.75, 4.0).origin, Origin::Interpolated);
    }

    #[test]
    fn alpha_modes_add_the_cases_a_value_depends_on() {
        // Mirror mode: the pair (+4, -4) is combined; with the -4 case missing, the alpha = 0 case stands in for the offset.
        let mut cases = vec![
            RawCase { mach: 0.5, alpha_deg: 0.0, beta_deg: 0.0, has_result: true, status: Convergence::Stalled },
            RawCase { mach: 0.5, alpha_deg: 4.0, beta_deg: 0.0, has_result: true, status: Convergence::Converged },
            RawCase { mach: 0.5, alpha_deg: -4.0, beta_deg: 0.0, has_result: true, status: Convergence::Converged },
            RawCase { mach: 0.5, alpha_deg: 8.0, beta_deg: 0.0, has_result: true, status: Convergence::Converged },
            RawCase { mach: 0.5, alpha_deg: -8.0, beta_deg: 0.0, has_result: false, status: Convergence::Unknown },
        ];
        let pts = |cases: &[RawCase], mirror: bool| -> Vec<SolvedPoint> {
            let all = solved(cases);
            let (v, _) = crate::table::apply_alpha_mode(&all, if mirror { AlphaMode::Mirror } else { AlphaMode::Single });
            v
        };
        let status_at = |cols: &[Column], a: f64| cols[0].pts.iter().find(|p| p.0 == a).map(|p| p.1);
        let m = axisym_columns(&cases, &pts(&cases, true), AlphaMode::Mirror, &[0.5]);
        assert_eq!(status_at(&m, 0.0), Some(Convergence::Stalled));
        assert_eq!(status_at(&m, 4.0), Some(Convergence::Converged), "both partners present: the offset cancels");
        assert_eq!(status_at(&m, 8.0), Some(Convergence::Stalled), "the -8 case is missing: the alpha = 0 case enters");
        assert_eq!(status_at(&m, -4.0), None, "negative angles are consumed by the mirror combination");
        // Offset mode: every nonzero angle depends on the alpha = 0 case.
        cases[4].has_result = true;
        let o = axisym_columns(&cases, &pts(&cases, false), AlphaMode::Offset, &[0.5]);
        assert_eq!(status_at(&o, 4.0), Some(Convergence::Stalled));
        assert_eq!(status_at(&o, -8.0), Some(Convergence::Stalled));
        // Single mode: each case is its own.
        let s = axisym_columns(&cases, &pts(&cases, false), AlphaMode::Single, &[0.5]);
        assert_eq!(status_at(&s, 4.0), Some(Convergence::Converged));
    }

    #[test]
    fn general_map_regions_images_and_extrapolation() {
        // A doubly symmetric shape: cases at alpha 0, 4 and beta 0, 4 (all four combinations) at Mach 0.5 and 1.0.
        let mut cases = Vec::new();
        for m in [0.5, 1.0] {
            for a in [0.0, 4.0] {
                for b in [0.0, 4.0] {
                    let s = if (m, a, b) == (1.0, 4.0, 4.0) { Convergence::Unfinished } else { Convergence::Converged };
                    cases.push(RawCase { mach: m, alpha_deg: a, beta_deg: b, has_result: true, status: s });
                }
            }
        }
        let cols = general_columns(&cases, &[0.5, 1.0], ShapeSymmetry::Axisymmetric, true, false);
        assert_eq!(cols.len(), 2);
        let (machs, alphas, betas) = ([0.0, 0.5, 0.75, 1.0], [-8.0, -4.0, -2.0, 0.0, 2.0, 4.0, 8.0], [-4.0, 0.0, 4.0]);
        let (q, hull) = general_map(&machs, &alphas, &betas, &cols);
        assert_eq!(q.len(), 4 * 7 * 3);
        let n = |m: f64, a: f64, b: f64| {
            let i = machs.iter().position(|&x| x == m).unwrap();
            let j = alphas.iter().position(|&x| x == a).unwrap();
            let k = betas.iter().position(|&x| x == b).unwrap();
            q.node((i * 7 + j) * 3 + k).unwrap()
        };
        let conv = Some(Convergence::Converged);
        // The mirror images of the solved points are computed too (the same flow).
        assert_eq!(n(0.5, -4.0, -4.0), NodeQuality::new(Origin::Computed, conv));
        assert_eq!(n(1.0, -4.0, 4.0), NodeQuality::new(Origin::Computed, Some(Convergence::Unfinished)));
        assert_eq!(n(0.5, 2.0, 0.0), NodeQuality::new(Origin::Interpolated, conv));
        assert_eq!(n(1.0, 2.0, 0.0), NodeQuality::new(Origin::Interpolated, conv), "no unfinished corner in the sideslip-0 cell");
        assert_eq!(n(1.0, 2.0, 4.0), NodeQuality::new(Origin::Interpolated, Some(Convergence::Unfinished)), "the cell reaches the unfinished corner");
        // Outside the rectangle of computed angles: the model fill, anchored at the edge.
        assert_eq!(n(0.5, 8.0, 0.0), NodeQuality::new(Origin::Empirical, conv));
        assert_eq!(n(0.75, 8.0, 4.0), NodeQuality::new(Origin::Empirical, Some(Convergence::Unfinished)));
        assert_eq!(n(0.0, 0.0, 0.0).origin, Origin::Extrapolated);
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
        let counts = case_counts(results.iter().map(|r| (r.result.is_none(), convergence_of(r.convergence().status))));
        assert_eq!((counts.total, counts.failed, counts.converged, counts.limit_cycle, counts.diverged), (4, 1, 2, 1, 1));
    }

    #[test]
    fn case_counts_follow_the_statuses() {
        let c = case_counts([(false, Convergence::Converged), (false, Convergence::Stalled), (true, Convergence::Unknown), (true, Convergence::Diverged)]);
        assert_eq!((c.total, c.failed, c.converged, c.stalled, c.unknown, c.diverged, c.unconverged()), (4, 2, 1, 1, 1, 1, 2));
    }
}
