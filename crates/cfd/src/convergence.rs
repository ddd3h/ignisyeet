// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Convergence classification of a CFD case, from the residual and coefficient history alone.
//!
//! [`classify`] is a pure function of a parsed [`History`], the row the case is judged at and the circumstances of the
//! run ([`Run`]). It does not depend on the solver's own stopping rule and changes nothing in how a case is run: it
//! is an assessment of the finished (or failed) run. The result, a [`Classification`], is stored in `done.json`, written
//! to `cfd_cases.csv` and summarised in `cfd_report.json`.
//!
//! # Statuses
//!
//! | status | meaning |
//! |---|---|
//! | [`Status::Converged`] | every equation dropped far enough and the coefficients are steady |
//! | [`Status::Unfinished`] | the residuals were still falling at the judged row |
//! | [`Status::Stalled`] | the residuals stopped falling before convergence, the coefficients do not oscillate periodically |
//! | [`Status::LimitCycle`] | the residuals do not fall and the coefficients oscillate periodically about a steady mean |
//! | [`Status::Diverged`] | non-finite values, residuals rising back, an absurd force, or SU2 aborted on a diverging solution |
//! | [`Status::Unknown`] | not enough evidence: no or a short history, or a result stored without evidence |
//!
//! # Evidence
//!
//! * **Every equation.** All residual columns SU2 writes (`rms[Rho]`, `rms[RhoU]`, `rms[RhoV]`, `rms[RhoW]`,
//!   `rms[RhoE]` and `rms[nu]` for RANS) are judged, not only the density: the density must have dropped
//!   [`Criteria::density_drop`] orders below its reference peak (see [`Reference`]), every other equation (momentum,
//!   energy, turbulence) [`Criteria::other_drop`] orders. The drop is taken from the largest of the last
//!   [`Criteria::residual_rows`] rows, so a dip of a chattering residual is no drop. A density residual at or below the
//!   target of the run ([`Run::target`]) counts as dropped enough by itself: a case that starts close to its solution has
//!   a small peak. A column that is missing is not judged.
//! * **Coefficients.** The forces and moments the case is run for over the last window: `CFx` and `CFz` (with sideslip
//!   `CFy`; `CD` and `CL` stand in for a missing `CFx` / `CFz`), the centre of pressure `xcp = -CMy / CFz` in
//!   reference lengths (with sideslip `xcp_yaw = CMz / CFy`) where the force is large enough to define it and the
//!   moment itself where it is not, and the rolling moment `CMx` of roll cases. Per series: mean, minimum, maximum, the
//!   half-range and the drift between the means of the two halves of the window, the last two relative to the scale of
//!   the series. Forces are scaled with the larger mean force (so a noisy near-zero normal force is judged against the
//!   axial force), the centre of pressure with the body length, a moment with the force scale times the body length over
//!   the reference length, and the rolling moment with its own mean, as in the acceptance checks of the runner.
//! * **Iterative uncertainty.** Per series, the half-range of the window (the unsteadiness that remains) plus the
//!   change still to come, extrapolated from the least-squares slope over the window with the time constant of the
//!   slower of the density and turbulence residuals, `tau = 1 / (r ln 10)` with `r` the decay in orders per iteration
//!   (at most the iteration budget, which is also the horizon when no residual falls). It is a conservative estimate
//!   of the distance of the reported value from the fully converged one and is reported in the units of the series and
//!   relative to its scale.
//!
//! # Decision
//!
//! In this order: SU2 aborted on a diverging solution, a non-finite residual or coefficient, or a divergence rule
//! (below) gives `diverged`; fewer than [`Criteria::min_rows`] rows (or no residual columns and no oscillation) gives
//! `unknown`; every equation dropped enough and every series steady gives `converged`; of the rest, a case with a
//! lagging equation (one not yet dropped enough; when none lags, the density or a turbulence residual) that is still
//! falling by more than [`Criteria::falling`] orders per window is `unfinished`; one whose coefficients oscillate
//! periodically about a steady mean is a `limit_cycle`; everything else is `stalled`.
//!
//! * A series is *steady* when its relative half-range, its relative drift and its relative extrapolated remaining
//!   change are all within its tolerance ([`Criteria::steady`]; the centre of pressure [`Criteria::xcp`]; the rolling
//!   moment [`Criteria::roll_moment`]).
//! * A series *oscillates periodically* when its half-range exceeds the tolerance and its mean crosses the window mean
//!   at least [`Criteria::cycle_crossings`] times at regular intervals longer than a few iterations; the oscillation is
//!   *about a steady mean* when the drift of every series stays within [`Criteria::cycle_drift`] of its half-range (or
//!   its tolerance). Noise and drift fail this.
//! * *Divergence rules*, on the median of the last [`Criteria::rise_rows`] rows: an equation [`Criteria::flow_rise`]
//!   (turbulence: [`Criteria::turbulence_rise`]) orders above its minimum since row 10 *and* back above the level it
//!   needs for convergence (a residual at the round-off floor wandering by orders is no divergence); an equation
//!   [`Criteria::above_reference`] orders above a stored cold-start reference peak; a force coefficient above
//!   [`Criteria::absurd_force`].
//!
//! The thresholds are those of the runner's acceptance checks where one exists
//! ([`crate::runner::RANS_RHO_DROP`], [`crate::runner::RANS_NU_DROP`], [`crate::runner::RANS_STALL_PROGRESS`],
//! [`crate::history::RANS_FORCE_DRIFT`], [`crate::history::RANS_XCP_DRIFT`], [`crate::history::DIVERGENCE_RHO_RISE`], ...).

use crate::case::ResidualPeak;
use crate::history::{
    slope, Equation, History, StabilityKind, ABSURD_FORCE, DIVERGENCE_NU_RISE, DIVERGENCE_RHO_RISE, DIVERGENCE_ROWS, RANS_FORCE_DRIFT, RANS_XCP_DRIFT,
};
use crate::runner::{RANS_NU_DROP, RANS_RESIDUAL_ROWS, RANS_RHO_DROP, RANS_STALL_PROGRESS};
use serde::{Deserialize, Serialize};

/// Fewest rows of a history that are classified (fewer: `unknown`); also twice the shortest window.
pub const MIN_ROWS: usize = 20;
/// Shortest window of rows the statistics are taken over.
const MIN_WINDOW: usize = MIN_ROWS / 2;
/// Tolerance of the rolling moment, as a fraction of its own mean (as in the acceptance checks).
pub const ROLL_MOMENT_TOLERANCE: f64 = 0.03;
/// Largest drift of an oscillating series, as a fraction of its half-range.
pub const CYCLE_DRIFT: f64 = 0.5;
/// Fewest crossings of the window mean of a periodic oscillation.
pub const CYCLE_CROSSINGS: usize = 4;
/// Rise of an equation above its cold-start reference peak taken as divergence (orders).
pub const ABOVE_REFERENCE: f64 = 1.0;
/// The centre of pressure is judged (instead of the moment) where the mean force is more than this many times its
/// tolerance (as in the acceptance checks).
const XCP_MIN_FORCE: f64 = 20.0;
/// Absolute floor of the force tolerance and of the rolling-moment tolerance (as in the acceptance checks).
const FORCE_FLOOR: f64 = 1e-5;
const ROLL_FLOOR: f64 = 2e-5;
/// Shortest half period of an oscillation counted as periodic (iterations): faster is noise.
const MIN_HALF_PERIOD: f64 = 3.0;

/// Convergence status of a case.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Status {
    /// Every equation dropped far enough below its reference peak and the coefficients are steady within tolerance.
    Converged,
    /// The residuals were still falling at the judged row (the iteration limit, a timeout or an early stop).
    Unfinished,
    /// The residuals stopped falling before convergence and the coefficients do not oscillate periodically.
    Stalled,
    /// The residuals do not fall and the coefficients oscillate periodically about a steady mean.
    LimitCycle,
    /// Non-finite values, residuals risen back, an absurd force, or SU2 aborted on a diverging solution.
    Diverged,
    /// Not enough evidence (also the status of a result stored without any).
    #[default]
    Unknown,
}

impl Status {
    /// All statuses in the order of reports and counts.
    pub const ALL: [Status; 6] = [Status::Converged, Status::Unfinished, Status::Stalled, Status::LimitCycle, Status::Diverged, Status::Unknown];

    /// The name used in files and messages: `converged`, `unfinished`, `stalled`, `limit_cycle`, `diverged`, `unknown`.
    pub fn name(self) -> &'static str {
        match self {
            Status::Converged => "converged",
            Status::Unfinished => "unfinished",
            Status::Stalled => "stalled",
            Status::LimitCycle => "limit_cycle",
            Status::Diverged => "diverged",
            Status::Unknown => "unknown",
        }
    }

    /// The case is known not to be converged: `unfinished`, `stalled`, `limit_cycle` or `diverged`.
    pub fn is_unconverged(self) -> bool {
        matches!(self, Status::Unfinished | Status::Stalled | Status::LimitCycle | Status::Diverged)
    }
}

/// Thresholds of [`classify`]. The defaults are the thresholds of the runner's acceptance checks where one exists.
#[derive(Debug, Clone, PartialEq)]
pub struct Criteria {
    /// Fewest rows that are classified (fewer: `unknown`).
    pub min_rows: usize,
    /// Orders the density residual (continuity) must drop below its reference peak ([`RANS_RHO_DROP`]).
    pub density_drop: f64,
    /// Orders every other equation (momentum, energy, turbulence) must drop ([`RANS_NU_DROP`], the drop the runner asks
    /// of the SA equation).
    pub other_drop: f64,
    /// The drop is taken from the largest residual of this many last rows ([`RANS_RESIDUAL_ROWS`]).
    pub residual_rows: usize,
    /// A residual is falling when its median over the last window is more than this many orders below the median over
    /// the window before ([`RANS_STALL_PROGRESS`]).
    pub falling: f64,
    /// Steady force or moment: relative half-range, relative drift and relative remaining change at most this
    /// ([`RANS_FORCE_DRIFT`]).
    pub steady: f64,
    /// The same for the centre of pressure, relative to the body length ([`RANS_XCP_DRIFT`]).
    pub xcp: f64,
    /// The same for the rolling moment, relative to its own mean ([`ROLL_MOMENT_TOLERANCE`]).
    pub roll_moment: f64,
    /// Largest drift of an oscillating series as a fraction of its half-range ([`CYCLE_DRIFT`]).
    pub cycle_drift: f64,
    /// Fewest crossings of the window mean of a periodic oscillation ([`CYCLE_CROSSINGS`]).
    pub cycle_crossings: usize,
    /// Rise of a flow equation above its minimum taken as divergence, orders ([`DIVERGENCE_RHO_RISE`]).
    pub flow_rise: f64,
    /// The same for a turbulence equation ([`DIVERGENCE_NU_RISE`]).
    pub turbulence_rise: f64,
    /// Rows of the median the divergence rules are judged on ([`DIVERGENCE_ROWS`]).
    pub rise_rows: usize,
    /// Rise above a stored cold-start reference peak taken as divergence, orders ([`ABOVE_REFERENCE`]).
    pub above_reference: f64,
    /// Largest plausible force coefficient ([`ABSURD_FORCE`]).
    pub absurd_force: f64,
}

impl Default for Criteria {
    fn default() -> Self {
        Self {
            min_rows: MIN_ROWS,
            density_drop: RANS_RHO_DROP,
            other_drop: RANS_NU_DROP,
            residual_rows: RANS_RESIDUAL_ROWS,
            falling: RANS_STALL_PROGRESS,
            steady: RANS_FORCE_DRIFT,
            xcp: RANS_XCP_DRIFT,
            roll_moment: ROLL_MOMENT_TOLERANCE,
            cycle_drift: CYCLE_DRIFT,
            cycle_crossings: CYCLE_CROSSINGS,
            flow_rise: DIVERGENCE_RHO_RISE,
            turbulence_rise: DIVERGENCE_NU_RISE,
            rise_rows: DIVERGENCE_ROWS,
            above_reference: ABOVE_REFERENCE,
            absurd_force: ABSURD_FORCE,
        }
    }
}

/// The residual levels a drop is measured from: the cold-start peak of each equation. A case that restarts from a
/// neighbour's solution (a warm start) has a low peak of its own; the reference of its chain is the peak of the cold
/// start it descends from. The peak used for an equation is the larger of this reference and the peak of the history.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Reference {
    levels: Vec<(String, f64)>,
}

impl Reference {
    /// The peak of every residual column of `h` (a cold first-order startup stage).
    pub fn from_history(h: &History) -> Self {
        let mut r = Reference::default();
        for e in h.equations() {
            let peak = h.rows.iter().map(|row| row[e.col]).filter(|x| x.is_finite()).fold(f64::NEG_INFINITY, f64::max);
            r.set(&e.name, peak);
        }
        r
    }

    /// The density and SA peaks a RANS chain stores (`ResidualPeak`).
    pub fn from_peak(p: ResidualPeak) -> Self {
        let mut r = Reference::default();
        r.set("rms[Rho]", p.rho);
        r.set("rms[nu]", p.nu);
        r
    }

    /// The peaks recorded in the evidence of a classification.
    pub fn from_classification(c: &Classification) -> Self {
        let mut r = Reference::default();
        for e in &c.equations {
            if let Some(p) = e.peak {
                r.set(&e.name, p);
            }
        }
        r
    }

    /// The larger peak per equation of `self` and `other`.
    pub fn merged(mut self, other: &Reference) -> Self {
        for (name, level) in &other.levels {
            self.set(name, *level);
        }
        self
    }

    /// The peak of equation `name` (case-insensitive).
    pub fn get(&self, name: &str) -> Option<f64> {
        self.levels.iter().find(|(n, _)| n.eq_ignore_ascii_case(name)).map(|(_, l)| *l)
    }

    pub fn is_empty(&self) -> bool {
        self.levels.is_empty()
    }

    fn set(&mut self, name: &str, level: f64) {
        if !level.is_finite() {
            return;
        }
        match self.levels.iter_mut().find(|(n, _)| n.eq_ignore_ascii_case(name)) {
            Some((_, l)) => *l = l.max(level),
            None => self.levels.push((name.to_string(), level)),
        }
    }
}

/// The circumstances of the run that is classified.
#[derive(Debug, Clone)]
pub struct Run {
    /// Rows of the window the coefficient statistics and the falling test are taken over (`stable_window`); at most
    /// half the judged rows.
    pub window: usize,
    /// Iteration limit of the stage (the longest extrapolation of a coefficient trend).
    pub budget: usize,
    /// Which coefficients the case is run for.
    pub kind: StabilityKind,
    /// Body length / reference length (the scale of the moments).
    pub length_ratio: f64,
    /// Cold-start peaks (empty: the peaks of the history itself).
    pub reference: Reference,
    /// log10 level of the density residual that counts as dropped enough by itself (the `convergence` target of an
    /// Euler case); `None`: only the drop below the reference peak counts.
    pub target: Option<f64>,
    /// SU2 stopped by itself on a diverging solution (its log says so).
    pub aborted_diverging: bool,
}

impl Default for Run {
    fn default() -> Self {
        Self {
            window: crate::config::DEFAULT_STABLE_WINDOW,
            budget: 3000,
            kind: StabilityKind::Pitch,
            length_ratio: 15.0,
            reference: Reference::default(),
            target: None,
            aborted_diverging: false,
        }
    }
}

/// Evidence of one equation. Levels are log10 RMS residuals; `None` is a value that is not finite or not available.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct EquationEvidence {
    /// Residual column as SU2 wrote it (`rms[Rho]`, ..., `rms[nu]`).
    pub name: String,
    /// Level in the first judged row.
    #[serde(default)]
    pub first: Option<f64>,
    /// Reference peak the drop is measured from: the larger of the cold-start reference and the peak of the history.
    #[serde(default)]
    pub peak: Option<f64>,
    /// Level in the last judged row.
    #[serde(default)]
    pub last: Option<f64>,
    /// Largest level of the last rows (the level the drop is measured to).
    #[serde(default)]
    pub level: Option<f64>,
    /// Orders the residual dropped: the peak minus the level.
    #[serde(default)]
    pub drop: Option<f64>,
    /// Orders the equation has to drop to count as converged.
    #[serde(default)]
    pub need: f64,
    /// Density only: the level that counts as dropped enough by itself (the run's target).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target: Option<f64>,
    /// Least-squares slope over the last window, orders per iteration (negative: falling).
    #[serde(default)]
    pub slope: Option<f64>,
    /// Orders the median level fell between the window before the last and the last window.
    #[serde(default)]
    pub progress: Option<f64>,
}

impl EquationEvidence {
    /// The equation dropped the orders it needs, or the density residual reached the run's target.
    pub fn dropped_enough(&self) -> bool {
        self.drop.is_some_and(|d| d >= self.need) || matches!((self.level, self.target), (Some(l), Some(t)) if l <= t)
    }

    /// Orders the drop is above (positive) or short of (negative) what the equation needs; infinite once the target is
    /// reached.
    pub fn margin(&self) -> Option<f64> {
        if matches!((self.level, self.target), (Some(l), Some(t)) if l <= t) {
            return Some(f64::INFINITY);
        }
        self.drop.map(|d| d - self.need)
    }
}

/// Evidence of one series (a coefficient, or the centre of pressure) over the last window of the judged rows.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct CoefficientEvidence {
    /// Column as SU2 wrote it (`CFx`, `CFz`, `CMy`, ...), or `xcp` / `xcp_yaw` for the centre of pressure.
    pub name: String,
    #[serde(default)]
    pub mean: Option<f64>,
    #[serde(default)]
    pub min: Option<f64>,
    #[serde(default)]
    pub max: Option<f64>,
    /// Half of (largest minus smallest value) of the window, relative to the scale of the series.
    #[serde(default)]
    pub half_range: Option<f64>,
    /// Difference of the means of the two halves of the window, relative to the scale of the series.
    #[serde(default)]
    pub drift: Option<f64>,
    /// Iterative uncertainty: half-range of the window plus the change still to come extrapolated from the trend, in the
    /// units of the series.
    #[serde(default)]
    pub uncertainty: Option<f64>,
    /// The same relative to the scale of the series.
    #[serde(default)]
    pub uncertainty_rel: Option<f64>,
    /// Crossings of the window mean (hysteresis of a quarter of the half-range).
    #[serde(default)]
    pub crossings: usize,
}

/// The classification of one case: the status, why, and the evidence it rests on.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Classification {
    #[serde(default)]
    pub status: Status,
    /// The decisive evidence in a sentence.
    #[serde(default)]
    pub reason: String,
    /// Rows of the history the evidence is cut at (the judged row).
    #[serde(default)]
    pub rows_judged: usize,
    /// Rows of the window the coefficient statistics and the falling test use.
    #[serde(default)]
    pub window: usize,
    #[serde(default)]
    pub equations: Vec<EquationEvidence>,
    #[serde(default)]
    pub coefficients: Vec<CoefficientEvidence>,
}

impl Classification {
    /// A classification without evidence: `unknown` with the reason.
    pub fn unknown(why: impl Into<String>) -> Self {
        Self { reason: why.into(), ..Default::default() }
    }

    /// Nothing recorded (the value of a result stored without a classification): not written to `done.json`.
    pub fn is_blank(&self) -> bool {
        self.status == Status::Unknown && self.reason.is_empty() && self.rows_judged == 0 && self.equations.is_empty() && self.coefficients.is_empty()
    }

    /// The equation furthest from what it needs (smallest drop minus need).
    pub fn worst_equation(&self) -> Option<&EquationEvidence> {
        self.equations.iter().filter(|e| e.margin().is_some()).min_by(|a, b| a.margin().unwrap().total_cmp(&b.margin().unwrap()))
    }

    /// Largest relative half-range of the judged series.
    pub fn max_half_range(&self) -> Option<f64> {
        self.coefficients.iter().filter_map(|c| c.half_range).reduce(f64::max)
    }
}

/// The density residual: the equation of continuity (`rms[Rho]`, legacy `Res_Flow[0]`).
fn is_density(name: &str) -> bool {
    ["rms[rho]", "res_flow[0]", "rms[p]"].iter().any(|n| name.trim().eq_ignore_ascii_case(n))
}

/// Orders the equation has to drop to count as converged.
fn needed_drop(e: &Equation, c: &Criteria) -> f64 {
    if is_density(&e.name) {
        c.density_drop
    } else {
        c.other_drop
    }
}

fn finite(x: f64) -> Option<f64> {
    x.is_finite().then_some(x)
}

fn mean(v: &[f64]) -> f64 {
    v.iter().sum::<f64>() / v.len() as f64
}

fn median(v: &[f64]) -> f64 {
    let mut s = v.to_vec();
    s.sort_by(f64::total_cmp);
    s[s.len() / 2]
}

/// A raw column the case is judged on.
struct RawCol {
    name: String,
    col: usize,
    force: bool,
}

/// The coefficient columns the case is judged on: the forces and moments the case is run for.
fn judged_columns(h: &History, kind: StabilityKind) -> Vec<RawCol> {
    let mut v = Vec::new();
    let mut add = |names: &[&str], force: bool| {
        if let Some(col) = h.col(names) {
            v.push(RawCol { name: h.columns[col].clone(), col, force });
        }
    };
    add(&["CFx", "CD"], true);
    add(&["CFz", "CL"], true);
    if kind == StabilityKind::Sideslip {
        add(&["CFy"], true);
    }
    add(&["CMy"], false);
    if kind == StabilityKind::Sideslip {
        add(&["CMz"], false);
    }
    if kind == StabilityKind::Roll {
        add(&["CMx"], false);
    }
    v
}

/// One judged series over the window: a coefficient, or the centre of pressure formed from a force and its moment.
struct Item {
    name: String,
    values: Vec<f64>,
    /// What the half-range, the drift and the remaining change are divided by.
    scale: f64,
    /// Tolerance of the relative half-range, drift and remaining change.
    tol: f64,
}

/// The series judged over the last `w` of the first `m` rows: the forces against the larger mean force, the centre of
/// pressure `-CMy / CFz` (with sideslip also `CMz / CFy`) against the body length where the force is large enough to
/// define it and the moment against the force scale times the length ratio where it is not, and the rolling moment
/// against its own mean. These are the quantities the acceptance checks of the runner judge and the table uses.
fn judged_items(h: &History, cols: &[RawCol], m: usize, w: usize, run: &Run, c: &Criteria) -> Vec<Item> {
    let series = |col: usize| -> Vec<f64> { h.rows[m - w..m].iter().map(|r| r[col]).collect() };
    let find = |names: &[&str]| cols.iter().find(|k| names.iter().any(|n| k.name.eq_ignore_ascii_case(n)));
    let force_max = cols.iter().filter(|k| k.force).map(|k| mean(&series(k.col)).abs()).fold(0.0, f64::max);
    let force_scale = force_max + FORCE_FLOOR / c.steady;
    let mut items: Vec<Item> =
        cols.iter().filter(|k| k.force).map(|k| Item { name: k.name.clone(), values: series(k.col), scale: force_scale, tol: c.steady }).collect();
    // The centre of pressure is `sign * moment / force`.
    let mut pair = |force: Option<&RawCol>, moment: Option<&RawCol>, sign: f64, xcp: &str| {
        let Some(mo) = moment else { return };
        if let Some(f) = force {
            let (fv, mv) = (series(f.col), series(mo.col));
            if mean(&fv).abs() > XCP_MIN_FORCE * (c.steady * force_max + FORCE_FLOOR) {
                let x: Vec<f64> = fv.iter().zip(&mv).map(|(f, m)| sign * m / f).collect();
                if x.iter().all(|v| v.is_finite()) {
                    items.push(Item { name: xcp.to_string(), values: x, scale: run.length_ratio, tol: c.xcp });
                    return;
                }
            }
        }
        items.push(Item { name: mo.name.clone(), values: series(mo.col), scale: force_scale * run.length_ratio, tol: c.steady });
    };
    pair(find(&["CFz", "CL"]), find(&["CMy"]), -1.0, "xcp");
    if run.kind == StabilityKind::Sideslip {
        pair(find(&["CFy"]), find(&["CMz"]), 1.0, "xcp_yaw");
    }
    if run.kind == StabilityKind::Roll {
        if let Some(k) = find(&["CMx"]) {
            let v = series(k.col);
            items.push(Item { name: k.name.clone(), scale: mean(&v).abs() + ROLL_FLOOR / c.roll_moment, values: v, tol: c.roll_moment });
        }
    }
    items
}

/// Crossings of the mean of `v` (Schmitt trigger at a quarter of `half`) and whether they are regular: at least
/// `min_crossings` of them, intervals of more than [`MIN_HALF_PERIOD`] rows, two thirds of them within half to one and
/// a half times the median interval.
fn crossings(v: &[f64], mean: f64, half: f64, min_crossings: usize) -> (usize, bool) {
    let threshold = 0.25 * half;
    let mut side: Option<bool> = None;
    let mut at = Vec::new();
    for (i, x) in v.iter().enumerate() {
        let d = x - mean;
        let s = if d > threshold {
            true
        } else if d < -threshold {
            false
        } else {
            continue;
        };
        if side.is_some_and(|p| p != s) {
            at.push(i as f64);
        }
        side = Some(s);
    }
    let n = at.len();
    if n < min_crossings.max(2) {
        return (n, false);
    }
    let gaps: Vec<f64> = at.windows(2).map(|w| w[1] - w[0]).collect();
    let m = median(&gaps);
    let regular = gaps.iter().filter(|g| **g >= 0.5 * m && **g <= 1.5 * m).count();
    (n, m >= MIN_HALF_PERIOD && 3 * regular >= 2 * gaps.len())
}

struct Stats {
    evidence: CoefficientEvidence,
    steady: bool,
    oscillating: bool,
    mean_steady: bool,
    period: f64,
}

/// Evidence and tests of every judged series; `tau` is the horizon of the extrapolation of its trend (iterations).
fn series_stats(items: &[Item], tau: f64, c: &Criteria) -> Vec<Stats> {
    items
        .iter()
        .map(|it| {
            let v = &it.values;
            let mean_v = mean(v);
            let (lo, hi) = (v.iter().cloned().fold(f64::INFINITY, f64::min), v.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
            let half = 0.5 * (hi - lo);
            let (a, b) = v.split_at(v.len() / 2);
            let drift = (mean(b) - mean(a)).abs();
            let extra = (slope(v) * tau).abs();
            let (cross, periodic) = crossings(v, mean_v, half, c.cycle_crossings);
            let (half_rel, drift_rel, extra_rel) = (half / it.scale, drift / it.scale, extra / it.scale);
            Stats {
                evidence: CoefficientEvidence {
                    name: it.name.clone(),
                    mean: finite(mean_v),
                    min: finite(lo),
                    max: finite(hi),
                    half_range: finite(half_rel),
                    drift: finite(drift_rel),
                    uncertainty: finite(half + extra),
                    uncertainty_rel: finite((half + extra) / it.scale),
                    crossings: cross,
                },
                steady: half_rel <= it.tol && drift_rel <= it.tol && extra_rel <= it.tol,
                oscillating: half_rel > it.tol && periodic,
                mean_steady: drift_rel <= it.tol.max(c.cycle_drift * half_rel),
                period: if cross >= 2 { 2.0 * v.len() as f64 / cross as f64 } else { f64::NAN },
            }
        })
        .collect()
}

/// The reason a history is divergent, if it is (on the first `m` rows, all finite).
fn divergence(h: &History, eqs: &[Equation], cols: &[RawCol], m: usize, run: &Run, c: &Criteria) -> Option<String> {
    let tail = |col: usize| -> f64 { median(&h.rows[m.saturating_sub(c.rise_rows)..m].iter().map(|r| r[col]).collect::<Vec<_>>()) };
    for e in eqs {
        let (need, rise) = (needed_drop(e, c), if e.turbulence { c.turbulence_rise } else { c.flow_rise });
        let v: Vec<f64> = h.rows[..m].iter().map(|r| r[e.col]).collect();
        let now = tail(e.col);
        let peak = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max).max(run.reference.get(&e.name).unwrap_or(f64::NEG_INFINITY));
        if m >= c.rise_rows + 10 {
            let min = v[10..].iter().cloned().fold(f64::INFINITY, f64::min);
            if now - min >= rise && now > peak - need {
                return Some(format!("the {} residual rose {:.1} orders above its minimum ({min:.2} -> {now:.2})", e.name, now - min));
            }
        }
        if let Some(r) = run.reference.get(&e.name) {
            if now >= r + c.above_reference {
                return Some(format!("the {} residual is {:.1} orders above its reference peak ({r:.2} -> {now:.2})", e.name, now - r));
            }
        }
    }
    for k in cols.iter().filter(|k| k.force) {
        let now = tail(k.col);
        if now.abs() > c.absurd_force {
            return Some(format!("{} = {now:.3e}", k.name));
        }
    }
    None
}

fn pct(x: f64) -> String {
    format!("{:.2} %", 100.0 * x)
}

/// Classifies the case whose (RANS: final-stage) history is `h`, judged at row `rows_judged` (the evidence is cut
/// there, so that it describes the solution the coefficients were taken from, not the rows SU2 wrote after the
/// runner decided). See the module documentation for the evidence and the decision.
pub fn classify(h: &History, rows_judged: usize, run: &Run, c: &Criteria) -> Classification {
    let n = rows_judged.min(h.rows.len());
    let eqs = h.equations();
    let cols = judged_columns(h, run.kind);
    let mut out = Classification { rows_judged: n, ..Default::default() };
    let diverged = |mut out: Classification, why: String| {
        out.status = Status::Diverged;
        out.reason = why;
        out
    };
    if n == 0 {
        return Classification::unknown("the history has no rows");
    }
    if eqs.is_empty() && cols.is_empty() {
        return Classification::unknown("the history has no residual and no coefficient columns");
    }
    // Rows before the first non-finite residual or judged coefficient: the evidence is taken from these.
    let bad = (0..n).find_map(|i| {
        let name = eqs.iter().map(|e| (e.col, &e.name)).chain(cols.iter().map(|k| (k.col, &k.name))).find(|(col, _)| !h.rows[i][*col].is_finite())?.1;
        Some((i, name.clone()))
    });
    let m = bad.as_ref().map_or(n, |b| b.0);
    let iteration = |i: usize| h.col(&["Inner_Iter", "Iteration", "Iter"]).map_or(i as f64, |c| h.rows[i][c]);
    let usable = m >= c.min_rows;
    let w = if usable { run.window.clamp(MIN_WINDOW, m / 2) } else { 0 };
    out.window = w;
    let mut stats: Vec<Stats> = Vec::new();
    // Equations whose fall decides `unfinished` when none lags: the density and the turbulence residuals.
    let primary: Vec<bool> = eqs.iter().map(|e| is_density(&e.name) || e.turbulence).collect();
    if usable {
        // Time constant of the slower of the density and turbulence residuals: the horizon of the extrapolation of a
        // coefficient trend (at most the iteration budget; a residual that does not fall leaves the whole budget).
        let eq_slopes: Vec<f64> = eqs.iter().map(|e| slope(&h.rows[m - w..m].iter().map(|r| r[e.col]).collect::<Vec<_>>())).collect();
        let rate = eq_slopes.iter().zip(&primary).filter(|(_, p)| **p).map(|(s, _)| -s).fold(f64::INFINITY, f64::min);
        let budget = run.budget.max(1) as f64;
        let tau = if rate.is_finite() && rate > 0.0 { (1.0 / (rate * std::f64::consts::LN_10)).min(budget) } else { budget };
        for (e, s) in eqs.iter().zip(&eq_slopes) {
            let v: Vec<f64> = h.rows[..m].iter().map(|r| r[e.col]).collect();
            let own = v.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let peak = own.max(run.reference.get(&e.name).unwrap_or(f64::NEG_INFINITY));
            let level = v[m.saturating_sub(c.residual_rows)..].iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            out.equations.push(EquationEvidence {
                name: e.name.clone(),
                first: finite(v[0]),
                peak: finite(peak),
                last: finite(v[m - 1]),
                level: finite(level),
                drop: finite(peak - level),
                need: needed_drop(e, c),
                target: run.target.filter(|_| is_density(&e.name)),
                slope: finite(*s),
                progress: finite(median(&v[m - 2 * w..m - w]) - median(&v[m - w..m])),
            });
        }
        stats = series_stats(&judged_items(h, &cols, m, w, run, c), tau, c);
        out.coefficients = stats.iter().map(|s| s.evidence.clone()).collect();
    }
    if run.aborted_diverging {
        return diverged(out, "SU2 stopped on a diverging solution".into());
    }
    if let Some((i, name)) = bad {
        return diverged(out, format!("{name} is not finite at iteration {}", iteration(i)));
    }
    if !usable {
        out.reason = format!("the history has {n} rows, fewer than the {} needed to judge it", c.min_rows);
        return out;
    }
    if let Some(why) = divergence(h, &eqs, &cols, n, run, c) {
        return diverged(out, why);
    }
    let cycle = stats.iter().any(|s| s.oscillating) && stats.iter().all(|s| s.mean_steady);
    let steady = stats.iter().all(|s| s.steady);
    if eqs.is_empty() {
        if cycle {
            out.status = Status::LimitCycle;
            out.reason = "the coefficients oscillate periodically about a steady mean; the history has no residual columns".into();
        } else {
            out.reason = "the history has no residual columns, so convergence cannot be judged".into();
        }
        return out;
    }
    let lagging: Vec<usize> = (0..out.equations.len()).filter(|&i| !out.equations[i].dropped_enough()).collect();
    let dropped = lagging.is_empty();
    // Still converging: a lagging equation is still falling; when none lags, the density or turbulence residual is.
    let falling_set: Vec<usize> = if dropped { (0..primary.len()).filter(|&i| primary[i]).collect() } else { lagging };
    let falling = falling_set.iter().map(|&i| &out.equations[i]).find(|e| e.progress.is_some_and(|p| p > c.falling)).cloned();
    let worst_text = out
        .worst_equation()
        .map(|e| format!("{} dropped {:.1} of {} orders", e.name, e.drop.unwrap_or(f64::NAN), e.need))
        .unwrap_or_else(|| "no residual level is usable".into());
    let coef_text = |s: &str| {
        stats.iter().filter_map(|k| k.evidence.half_range).reduce(f64::max).map_or(String::new(), |x| format!("; {s} (largest half-range {})", pct(x)))
    };
    let none = if cols.is_empty() { "; the history has no coefficient columns" } else { "" };
    if dropped && steady {
        out.status = Status::Converged;
        out.reason = format!("every equation dropped enough (least margin: {worst_text}){}{none}", coef_text("coefficients steady"));
    } else if let Some(e) = falling {
        out.status = Status::Unfinished;
        out.reason = format!(
            "{} dropped {:.1} of {} orders and was still falling ({:.2} orders over the last {w} iterations)",
            e.name,
            e.drop.unwrap_or(f64::NAN),
            e.need,
            e.progress.unwrap_or(0.0)
        );
    } else if cycle {
        out.status = Status::LimitCycle;
        let osc = stats
            .iter()
            .filter(|s| s.oscillating)
            .max_by(|a, b| a.evidence.half_range.unwrap_or(0.0).total_cmp(&b.evidence.half_range.unwrap_or(0.0)))
            .expect("a cycle has an oscillating series");
        out.reason = format!(
            "{} oscillates about a steady mean (half-range {}, period about {:.0} iterations) while the residuals do not fall ({worst_text})",
            osc.evidence.name,
            pct(osc.evidence.half_range.unwrap_or(f64::NAN)),
            osc.period
        );
    } else {
        out.status = Status::Stalled;
        let why = if dropped {
            "the residuals dropped enough but stopped falling while the coefficients still drift or fluctuate irregularly"
        } else {
            "the residuals stopped falling before they dropped enough"
        };
        out.reason = format!("{worst_text}; {why}{}{none}", coef_text(if steady { "coefficients steady" } else { "coefficients not steady" }));
    }
    out
}

/// Counts of cases per status, in the order of [`Status::ALL`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize)]
pub struct StatusCounts {
    pub converged: usize,
    pub unfinished: usize,
    pub stalled: usize,
    pub limit_cycle: usize,
    pub diverged: usize,
    pub unknown: usize,
}

impl StatusCounts {
    pub fn add(&mut self, s: Status) {
        match s {
            Status::Converged => self.converged += 1,
            Status::Unfinished => self.unfinished += 1,
            Status::Stalled => self.stalled += 1,
            Status::LimitCycle => self.limit_cycle += 1,
            Status::Diverged => self.diverged += 1,
            Status::Unknown => self.unknown += 1,
        }
    }

    pub fn get(&self, s: Status) -> usize {
        match s {
            Status::Converged => self.converged,
            Status::Unfinished => self.unfinished,
            Status::Stalled => self.stalled,
            Status::LimitCycle => self.limit_cycle,
            Status::Diverged => self.diverged,
            Status::Unknown => self.unknown,
        }
    }

    pub fn total(&self) -> usize {
        Status::ALL.iter().map(|s| self.get(*s)).sum()
    }

    /// Cases known not to be converged.
    pub fn unconverged(&self) -> usize {
        Status::ALL.iter().filter(|s| s.is_unconverged()).map(|s| self.get(*s)).sum()
    }

    /// `12 converged, 1 unfinished, 2 stalled, 0 limit_cycle, 0 diverged, 0 unknown`.
    pub fn line(&self) -> String {
        Status::ALL.iter().map(|s| format!("{} {}", self.get(*s), s.name())).collect::<Vec<_>>().join(", ")
    }
}

/// One case of the summary in `cfd_report.json`.
#[derive(Debug, Clone, PartialEq, Default, Serialize)]
pub struct CaseConvergence {
    /// Case directory name.
    pub case: String,
    pub status: Status,
    /// The equation furthest from what it needs and the orders it dropped.
    pub worst_equation: Option<String>,
    pub worst_drop: Option<f64>,
    /// Largest relative half-range of the judged series.
    pub half_range_max: Option<f64>,
    pub reason: String,
}

impl CaseConvergence {
    pub fn new(case: impl Into<String>, c: &Classification) -> Self {
        let w = c.worst_equation();
        Self {
            case: case.into(),
            status: c.status,
            worst_equation: w.map(|e| e.name.clone()),
            worst_drop: w.and_then(|e| e.drop),
            half_range_max: c.max_half_range(),
            reason: c.reason.clone(),
        }
    }
}

/// Counts per status and the classification of every case, for `cfd_report.json`.
#[derive(Debug, Clone, PartialEq, Default, Serialize)]
pub struct ConvergenceSummary {
    pub counts: StatusCounts,
    pub cases: Vec<CaseConvergence>,
}

impl ConvergenceSummary {
    pub fn from_cases<'a>(cases: impl IntoIterator<Item = (String, &'a Classification)>) -> Self {
        let mut s = Self::default();
        for (name, c) in cases {
            s.counts.add(c.status);
            s.cases.push(CaseConvergence::new(name, c));
        }
        s
    }
}

/// The warning about cases that are not converged (`None` when there is none).
pub fn not_converged_warning(s: &ConvergenceSummary) -> Option<String> {
    let n = s.counts.unconverged();
    if n == 0 {
        return None;
    }
    let groups: Vec<String> = Status::ALL
        .iter()
        .filter(|st| st.is_unconverged() && s.counts.get(**st) > 0)
        .map(|st| {
            let names: Vec<&str> = s.cases.iter().filter(|c| c.status == *st).map(|c| c.case.as_str()).collect();
            let shown = names.iter().take(6).cloned().collect::<Vec<_>>().join(", ");
            let more = if names.len() > 6 { format!(", and {} more", names.len() - 6) } else { String::new() };
            format!("{} {} ({shown}{more})", names.len(), st.name())
        })
        .collect();
    Some(format!(
        "[IY-F528] {n} of {} cases are not converged: {}; their coefficients carry an iterative error, see convergence, worst_equation and \
         worst_equation_drop in cfd_cases.csv and convergence in cfd_report.json",
        s.counts.total(),
        groups.join("; ")
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    const COLS: &str = "\"Inner_Iter\",\"rms[Rho]\",\"rms[RhoU]\",\"rms[RhoV]\",\"rms[RhoW]\",\"rms[RhoE]\",\"rms[nu]\",\"CL\",\"CD\",\"CMy\",\"CFx\",\"CFz\"";

    /// `n` rows of an RANS history: the density residual `rho(i)`, the other flow equations at fixed offsets above it,
    /// the SA residual `nu(i)`, `(CFx, CFz)` = `cf(i)`, CL = CFz, CD = CFx and the nose moment CMy for a centre of
    /// pressure 8 reference lengths behind the nose. A NaN density residual is written as `NaN`.
    fn history(n: usize, rho: impl Fn(usize) -> f64, nu: impl Fn(usize) -> f64, cf: impl Fn(usize) -> (f64, f64)) -> History {
        history_with(n, &rho, &rho, nu, cf)
    }

    /// As [`history`], the momentum and energy equations following `flow(i)` instead of the density.
    fn history_with(n: usize, rho: &dyn Fn(usize) -> f64, flow: &dyn Fn(usize) -> f64, nu: impl Fn(usize) -> f64, cf: impl Fn(usize) -> (f64, f64)) -> History {
        let mut t = format!("{COLS}\n");
        for i in 0..n {
            let (r, f) = (rho(i), flow(i));
            let (fx, fz) = cf(i);
            t += &format!("{i},{r},{},{},{},{},{},{fz},{fx},{},{fx},{fz}\n", f + 1.0, f + 0.5, f + 0.5, f + 4.0, nu(i), -8.0 * fz);
        }
        History::parse(&t).unwrap()
    }

    /// Exponential approach from `from` to `to` with the time constant `tau` rows.
    fn approach(i: usize, from: f64, to: f64, tau: f64) -> f64 {
        to + (from - to) * (-(i as f64) / tau).exp()
    }

    fn steady_forces(i: usize) -> (f64, f64) {
        (approach(i, 0.36, 0.30, 40.0), approach(i, 0.28, 0.40, 40.0))
    }

    /// Reproducible pseudo-random numbers in [-1, 1).
    fn noise(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*seed >> 33) as f64 / (1u64 << 30) as f64) - 1.0
    }

    fn run() -> Run {
        Run { window: 60, budget: 3000, length_ratio: 10.0, ..Default::default() }
    }

    fn classify_all(h: &History) -> Classification {
        classify(h, h.rows.len(), &run(), &Criteria::default())
    }

    #[test]
    fn a_converged_run_is_converged_and_the_judged_row_cuts_the_evidence() {
        let h = history(500, |i| approach(i, -2.0, -8.0, 60.0), |i| approach(i, -7.0, -11.0, 60.0), steady_forces);
        let c = classify_all(&h);
        assert_eq!(c.status, Status::Converged, "{}", c.reason);
        assert_eq!(c.rows_judged, 500);
        // Every equation is evidence, with its own reference peak and the orders it needs.
        let names: Vec<&str> = c.equations.iter().map(|e| e.name.as_str()).collect();
        assert_eq!(names, ["rms[Rho]", "rms[RhoU]", "rms[RhoV]", "rms[RhoW]", "rms[RhoE]", "rms[nu]"]);
        assert!(c.equations.iter().all(|e| e.dropped_enough() && e.drop.unwrap() > 3.0));
        assert_eq!((c.equations[0].need, c.equations[5].need), (3.0, 2.0));
        assert!((c.equations[0].peak.unwrap() + 2.0).abs() < 1e-9);
        let cn: Vec<&str> = c.coefficients.iter().map(|k| k.name.as_str()).collect();
        assert_eq!(cn, ["CFx", "CFz", "xcp"]);
        // xcp = -CMy / CFz = 8 reference lengths.
        let xcp = &c.coefficients[2];
        assert!((xcp.mean.unwrap() - 8.0).abs() < 1e-9 && xcp.half_range.unwrap() < 1e-9);
        assert!(c.max_half_range().unwrap() < 0.005);
        // The same history judged at row 60: the residuals are still falling and the coefficients still settling.
        let early = classify(&h, 60, &run(), &Criteria::default());
        assert_eq!((early.status, early.rows_judged), (Status::Unfinished, 60), "{}", early.reason);
        assert!(early.reason.contains("still falling"));
        // Rows beyond the history are not invented.
        assert_eq!(classify(&h, 10_000, &run(), &Criteria::default()).rows_judged, 500);
    }

    #[test]
    fn a_stall_of_the_turbulence_equation_alone_is_a_stall() {
        // The flow equations drop 6 orders, the SA residual 1 order and then stops: the weakest equation decides.
        let h = history(500, |i| approach(i, -2.0, -8.0, 60.0), |i| approach(i, -6.0, -7.0, 30.0), steady_forces);
        let c = classify_all(&h);
        assert_eq!(c.status, Status::Stalled, "{}", c.reason);
        let worst = c.worst_equation().unwrap();
        assert_eq!(worst.name, "rms[nu]");
        assert!(worst.drop.unwrap() < 1.1 && !worst.dropped_enough());
        assert!(c.equations[..5].iter().all(|e| e.dropped_enough()));
        assert!(c.reason.contains("rms[nu]"), "{}", c.reason);
        // The same flow residuals with an SA residual that dropped 2.5 orders: converged.
        let ok = history(500, |i| approach(i, -2.0, -8.0, 60.0), |i| approach(i, -6.0, -8.5, 30.0), steady_forces);
        assert_eq!(classify_all(&ok).status, Status::Converged);
    }

    #[test]
    fn a_non_finite_value_mid_run_is_a_divergence_with_the_evidence_before_it() {
        let h = history(500, |i| if i < 400 { approach(i, -2.0, -8.0, 60.0) } else { f64::NAN }, |i| approach(i, -7.0, -11.0, 60.0), steady_forces);
        let c = classify_all(&h);
        assert_eq!(c.status, Status::Diverged);
        assert!(c.reason.contains("rms[Rho] is not finite at iteration 400"), "{}", c.reason);
        // The evidence is that of the 400 finite rows, and every number in it is finite.
        assert!(!c.equations.is_empty() && c.equations.iter().all(|e| e.peak.is_some() && e.drop.is_some()));
        // Judged before the NaN, the same history is fine.
        assert_eq!(classify(&h, 390, &run(), &Criteria::default()).status, Status::Converged);
        // A non-finite coefficient counts too.
        let t = format!("{COLS}\n")
            + &(0..60).map(|i| format!("{i},-{},-3,-3,-3,-3,-8,0.4,0.3,-3.2,0.3,{}\n", 3 + i / 10, if i == 40 { "inf" } else { "0.4" })).collect::<String>();
        let inf = History::parse(&t).unwrap();
        let c = classify(&inf, 60, &run(), &Criteria::default());
        assert!(c.status == Status::Diverged && c.reason.contains("CFz is not finite at iteration 40"), "{:?} {}", c.status, c.reason);
    }

    #[test]
    fn an_oscillating_lift_with_a_flat_residual_is_a_limit_cycle_and_noise_is_a_stall() {
        let w = std::f64::consts::PI * 2.0 / 40.0;
        let flat_res = |i: usize| approach(i.min(150), -2.0, -8.0, 40.0);
        let flat_nu = |i: usize| approach(i.min(150), -7.0, -11.0, 40.0);
        // The residuals dropped 6 orders by row 150 and stay put; CL swings by 5 % with a period of 40 rows.
        let h = history(700, flat_res, flat_nu, |i| (0.3, 0.4 * (1.0 + 0.05 * (w * i as f64).sin())));
        let c = classify(&h, 700, &Run { window: 200, ..run() }, &Criteria::default());
        assert_eq!(c.status, Status::LimitCycle, "{}", c.reason);
        let cfz = c.coefficients.iter().find(|k| k.name == "CFz").unwrap();
        assert!(cfz.half_range.unwrap() > 0.04 && cfz.crossings >= 4, "{cfz:?}");
        assert!(c.reason.contains("oscillates"), "{}", c.reason);
        // The same amplitude as irregular noise is not periodic: a stall.
        let mut seed = 7u64;
        let noisy: Vec<f64> = (0..700).map(|_| 0.4 * (1.0 + 0.05 * noise(&mut seed))).collect();
        let h = history(700, flat_res, flat_nu, |i| (0.3, noisy[i]));
        let c = classify(&h, 700, &Run { window: 200, ..run() }, &Criteria::default());
        assert_eq!(c.status, Status::Stalled, "{}", c.reason);
        // A drifting coefficient is not a cycle either.
        let h = history(700, flat_res, flat_nu, |i| (0.3, 0.4 + 2e-4 * i as f64));
        assert_eq!(classify(&h, 700, &Run { window: 200, ..run() }, &Criteria::default()).status, Status::Stalled);
    }

    #[test]
    fn a_run_cut_while_the_residual_still_falls_is_unfinished() {
        // The density falls by 0.01 orders per row, the SA residual by 0.005.
        let h = history(900, |i| -2.0 - 0.01 * i as f64, |i| -7.0 - 0.005 * i as f64, |_| (0.3, 0.4));
        // Row 340: the density has dropped its 3 orders, SA 1.6 of 2 and still falls by 0.3 orders per window.
        let cut = classify(&h, 340, &run(), &Criteria::default());
        assert_eq!(cut.status, Status::Unfinished, "{}", cut.reason);
        assert!(cut.reason.contains("rms[nu]") && cut.reason.contains("still falling"), "{}", cut.reason);
        assert_eq!(classify(&h, 900, &run(), &Criteria::default()).status, Status::Converged);
        // The coefficients being flat does not make an unfinished run converged.
        assert!(cut.max_half_range().unwrap() < 1e-9);
    }

    #[test]
    fn a_residual_that_never_drops_and_stays_put_is_stalled() {
        let h = history(400, |_| -2.0, |_| -7.0, |_| (0.3, 0.4));
        let c = classify_all(&h);
        assert_eq!(c.status, Status::Stalled, "{}", c.reason);
        assert!(c.reason.contains("stopped falling before they dropped enough"));
    }

    #[test]
    fn nothing_recorded_or_too_little_history_is_unknown() {
        // The default value is what an old done.json without the field deserialises to.
        let d = Classification::default();
        assert_eq!(d.status, Status::Unknown);
        assert!(d.is_blank());
        let old: Classification = serde_json::from_str("{}").unwrap();
        assert!(old.is_blank() && old.status == Status::Unknown);
        let h = history(12, |i| -2.0 - i as f64, |_| -7.0, |_| (0.3, 0.4));
        let c = classify_all(&h);
        assert_eq!(c.status, Status::Unknown);
        assert!(c.reason.contains("fewer than the 20"), "{}", c.reason);
        assert!(!c.is_blank());
        assert_eq!(classify(&History::default(), 0, &run(), &Criteria::default()).status, Status::Unknown);
        assert_eq!(classify(&h, 0, &run(), &Criteria::default()).status, Status::Unknown);
        let none = History::parse("\"Inner_Iter\",\"Linear_Solver_Iterations\"\n0,5\n1,5\n").unwrap();
        assert!(classify(&none, 2, &run(), &Criteria::default()).reason.contains("no residual and no coefficient columns"));
    }

    #[test]
    fn missing_columns_are_judged_from_what_exists() {
        // Residuals only: classified, and the reason says the coefficients were not available.
        let mut t = String::from("\"Inner_Iter\",\"rms[Rho]\",\"rms[nu]\"\n");
        for i in 0..300 {
            t += &format!("{i},{},{}\n", approach(i, -2.0, -8.0, 40.0), approach(i, -7.0, -10.0, 40.0));
        }
        let c = classify_all(&History::parse(&t).unwrap());
        assert_eq!(c.status, Status::Converged);
        assert!(c.reason.contains("no coefficient columns") && c.coefficients.is_empty());
        // Coefficients only: an oscillation is a limit cycle; steady is not claimed as converged.
        let coef_only = |osc: bool| -> History {
            let mut t = String::from("\"Inner_Iter\",\"CFx\",\"CFz\",\"CMy\"\n");
            for i in 0..400 {
                let a = if osc { 0.05 * (2.0 * std::f64::consts::PI * i as f64 / 30.0).sin() } else { 0.0 };
                t += &format!("{i},0.3,{},{}\n", 0.4 * (1.0 + a), -3.2 * (1.0 + a));
            }
            History::parse(&t).unwrap()
        };
        assert_eq!(classify_all(&coef_only(true)).status, Status::LimitCycle);
        let c = classify_all(&coef_only(false));
        assert_eq!(c.status, Status::Unknown);
        assert!(c.reason.contains("no residual columns"), "{}", c.reason);
        // CD and CL stand in for CFx and CFz.
        let t = "\"Inner_Iter\",\"rms[Rho]\",\"CD\",\"CL\"\n".to_string()
            + &(0..200).map(|i| format!("{i},{},0.3,0.4\n", approach(i, -2.0, -8.0, 30.0))).collect::<String>();
        let c = classify_all(&History::parse(&t).unwrap());
        assert_eq!(c.status, Status::Converged);
        assert_eq!(c.coefficients.iter().map(|k| k.name.as_str()).collect::<Vec<_>>(), ["CD", "CL"]);
    }

    #[test]
    fn divergence_rules() {
        let calm = |i: usize| (approach(i, -2.0, -8.0, 40.0), approach(i, -7.0, -11.0, 40.0));
        let mk = |n: usize, rho: &dyn Fn(usize) -> f64, nu: &dyn Fn(usize) -> f64, fz: &dyn Fn(usize) -> f64| history(n, rho, nu, |i| (0.3, fz(i)));
        // Limiter chatter of one order around a stalled level is no divergence.
        let chatter = mk(400, &|i| if i % 50 < 5 { -5.1 } else { -4.0 }, &|_| -7.8, &|_| 0.4);
        assert_ne!(classify_all(&chatter).status, Status::Diverged);
        // The SA residual jumping 5 orders after having converged.
        let blow = mk(400, &|i| calm(i).0, &|i| if i < 380 { calm(i).1 } else { calm(i).1 + 0.3 * (i - 379) as f64 }, &|_| 0.4);
        let c = classify_all(&blow);
        assert!(c.status == Status::Diverged && c.reason.contains("rms[nu] residual rose"), "{:?} {}", c.status, c.reason);
        // A residual wandering by three orders at the round-off floor, far below what it needs, is not one.
        let floor = mk(400, &|i| calm(i).0, &|i| calm(i).1, &|_| 0.4);
        let mut t = format!("{COLS}\n");
        for r in &floor.rows {
            let i = r[0] as usize;
            let rhow = if i < 100 {
                approach(i, -1.0, -14.0, 15.0)
            } else if i % 40 < 20 {
                -14.0
            } else {
                -11.0
            };
            t += &format!("{i},{},{},{},{rhow},{},{},{},{},{},{},{}\n", r[1], r[2], r[3], r[5], r[6], r[7], r[8], r[9], r[10], r[11]);
        }
        let wander = History::parse(&t).unwrap();
        let c = classify_all(&wander);
        assert_eq!(c.status, Status::Converged, "{}", c.reason);
        // An absurd force.
        let big = mk(400, &|i| calm(i).0, &|i| calm(i).1, &|_| -394.0);
        assert!(classify_all(&big).reason.contains("CFz = -3.940e2"));
        // SU2 aborting on a diverging solution decides, whatever the history looks like.
        let r = Run { aborted_diverging: true, ..run() };
        let c = classify(&floor, 400, &r, &Criteria::default());
        assert!(c.status == Status::Diverged && c.reason.contains("SU2 stopped"), "{}", c.reason);
        assert!(!c.equations.is_empty());
        // An equation far above the cold-start peak it is measured from.
        let r = Run { reference: Reference::from_peak(ResidualPeak { rho: -9.0, nu: -12.0 }), ..run() };
        let c = classify(&floor, 400, &r, &Criteria::default());
        assert!(c.status == Status::Diverged && c.reason.contains("above its reference peak"), "{}", c.reason);
    }

    #[test]
    fn the_cold_start_reference_keeps_a_warm_start_honest() {
        // A warm start: its own residual peak is low, so its own drop is small; against the cold start it descends from
        // it has dropped enough.
        let h = history(400, |i| approach(i, -5.0, -7.5, 50.0), |i| approach(i, -9.0, -10.5, 50.0), steady_forces);
        let own = classify_all(&h);
        assert_ne!(own.status, Status::Converged, "{}", own.reason);
        let cold = Reference::from_peak(ResidualPeak { rho: -2.0, nu: -7.0 });
        let r = Run { reference: cold, ..run() };
        let c = classify(&h, 400, &r, &Criteria::default());
        assert_eq!(c.status, Status::Converged, "{}", c.reason);
        assert_eq!(c.equations[0].peak, Some(-2.0));
        assert_eq!(c.equations[5].peak, Some(-7.0));
        // A reference below the history's own peak is raised to it.
        let low = Run { reference: Reference::from_peak(ResidualPeak { rho: -9.0, nu: -12.0 }), ..run() };
        assert_eq!(classify(&h, 400, &low, &Criteria::default()).equations[0].peak, Some(-5.0));
        // The peaks of a classification feed the next case of a chain; the other equations carry on from their own peaks.
        let next = Reference::from_classification(&c);
        assert_eq!(next.get("rms[rho]"), Some(-2.0));
        assert!(next.get("rms[RhoE]").is_some());
        assert_eq!(Reference::from_history(&h).get("rms[Rho]"), Some(-5.0));
        let merged = Reference::from_peak(ResidualPeak { rho: -4.0, nu: -8.0 }).merged(&Reference::from_peak(ResidualPeak { rho: -3.0, nu: -9.0 }));
        assert_eq!((merged.get("rms[Rho]"), merged.get("rms[nu]")), (Some(-3.0), Some(-8.0)));
        assert!(Reference::default().is_empty() && Reference::from_peak(ResidualPeak { rho: f64::NAN, nu: -1.0 }).get("rms[Rho]").is_none());
    }

    #[test]
    fn a_density_residual_at_the_target_counts_as_dropped() {
        // A start close to the solution: the density residual peaks at -6.2 and ends at -7.0, a drop of 0.8 orders; the
        // other equations dropped 6.
        let near = |flow_to: f64| {
            history_with(500, &|i| approach(i, -6.2, -7.0, 40.0), &|i| approach(i, -3.0, flow_to, 40.0), |i| approach(i, -8.0, -11.0, 40.0), steady_forces)
        };
        let h = near(-9.0);
        let c = classify_all(&h);
        assert_ne!(c.status, Status::Converged, "{}", c.reason);
        assert_eq!(c.worst_equation().unwrap().name, "rms[Rho]");
        let with_target = Run { target: Some(-6.0), ..run() };
        let c = classify(&h, 500, &with_target, &Criteria::default());
        assert_eq!(c.status, Status::Converged, "{}", c.reason);
        assert_eq!(c.equations[0].target, Some(-6.0));
        assert!(c.equations[1].target.is_none());
        // The target covers the density only: a lagging momentum equation still counts.
        let lag = near(-3.5);
        let c = classify(&lag, 500, &with_target, &Criteria::default());
        assert_ne!(c.status, Status::Converged, "{}", c.reason);
        assert_eq!(c.worst_equation().map(|e| e.name.clone()), Some("rms[RhoU]".to_string()));
    }

    #[test]
    fn iterative_uncertainty_is_the_half_range_plus_the_extrapolated_change() {
        // Both residuals fall by 0.01 orders per row, so the time constant is 1 / (0.01 ln 10) rows; CFz creeps by 1e-4 per row.
        let h = history(200, |i| -2.0 - 0.01 * i as f64, |i| -7.0 - 0.01 * i as f64, |i| (0.3, 0.4 + 1e-4 * i as f64));
        let c = classify_all(&h);
        let cfz = c.coefficients.iter().find(|k| k.name == "CFz").unwrap();
        let half = 0.5 * 59.0 * 1e-4;
        let tau = 1.0 / (0.01 * std::f64::consts::LN_10);
        assert!((cfz.uncertainty.unwrap() - (half + 1e-4 * tau)).abs() < 1e-9, "{cfz:?}");
        // Relative to the force scale: the larger mean force (CFz, about 0.4) plus the floor of the tolerance.
        let scale = cfz.uncertainty.unwrap() / cfz.uncertainty_rel.unwrap();
        assert!((scale - (0.4 + 1e-4 * 169.5 + 0.002)).abs() < 1e-9, "{scale}");
        // A flat residual leaves the whole budget as the horizon.
        let flat = history(200, |_| -2.0, |_| -7.0, |i| (0.3, 0.4 + 1e-4 * i as f64));
        let u = classify(&flat, 200, &Run { budget: 1000, ..run() }, &Criteria::default()).coefficients[1].uncertainty.unwrap();
        assert!((u - (half + 1e-4 * 1000.0)).abs() < 1e-9);
    }

    #[test]
    fn the_centre_of_pressure_replaces_the_moment_only_where_the_force_defines_it() {
        let names = |c: &Classification| c.coefficients.iter().map(|k| k.name.clone()).collect::<Vec<_>>();
        // Normal force near zero (alpha = 0): the moment itself is judged.
        let h = history(200, |i| approach(i, -2.0, -8.0, 30.0), |i| approach(i, -7.0, -11.0, 30.0), |_| (0.3, 1e-6));
        assert_eq!(names(&classify_all(&h)), ["CFx", "CFz", "CMy"]);
        let h = history(200, |i| approach(i, -2.0, -8.0, 30.0), |i| approach(i, -7.0, -11.0, 30.0), |_| (0.3, 0.4));
        assert_eq!(names(&classify_all(&h)), ["CFx", "CFz", "xcp"]);
        // A coefficient set for sideslip and for roll adds its own columns.
        let full = "\"Inner_Iter\",\"rms[Rho]\",\"CFx\",\"CFy\",\"CFz\",\"CMx\",\"CMy\",\"CMz\"\n".to_string()
            + &(0..200).map(|i| format!("{i},{},0.3,0.1,0.4,0.002,-3.2,0.8\n", approach(i, -2.0, -8.0, 30.0))).collect::<String>();
        let f = History::parse(&full).unwrap();
        let of = |kind| names(&classify(&f, 200, &Run { kind, ..run() }, &Criteria::default()));
        assert_eq!(of(StabilityKind::Pitch), ["CFx", "CFz", "xcp"]);
        assert_eq!(of(StabilityKind::Sideslip), ["CFx", "CFz", "CFy", "xcp", "xcp_yaw"]);
        assert_eq!(of(StabilityKind::Roll), ["CFx", "CFz", "xcp", "CMx"]);
    }

    #[test]
    fn the_classification_round_trips_through_json_and_skips_what_is_not_finite() {
        let h = history(500, |i| approach(i, -2.0, -8.0, 40.0), |i| approach(i, -7.0, -11.0, 40.0), steady_forces);
        let c = classify_all(&h);
        let back: Classification = serde_json::from_str(&serde_json::to_string(&c).unwrap()).unwrap();
        assert_eq!((back.status, &back.reason, back.rows_judged, back.window), (c.status, &c.reason, c.rows_judged, c.window));
        assert_eq!((back.equations.len(), back.coefficients.len()), (c.equations.len(), c.coefficients.len()));
        assert!((back.equations[5].drop.unwrap() - c.equations[5].drop.unwrap()).abs() < 1e-12);
        assert_eq!(back.coefficients[1].name, "CFz");
        assert!(serde_json::to_string(&c).unwrap().contains("\"status\":\"converged\""));
        // A value that is not finite is written as null and read back as None (it must not make the file unreadable).
        let mut e = c.equations[0].clone();
        e.drop = Some(f64::NAN);
        let json = serde_json::to_string(&e).unwrap();
        assert!(json.contains("\"drop\":null"));
        assert_eq!(serde_json::from_str::<EquationEvidence>(&json).unwrap().drop, None);
        for s in Status::ALL {
            assert_eq!(serde_json::to_string(&s).unwrap(), format!("\"{}\"", s.name()));
        }
    }

    #[test]
    fn counts_summary_and_warning() {
        let conv = Classification { status: Status::Converged, ..Default::default() };
        let stalled = Classification {
            status: Status::Stalled,
            reason: "stuck".into(),
            equations: vec![EquationEvidence { name: "rms[nu]".into(), drop: Some(0.9), need: 2.0, ..Default::default() }],
            ..Default::default()
        };
        let div = Classification { status: Status::Diverged, ..Default::default() };
        let s = ConvergenceSummary::from_cases([
            ("m1.000_a00.00".to_string(), &conv),
            ("m1.000_a02.00".to_string(), &stalled),
            ("m1.000_a04.00".to_string(), &stalled),
            ("m1.000_a06.00".to_string(), &div),
            ("m1.000_a08.00".to_string(), &Classification::default()),
        ]);
        assert_eq!((s.counts.total(), s.counts.unconverged()), (5, 3));
        assert_eq!(s.counts.line(), "1 converged, 0 unfinished, 2 stalled, 0 limit_cycle, 1 diverged, 1 unknown");
        assert_eq!((s.cases[1].worst_equation.as_deref(), s.cases[1].worst_drop), (Some("rms[nu]"), Some(0.9)));
        let w = not_converged_warning(&s).unwrap();
        assert!(w.starts_with("[IY-F528] 3 of 5 cases are not converged: 2 stalled (m1.000_a02.00, m1.000_a04.00); 1 diverged (m1.000_a06.00)"), "{w}");
        let ok = ConvergenceSummary::from_cases([("a".to_string(), &conv), ("b".to_string(), &Classification::default())]);
        assert!(not_converged_warning(&ok).is_none());
        let json = serde_json::to_string(&s).unwrap();
        assert!(json.contains("\"counts\":{\"converged\":1,\"unfinished\":0,\"stalled\":2,\"limit_cycle\":0,\"diverged\":1,\"unknown\":1}"), "{json}");
    }
}
