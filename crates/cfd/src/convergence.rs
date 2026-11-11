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
//!   change still to come: the slope of the window times a horizon. The slope counts only when it is statistically
//!   significant (more than [`Criteria::trend_sigmas`] standard errors from zero, the standard error taken from the
//!   scatter of the window about its line), so that the noise of a converged coefficient is not extrapolated. While a
//!   residual of the falling set (the lagging equations, or the density and turbulence residuals when none lags) is still
//!   falling ([`crate::history::falling_rate`]: more than [`Criteria::falling`] orders between the window before the last and
//!   the last), the horizon is the time constant of the slowest of those, `tau = 1 / (r ln 10)` with `r` its decay in orders
//!   per iteration; once none falls any more the trend is followed for at most [`Criteria::horizon_windows`] windows, less
//!   when the density and turbulence residuals still decay with a shorter time constant
//!   ([`crate::history::trend_horizon`]). The iteration limit of the run plays no part, so that the verdict on a history
//!   does not depend on it. A coefficient that keeps drifting after the residuals stopped falling, with a time constant much
//!   longer than the window, is not covered: when its slope is not significant over the window, or the slope times the
//!   horizon stays inside the tolerance, its distance from the value it settles at can exceed the estimate. The estimate is
//!   reported in the units of the series and relative to its scale.
//!
//! # Decision
//!
//! In this order: SU2 aborted on a diverging solution, a non-finite residual or coefficient, or a divergence rule
//! (below) gives `diverged`; fewer than [`Criteria::min_rows`] rows (or no residual columns and no oscillation) gives
//! `unknown`; an equation whose residual is *rising* (its slope over the last window is more than
//! [`Criteria::trend_sigmas`] standard errors above zero, amounts to more than [`Criteria::falling`] orders over the
//! window, and at that rate would take the residual back to the level the equation needs within
//! [`Criteria::rise_windows`] windows) turns `converged` and `unfinished` into `stalled`, whatever else falls, with the
//! equation and its slope in the reason (a limit cycle keeps its label: the residual of an oscillating flow chatters); every equation dropped enough and every series
//! steady gives `converged`; of the rest, a case with a
//! lagging equation (one not yet dropped enough; when none lags, the density or a turbulence residual) that is still
//! falling by more than [`Criteria::falling`] orders per window is `unfinished`; one whose coefficients oscillate
//! periodically about a steady mean is a `limit_cycle`; everything else is `stalled`. The `reason` of a case names the
//! equation or the series and the criterion that decided, with its numbers.
//!
//! * A series is *steady* when its relative half-range, its relative drift between the two halves of the window (counted
//!   only for a significant trend) and its relative extrapolated remaining change are all within its tolerance
//!   ([`Criteria::steady`]; the centre of pressure [`Criteria::xcp`]; the rolling moment [`Criteria::roll_moment`]).
//! * A series *oscillates periodically* when it swings about its trend line by more than the tolerance over the
//!   periodicity tail (the last [`Criteria::tail_windows`] windows, at most half the rows) and the swing is regular: at
//!   least [`Criteria::cycle_crossings`] crossings of the trend line (two full periods), a period of at least twice
//!   [`Criteria::min_gap`] rows, and periods (the spacing of crossings in the same direction, so that unequal halves of a
//!   wave do not matter) whose coefficient of variation is below [`Criteria::cycle_gap_cv`]. White noise has no regular
//!   spacing, a drift has no crossings, and a series within its tolerance reports none. The oscillation is *about a steady
//!   mean* when the trend line of the tail rises or falls by at most [`Criteria::cycle_drift`] of the swing (or the
//!   tolerance) for every series.
//! * *Divergence rules*, on the median of the last [`Criteria::rise_rows`] rows: an equation [`Criteria::flow_rise`]
//!   (turbulence: [`Criteria::turbulence_rise`]) orders above its minimum since row 10 *and* back above the level it
//!   needs for convergence from its peak (a residual at the round-off floor wandering by orders is no divergence, and a
//!   warm start is measured from the peak of the cold start of its chain, [`Reference`]); an equation
//!   [`Criteria::above_reference`] orders above a stored cold-start reference peak; a force coefficient above
//!   [`Criteria::absurd_force`].
//!
//! The thresholds are those of the runner's acceptance checks where one exists
//! ([`RANS_RHO_DROP`], [`RANS_NU_DROP`], [`RANS_STALL_PROGRESS`], [`RANS_FORCE_DRIFT`], [`RANS_XCP_DRIFT`],
//! [`DIVERGENCE_RHO_RISE`], ...); they live in [`crate::history`], so that this module depends on the history only.

pub use crate::history::HORIZON_WINDOWS;
use crate::history::{
    falling_rate, trend_horizon, Equation, History, ResidualPeak, StabilityKind, ABSURD_FORCE, DIVERGENCE_NU_RISE, DIVERGENCE_RHO_RISE, DIVERGENCE_ROWS,
    RANS_FORCE_DRIFT, RANS_NU_DROP, RANS_RESIDUAL_ROWS, RANS_RHO_DROP, RANS_STALL_PROGRESS, RANS_XCP_DRIFT,
};
use serde::{Deserialize, Serialize};

/// Fewest rows of a history that are classified (fewer: `unknown`); also twice the shortest window.
pub const MIN_ROWS: usize = 20;
/// Shortest window of rows the statistics are taken over.
const MIN_WINDOW: usize = MIN_ROWS / 2;
/// Window of [`Run::default`]: the default of `stable_window` (the runner always passes the real one).
pub const DEFAULT_WINDOW: usize = 60;
/// Tolerance of the rolling moment, as a fraction of its own mean (as in the acceptance checks).
pub const ROLL_MOMENT_TOLERANCE: f64 = 0.03;
/// Largest drift of an oscillating series, as a fraction of its half-range.
pub const CYCLE_DRIFT: f64 = 0.5;
/// Fewest crossings of the trend line of a periodic oscillation: two full periods.
pub const CYCLE_CROSSINGS: usize = 5;
/// The periodicity is judged on this many windows (at most half the rows).
pub const TAIL_WINDOWS: usize = 4;
/// Fewest rows in a half period of an oscillation counted as periodic: faster is noise.
pub const MIN_GAP: f64 = 5.0;
/// Largest coefficient of variation of the periods (spacings of crossings in the same direction) of a periodic oscillation.
pub const CYCLE_GAP_CV: f64 = 0.25;
/// A coefficient trend counts when its slope is this many standard errors from zero.
pub const TREND_SIGMAS: f64 = 2.0;
/// A rising residual counts when, at its rate over the last window, it would be back at the level it needs within this
/// many windows (a residual that drifts upwards far below that level is not a threat to the convergence).
pub const RISE_WINDOWS: f64 = 4.0;
/// Rise of an equation above its cold-start reference peak taken as divergence (orders).
pub const ABOVE_REFERENCE: f64 = 1.0;
/// The centre of pressure is judged (instead of the moment) where the mean force is more than this many times its
/// tolerance (as in the acceptance checks).
const XCP_MIN_FORCE: f64 = 20.0;
/// Absolute floor of the force tolerance and of the rolling-moment tolerance (as in the acceptance checks).
const FORCE_FLOOR: f64 = 1e-5;
const ROLL_FLOOR: f64 = 2e-5;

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
    /// Fewest crossings of the trend line of a periodic oscillation ([`CYCLE_CROSSINGS`]).
    pub cycle_crossings: usize,
    /// The periodicity is judged on this many windows ([`TAIL_WINDOWS`]).
    pub tail_windows: usize,
    /// Fewest rows in a half period of a periodic oscillation ([`MIN_GAP`]).
    pub min_gap: f64,
    /// Largest coefficient of variation of the periods of an oscillation ([`CYCLE_GAP_CV`]).
    pub cycle_gap_cv: f64,
    /// A coefficient trend counts when its slope is this many standard errors from zero ([`TREND_SIGMAS`]).
    pub trend_sigmas: f64,
    /// A rising residual counts when it would be back at the level it needs within this many windows ([`RISE_WINDOWS`]).
    pub rise_windows: f64,
    /// Windows a trend is extrapolated over once no residual falls any more ([`HORIZON_WINDOWS`]).
    pub horizon_windows: f64,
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
            tail_windows: TAIL_WINDOWS,
            min_gap: MIN_GAP,
            cycle_gap_cv: CYCLE_GAP_CV,
            trend_sigmas: TREND_SIGMAS,
            rise_windows: RISE_WINDOWS,
            horizon_windows: HORIZON_WINDOWS,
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
    /// The power-on axial coefficient the table adds to the CFD axial force at the node of the case (the terms of the build-up
    /// that the CFD does not give, [`crate::forces::axial_addition`]): the axial force is judged against the larger of the force
    /// scale and the axial coefficient the table holds there. `None`: against the force scale.
    pub table_axial: Option<f64>,
    /// An angle-of-attack-0 case of a mirror or offset table (its normal force and moment are subtracted from the cases at
    /// positive angles of its Mach number in offset mode, and in mirror mode only at an angle whose +-alpha pair lacks a side):
    /// they are judged on the scales of the case at the smallest positive angle. `None`: on the case's own force scale.
    pub zero_angle: Option<ZeroAngleScale>,
}

/// The scales of [`Run::zero_angle`]: the force scale (the larger mean force) and the mean `|CN|` of the case at the smallest
/// positive angle of attack of the Mach number.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZeroAngleScale {
    pub force: f64,
    pub cn: f64,
}

impl Default for Run {
    fn default() -> Self {
        Self {
            window: DEFAULT_WINDOW,
            kind: StabilityKind::Pitch,
            length_ratio: 15.0,
            reference: Reference::default(),
            target: None,
            aborted_diverging: false,
            table_axial: None,
            zero_angle: None,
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
    /// Orders the median level fell between the window before the last and the last window (negative: it rose).
    #[serde(default)]
    pub progress: Option<f64>,
    /// The residual is rising: its least-squares slope over the last window is more than [`Criteria::trend_sigmas`]
    /// standard errors above zero and amounts to more than [`Criteria::falling`] orders over the window (the mirror of
    /// falling), and at that rate the residual would be back at the level the equation needs within
    /// [`Criteria::rise_windows`] windows. A case with a rising equation is neither `converged` nor `unfinished`.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub rising: bool,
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
    /// The least-squares trend of the window is statistically significant (see [`Criteria::trend_sigmas`]); only then do the
    /// drift and the extrapolation count.
    #[serde(default)]
    pub trend_significant: bool,
    /// The change still to come, extrapolated from the trend of the window over [`Classification::horizon`] iterations
    /// (0 without a significant trend), relative to the scale of the series.
    #[serde(default)]
    pub extrapolated: Option<f64>,
    /// Iterative uncertainty: half-range of the window plus the change still to come extrapolated from the trend, in the
    /// units of the series.
    #[serde(default)]
    pub uncertainty: Option<f64>,
    /// The same relative to the scale of the series.
    #[serde(default)]
    pub uncertainty_rel: Option<f64>,
    /// Crossings of the trend line over the periodicity tail (hysteresis of a quarter of the half-range); 0 when the
    /// oscillation is within the tolerance.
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
    /// Iterations the coefficient trends were extrapolated over.
    #[serde(default)]
    pub horizon: usize,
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

/// One judged series: a coefficient, or the centre of pressure formed from a force and its moment. `values` are the
/// last `tail` rows (the periodicity tail); the window the steadiness is judged on is the end of it.
struct Item {
    name: String,
    values: Vec<f64>,
    /// What the half-range, the drift and the remaining change are divided by.
    scale: f64,
    /// Tolerance of the relative half-range, drift and remaining change.
    tol: f64,
}

/// The series judged over the last `tail` of the first `m` rows (the last `w` of them are the window): the forces against
/// the larger mean force, the centre of pressure `-CMy / CFz` (with sideslip also `CMz / CFy`) against the body length
/// where the force is large enough to define it and the moment against the force scale times the length ratio where it
/// is not, and the rolling moment against its own mean. These are the quantities the acceptance checks of the runner
/// judge and the table uses. With the scales of the table: the axial force against the larger of the force scale and the
/// axial coefficient the table holds at the node ([`Run::table_axial`]); the normal force of an angle-0 case of a mirror or
/// offset table against
/// the force scale of the case at the smallest positive angle and its moment against the centre-of-pressure tolerance times
/// `|CN|` of that case ([`Run::zero_angle`]).
fn judged_items(h: &History, cols: &[RawCol], m: usize, w: usize, tail: usize, run: &Run, c: &Criteria) -> Vec<Item> {
    let series = |col: usize| -> Vec<f64> { h.rows[m - tail..m].iter().map(|r| r[col]).collect() };
    let window_mean = |v: &[f64]| mean(&v[v.len() - w..]);
    let find = |names: &[&str]| cols.iter().find(|k| names.iter().any(|n| k.name.eq_ignore_ascii_case(n)));
    let is = |k: &RawCol, names: &[&str]| names.iter().any(|n| k.name.eq_ignore_ascii_case(n));
    let force_max = cols.iter().filter(|k| k.force).map(|k| window_mean(&series(k.col)).abs()).fold(0.0, f64::max);
    let force_scale = force_max + FORCE_FLOOR / c.steady;
    let mut items: Vec<Item> = cols
        .iter()
        .filter(|k| k.force)
        .map(|k| {
            let values = series(k.col);
            let scale = match (run.table_axial.filter(|_| is(k, &["CFx", "CD"])), run.zero_angle.filter(|_| is(k, &["CFz", "CL"]))) {
                (Some(add), _) => force_max.max((window_mean(&values) + add).max(0.0)) + FORCE_FLOOR / c.steady,
                (None, Some(z)) => z.force,
                (None, None) => force_scale,
            };
            Item { name: k.name.clone(), values, scale, tol: c.steady }
        })
        .collect();
    // The centre of pressure is `sign * moment / force`.
    let mut pair = |force: Option<&RawCol>, moment: Option<&RawCol>, sign: f64, xcp: &str| {
        let Some(mo) = moment else { return };
        if let Some(z) = run.zero_angle.filter(|_| xcp == "xcp") {
            items.push(Item { name: mo.name.clone(), values: series(mo.col), scale: z.cn * run.length_ratio, tol: c.xcp });
            return;
        }
        if let Some(f) = force {
            let (fv, mv) = (series(f.col), series(mo.col));
            if window_mean(&fv).abs() > XCP_MIN_FORCE * (c.steady * force_max + FORCE_FLOOR) {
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
            items.push(Item { name: k.name.clone(), scale: window_mean(&v).abs() + ROLL_FLOOR / c.roll_moment, values: v, tol: c.roll_moment });
        }
    }
    items
}

/// Least-squares line through `v` against the row index: (slope per row, intercept at row 0, standard error of the slope
/// from the scatter of `v` about the line; 0 for fewer than three values).
fn trend(v: &[f64]) -> (f64, f64, f64) {
    let n = v.len() as f64;
    if v.len() < 2 {
        return (0.0, v.first().copied().unwrap_or(0.0), 0.0);
    }
    let (xm, ym) = ((n - 1.0) / 2.0, mean(v));
    let sxx: f64 = (0..v.len()).map(|i| (i as f64 - xm).powi(2)).sum();
    let sxy: f64 = v.iter().enumerate().map(|(i, y)| (i as f64 - xm) * (y - ym)).sum();
    let (b, a) = (sxy / sxx, ym - sxy / sxx * xm);
    if v.len() < 3 {
        return (b, a, 0.0);
    }
    let sse: f64 = v.iter().enumerate().map(|(i, y)| (y - a - b * i as f64).powi(2)).sum();
    (b, a, (sse / (n - 2.0) / sxx).sqrt())
}

/// Oscillation of a series about its trend line.
struct Oscillation {
    /// Half of (largest minus smallest value) about the trend line.
    half: f64,
    /// Crossings of the trend line (Schmitt trigger at a quarter of `half`).
    crossings: usize,
    /// At least [`Criteria::cycle_crossings`] crossings (two full periods), a mean period of at least twice
    /// [`Criteria::min_gap`] rows and periods whose coefficient of variation is below [`Criteria::cycle_gap_cv`].
    periodic: bool,
    /// Mean period (rows): the spacing of crossings in the same direction.
    period: f64,
    /// Slope of the trend line (per row).
    slope: f64,
}

/// The oscillation of `v` about its least-squares line. A period is the spacing of two successive crossings in the same
/// direction (rising or falling), so that a waveform with unequal halves is as periodic as a sine; noise has no regular
/// spacing and drift has too few crossings.
fn oscillation(v: &[f64], c: &Criteria) -> Oscillation {
    let (b, a, _) = trend(v);
    let d: Vec<f64> = v.iter().enumerate().map(|(i, y)| y - a - b * i as f64).collect();
    let half = 0.5 * (d.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - d.iter().cloned().fold(f64::INFINITY, f64::min));
    let threshold = 0.25 * half;
    let mut side: Option<bool> = None;
    let (mut rising, mut falling) = (Vec::new(), Vec::new());
    for (i, x) in d.iter().enumerate() {
        let s = if *x > threshold {
            true
        } else if *x < -threshold {
            false
        } else {
            continue;
        };
        if side.is_some_and(|p| p != s) {
            if s {
                rising.push(i as f64);
            } else {
                falling.push(i as f64);
            }
        }
        side = Some(s);
    }
    let crossings = rising.len() + falling.len();
    let periods: Vec<f64> = rising.windows(2).chain(falling.windows(2)).map(|w| w[1] - w[0]).collect();
    if periods.len() < 2 {
        return Oscillation { half, crossings, periodic: false, period: f64::NAN, slope: b };
    }
    let period = mean(&periods);
    let cv = (periods.iter().map(|p| (p - period).powi(2)).sum::<f64>() / periods.len() as f64).sqrt() / period;
    Oscillation { half, crossings, periodic: crossings >= c.cycle_crossings && period >= 2.0 * c.min_gap && cv < c.cycle_gap_cv, period, slope: b }
}

struct Stats {
    evidence: CoefficientEvidence,
    steady: bool,
    oscillating: bool,
    mean_steady: bool,
    period: f64,
    /// The criterion furthest beyond its tolerance (ratio to the tolerance, text), if any is.
    failing: Option<(f64, String)>,
}

/// Evidence and tests of every judged series. The statistics are those of the last `w` rows (the end of the series); the
/// periodicity is judged on the whole series (the periodicity tail). `horizon` is how many iterations the trend of
/// the window is extrapolated over; a trend counts only when it is statistically significant, that is when its slope is
/// more than [`Criteria::trend_sigmas`] standard errors from zero (the standard error from the scatter of the window about
/// its line), so that the noise of a converged coefficient is not extrapolated.
fn series_stats(items: &[Item], w: usize, horizon: f64, c: &Criteria) -> Vec<Stats> {
    items
        .iter()
        .map(|it| {
            let v = &it.values[it.values.len() - w..];
            let mean_v = mean(v);
            let (lo, hi) = (v.iter().cloned().fold(f64::INFINITY, f64::min), v.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
            let half = 0.5 * (hi - lo);
            let (a, b) = v.split_at(v.len() / 2);
            let drift = (mean(b) - mean(a)).abs();
            let (slope_w, _, se) = trend(v);
            let significant = slope_w.abs() > c.trend_sigmas * se;
            let (drift_eff, extra) = if significant { (drift, slope_w.abs() * horizon) } else { (0.0, 0.0) };
            let osc = oscillation(&it.values, c);
            let amplitude = osc.half / it.scale;
            let oscillating_beyond_tol = amplitude > it.tol;
            let (half_rel, drift_rel, extra_rel) = (half / it.scale, drift_eff / it.scale, extra / it.scale);
            let tol = it.tol;
            // Every criterion the series fails, with its number; the series that fails the most is the one the reason names.
            let mut pieces = Vec::new();
            if half_rel > tol {
                pieces.push(format!("half-range {} (limit {})", pct(half_rel), pct(tol)));
            }
            if drift_rel > tol {
                pieces.push(format!("{} between the two halves of the last {w} iterations (limit {})", pct(drift_rel), pct(tol)));
            }
            if extra_rel > tol {
                pieces.push(format!("{} still to come over the next {horizon:.0} iterations (limit {})", pct(extra_rel), pct(tol)));
            }
            let ratio = (half_rel / tol).max(drift_rel / tol).max(extra_rel / tol);
            let failing = (!pieces.is_empty()).then(|| (ratio, format!("{}: {}", it.name, pieces.join(", "))));
            Stats {
                evidence: CoefficientEvidence {
                    name: it.name.clone(),
                    mean: finite(mean_v),
                    min: finite(lo),
                    max: finite(hi),
                    half_range: finite(half / it.scale),
                    drift: finite(drift / it.scale),
                    trend_significant: significant,
                    extrapolated: finite(extra_rel),
                    uncertainty: finite(half + extra),
                    uncertainty_rel: finite((half + extra) / it.scale),
                    crossings: if oscillating_beyond_tol { osc.crossings } else { 0 },
                },
                steady: failing.is_none(),
                oscillating: oscillating_beyond_tol && osc.periodic,
                // About a steady mean: the trend line over the whole periodicity tail rises or falls by at most a part of the
                // oscillation (the drift of the window itself says little when the window is shorter than a period).
                mean_steady: osc.slope.abs() * (it.values.len() - 1) as f64 / it.scale <= tol.max(c.cycle_drift * amplitude),
                period: osc.period,
                failing,
            }
        })
        .collect()
}

/// The evidence of a column of the history that the classification does not judge, for example the force on one marker
/// (`CFx(wall)`, `CFx(base)`), by the estimator the classification applies to its own series: the judged rows, the window and
/// the horizon that `class` recorded, so that the iterative uncertainty of a part is on the footing of that of the total (the
/// uncertainty is half the range of the window plus the change still to come from a significant trend, in the units of the
/// column). `None` when the column is missing or not finite over the window, or when `class` carries no window.
pub fn column_evidence(h: &History, name: &str, class: &Classification, c: &Criteria) -> Option<CoefficientEvidence> {
    let (m, w) = (class.rows_judged.min(h.rows.len()), class.window);
    if w == 0 || m < w {
        return None;
    }
    let col = h.col(&[name])?;
    let values: Vec<f64> = h.rows[m - w..m].iter().map(|r| r[col]).collect();
    if values.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let item = Item { name: h.columns[col].clone(), values, scale: 1.0, tol: c.steady };
    series_stats(&[item], w, class.horizon as f64, c).pop().map(|s| s.evidence)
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
    let (mut dropped, mut falling) = (false, None::<EquationEvidence>);
    if usable {
        let eq_trends: Vec<(f64, f64, f64)> = eqs.iter().map(|e| trend(&h.rows[m - w..m].iter().map(|r| r[e.col]).collect::<Vec<_>>())).collect();
        let eq_slopes: Vec<f64> = eq_trends.iter().map(|t| t.0).collect();
        for (e, t) in eqs.iter().zip(&eq_trends) {
            let s = &t.0;
            let progress = finite(
                median(&h.rows[m - 2 * w..m - w].iter().map(|r| r[e.col]).collect::<Vec<_>>())
                    - median(&h.rows[m - w..m].iter().map(|r| r[e.col]).collect::<Vec<_>>()),
            );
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
                progress,
                rising: false,
            });
            // Rising: the slope over the window is significantly positive, amounts to more than `falling` orders over the
            // window, and at that rate the residual is back at the level the equation needs within `rise_windows` windows
            // (at once when it is above it already).
            let ev = out.equations.last_mut().expect("just pushed");
            let rise = *s * w as f64;
            let required = (peak - ev.need).max(ev.target.unwrap_or(f64::NEG_INFINITY));
            ev.rising = rise > c.falling && *s > c.trend_sigmas * t.2 && (required - level) < c.rise_windows * rise;
        }
        let lagging: Vec<usize> = (0..out.equations.len()).filter(|&i| !out.equations[i].dropped_enough()).collect();
        dropped = lagging.is_empty();
        // Still converging: a lagging equation is still falling; when none lags, the density or turbulence residual is.
        let falling_set: Vec<usize> = if dropped { (0..primary.len()).filter(|&i| primary[i]).collect() } else { lagging };
        falling = falling_set.iter().map(|&i| &out.equations[i]).find(|e| e.progress.is_some_and(|p| p > c.falling)).cloned();
        // The horizon of the extrapolation of a coefficient trend: the time constant of the slowest equation of the falling
        // set that is still falling. Once none falls any more, the trend is followed for at most `c.horizon_windows` windows
        // (two by default), less when the density and turbulence residuals still decay with a shorter time constant. The
        // iteration limit of the run plays no part, so the verdict on a history does not depend on it. A coefficient that
        // keeps drifting after the residuals stopped falling, with a time constant much longer than the window, is not
        // covered (see the module comment).
        let rates = falling_set.iter().filter_map(|&i| falling_rate(eq_slopes[i], out.equations[i].progress.unwrap_or(f64::NAN), w, c.falling));
        let decay = eq_slopes.iter().zip(&primary).filter(|(_, p)| **p).map(|(s, _)| -s);
        let horizon = trend_horizon(rates, decay, w, c.horizon_windows);
        out.horizon = horizon.round() as usize;
        let tail = (c.tail_windows * w).min(m / 2).max(w);
        stats = series_stats(&judged_items(h, &cols, m, w, tail, run, c), w, horizon, c);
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
    let steady = stats.iter().all(|s| s.steady);
    let cycle = !steady && stats.iter().any(|s| s.oscillating) && stats.iter().all(|s| s.mean_steady);
    if eqs.is_empty() {
        if cycle {
            out.status = Status::LimitCycle;
            out.reason = "the coefficients oscillate periodically about a steady mean; the history has no residual columns".into();
        } else {
            out.reason = "the history has no residual columns, so convergence cannot be judged".into();
        }
        return out;
    }
    // A residual that climbs is not converging: neither `converged` nor `unfinished`, whatever else falls.
    // (the first of equal rises in column order: the density before the others)
    let rising = out.equations.iter().rev().filter(|e| e.rising).max_by(|a, b| a.slope.unwrap_or(0.0).total_cmp(&b.slope.unwrap_or(0.0))).cloned();
    let worst_text = out
        .worst_equation()
        .map(|e| format!("{} dropped {:.1} of {} orders", e.name, e.drop.unwrap_or(f64::NAN), e.need))
        .unwrap_or_else(|| "no residual level is usable".into());
    let largest = stats.iter().filter_map(|k| k.evidence.half_range).reduce(f64::max);
    let largest_text = largest.map_or(String::new(), |x| format!(" (largest half-range {})", pct(x)));
    // The criterion of the coefficients that fails the most, or that they are steady.
    let failing_text = stats
        .iter()
        .filter_map(|s| s.failing.as_ref())
        .max_by(|a, b| a.0.total_cmp(&b.0))
        .map_or_else(|| format!("coefficients steady{largest_text}"), |(_, t)| format!("coefficients not steady: {t}"));
    let none = if cols.is_empty() { "; the history has no coefficient columns" } else { "" };
    // A rising residual turns what would be `converged` or `unfinished` into `stalled`; a periodic oscillation of the
    // coefficients (the residual of a limit cycle chatters, and its slope over one window depends on the phase) keeps its label.
    let rising = rising.filter(|_| (dropped && steady) || falling.is_some());
    if let Some(e) = rising {
        out.status = Status::Stalled;
        out.reason = format!(
            "{} is rising, by {:.2} orders over the last {w} iterations (slope {:+.4} orders per iteration, to {:.1} from a peak of {:.1}); {worst_text}; {failing_text}{none}",
            e.name,
            e.slope.unwrap_or(f64::NAN) * w as f64,
            e.slope.unwrap_or(f64::NAN),
            e.level.unwrap_or(f64::NAN),
            e.peak.unwrap_or(f64::NAN),
        );
    } else if dropped && steady {
        out.status = Status::Converged;
        out.reason = format!("every equation dropped enough (least margin: {worst_text}); {failing_text}{none}");
    } else if let Some(e) = falling {
        out.status = Status::Unfinished;
        out.reason = format!(
            "{} dropped {:.1} of {} orders and was still falling ({:.2} orders over the last {w} iterations); {failing_text}{none}",
            e.name,
            e.drop.unwrap_or(f64::NAN),
            e.need,
            e.progress.unwrap_or(0.0)
        );
    } else if cycle {
        out.status = Status::LimitCycle;
        let osc =
            stats.iter().filter(|s| s.oscillating).max_by(|a, b| a.evidence.crossings.cmp(&b.evidence.crossings)).expect("a cycle has an oscillating series");
        out.reason = format!(
            "{} oscillates about a steady mean (half-range {}, period about {:.0} iterations) while the residuals do not fall ({worst_text})",
            osc.evidence.name,
            pct(osc.evidence.half_range.unwrap_or(f64::NAN)),
            osc.period
        );
    } else {
        out.status = Status::Stalled;
        let why = if dropped {
            "the residuals dropped enough but stopped falling while the coefficients are not steady"
        } else {
            "the residuals stopped falling before they dropped enough"
        };
        out.reason = format!("{worst_text}; {why}; {failing_text}{none}");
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
    /// The cases that were kept (not among `failed_cases`, the directory names of the failed ones) although their classification
    /// says they are not converged: what [`Status::is_unconverged`] counts, which is `unfinished`, `stalled`, `limit_cycle` and
    /// `diverged`. The runner keeps no `diverged` case (it fails), so in a run the count is that of the first three. The same
    /// source as [`StatusCounts::line`].
    pub fn kept_unconverged(&self, failed_cases: &[String]) -> usize {
        self.cases.iter().filter(|c| c.status.is_unconverged() && !failed_cases.contains(&c.case)).count()
    }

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
        Run { window: 60, length_ratio: 10.0, ..Default::default() }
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
        assert_eq!(c.horizon, tau.round() as usize);
        // Once no residual falls the trend is followed for two windows.
        let flat = history(200, |_| -2.0, |_| -7.0, |i| (0.3, 0.4 + 1e-4 * i as f64));
        let f = classify(&flat, 200, &run(), &Criteria::default());
        assert_eq!(f.horizon, 120);
        assert!((f.coefficients[1].uncertainty.unwrap() - (half + 1e-4 * 120.0)).abs() < 1e-9);
        // A residual that is still falling extrapolates over its own time constant, however long that is (0.25 orders per
        // window of 500 rows: 869 rows).
        let slow = history(1200, |i| -2.0 - 0.0005 * i as f64, |i| -7.0 - 0.0005 * i as f64, |i| (0.3, 0.4 + 1e-4 * i as f64));
        let s = classify(&slow, 1200, &Run { window: 500, ..run() }, &Criteria::default());
        assert_eq!(s.horizon, (1.0 / (0.0005 * std::f64::consts::LN_10)).round() as usize, "{}", s.reason);
    }

    #[test]
    fn where_no_residual_falls_the_horizon_is_the_shorter_of_the_residual_time_constant_and_two_windows() {
        // Flat for 200 rows, then both residuals decay by 1.5e-3 orders per row: 0.15 orders between the window medians (not
        // falling), a time constant of 290 rows from the slope, below two windows of 200.
        let decay = |i: usize, base: f64| if i < 200 { base } else { base - 1.5e-3 * (i - 200) as f64 };
        let h = history(400, |i| decay(i, -9.0), |i| decay(i, -12.0), |_| (0.3, 0.4));
        let reference = Reference::from_peak(ResidualPeak { rho: -2.0, nu: -5.0 });
        let c = classify(&h, 400, &Run { window: 200, reference, ..run() }, &Criteria::default());
        assert_eq!(c.horizon, (1.0 / (1.5e-3 * std::f64::consts::LN_10)).round() as usize, "{}", c.reason);
    }

    #[test]
    fn the_horizon_is_the_time_constant_of_the_slowest_residual_that_still_falls() {
        // Both residuals dropped enough below the cold-start peaks; the density still falls by 0.01 orders per row, the SA
        // residual has stopped. The stopped one is left out: the horizon is the time constant of the density (43 rows).
        let h = history(400, |i| -4.0 - 0.01 * i as f64, |_| -9.0, |i| (0.3, 0.4 + 1e-6 * i as f64));
        let reference = Reference::from_peak(ResidualPeak { rho: -2.0, nu: -5.0 });
        let c = classify(&h, 400, &Run { window: 200, reference, ..run() }, &Criteria::default());
        assert!(c.equations.iter().all(|e| e.dropped_enough()), "{:?}", c.equations);
        assert_eq!(c.horizon, (1.0 / (0.01 * std::f64::consts::LN_10)).round() as usize, "{}", c.reason);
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

    /// `n` rows of an Euler-like history (density and four more flow equations): `cf(i)` = (CFx, CFz, CMy).
    fn euler_history(n: usize, rho: impl Fn(usize) -> f64, cf: &mut dyn FnMut(usize) -> (f64, f64, f64)) -> History {
        let mut t = String::from("\"Inner_Iter\",\"rms[Rho]\",\"rms[RhoU]\",\"rms[RhoV]\",\"rms[RhoW]\",\"rms[RhoE]\",\"CFx\",\"CFz\",\"CMy\"\n");
        for i in 0..n {
            let r = rho(i);
            let (fx, fz, my) = cf(i);
            t += &format!("{i},{r},{},{},{},{},{fx},{fz},{my}\n", r + 1.0, r + 0.5, r + 0.5, r + 2.0);
        }
        History::parse(&t).unwrap()
    }

    /// Forces with the moment of a centre of pressure that stays 8 reference lengths behind the nose.
    fn tracked(fx: f64, fz: f64) -> (f64, f64, f64) {
        (fx, fz, -8.0 * fz)
    }

    fn euler_run() -> Run {
        Run { window: 60, length_ratio: 10.0, target: Some(-6.0), ..Default::default() }
    }

    fn rans_run() -> Run {
        Run { window: 200, length_ratio: 10.0, ..Default::default() }
    }

    #[test]
    fn the_noise_of_a_converged_coefficient_is_not_a_trend() {
        // Residuals 8 orders down and flat, the coefficients scattered by +-0.05 % (uniform): once nothing falls the trend is
        // followed for two windows, and only when it is significant. Extrapolating the slope of the noise over a whole
        // iteration limit made these cases `stalled`.
        for (amp, name) in [(0.0005, "+-0.05 %"), (0.001, "+-0.1 %")] {
            for run in [euler_run(), rans_run()] {
                let n = if run.window == 60 { 400 } else { 1200 };
                let mut seed = 5u64;
                let h = euler_history(n, |i| approach(i, -1.0, -9.0, 40.0), &mut |_| {
                    (0.3, 0.4 * (1.0 + amp * noise(&mut seed)), -3.2 * (1.0 + amp * noise(&mut seed)))
                });
                let c = classify(&h, n, &run, &Criteria::default());
                assert_eq!(c.status, Status::Converged, "{name}, window {}: {}", run.window, c.reason);
                assert_eq!(c.horizon, 2 * run.window);
                assert!(c.coefficients.iter().all(|k| k.extrapolated.unwrap() == 0.0 || k.trend_significant), "{:?}", c.coefficients);
            }
        }
    }

    #[test]
    fn a_significant_creep_is_extrapolated_and_the_reason_names_the_criterion() {
        // CFz creeps by 5e-5 per row (0.37 % over the window, within the half-range and drift tolerances) under a little noise;
        // the residuals have stopped, so the trend is followed for two windows (120 rows): 1.5 % to come.
        let mut seed = 9u64;
        let h = euler_history(400, |i| approach(i, -1.0, -9.0, 40.0), &mut |i| tracked(0.3, 0.4 + 5e-5 * i as f64 + 2e-5 * noise(&mut seed)));
        let c = classify(&h, 400, &euler_run(), &Criteria::default());
        assert_eq!(c.status, Status::Stalled, "{}", c.reason);
        assert!(c.reason.contains("CFz: ") && c.reason.contains("still to come over the next 120 iterations (limit 0.50 %)"), "{}", c.reason);
        assert!(!c.reason.contains("half-range 0."), "the half-range passes: {}", c.reason);
        let cfz = c.coefficients.iter().find(|k| k.name == "CFz").unwrap();
        assert!(cfz.trend_significant && cfz.half_range.unwrap() < 0.005 && cfz.drift.unwrap() < 0.005 && cfz.extrapolated.unwrap() > 0.01, "{cfz:?}");
        // The same creep while a residual is still falling is followed over the time constant of the residual: still unfinished.
        let h = euler_history(400, |i| -1.0 - 0.004 * i as f64, &mut |i| tracked(0.3, 0.4 + 5e-5 * i as f64));
        let u = classify(&h, 400, &euler_run(), &Criteria::default());
        assert_eq!(u.status, Status::Unfinished, "{}", u.reason);
        assert_eq!(u.horizon, (1.0 / (0.004 * std::f64::consts::LN_10)).round() as usize);
        assert!(u.reason.contains("still to come over the next 109 iterations"), "{}", u.reason);
        // A step of the lift in the middle of the window: the drift between the halves is what fails.
        let h = euler_history(400, |i| approach(i, -1.0, -9.0, 40.0), &mut |i| tracked(0.3, if i < 370 { 0.4 } else { 0.4 * 1.012 }));
        let s = classify(&h, 400, &euler_run(), &Criteria::default());
        assert!(
            s.status == Status::Stalled && s.reason.contains("between the two halves of the last 60 iterations (limit 0.50 %)"),
            "{:?} {}",
            s.status,
            s.reason
        );
        // Scatter beyond the half-range tolerance, without a trend or a period, names the half-range.
        let mut seed = 11u64;
        let h = euler_history(400, |i| approach(i, -1.0, -9.0, 40.0), &mut |_| tracked(0.3, 0.4 * (1.0 + 0.0062 * noise(&mut seed))));
        let r = classify(&h, 400, &euler_run(), &Criteria::default());
        assert_eq!(r.status, Status::Stalled, "{}", r.reason);
        assert!(r.reason.contains(": half-range ") && r.reason.contains("(limit 0.50 %)"), "{}", r.reason);
    }

    #[test]
    fn a_periodic_oscillation_is_a_limit_cycle_when_two_periods_fit_in_the_tail() {
        let w = std::f64::consts::PI * 2.0;
        let flat = |i: usize| approach(i.min(150), -1.0, -7.0, 40.0);
        // Euler, window 60: the tail is 240 rows.
        for period in [20.0, 35.0, 50.0, 80.0] {
            let h = euler_history(500, flat, &mut |i| (0.3, 0.4 * (1.0 + 0.01 * (w * i as f64 / period).sin()), -3.2));
            let c = classify(&h, 500, &euler_run(), &Criteria::default());
            assert_eq!(c.status, Status::LimitCycle, "euler period {period}: {}", c.reason);
            assert!(c.reason.contains(&format!("period about {period:.0} iterations")), "{}", c.reason);
        }
        // RANS, window 200: the tail is 800 rows.
        for period in [50.0, 100.0] {
            let h = euler_history(1500, flat, &mut |i| (0.3, 0.4 * (1.0 + 0.03 * (w * i as f64 / period).sin()), -3.2));
            let c = classify(&h, 1500, &rans_run(), &Criteria::default());
            assert_eq!(c.status, Status::LimitCycle, "rans period {period}: {}", c.reason);
        }
        // Fewer than two periods in the tail is not enough evidence of a cycle.
        let h = euler_history(1500, flat, &mut |i| (0.3, 0.4 * (1.0 + 0.03 * (w * i as f64 / 450.0).sin()), -3.2));
        assert_eq!(classify(&h, 1500, &rans_run(), &Criteria::default()).status, Status::Stalled);
        // A waveform with unequal halves (a long low phase and short peaks, like the wake of a real RANS case) is as periodic as a sine.
        let h = euler_history(1500, flat, &mut |i| (0.3, 0.4 * (1.0 + 0.03 * if (i % 110) < 35 { 1.0 } else { -0.4 }), -3.2));
        let c = classify(&h, 1500, &rans_run(), &Criteria::default());
        assert_eq!(c.status, Status::LimitCycle, "{}", c.reason);
        // The oscillation of a series that also drifts is not about a steady mean.
        let h = euler_history(1500, flat, &mut |i| (0.3, 0.4 * (1.0 + 0.03 * (w * i as f64 / 100.0).sin()) + 4e-4 * i as f64, -3.2));
        assert_eq!(classify(&h, 1500, &rans_run(), &Criteria::default()).status, Status::Stalled);
    }

    #[test]
    fn white_noise_is_not_a_limit_cycle() {
        let flat = |i: usize| approach(i.min(150), -1.0, -7.0, 40.0);
        // Beyond every tolerance (xcp 0.2 % of the body length, forces 0.5 %), so that the series is unsteady, not periodic.
        for (amp, run, n) in
            [(0.002, euler_run(), 500), (0.003, euler_run(), 500), (0.05, euler_run(), 500), (0.002, rans_run(), 1500), (0.05, rans_run(), 1500)]
        {
            for seed0 in [1u64, 2, 3, 4, 5] {
                let mut seed = seed0;
                let h = euler_history(n, flat, &mut |_| (0.3, 0.4 * (1.0 + amp * noise(&mut seed)), -3.2 * (1.0 + amp * noise(&mut seed))));
                let c = classify(&h, n, &run, &Criteria::default());
                assert_ne!(c.status, Status::LimitCycle, "noise {amp}, seed {seed0}, window {}: {}", run.window, c.reason);
                assert_ne!(c.status, Status::Converged, "noise {amp} is beyond the tolerance: {}", c.reason);
            }
        }
    }

    #[test]
    fn a_rising_residual_is_neither_converged_nor_unfinished() {
        // The density has dropped 8 orders, then climbs by 0.02 orders per row for the last 100 rows (1.2 orders per window),
        // still far below the level it needs; the coefficients are flat.
        let rho = |i: usize| if i < 300 { approach(i, -1.0, -9.0, 40.0) } else { -9.0 + 0.02 * (i - 300) as f64 };
        let h = euler_history(400, rho, &mut |_| (0.3, 0.4, -3.2));
        let c = classify(&h, 400, &euler_run(), &Criteria::default());
        assert_eq!(c.status, Status::Stalled, "{}", c.reason);
        assert!(c.reason.contains("rms[Rho] is rising") && c.reason.contains("slope +0.0200 orders per iteration"), "{}", c.reason);
        assert!(c.equations[0].rising && c.equations[0].dropped_enough(), "{:?}", c.equations[0]);
        // The same history without the climb is converged.
        let calm = euler_history(400, |i| approach(i, -1.0, -9.0, 40.0), &mut |_| (0.3, 0.4, -3.2));
        assert_eq!(classify(&calm, 400, &euler_run(), &Criteria::default()).status, Status::Converged);
        // Another equation that is still falling does not make it `unfinished`: the density climbs.
        let lag = history_with(500, &rho_long, &|i| -3.0 - 0.003 * i as f64, |_| -7.0, |_| (0.3, 0.4));
        let u = classify(&lag, 500, &rans_run(), &Criteria::default());
        assert_eq!(u.status, Status::Stalled, "{}", u.reason);
        assert!(u.reason.contains("rms[Rho] is rising"), "{}", u.reason);
        let falling_only = history_with(500, &|i| approach(i, -1.0, -9.0, 40.0), &|i| -3.0 - 0.003 * i as f64, |_| -7.0, |_| (0.3, 0.4));
        assert_eq!(classify(&falling_only, 500, &rans_run(), &Criteria::default()).status, Status::Unfinished);
        // A slow creep upwards (0.001 orders per row, 0.06 per window) and the chatter of a flat residual are not a rise.
        let creep = euler_history(400, |i| if i < 300 { approach(i, -1.0, -9.0, 40.0) } else { -9.0 + 0.001 * (i - 300) as f64 }, &mut |_| (0.3, 0.4, -3.2));
        let c = classify(&creep, 400, &euler_run(), &Criteria::default());
        assert!(c.equations.iter().all(|e| !e.rising) && c.status == Status::Converged, "{}", c.reason);
        // A drift upwards of 0.3 orders per window far below the level the equation needs (8 orders of margin) does not threaten
        // the convergence: it would take more than four windows to give the margin back. Faster, it does.
        let deep = |rate: f64| {
            euler_history(400, move |i| if i < 300 { approach(i, -1.0, -9.0, 40.0) } else { -9.0 + rate * (i - 300) as f64 }, &mut |_| (0.3, 0.4, -3.2))
        };
        let c = classify(&deep(0.005), 400, &euler_run(), &Criteria::default());
        assert!(c.equations.iter().all(|e| !e.rising) && c.status == Status::Converged, "{}", c.reason);
        assert_eq!(classify(&deep(0.02), 400, &euler_run(), &Criteria::default()).status, Status::Stalled);
        let mut seed = 4u64;
        let jitter: Vec<f64> = (0..400).map(|_| 0.3 * noise(&mut seed)).collect();
        let chatter = euler_history(400, |i| approach(i, -1.0, -9.0, 40.0) + jitter[i], &mut |_| (0.3, 0.4, -3.2));
        let c = classify(&chatter, 400, &euler_run(), &Criteria::default());
        assert!(c.equations.iter().all(|e| !e.rising), "{c:?}");
        // The residual of a limit cycle chatters and its slope over one window depends on the phase: a periodic oscillation of
        // the lift keeps its label even when the density residual climbs in the last window.
        let w = std::f64::consts::PI * 2.0 / 35.0;
        let osc = euler_history(500, |i| approach(i.min(150), -1.0, -7.0, 40.0) + if i >= 400 { 0.02 * (i - 400) as f64 } else { 0.0 }, &mut |i| {
            (0.3, 0.4 * (1.0 + 0.01 * (w * i as f64).sin()), -3.2)
        });
        let o = classify(&osc, 500, &euler_run(), &Criteria::default());
        assert!(o.equations[0].rising && o.status == Status::LimitCycle, "{}", o.reason);
        // A climb back to the level the equation needs is a divergence and keeps its own criterion.
        let back = euler_history(400, |i| if i < 300 { approach(i, -1.0, -9.0, 40.0) } else { -9.0 + 0.07 * (i - 300) as f64 }, &mut |_| (0.3, 0.4, -3.2));
        let d = classify(&back, 400, &euler_run(), &Criteria::default());
        assert_eq!(d.status, Status::Diverged, "{}", d.reason);
    }

    /// Density that drops 8 orders in 300 rows and then climbs 0.02 orders per row.
    fn rho_long(i: usize) -> f64 {
        if i < 300 {
            approach(i, -1.0, -9.0, 40.0)
        } else {
            -9.0 + 0.02 * (i - 300) as f64
        }
    }

    #[test]
    fn the_default_window_is_the_default_of_stable_window() {
        assert_eq!(DEFAULT_WINDOW, crate::config::DEFAULT_STABLE_WINDOW);
        assert_eq!(Run::default().window, DEFAULT_WINDOW);
    }

    #[test]
    fn a_flat_coefficient_has_no_crossings() {
        // A constant series and one scattered far below the tolerance report none: the count is the oscillation's, and a
        // series within its tolerance does not oscillate.
        let mut seed = 2u64;
        let h = euler_history(300, |i| approach(i, -1.0, -9.0, 30.0), &mut |_| (0.3, 0.4 * (1.0 + 1e-4 * noise(&mut seed)), -3.2));
        let c = classify(&h, 300, &euler_run(), &Criteria::default());
        assert_eq!(c.status, Status::Converged, "{}", c.reason);
        assert!(c.coefficients.iter().all(|k| k.crossings == 0), "{:?}", c.coefficients);
    }

    #[test]
    fn a_warm_start_is_not_called_divergent_for_a_rise_that_stays_far_below_the_cold_start_it_descends_from() {
        // A warm start whose density residual begins at -4 (its own peak), falls to -8.5 and chatters back to -6: 2.5 orders
        // above its minimum, and above the level -7 that its own peak would ask for. The cold start of its chain peaked at -1.
        let rho = |i: usize| if i < 300 { approach(i, -4.0, -8.5, 40.0) } else { (-8.5 + 0.05 * (i - 300) as f64).min(-6.0) };
        let h = euler_history(400, rho, &mut |_| (0.3, 0.4, -3.2));
        let own = classify(&h, 400, &euler_run(), &Criteria::default());
        assert_eq!(own.status, Status::Diverged, "{}", own.reason);
        assert!(own.reason.contains("rms[Rho] residual rose 2.5 orders above its minimum"), "{}", own.reason);
        let chain = Run { reference: Reference::from_peak(ResidualPeak { rho: -1.0, nu: -7.0 }), ..euler_run() };
        let c = classify(&h, 400, &chain, &Criteria::default());
        assert_ne!(c.status, Status::Diverged, "{}", c.reason);
        assert_eq!(c.equations[0].peak, Some(-1.0));
        // A real rise back to the level of the cold start is still caught.
        let rise = |i: usize| if i < 300 { approach(i, -4.0, -8.5, 40.0) } else { -8.5 + 0.1 * (i - 300) as f64 };
        let h = euler_history(400, rise, &mut |_| (0.3, 0.4, -3.2));
        assert_eq!(classify(&h, 400, &chain, &Criteria::default()).status, Status::Diverged);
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

    #[test]
    fn the_axial_force_is_judged_against_the_axial_coefficient_the_table_gives_the_node() {
        // An alpha 0 Euler case at its floor whose pressure axial force (0.02) swings by 1.5 % with a period of 20 rows: beyond
        // 0.5 % of its own force scale, within 0.5 % of the axial coefficient the table holds at the node (0.02 plus 0.43 of
        // friction, base and fin drag).
        let w = std::f64::consts::PI * 2.0;
        let swing = |amp: f64| euler_history(400, |i| approach(i, -1.0, -9.0, 40.0), &mut |i| (0.02 + amp * (w * i as f64 / 20.0).sin(), 0.0, 0.0));
        let own = classify(&swing(0.0003), 400, &euler_run(), &Criteria::default());
        assert_ne!(own.status, Status::Converged, "{}", own.reason);
        assert!(own.reason.contains("CFx"), "{}", own.reason);
        let table = Run { table_axial: Some(0.43), ..euler_run() };
        let c = classify(&swing(0.0003), 400, &table, &Criteria::default());
        assert_eq!(c.status, Status::Converged, "{}", c.reason);
        // A swing of 1.5 % of the axial coefficient of the table fails against it as well.
        let big = classify(&swing(0.0068), 400, &table, &Criteria::default());
        assert_ne!(big.status, Status::Converged, "{}", big.reason);
        // The normal force keeps the force scale: a CFz swing of 1.5 % of it fails with the axial coefficient of the table set.
        let cn = euler_history(400, |i| approach(i, -1.0, -9.0, 40.0), &mut |i| tracked(0.02, 0.4 * (1.0 + 0.015 * (w * i as f64 / 20.0).sin())));
        assert_ne!(classify(&cn, 400, &table, &Criteria::default()).status, Status::Converged);
    }

    #[test]
    fn the_normal_force_and_moment_of_an_offset_case_are_judged_on_the_case_at_the_smallest_positive_angle() {
        // An alpha 0 case (CFx 0.02) whose CFz swings by 2e-4 and CMy by 3e-3 about 0 (period 20 rows): against its own force
        // scale (0.022) both fail; against the case at alpha 4 (force scale 0.7, CN 0.7) CFz is within 0.5 % of 0.7 and the
        // moment within 0.002 body lengths of the centre of pressure there (0.002 x 0.7 x 10 = 0.014).
        let w = std::f64::consts::PI * 2.0;
        let h = euler_history(400, |i| approach(i, -1.0, -9.0, 40.0), &mut |i| {
            let s = (w * i as f64 / 20.0).sin();
            (0.02, 2e-4 * s, 3e-3 * s)
        });
        let own = classify(&h, 400, &euler_run(), &Criteria::default());
        assert_ne!(own.status, Status::Converged, "{}", own.reason);
        let offset = Run { zero_angle: Some(ZeroAngleScale { force: 0.7, cn: 0.7 }), ..euler_run() };
        let c = classify(&h, 400, &offset, &Criteria::default());
        assert_eq!(c.status, Status::Converged, "{}", c.reason);
        // A moment swing of 0.003 body lengths of the centre of pressure at alpha 4 (0.021) fails against it.
        let far = euler_history(400, |i| approach(i, -1.0, -9.0, 40.0), &mut |i| (0.02, 0.0, 0.021 * (w * i as f64 / 20.0).sin()));
        assert_ne!(classify(&far, 400, &offset, &Criteria::default()).status, Status::Converged);
        // The axial force keeps its own scale.
        let ax = euler_history(400, |i| approach(i, -1.0, -9.0, 40.0), &mut |i| (0.02 + 0.0003 * (w * i as f64 / 20.0).sin(), 0.0, 0.0));
        assert_ne!(classify(&ax, 400, &offset, &Criteria::default()).status, Status::Converged);
    }
}
