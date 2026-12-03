// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Grid convergence index (GCI) of a series of CFD levels, computed only where its applicability conditions hold.
//!
//! The method is that of Celik, Ghia, Roache, Freitas, Coleman and Raad, "Procedure for Estimation and Reporting of
//! Uncertainty Due to Discretization in CFD Applications", J. Fluids Eng. 130 (2008) 078001, with the safety factor
//! 1.25 for three or more levels. For three levels of a quantity `f` (`f1` the finest) and the refinement ratios
//! `r21 = h2 / h1`, `r32 = h3 / h2`:
//!
//! * `eps21 = f2 - f1`, `eps32 = f3 - f2`, `R = eps21 / eps32`;
//! * the observed order `p` solves `p = |ln|eps32 / eps21| + ln((r21^p - 1) / (r32^p - 1))| / ln r21` (fixed-point
//!   iteration, started at 2; for a constant ratio it is `p = ln(1 / R) / ln r`);
//! * `f_ext = (r21^p f1 - f2) / (r21^p - 1)`, `e_a = |(f1 - f2) / f1|`, `e_ext = |(f_ext - f1) / f_ext|`,
//!   `GCI_fine = 1.25 e_a / (r21^p - 1)`.
//!
//! Two GCIs are computed for every triplet and basis. **`gci_celik`** is the one above: `Fs = 1.25` with the observed order.
//! The reported GCI (**`gci_fine`**) follows the conservative rule of Oberkampf and Roy (2010, chapter 8, discretization error) and Roy and Oberkampf
//! (2011): where the observed order is within 10 % of the formal order `p_f = 2`, `Fs = 1.25` and `p = p_hat`; otherwise
//! `Fs = 3` and `p = min(max(0.5, p_hat), p_f)`, in `Fs e_a / (r21^p - 1)`. The factor of 3 covers an observed order that does not
//! describe the error, which the 1.25 of Celik et al. does not (see the exact-solution rows of the tests).
//!
//! The estimate is **conditional**: it assumes that the levels are geometrically similar, that the differences are
//! discretisation error and not iteration error, that the sequence converges monotonically and that the levels are in the
//! asymptotic range. On an exact-solution test in which these premises were not checked, the bound did not contain the true
//! error in two of seven inviscid and three of five laminar-plate rows (IY-TR-2026-01). [`assess_study`] therefore evaluates
//! seven gates and reports a GCI only where every gate passes (G7 may be `not_tested`). Everything else is
//! "not computed: <gate>". The result is an estimate of the discretisation error under those gates, not a bound.
//!
//! | gate | condition |
//! |---|---|
//! | G1 levels | at least 3 levels with distinct `size_factor`; every refinement ratio `r >= 1.1` (a ratio below 1.3 is a warning) |
//! | G2 same problem | the same configuration apart from `size_factor`, the same cases, the same far field |
//! | G3 similarity | nominal and measured ratios agree; the median cell size of every band outside the prism layer follows the nominal ratio |
//! | G4 iterative | every case used is `converged`; the iterative uncertainty is at most 0.1 of the difference it enters |
//! | G5 monotone | `0 < R < 1`; a difference not larger than the iterative uncertainty is noise |
//! | G6 order | `0.25 <= p <= 10` (outside it the sequence is noise or not asymptotic: refused); outside `0.5 <= p <= 3` a warning, the reported GCI uses the order the conservative rule chooses and the GCI of Celik et al. is not computed |
//! | G7 asymptotic | needs 4 levels: the orders of neighbouring triplets agree and so do their GCIs |
//!
//! Two refinement ratios are used: the **nominal** one, from `size_factor`, and the **measured** one,
//! `r = (N1 / N2)^(1/3)` from the cell counts (the far field is fixed, so the domain volume is the same). Both are
//! computed and reported. Every gate that depends on the ratio must pass for both; the GCI of the row is the larger of
//! the two.
//!
//! With four or more levels a second estimator is computed for every quantity beside the triplets: the least-squares
//! procedure of Eça and Hoekstra, "A procedure for the estimation of the numerical uncertainty of CFD calculations based on grid
//! refinement studies", J. Comput. Phys. 262 (2014) 104-130 ([`least_squares`]). It fits power series of the cell size to all
//! levels and folds the scatter of the data into the uncertainty, so it does not need the monotone, asymptotic triplets that G5
//! to G7 ask for. G1 to G4 apply to it over the whole series ([`LsQuantity`]); the cell size is the one from the cell counts.
//! A quantity has an uncertainty when either estimator is computed ([`Assessment::complete`]); where both are, the larger is the
//! one to take ([`Assessment::preferred`]).
//!
//! This module is pure: the levels and samples are plain values. Reading the output directories is the caller's task.

use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};

/// The sentence every report of a GCI carries.
pub const CONDITIONAL_STATEMENT: &str =
    "The GCI is a conditional estimate of the discretisation error under the gates G1-G7 listed here, not a bound on the error.";

/// The flag of a row whose reported GCI exceeds the value (`GciCriteria::gci_unresolved`).
pub const UNRESOLVED_FLAG: &str = "GCI above 100 % of f1: not resolved";

/// Name of the band of the prism layer in [`LevelBand::name`] (the band `0..T` of [`crate::size_bands`]).
pub const LAYER_BAND: &str = "0..T";

/// The thresholds of the gates. The defaults are the ones the report documents; nothing else in this module holds a
/// threshold.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct GciCriteria {
    /// Safety factor `Fs` of the GCI (Celik et al.: 1.25 for three or more levels).
    pub safety_factor: f64,
    /// G1: levels needed.
    pub min_levels: usize,
    /// G1: smallest refinement ratio of two consecutive levels.
    pub ratio_min: f64,
    /// G1: a ratio below this value is a warning (Celik et al. recommend 1.3).
    pub ratio_warn: f64,
    /// G3: relative difference of the nominal and the measured ratio, and of the median-size ratio of a band and the
    /// nominal ratio.
    pub similarity_tolerance: f64,
    /// G4: the iterative uncertainty of a level may be at most this fraction of the difference it enters.
    pub iterative_fraction: f64,
    /// G6: the range of the observed order in which the GCI of Celik et al. is computed; outside it G6 warns (the reported,
    /// conservative GCI limits the order itself).
    pub order_min: f64,
    pub order_max: f64,
    /// G6: an observed order outside this range indicates noise or a sequence that is not asymptotic: the triplet is refused. Below
    /// about 0.19 the conservative GCI no longer covers even an exact power law (`3 (r^p - 1) / (r^0.5 - 1) < 1`); at 0.25 it covers
    /// it by a factor of about 1.4 for refinement ratios of 1.1 to 2.
    pub order_hard_min: f64,
    pub order_hard_max: f64,
    /// G6: the formal order of the scheme and the deviation from it that is a warning.
    pub formal_order: f64,
    pub order_warn_deviation: f64,
    /// Conservative GCI (Oberkampf and Roy): the observed order is "close" to the formal order when it is within this
    /// fraction of it; the safety factor is then [`GciCriteria::safety_factor`] and the order the observed one.
    pub conservative_tolerance: f64,
    /// Conservative GCI: safety factor otherwise, and the lowest order used then (the highest is the formal order).
    pub conservative_safety_factor: f64,
    pub conservative_order_min: f64,
    /// A reported GCI above this fraction of |f1| is flagged (`IY-F545`): the discretisation uncertainty exceeds the value.
    pub gci_unresolved: f64,
    /// G7: levels needed.
    pub asymptotic_levels: usize,
    /// G7: relative difference of the orders of two neighbouring triplets, relative to the order of the finer one.
    pub asymptotic_order_agreement: f64,
    /// G7: range of `GCI_32 / (r21^p GCI_21)`.
    pub asymptotic_ratio_min: f64,
    pub asymptotic_ratio_max: f64,
    /// The least-squares estimate of Eça and Hoekstra (2014) over four or more levels ([`least_squares`]).
    pub least_squares: LsCriteria,
}

impl Default for GciCriteria {
    fn default() -> Self {
        Self {
            safety_factor: 1.25,
            min_levels: 3,
            ratio_min: 1.1,
            ratio_warn: 1.3,
            similarity_tolerance: 0.05,
            iterative_fraction: 0.1,
            order_min: 0.5,
            order_max: 3.0,
            order_hard_min: 0.25,
            order_hard_max: 10.0,
            formal_order: 2.0,
            order_warn_deviation: 1.0,
            conservative_tolerance: 0.1,
            conservative_safety_factor: 3.0,
            conservative_order_min: 0.5,
            gci_unresolved: 1.0,
            asymptotic_levels: 4,
            asymptotic_order_agreement: 0.25,
            asymptotic_ratio_min: 0.85,
            asymptotic_ratio_max: 1.15,
            least_squares: LsCriteria::default(),
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// Gates

/// A gate of the applicability conditions.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum Gate {
    G1,
    G2,
    G3,
    G4,
    G5,
    G6,
    G7,
}

impl Gate {
    pub const ALL: [Gate; 7] = [Gate::G1, Gate::G2, Gate::G3, Gate::G4, Gate::G5, Gate::G6, Gate::G7];

    pub fn id(self) -> &'static str {
        ["G1", "G2", "G3", "G4", "G5", "G6", "G7"][self.index()]
    }

    pub fn name(self) -> &'static str {
        ["levels", "same_problem", "similarity", "iterative", "monotone", "order", "asymptotic"][self.index()]
    }

    pub fn index(self) -> usize {
        self as usize
    }
}

/// Outcome of a gate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum Verdict {
    Pass,
    Fail,
    /// The data to decide it is not there (or, for G7, the series is too short). Only G7 may be `not_tested` in a GCI
    /// that is reported.
    NotTested,
}

impl Verdict {
    pub fn name(self) -> &'static str {
        match self {
            Verdict::Pass => "pass",
            Verdict::Fail => "fail",
            Verdict::NotTested => "not_tested",
        }
    }
}

/// The result of one gate with the numbers it rests on.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct GateResult {
    pub gate: Gate,
    pub verdict: Verdict,
    /// A short code of the failure (`oscillatory`, `not_converging`, `below_noise`, ...); empty for a pass.
    pub reason: String,
    /// What the gate found, with the numbers (a sentence).
    pub detail: String,
    /// Findings that do not fail the gate. Each starts with its `[IY-Fnnn]` code.
    pub warnings: Vec<String>,
}

impl GateResult {
    fn pass(gate: Gate, detail: impl Into<String>) -> Self {
        Self { gate, verdict: Verdict::Pass, reason: String::new(), detail: detail.into(), warnings: Vec::new() }
    }

    fn fail(gate: Gate, reason: &str, detail: impl Into<String>) -> Self {
        Self { gate, verdict: Verdict::Fail, reason: reason.into(), detail: detail.into(), warnings: Vec::new() }
    }

    fn not_tested(gate: Gate, reason: &str, detail: impl Into<String>) -> Self {
        Self { gate, verdict: Verdict::NotTested, reason: reason.into(), detail: detail.into(), warnings: Vec::new() }
    }

    fn with_warnings(mut self, w: Vec<String>) -> Self {
        self.warnings = w;
        self
    }

    pub fn passed(&self) -> bool {
        self.verdict == Verdict::Pass
    }
}

// ---------------------------------------------------------------------------------------------------------------------
// The estimate (Celik et al. 2008)

/// The Richardson extrapolation and the GCI of one triplet and one pair of refinement ratios. The GCIs are fractions.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Estimate {
    pub r21: f64,
    pub r32: f64,
    pub eps21: f64,
    pub eps32: f64,
    /// `R = eps21 / eps32`.
    pub ratio: f64,
    /// Observed order.
    pub p: f64,
    pub extrapolated: f64,
    /// `|(f1 - f2) / f1|`.
    pub e_a: f64,
    /// `|(f_ext - f1) / f_ext|`.
    pub e_ext: f64,
    /// Celik et al. (2008): `Fs e_a / (r21^p - 1)` with `Fs = 1.25` and the observed order.
    pub gci_fine: f64,
    /// Celik et al. (2008): `Fs |(f2 - f3) / f2| / (r32^p - 1)`.
    pub gci_coarse: f64,
    /// The conservative GCI (Oberkampf and Roy), the one that is reported.
    pub conservative: Conservative,
}

/// The conservative GCI of Oberkampf and Roy: the safety factor and the order the rule chose, and the resulting GCI.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Conservative {
    pub fs: f64,
    pub p: f64,
    /// `fs e_a / (r21^p - 1)`, a fraction of `|f1|`.
    pub gci_fine: f64,
}

/// The conservative rule (Oberkampf and Roy 2010, chapter 8; Roy and Oberkampf 2011): `Fs = 1.25` with `p = p_hat` if
/// `|p_hat - p_f| / p_f <= 0.1`, else `Fs = 3` with `p = min(max(0.5, p_hat), p_f)`.
pub fn conservative_gci(p_hat: f64, e_a: f64, r21: f64, c: &GciCriteria) -> Conservative {
    let pf = c.formal_order;
    // the boundary belongs to "close" (a relative rounding of 1e-12 is not a difference of the orders)
    let (fs, p) = if (p_hat - pf).abs() <= c.conservative_tolerance * pf * (1.0 + 1e-12) {
        (c.safety_factor, p_hat)
    } else {
        (c.conservative_safety_factor, p_hat.max(c.conservative_order_min).min(pf))
    };
    Conservative { fs, p, gci_fine: fs * e_a / (r21.powf(p) - 1.0) }
}

/// Why a triplet has no estimate.
#[derive(Debug, Clone, PartialEq)]
pub enum EstimateError {
    /// A refinement ratio is not finite or not above 1.
    Ratio,
    /// A value is not finite, or `f1` or `f2` is zero (the relative differences are undefined).
    Value,
    /// A difference is zero.
    NoChange,
    /// The differences change sign.
    Oscillatory,
    /// The finer pair changes at least as much as the coarser pair.
    NotConverging,
    /// The fixed-point iteration for the order did not converge.
    NoFixedPoint,
    /// The order is not positive.
    NotPositive(f64),
}

impl std::fmt::Display for EstimateError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            EstimateError::Ratio => write!(f, "a refinement ratio is not above 1"),
            EstimateError::Value => write!(f, "a value is not finite or the finer two are zero, so the relative differences are undefined"),
            EstimateError::NoChange => write!(f, "no change between two of the levels, the order is undefined"),
            EstimateError::Oscillatory => write!(f, "oscillatory convergence: the differences change sign"),
            EstimateError::NotConverging => write!(f, "the finer pair changes at least as much as the coarser pair: not converging"),
            EstimateError::NoFixedPoint => write!(f, "the fixed-point iteration for the order did not converge"),
            EstimateError::NotPositive(p) => write!(f, "the observed order is not positive ({p:.4})"),
        }
    }
}

const FIXED_POINT_MAX_ITER: usize = 200;
const FIXED_POINT_TOL: f64 = 1e-12;
const ROOT_MAX_ITER: usize = 200;
/// Upper end of the orders searched when the fixed-point iteration fails.
const ROOT_P_MAX: f64 = 50.0;

/// `ln|eps32 / eps21| + ln((r21^p - 1) / (r32^p - 1)) - p ln r21`: zero at the observed order of a monotone triplet.
fn order_residual(r21: f64, r32: f64, ln_abs_ratio: f64, p: f64) -> f64 {
    ln_abs_ratio + ((r21.powf(p) - 1.0) / (r32.powf(p) - 1.0)).ln() - p * r21.ln()
}

/// Observed order of a monotone triplet. First the fixed-point iteration of Celik et al. (2008), started at 2, which gives the
/// published values. For refinement ratios that differ strongly the iteration can oscillate or leave the finite range; the
/// order is then the root of the same equation, found by bisection. Both give the same number where both exist.
fn observed_order(r21: f64, r32: f64, abs_ratio: f64) -> Result<f64, EstimateError> {
    let a = abs_ratio.ln();
    let mut p = 2.0;
    for _ in 0..FIXED_POINT_MAX_ITER {
        let q = ((r21.powf(p) - 1.0) / (r32.powf(p) - 1.0)).ln();
        let next = (a + q).abs() / r21.ln();
        if !next.is_finite() {
            break;
        }
        if (next - p).abs() < FIXED_POINT_TOL {
            // the fixed point of the branch in which the argument of the absolute value is positive
            if a + q > 0.0 {
                return Ok(next);
            }
            break;
        }
        p = next;
    }
    // bisection on a bracket [lo, hi] with a sign change of the residual
    let (mut lo, mut hi) = (1e-9, ROOT_P_MAX);
    let (flo, fhi) = (order_residual(r21, r32, a, lo), order_residual(r21, r32, a, hi));
    if !flo.is_finite() || !fhi.is_finite() {
        return Err(EstimateError::NoFixedPoint);
    }
    if flo <= 0.0 {
        return Err(EstimateError::NotPositive(0.0));
    }
    if fhi >= 0.0 {
        return Err(EstimateError::NoFixedPoint);
    }
    for _ in 0..ROOT_MAX_ITER {
        let mid = 0.5 * (lo + hi);
        let f = order_residual(r21, r32, a, mid);
        if !f.is_finite() {
            return Err(EstimateError::NoFixedPoint);
        }
        if f > 0.0 {
            lo = mid;
        } else {
            hi = mid;
        }
        if hi - lo < 1e-15 * hi.max(1.0) {
            break;
        }
    }
    Ok(0.5 * (lo + hi))
}

/// The Richardson extrapolation and the GCI of `f = [f1, f2, f3]` (finest first) with the refinement ratios `r21`, `r32`
/// (coarse over fine size), with the safety factor and the conservative rule of `c`. Fails for a sequence that is not
/// monotone or does not converge (see [`EstimateError`]).
pub fn estimate(f: [f64; 3], r21: f64, r32: f64, c: &GciCriteria) -> Result<Estimate, EstimateError> {
    let fs = c.safety_factor;
    if !(r21.is_finite() && r32.is_finite() && r21 > 1.0 && r32 > 1.0) {
        return Err(EstimateError::Ratio);
    }
    if !f.iter().all(|v| v.is_finite()) || f[0] == 0.0 || f[1] == 0.0 {
        return Err(EstimateError::Value);
    }
    let (eps21, eps32) = (f[1] - f[0], f[2] - f[1]);
    if eps21 == 0.0 || eps32 == 0.0 {
        return Err(EstimateError::NoChange);
    }
    if eps21 * eps32 < 0.0 {
        return Err(EstimateError::Oscillatory);
    }
    if eps32.abs() <= eps21.abs() {
        return Err(EstimateError::NotConverging);
    }
    let p = observed_order(r21, r32, (eps32 / eps21).abs())?;
    if p <= 0.0 {
        return Err(EstimateError::NotPositive(p));
    }
    let extrapolated = (r21.powf(p) * f[0] - f[1]) / (r21.powf(p) - 1.0);
    let e_a = (eps21 / f[0]).abs();
    let e_ext = ((extrapolated - f[0]) / extrapolated).abs();
    let gci_fine = fs * e_a / (r21.powf(p) - 1.0);
    let gci_coarse = fs * (eps32 / f[1]).abs() / (r32.powf(p) - 1.0);
    let conservative = conservative_gci(p, e_a, r21, c);
    Ok(Estimate { r21, r32, eps21, eps32, ratio: eps21 / eps32, p, extrapolated, e_a, e_ext, gci_fine, gci_coarse, conservative })
}

// ---------------------------------------------------------------------------------------------------------------------
// Levels

/// One band of the cell size by distance from the wall ([`crate::size_bands::SizeBand`]).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LevelBand {
    pub name: String,
    pub from_m: f64,
    pub to_m: Option<f64>,
    pub cells: usize,
    /// Median cell length `volume^(1/3)` [m].
    pub median_m: Option<f64>,
}

/// What identifies the problem a level solved, for G2. Anything that cannot be established stays `None` (the sub-check is
/// then `not_tested`).
#[derive(Debug, Clone, Default, PartialEq, Serialize)]
pub struct ProblemFingerprint {
    /// The configuration hash computed without `aero.cfd.size_factor`.
    pub family_hash: Option<String>,
    /// The cases of the level (including failed ones), by directory name.
    pub cases: BTreeSet<String>,
    /// Far-field descriptor (radius, centre, shape) per mesh.
    pub far_field: Option<BTreeMap<String, String>>,
    /// Digest of the solver settings (the SU2 configuration of the case without its restart lines) per case.
    pub solver_settings: Option<BTreeMap<String, String>>,
    /// The descriptors of the table (alpha mode, domain, symmetry, reference dimensions, ...).
    pub descriptors: Option<String>,
    /// Per Mach number of a mesh per Mach number (the key is the Mach number as written), whether the mesh has the fin-tip edge
    /// refinement (`applied`: true). A fallback, `not_applicable` and a mesh without the record (an older version) are
    /// meshes without it (false). Empty for a level with one mesh.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub tip_refined: BTreeMap<String, bool>,
    /// Per Mach number of a mesh per Mach number, whether the mesh has the near-wake box (`applied`: true; `not_applicable` and
    /// a mesh without the record are meshes without it). Empty for a level with one mesh.
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub wake_refined: BTreeMap<String, bool>,
}

/// The mesh of one Mach number (a RANS run builds one mesh per Mach number).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MachMesh {
    pub mach: f64,
    /// Cells of the mesh (0: not recorded).
    pub cells: u64,
    pub bands: Vec<LevelBand>,
}

/// One level of a series: the output directory of one run.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LevelInfo {
    /// The output directory the level was read from.
    pub label: String,
    /// `aero.cfd.size_factor`.
    pub size_factor: f64,
    /// Cells of the mesh (0: not recorded). With a mesh per Mach number: of the mesh the run reports as its mesh.
    pub cells: u64,
    pub bands: Vec<LevelBand>,
    /// One mesh per Mach number (RANS). When it is not empty, the quantities of a Mach number are judged on the mesh of
    /// that Mach number (`cells` and `bands` above are not used).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mach_meshes: Vec<MachMesh>,
    pub problem: ProblemFingerprint,
}

impl LevelInfo {
    pub fn has_mach_meshes(&self) -> bool {
        !self.mach_meshes.is_empty()
    }

    /// The cell count and the size bands of the mesh a quantity at `mach` is judged on: the mesh of that Mach number when the
    /// level has one mesh per Mach number (nothing is known of a Mach number without one), else the single mesh.
    pub fn mesh_for(&self, mach: Option<f64>) -> (u64, &[LevelBand]) {
        if self.mach_meshes.is_empty() {
            return (self.cells, &self.bands);
        }
        match mach.and_then(|m| self.mach_meshes.iter().find(|x| (x.mach - m).abs() < 1e-6)) {
            Some(x) => (x.cells, &x.bands),
            None => (0, &[]),
        }
    }
}

/// The state of the case a sample comes from.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum CaseState {
    Converged,
    /// Any other state of the classification (`unfinished`, `stalled`, `limit_cycle`, `diverged`, `unknown`).
    NotConverged(String),
    /// The case has no result (failed, or the quantity is not in the output).
    NoResult(String),
}

/// The iterative uncertainty of a sample, in the units of its value.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub enum Iterative {
    Known(f64),
    /// It cannot be determined; the reason.
    Unavailable(String),
}

/// A quantity at one level.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Sample {
    /// NaN when the case has no result.
    pub value: f64,
    pub state: CaseState,
    pub iterative: Iterative,
}

/// Refinement ratios of consecutive levels, finest pair first: `nominal` from `size_factor`, `measured` from the cell
/// counts (`None` when a count is missing).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Ratios {
    pub nominal: Vec<f64>,
    pub measured: Option<Vec<f64>>,
}

/// The ratios of levels sorted finest first, the measured ones from the mesh of `mach` ([`LevelInfo::mesh_for`]).
pub fn pair_ratios(levels: &[LevelInfo], mach: Option<f64>) -> Ratios {
    let nominal = levels.windows(2).map(|w| w[1].size_factor / w[0].size_factor).collect();
    let cells: Vec<u64> = levels.iter().map(|l| l.mesh_for(mach).0).collect();
    let measured = if cells.iter().all(|&n| n > 0) { Some(cells.windows(2).map(|w| (w[0] as f64 / w[1] as f64).powf(1.0 / 3.0)).collect()) } else { None };
    Ratios { nominal, measured }
}

fn pct(x: f64) -> String {
    format!("{:.1} %", 100.0 * x)
}

/// G1 for a triplet from its ratios.
fn gate_levels(r_nom: [f64; 2], r_meas: Option<[f64; 2]>, c: &GciCriteria) -> GateResult {
    let mut all: Vec<(&str, f64)> = vec![("nominal r21", r_nom[0]), ("nominal r32", r_nom[1])];
    if let Some(m) = r_meas {
        all.push(("measured r21", m[0]));
        all.push(("measured r32", m[1]));
    }
    let text = all.iter().map(|(n, r)| format!("{n} {r:.3}")).collect::<Vec<_>>().join(", ");
    if r_nom.iter().any(|r| !r.is_finite() || (r - 1.0).abs() < 1e-9) {
        return GateResult::fail(Gate::G1, "not_distinct", format!("levels with the same size_factor are not distinct levels ({text})"));
    }
    if let Some((n, r)) = all.iter().find(|(_, r)| !r.is_finite() || *r < c.ratio_min) {
        return GateResult::fail(Gate::G1, "ratio_too_small", format!("refinement ratio {n} = {r:.3} is below {} ({text})", c.ratio_min));
    }
    let mut w = Vec::new();
    if let Some((n, r)) = all.iter().find(|(_, r)| *r < c.ratio_warn) {
        w.push(format!(
            "[IY-F540] refinement ratio {n} = {r:.3} is below {}: Celik et al. recommend a ratio of at least {} for an observed order to be reliable",
            c.ratio_warn, c.ratio_warn
        ));
    }
    GateResult::pass(Gate::G1, text).with_warnings(w)
}

/// G2 for the levels of a triplet (or of the whole series), judged for a quantity of the Mach number `mach` (`None`: the
/// single mesh of the levels): the fin-tip refinement is compared on the mesh of that Mach number only.
pub fn gate_same_problem(levels: &[&LevelInfo], mach: Option<f64>) -> GateResult {
    let first = levels[0];
    let mut fails: Vec<String> = Vec::new();
    // the case set
    let cases_equal = levels.iter().all(|l| l.problem.cases == first.problem.cases);
    if !cases_equal {
        for l in &levels[1..] {
            let (missing, extra): (Vec<_>, Vec<_>) = (
                first.problem.cases.difference(&l.problem.cases).cloned().collect::<Vec<_>>(),
                l.problem.cases.difference(&first.problem.cases).cloned().collect::<Vec<_>>(),
            );
            if !missing.is_empty() || !extra.is_empty() {
                fails.push(format!("the case set of {} differs from that of {} (missing {:?}, extra {:?})", l.label, first.label, missing, extra));
            }
        }
    }
    // the configuration hash without size_factor
    let hashes: Vec<&Option<String>> = levels.iter().map(|l| &l.problem.family_hash).collect();
    let hash_state = if hashes.iter().all(|h| h.is_some()) {
        if hashes.iter().all(|h| **h == *hashes[0]) {
            Verdict::Pass
        } else {
            fails.push(format!(
                "the configurations differ apart from size_factor (hash without size_factor: {})",
                levels.iter().map(|l| format!("{} {}", l.label, l.problem.family_hash.as_deref().unwrap_or("-"))).collect::<Vec<_>>().join(", ")
            ));
            Verdict::Fail
        }
    } else {
        Verdict::NotTested
    };
    // far field
    let far_state = compare_all(levels, |l| l.problem.far_field.as_ref(), "the far field (radius, centre, shape)", &mut fails);
    // The fin-tip edges of the mesh of the quantity's Mach number: refined on every level or on none. The refinement falls back
    // per mesh, so the levels of one configuration can differ; a level without the record counts as not refined, so levels that
    // all lack it agree and only the other checks decide. Another Mach number of the levels does not enter.
    let mut tip_warnings = Vec::new();
    let of_mach = |k: &String| mach.is_none_or(|m| k.parse::<f64>().is_ok_and(|v| (v - m).abs() < 1e-6));
    let tip_machs: BTreeSet<&String> = levels.iter().flat_map(|l| l.problem.tip_refined.keys()).filter(|k| of_mach(k)).collect();
    let tip_diff: Vec<String> = tip_machs
        .into_iter()
        .filter_map(|m| {
            let states: Vec<bool> = levels.iter().map(|l| l.problem.tip_refined.get(m).copied().unwrap_or(false)).collect();
            states.iter().any(|s| *s != states[0]).then(|| {
                let each = levels.iter().zip(&states).map(|(l, s)| format!("{} {}", l.label, if *s { "refined" } else { "not refined" }));
                format!("M {m}: {}", each.collect::<Vec<_>>().join(", "))
            })
        })
        .collect();
    if !tip_diff.is_empty() {
        let w = format!(
            "[IY-F547] the fin-tip edges of the meshes are refined on some levels and not on others ({}): the levels are different meshes, not \
             one mesh refined by size_factor",
            tip_diff.join("; ")
        );
        fails.push(w.clone());
        tip_warnings.push(w);
    }
    // The near wake of the mesh of the quantity's Mach number: the box on every level or on none (the same rule as the tips).
    let wake_machs: BTreeSet<&String> = levels.iter().flat_map(|l| l.problem.wake_refined.keys()).filter(|k| of_mach(k)).collect();
    let wake_diff: Vec<String> = wake_machs
        .into_iter()
        .filter_map(|m| {
            let states: Vec<bool> = levels.iter().map(|l| l.problem.wake_refined.get(m).copied().unwrap_or(false)).collect();
            states.iter().any(|s| *s != states[0]).then(|| {
                let each = levels.iter().zip(&states).map(|(l, s)| format!("{} {}", l.label, if *s { "wake refined" } else { "wake not refined" }));
                format!("M {m}: {}", each.collect::<Vec<_>>().join(", "))
            })
        })
        .collect();
    if !wake_diff.is_empty() {
        let w = format!(
            "[IY-F549] the near wake of the meshes is refined on some levels and not on others ({}): the levels are different meshes, not one mesh \
             refined by size_factor",
            wake_diff.join("; ")
        );
        fails.push(w.clone());
        tip_warnings.push(w);
    }
    // Solver settings and table descriptors replace the hash where none is recorded. With a hash that agrees they are not compared:
    // the configuration is the same, and what the SU2 configuration of a case holds beyond it (a retry with conservative CFL
    // limits, a case that left no configuration) is a property of how that case ran, which G4 judges.
    let (settings_state, descr_state) = if hash_state == Verdict::NotTested {
        (
            compare_all(levels, |l| l.problem.solver_settings.as_ref(), "the solver settings", &mut fails),
            compare_all(levels, |l| l.problem.descriptors.as_ref(), "the table descriptors (alpha mode, domain, symmetry, reference dimensions)", &mut fails),
        )
    } else {
        (Verdict::NotTested, Verdict::NotTested)
    };
    if !fails.is_empty() {
        return GateResult::fail(Gate::G2, "different_problem", format!("not the same problem: {}", fails.join("; "))).with_warnings(tip_warnings);
    }
    let basis = if hash_state == Verdict::Pass {
        Some("the configuration hash without size_factor agrees")
    } else if settings_state == Verdict::Pass && descr_state == Verdict::Pass && far_state == Verdict::Pass {
        Some("the case set, the far field, the solver settings and the table descriptors agree (no configuration hash recorded)")
    } else {
        None
    };
    match basis {
        Some(b) => GateResult::pass(Gate::G2, format!("{b}; {} cases", first.problem.cases.len())),
        None => GateResult::not_tested(
            Gate::G2,
            "not_established",
            format!(
                "the output does not record enough to establish that the levels solved one problem (hash {}, far field {}, solver settings {}, descriptors {})",
                hash_state.name(),
                far_state.name(),
                settings_state.name(),
                descr_state.name()
            ),
        ),
    }
}

/// Pass if every level has the item and all are equal, Fail (and a line in `fails`) if two differ, NotTested if a level lacks it.
fn compare_all<T: PartialEq + std::fmt::Debug>(levels: &[&LevelInfo], get: impl Fn(&LevelInfo) -> Option<&T>, what: &str, fails: &mut Vec<String>) -> Verdict {
    let items: Vec<Option<&T>> = levels.iter().map(|l| get(l)).collect();
    if items.iter().any(|i| i.is_none()) {
        return Verdict::NotTested;
    }
    let first = items[0].unwrap();
    for (l, i) in levels.iter().zip(&items).skip(1) {
        if *i.unwrap() != *first {
            fails.push(format!("{what} of {} differs from that of {}", l.label, levels[0].label));
            return Verdict::Fail;
        }
    }
    Verdict::Pass
}

/// G3 for the levels of a triplet with their ratios, on the meshes of `mach` ([`LevelInfo::mesh_for`]).
fn gate_similarity(levels: [&LevelInfo; 3], mach: Option<f64>, r_nom: [f64; 2], r_meas: Option<[f64; 2]>, c: &GciCriteria) -> GateResult {
    let tol = c.similarity_tolerance;
    let scope = mach.filter(|_| levels.iter().any(|l| l.has_mach_meshes())).map_or(String::new(), |m| format!("M {m}: "));
    let views: Vec<(&str, &[LevelBand])> = levels.iter().map(|l| (l.label.as_str(), l.mesh_for(mach).1)).collect();
    let Some(r_meas) = r_meas else {
        return GateResult::not_tested(
            Gate::G3,
            "no_cell_counts",
            format!("{scope}the measured refinement ratio needs the cell count of every level's mesh, which is not recorded"),
        );
    };
    let mut fails: Vec<String> = Vec::new();
    let mut warnings: Vec<String> = Vec::new();
    let mut worst = 0.0f64;
    let mut worst_what = String::new();
    for i in 0..2 {
        let dev = r_meas[i] / r_nom[i] - 1.0;
        if dev.abs() > tol {
            fails.push(format!("measured ratio {:.3} differs from the nominal {:.3} by {}", r_meas[i], r_nom[i], pct(dev.abs())));
        }
        if dev.abs() > worst {
            worst = dev.abs();
            worst_what = format!("measured ratio of pair {}", i + 1);
        }
    }
    let ratio_reason = !fails.is_empty();
    let mut compared = 0usize;
    let any_bands = views.iter().all(|v| !v.1.is_empty());
    if any_bands {
        for i in 0..2 {
            let (fine, coarse) = (views[i], views[i + 1]);
            let names_f: Vec<&str> = fine.1.iter().map(|b| b.name.as_str()).collect();
            let names_c: Vec<&str> = coarse.1.iter().map(|b| b.name.as_str()).collect();
            if names_f != names_c {
                fails.push(format!("the size bands of {} ({}) and {} ({}) are not the same", fine.0, names_f.join(" "), coarse.0, names_c.join(" ")));
                continue;
            }
            for (bf, bc) in fine.1.iter().zip(coarse.1) {
                let same_edges = (bf.from_m - bc.from_m).abs() <= 1e-6 * bf.from_m.abs().max(bc.from_m.abs()).max(1e-12)
                    && match (bf.to_m, bc.to_m) {
                        (Some(a), Some(b)) => (a - b).abs() <= 1e-6 * a.abs().max(b.abs()),
                        (None, None) => true,
                        _ => false,
                    };
                if !same_edges {
                    fails.push(format!("band {} has other edges on {} and {}", bf.name, fine.0, coarse.0));
                    continue;
                }
                let (Some(mf), Some(mc)) = (bf.median_m, bc.median_m) else { continue };
                if !(mf > 0.0 && mc > 0.0) {
                    continue;
                }
                let dev = mc / mf / r_nom[i] - 1.0;
                if bf.name == LAYER_BAND {
                    if dev.abs() > tol {
                        warnings.push(format!(
                            "[IY-F542] the prism layer band (0..T) is {:+.1} % off the nominal ratio {:.3} between {} and {}: it is known not to follow size_factor exactly",
                            100.0 * dev,
                            r_nom[i],
                            fine.0,
                            coarse.0
                        ));
                    }
                    continue;
                }
                compared += 1;
                if dev.abs() > worst {
                    worst = dev.abs();
                    worst_what = format!("band {} between {} and {}", bf.name, fine.0, coarse.0);
                }
                if dev.abs() > tol {
                    fails.push(format!(
                        "the median cell size of band {} changes by {:.3} between {} and {} against the nominal ratio {:.3} ({:+.1} %)",
                        bf.name,
                        mc / mf,
                        fine.0,
                        coarse.0,
                        r_nom[i],
                        100.0 * dev
                    ));
                }
            }
        }
    }
    if !fails.is_empty() {
        let reason = if ratio_reason { "ratio_mismatch" } else { "bands_not_similar" };
        return GateResult::fail(Gate::G3, reason, format!("{scope}the levels are not geometrically similar: {}", fails.join("; "))).with_warnings(warnings);
    }
    if !any_bands || compared == 0 {
        return GateResult::not_tested(
            Gate::G3,
            "no_size_bands",
            format!("{scope}the cell size by distance from the wall is not recorded (or no band outside the prism layer holds cells), so the similarity of the meshes cannot be checked"),
        )
            .with_warnings(warnings);
    }
    GateResult::pass(
        Gate::G3,
        format!(
            "{scope}measured and nominal ratios agree and {compared} band comparisons are within {}; largest deviation {} ({worst_what})",
            pct(tol),
            pct(worst)
        ),
    )
    .with_warnings(warnings)
}

// ---------------------------------------------------------------------------------------------------------------------
// One quantity over a series of levels

/// The gates of a triplet that do not depend on the quantity (G1 to G3; G1 is added by [`assess_series`]).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct FamilyGates {
    pub g2: GateResult,
    pub g3: GateResult,
}

/// The estimate of a triplet on one refinement ratio.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct BasisResult {
    /// `nominal` or `measured`.
    pub basis: &'static str,
    pub r21: f64,
    pub r32: f64,
    pub estimate: Option<Estimate>,
    /// Why there is no estimate.
    pub error: Option<String>,
}

/// The assessment of one triplet of one quantity.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct TripletResult {
    /// Index of the finest level of the triplet.
    pub first_level: usize,
    pub values: [f64; 3],
    pub iterative: [Option<f64>; 3],
    pub nominal: BasisResult,
    pub measured: Option<BasisResult>,
    /// G1 to G7 in order.
    pub gates: Vec<GateResult>,
    /// Every gate passed (G7 may be `not_tested`).
    pub computed: bool,
    /// The reported GCI (the conservative rule of Oberkampf and Roy): the larger of the two bases, when computed.
    pub gci_fine: Option<f64>,
    /// The GCI of Celik et al. (`Fs = 1.25` with the observed order): the larger of the two bases, when the row is computed and
    /// the observed order of every basis is in `order_min` to `order_max` (else `None`: "not computed (G6)").
    pub gci_celik: Option<f64>,
    /// The observed order of every basis is in `order_min` to `order_max`, the range in which the GCI of Celik et al. is computed.
    pub celik_in_range: bool,
    /// Remarks that go with a computed GCI (for example "asymptotic range not tested").
    pub flags: Vec<String>,
    /// The warnings of all gates.
    pub warnings: Vec<String>,
}

impl TripletResult {
    pub fn gate(&self, g: Gate) -> &GateResult {
        &self.gates[g.index()]
    }

    /// The gate that decides a result that is not computed: the first gate that did not pass (G7 `not_tested` does not
    /// count). A difference below the iterative noise is reported as G5, not as G4.
    pub fn decisive_gate(&self) -> Option<&GateResult> {
        let noise = self.gate(Gate::G5).reason == "below_noise" && self.gate(Gate::G5).verdict == Verdict::Fail;
        self.gates.iter().find(|g| match g.gate {
            Gate::G7 => g.verdict == Verdict::Fail,
            Gate::G4 if noise && g.reason == "not_negligible" => false,
            _ => g.verdict != Verdict::Pass,
        })
    }

    /// `computed`, or `not computed: <gate> <what it found>`.
    pub fn status(&self) -> String {
        match self.decisive_gate() {
            None => "computed".into(),
            Some(g) => {
                let how = if g.verdict == Verdict::NotTested { " (not tested)" } else { "" };
                format!("not computed: {} {}{how}: {}", g.gate.id(), g.gate.name(), g.detail)
            }
        }
    }
}

fn sample_text(i: usize) -> String {
    format!("level {}", i + 1)
}

/// G4 for the three samples of a triplet and the differences `eps21`, `eps32` (NaN when a value is missing).
fn gate_iterative(s: [&Sample; 3], eps: [f64; 2], c: &GciCriteria) -> GateResult {
    let mut fails: Vec<String> = Vec::new();
    for (i, x) in s.iter().enumerate() {
        match &x.state {
            CaseState::Converged => {}
            CaseState::NotConverged(st) => fails.push(format!("{} is {st}, not converged", sample_text(i))),
            CaseState::NoResult(why) => fails.push(format!("{} has no result ({why})", sample_text(i))),
        }
    }
    if !fails.is_empty() {
        return GateResult::fail(Gate::G4, "not_converged", format!("every case used has to be converged: {}", fails.join("; ")));
    }
    let mut u = [0.0f64; 3];
    let mut missing: Vec<String> = Vec::new();
    for (i, x) in s.iter().enumerate() {
        match &x.iterative {
            Iterative::Known(v) if v.is_finite() && *v >= 0.0 => u[i] = *v,
            Iterative::Known(_) => missing.push(format!("{}: the iterative uncertainty is not a finite number", sample_text(i))),
            Iterative::Unavailable(why) => missing.push(format!("{}: {why}", sample_text(i))),
        }
    }
    if !missing.is_empty() {
        return GateResult::not_tested(Gate::G4, "uncertainty_unavailable", format!("the iterative uncertainty cannot be determined ({})", missing.join("; ")));
    }
    // a level may contribute at most iterative_fraction of every difference it enters
    let limit = [c.iterative_fraction * eps[0].abs(), c.iterative_fraction * eps[0].abs().min(eps[1].abs()), c.iterative_fraction * eps[1].abs()];
    for i in 0..3 {
        if !matches!(u[i].partial_cmp(&limit[i]), Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)) {
            return GateResult::fail(
                Gate::G4,
                "not_negligible",
                format!(
                    "iterative error not negligible: the uncertainty of {} is {:.3e}, above {} of the difference it enters ({:.3e})",
                    sample_text(i),
                    u[i],
                    c.iterative_fraction,
                    limit[i] / c.iterative_fraction
                ),
            );
        }
    }
    GateResult::pass(
        Gate::G4,
        format!(
            "all cases converged; iterative uncertainties {:.2e}, {:.2e}, {:.2e} against differences {:.2e}, {:.2e}",
            u[0],
            u[1],
            u[2],
            eps[0].abs(),
            eps[1].abs()
        ),
    )
}

/// G5 from the differences and, when known, the iterative uncertainties of the three levels.
fn gate_monotone(eps: [f64; 2], u: Option<[f64; 3]>) -> GateResult {
    if !eps.iter().all(|e| e.is_finite()) {
        return GateResult::fail(Gate::G5, "undefined", "a value is missing or not finite, so the differences are undefined");
    }
    if let Some(u) = u {
        let noise = [(u[0] * u[0] + u[1] * u[1]).sqrt(), (u[1] * u[1] + u[2] * u[2]).sqrt()];
        if eps[0].abs() <= noise[0] || eps[1].abs() <= noise[1] {
            return GateResult::fail(
                Gate::G5,
                "below_noise",
                format!(
                    "differences below iterative noise: |eps21| = {:.3e} (noise {:.3e}), |eps32| = {:.3e} (noise {:.3e}); the solution is not at fault, but the differences carry no information on the discretisation error",
                    eps[0].abs(),
                    noise[0],
                    eps[1].abs(),
                    noise[1]
                ),
            );
        }
    }
    if eps[0] == 0.0 || eps[1] == 0.0 {
        return GateResult::fail(Gate::G5, "no_change", "no change between two of the levels: the order is undefined");
    }
    let r = eps[0] / eps[1];
    if r < 0.0 {
        GateResult::fail(Gate::G5, "oscillatory", format!("oscillatory convergence: the differences change sign (R = eps21/eps32 = {r:.4})"))
    } else if r >= 1.0 {
        GateResult::fail(
            Gate::G5,
            "not_converging",
            format!("not converging: the finer pair changes at least as much as the coarser pair (R = eps21/eps32 = {r:.4})"),
        )
    } else {
        GateResult::pass(Gate::G5, format!("monotone convergence, R = eps21/eps32 = {r:.4}"))
    }
}

/// G6 from the estimates of the two bases.
fn gate_order(bases: &[&BasisResult], c: &GciCriteria) -> GateResult {
    let mut fails: Vec<String> = Vec::new();
    let mut warns: Vec<String> = Vec::new();
    let mut ps: Vec<String> = Vec::new();
    let mut implausible = false;
    for b in bases {
        match (&b.estimate, &b.error) {
            (Some(e), _) => {
                ps.push(format!("p = {:.3} ({})", e.p, b.basis));
                if e.p < c.order_hard_min || e.p > c.order_hard_max {
                    implausible = true;
                    fails.push(format!(
                        "observed order {:.3} ({} ratios) is outside {} to {}: noise or a sequence that is not asymptotic",
                        e.p, b.basis, c.order_hard_min, c.order_hard_max
                    ));
                } else if e.p < c.order_min || e.p > c.order_max {
                    warns.push(format!(
                        "[IY-F544] observed order {:.3} ({} ratios) is outside {} to {}; the conservative rule uses p = {:.3}, Fs = {}",
                        e.p, b.basis, c.order_min, c.order_max, e.conservative.p, e.conservative.fs
                    ));
                } else if (e.p - c.formal_order).abs() > c.order_warn_deviation {
                    warns.push(format!(
                        "[IY-F541] observed order {:.3} ({} ratios) differs from the formal order {} by more than {}",
                        e.p, b.basis, c.formal_order, c.order_warn_deviation
                    ));
                }
            }
            (None, why) => fails.push(format!("no order ({} ratios): {}", b.basis, why.as_deref().unwrap_or("undefined"))),
        }
    }
    if !fails.is_empty() {
        let reason = if bases.iter().any(|b| b.estimate.is_none()) {
            "no_order"
        } else if implausible {
            "order_implausible"
        } else {
            "order_out_of_range"
        };
        return GateResult::fail(Gate::G6, reason, fails.join("; ")).with_warnings(warns);
    }
    GateResult::pass(Gate::G6, ps.join(", ")).with_warnings(warns)
}

fn basis_of(name: &'static str, f: [f64; 3], r: [f64; 2], c: &GciCriteria) -> BasisResult {
    match estimate(f, r[0], r[1], c) {
        Ok(e) => BasisResult { basis: name, r21: r[0], r32: r[1], estimate: Some(e), error: None },
        Err(e) => BasisResult { basis: name, r21: r[0], r32: r[1], estimate: None, error: Some(e.to_string()) },
    }
}

/// G7 of the triplet `k`: its order and GCI against those of its neighbours (`bases[k]` are its estimates).
fn gate_asymptotic(k: usize, nominal: &[BasisResult], measured: Option<&[BasisResult]>, c: &GciCriteria) -> GateResult {
    let n = nominal.len();
    // `n` triplets are `n + 2` levels; one triplet has no neighbour to compare with
    if n < 2 || n + 2 < c.asymptotic_levels {
        return GateResult::not_tested(
            Gate::G7,
            "too_few_levels",
            format!("the asymptotic range needs at least {} levels; with 3 the ratio GCI_32/(r21^p GCI_21) is 1 by construction", c.asymptotic_levels),
        );
    }
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    if k >= 1 {
        pairs.push((k - 1, k));
    }
    if k + 1 < n {
        pairs.push((k, k + 1));
    }
    if nominal[k].estimate.is_none() || measured.is_some_and(|m| m[k].estimate.is_none()) {
        return GateResult::not_tested(Gate::G7, "no_order", "the triplet has no order to compare");
    }
    let mut fails: Vec<String> = Vec::new();
    let mut notes: Vec<String> = Vec::new();
    let sets: Vec<(&str, &[BasisResult])> = std::iter::once(("nominal", nominal)).chain(measured.map(|m| ("measured", m))).collect();
    for (name, set) in sets {
        for &(a, b) in &pairs {
            let (Some(ea), Some(eb)) = (set[a].estimate.as_ref(), set[b].estimate.as_ref()) else {
                let nb = if a == k { b } else { a };
                fails.push(format!("the neighbouring triplet L{}-L{} has no order ({name} ratios)", nb + 1, nb + 3));
                continue;
            };
            let dev = (eb.p - ea.p).abs() / ea.p;
            // GCI of the fine pair of the coarser triplet against that of the finer triplet, scaled by (h_{a+1}/h_a)^p of the finer one
            let ratio = eb.gci_fine / (ea.r21.powf(ea.p) * ea.gci_fine);
            notes.push(format!(
                "{name}: p(L{}-L{}) = {:.3}, p(L{}-L{}) = {:.3} (difference {}), GCI ratio {:.3}",
                a + 1,
                a + 3,
                ea.p,
                b + 1,
                b + 3,
                eb.p,
                pct(dev),
                ratio
            ));
            if !matches!(dev.partial_cmp(&c.asymptotic_order_agreement), Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal)) {
                fails.push(format!(
                    "the observed order changes from {:.3} (L{}-L{}) to {:.3} (L{}-L{}), more than {} ({name} ratios)",
                    ea.p,
                    a + 1,
                    a + 3,
                    eb.p,
                    b + 1,
                    b + 3,
                    pct(c.asymptotic_order_agreement)
                ));
            }
            if !(ratio >= c.asymptotic_ratio_min && ratio <= c.asymptotic_ratio_max) {
                fails.push(format!("GCI_32/(r21^p GCI_21) = {ratio:.3} is outside {} to {} ({name} ratios)", c.asymptotic_ratio_min, c.asymptotic_ratio_max));
            }
        }
    }
    if fails.is_empty() {
        GateResult::pass(Gate::G7, notes.join("; "))
    } else {
        GateResult::fail(Gate::G7, "not_asymptotic", format!("outside the asymptotic range: {}", fails.join("; ")))
    }
}

/// Assesses one quantity over a series of `n` levels (finest first): one [`TripletResult`] for each consecutive triplet.
/// `family[k]` holds G2 and G3 of triplet `k`.
pub fn assess_series(samples: &[Sample], ratios: &Ratios, family: &[FamilyGates], c: &GciCriteria) -> Vec<TripletResult> {
    let n = samples.len();
    if n < 3 {
        return Vec::new();
    }
    let t = n - 2;
    let triple = |k: usize| [samples[k].value, samples[k + 1].value, samples[k + 2].value];
    let nominal: Vec<BasisResult> = (0..t).map(|k| basis_of("nominal", triple(k), [ratios.nominal[k], ratios.nominal[k + 1]], c)).collect();
    let measured: Option<Vec<BasisResult>> = ratios.measured.as_ref().map(|m| (0..t).map(|k| basis_of("measured", triple(k), [m[k], m[k + 1]], c)).collect());
    let mut out = Vec::with_capacity(t);
    for k in 0..t {
        let s = [&samples[k], &samples[k + 1], &samples[k + 2]];
        let v = triple(k);
        let eps = [v[1] - v[0], v[2] - v[1]];
        let u: Option<[f64; 3]> = match (&s[0].iterative, &s[1].iterative, &s[2].iterative) {
            (Iterative::Known(a), Iterative::Known(b), Iterative::Known(c)) if a.is_finite() && b.is_finite() && c.is_finite() => Some([*a, *b, *c]),
            _ => None,
        };
        let r_meas = ratios.measured.as_ref().map(|m| [m[k], m[k + 1]]);
        let g1 = gate_levels([ratios.nominal[k], ratios.nominal[k + 1]], r_meas, c);
        let g4 = gate_iterative(s, eps, c);
        let g5 = gate_monotone(eps, u);
        let mut bases: Vec<&BasisResult> = vec![&nominal[k]];
        if let Some(m) = &measured {
            bases.push(&m[k]);
        }
        let g6 = if g5.passed() {
            gate_order(&bases, c)
        } else {
            GateResult::not_tested(Gate::G6, "needs_monotone", "the order is only estimated for a monotone sequence (G5)")
        };
        let g7 = gate_asymptotic(k, &nominal, measured.as_deref(), c);
        let gates = vec![g1, family[k].g2.clone(), family[k].g3.clone(), g4, g5, g6, g7];
        let computed = gates.iter().all(|g| g.passed() || (g.gate == Gate::G7 && g.verdict == Verdict::NotTested));
        let larger = |get: &dyn Fn(&Estimate) -> f64| {
            computed
                .then(|| {
                    let a = nominal[k].estimate.as_ref().map(get);
                    let b = measured.as_ref().and_then(|m| m[k].estimate.as_ref().map(get));
                    match (a, b) {
                        (Some(a), Some(b)) => Some(a.max(b)),
                        (a, b) => a.or(b),
                    }
                })
                .flatten()
        };
        let gci_fine = larger(&|e| e.conservative.gci_fine);
        let in_range = |b: &BasisResult| b.estimate.as_ref().is_some_and(|e| e.p >= c.order_min && e.p <= c.order_max);
        let celik_in_range = in_range(&nominal[k]) && measured.as_ref().is_none_or(|m| in_range(&m[k]));
        let gci_celik = if celik_in_range { larger(&|e| e.gci_fine) } else { None };
        let mut flags = Vec::new();
        let mut warnings: Vec<String> = gates.iter().flat_map(|g| g.warnings.iter().cloned()).collect();
        // a flag, not a gate: the row stays computed
        if let Some(g) = gci_fine.filter(|g| *g > c.gci_unresolved) {
            flags.push(UNRESOLVED_FLAG.to_string());
            warnings.push(format!(
                "[IY-F545] the reported GCI is {:.0} % of |f1|: the discretisation uncertainty exceeds the value itself, so this family does not establish even the sign of the quantity; refine further or treat the quantity as unresolved",
                100.0 * g
            ));
        }
        if computed && gates[Gate::G7.index()].verdict == Verdict::NotTested {
            flags.push("asymptotic range not tested".to_string());
            warnings.push(format!(
                "[IY-F543] asymptotic range not tested: the series has fewer than {} levels, so the GCI rests on the assumption that the levels are in the asymptotic range",
                c.asymptotic_levels
            ));
        }
        let iterative = [0, 1, 2].map(|i| if let Iterative::Known(x) = &s[i].iterative { Some(*x) } else { None });
        out.push(TripletResult {
            first_level: k,
            values: v,
            iterative,
            nominal: nominal[k].clone(),
            measured: measured.as_ref().map(|m| m[k].clone()),
            gates,
            computed,
            gci_fine,
            gci_celik,
            celik_in_range,
            flags,
            warnings,
        });
    }
    out
}

// ---------------------------------------------------------------------------------------------------------------------
// A study: the levels and the quantities

/// Identifies a quantity of a case (or, without `alpha_deg`, of a Mach number).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct QuantityKey {
    /// `cn`, `ca_cfd`, `nose_moment`, `xcp`, ...
    pub quantity: String,
    pub mach: f64,
    pub alpha_deg: Option<f64>,
    pub beta_deg: f64,
    pub roll_hat: f64,
}

impl QuantityKey {
    /// `M 1.832 alpha 2 deg` and the sideslip and roll when they are not zero.
    pub fn case_label(&self) -> String {
        let mut s = format!("M {}", self.mach);
        if let Some(a) = self.alpha_deg {
            s += &format!(" alpha {a} deg");
        }
        if self.beta_deg != 0.0 {
            s += &format!(" beta {} deg", self.beta_deg);
        }
        if self.roll_hat != 0.0 {
            s += &format!(" roll {}", self.roll_hat);
        }
        s
    }
}

/// A quantity with its samples, one per level in the order of the levels given to [`assess_study`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct QuantityInput {
    pub key: QuantityKey,
    pub samples: Vec<Sample>,
}

/// The G1 to G3 results of one triplet of levels (the same for every quantity of the mesh).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct TripletFamily {
    /// The Mach number whose mesh the measured ratio and the size bands come from (`None`: the single mesh of the run).
    pub mach: Option<f64>,
    pub first_level: usize,
    pub labels: [String; 3],
    pub size_factors: [f64; 3],
    pub gates: Vec<GateResult>,
}

/// One row of the result: a quantity and a triplet.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Row {
    pub key: QuantityKey,
    pub triplet: TripletResult,
    pub labels: [String; 3],
    pub size_factors: [f64; 3],
}

/// The ratios and the gates of the levels for one mesh: the single mesh of the run, or the mesh of one Mach number.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct MeshAssessment {
    pub mach: Option<f64>,
    pub ratios: Ratios,
    /// G1 to G3 of every consecutive triplet of levels.
    pub families: Vec<TripletFamily>,
}

/// The result of [`assess_study`].
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Assessment {
    pub criteria: GciCriteria,
    /// The levels, finest first.
    pub levels: Vec<LevelInfo>,
    /// G1 of the whole series (at least 3 distinct levels).
    pub levels_gate: GateResult,
    /// One entry for the single mesh of the runs, or one per Mach number when the runs have one mesh per Mach number.
    pub meshes: Vec<MeshAssessment>,
    pub rows: Vec<Row>,
    /// The least-squares estimate of every quantity over all levels, in the order of the quantities.
    pub least_squares: Vec<LsQuantity>,
}

impl Assessment {
    /// The least-squares estimate of a quantity.
    pub fn least_squares_of(&self, key: &QuantityKey) -> Option<&LsQuantity> {
        self.least_squares.iter().find(|l| l.key == *key)
    }

    /// Quantities with an uncertainty from either estimator (the GCI of the finest triplet or the least-squares estimate), and
    /// the number of quantities.
    pub fn counts_either(&self) -> (usize, usize) {
        let ok = self.least_squares.iter().filter(|l| l.computed || self.finest_rows().any(|r| r.key == l.key && r.triplet.computed)).count();
        (ok, self.least_squares.len())
    }

    /// Quantities whose least-squares estimate is computed.
    pub fn counts_least_squares(&self) -> usize {
        self.least_squares.iter().filter(|l| l.computed).count()
    }

    /// Every quantity has an uncertainty from either estimator (the exit status of `cfd-gci`).
    pub fn complete(&self) -> bool {
        let (ok, all) = self.counts_either();
        ok == all && self.levels_gate.passed()
    }

    /// The uncertainty of the finest level to take, by the precedence of the two estimators: where both are computed, the
    /// larger of the reported GCI and the least-squares uncertainty; otherwise the one that is computed.
    pub fn preferred(&self, key: &QuantityKey) -> Option<Preferred> {
        let gci = self.finest_rows().find(|r| r.key == *key).and_then(|r| {
            let t = &r.triplet;
            let g = t.gci_fine?;
            // the safety factor of the basis whose GCI is reported (the larger of the two)
            let fs = std::iter::once(&t.nominal)
                .chain(t.measured.as_ref())
                .filter_map(|b| b.estimate.as_ref())
                .max_by(|a, b| a.conservative.gci_fine.total_cmp(&b.conservative.gci_fine))
                .map_or(f64::NAN, |e| e.conservative.fs);
            Some(Preferred { source: PreferredSource::Gci, fraction: Some(g), abs: g * t.values[0].abs(), fs, poor_fit: false, poor_fit_factor: None })
        });
        let ls = self.least_squares_of(key).filter(|l| l.computed).and_then(|l| l.estimate.as_ref()).map(|e| Preferred {
            source: PreferredSource::LeastSquares,
            fraction: e.u_fine_relative(),
            abs: e.u_fine(),
            fs: e.fs,
            poor_fit: !e.good_fit,
            poor_fit_factor: e.poor_fit_factor,
        });
        match (gci, ls) {
            (Some(g), Some(l)) => Some(if l.abs > g.abs { l } else { g }),
            (g, l) => g.or(l),
        }
    }
    /// The rows of the finest triplet: one per quantity.
    pub fn finest_rows(&self) -> impl Iterator<Item = &Row> {
        self.rows.iter().filter(|r| r.triplet.first_level == 0)
    }

    /// Quantities whose finest triplet is computed, and the number of quantities.
    pub fn counts(&self) -> (usize, usize) {
        let all = self.finest_rows().count();
        (self.finest_rows().filter(|r| r.triplet.computed).count(), all)
    }

    pub fn all_computed(&self) -> bool {
        let (ok, all) = self.counts();
        ok == all && self.levels_gate.passed()
    }
}

/// The ratios and the gates of the levels (G1 to G3 of every consecutive triplet) for the mesh of `mach`.
fn mesh_assessment(sorted: &[LevelInfo], mach: Option<f64>, c: &GciCriteria) -> (MeshAssessment, Vec<FamilyGates>) {
    let ratios = pair_ratios(sorted, mach);
    let t = sorted.len().saturating_sub(2);
    let mut families = Vec::with_capacity(t);
    let mut fam_gates = Vec::with_capacity(t);
    for k in 0..t {
        let three = [&sorted[k], &sorted[k + 1], &sorted[k + 2]];
        let r_nom = [ratios.nominal[k], ratios.nominal[k + 1]];
        let r_meas = ratios.measured.as_ref().map(|m| [m[k], m[k + 1]]);
        let g1 = gate_levels(r_nom, r_meas, c);
        let g2 = gate_same_problem(&three, mach);
        let g3 = gate_similarity(three, mach, r_nom, r_meas, c);
        families.push(TripletFamily {
            mach,
            first_level: k,
            labels: [three[0].label.clone(), three[1].label.clone(), three[2].label.clone()],
            size_factors: [three[0].size_factor, three[1].size_factor, three[2].size_factor],
            gates: vec![g1, g2.clone(), g3.clone()],
        });
        fam_gates.push(FamilyGates { g2, g3 });
    }
    (MeshAssessment { mach, ratios, families }, fam_gates)
}

/// Assesses the quantities over the levels. The levels may come in any order: they are sorted by `size_factor`, finest
/// (smallest factor) first, and the samples of every quantity follow (`samples[i]` belongs to `levels[i]` of the argument).
pub fn assess_study(levels: Vec<LevelInfo>, quantities: Vec<QuantityInput>, c: &GciCriteria) -> Assessment {
    let mut order: Vec<usize> = (0..levels.len()).collect();
    order.sort_by(|&a, &b| levels[a].size_factor.total_cmp(&levels[b].size_factor));
    let sorted: Vec<LevelInfo> = order.iter().map(|&i| levels[i].clone()).collect();
    // G1 of the series
    let distinct = {
        let mut v: Vec<f64> = sorted.iter().map(|l| l.size_factor).collect();
        v.dedup_by(|a, b| (*a - *b).abs() <= 1e-9 * a.abs().max(b.abs()));
        v.len()
    };
    let levels_gate = if sorted.len() < c.min_levels || distinct < c.min_levels {
        GateResult::fail(
            Gate::G1,
            "too_few_levels",
            format!("a GCI needs at least {} levels with distinct size_factor, got {} levels with {} distinct values", c.min_levels, sorted.len(), distinct),
        )
    } else {
        GateResult::pass(Gate::G1, format!("{} levels with distinct size_factor", sorted.len()))
    };
    // The gates of the levels depend on the mesh: the single mesh of the run, or the mesh of the Mach number of a quantity.
    let per_mach = sorted.iter().any(|l| l.has_mach_meshes());
    let key_of = |mach: Option<f64>| mach.filter(|_| per_mach).map(|m| (m * 1e6).round() as i64);
    let mut meshes: BTreeMap<Option<i64>, (MeshAssessment, Vec<FamilyGates>)> = BTreeMap::new();
    if quantities.is_empty() {
        match sorted.first() {
            Some(first) if per_mach => {
                for m in &first.mach_meshes {
                    meshes.entry(key_of(Some(m.mach))).or_insert_with(|| mesh_assessment(&sorted, Some(m.mach), c));
                }
            }
            _ => {
                meshes.entry(None).or_insert_with(|| mesh_assessment(&sorted, None, c));
            }
        }
    }
    let mut rows = Vec::new();
    let mut least_squares = Vec::new();
    for q in quantities {
        let mach = per_mach.then_some(q.key.mach);
        let (m, fam_gates) = meshes.entry(key_of(mach)).or_insert_with(|| mesh_assessment(&sorted, mach, c));
        let samples: Vec<Sample> = order.iter().map(|&i| q.samples[i].clone()).collect();
        for tr in assess_series(&samples, &m.ratios, fam_gates, c) {
            let k = tr.first_level;
            rows.push(Row { key: q.key.clone(), triplet: tr, labels: m.families[k].labels.clone(), size_factors: m.families[k].size_factors });
        }
        least_squares.push(assess_least_squares(q.key.clone(), &samples, &sorted, &levels_gate, m, c));
    }
    Assessment { criteria: c.clone(), levels: sorted, levels_gate, meshes: meshes.into_values().map(|(m, _)| m).collect(), rows, least_squares }
}

// ---------------------------------------------------------------------------------------------------------------------
// The least-squares estimate (Eça and Hoekstra 2014)
//
// L. Eça and M. Hoekstra, "A procedure for the estimation of the numerical uncertainty of CFD calculations based on grid
// refinement studies", J. Comput. Phys. 262 (2014) 104-130, doi:10.1016/j.jcp.2014.01.006 (the DOI printed on the paper; read
// from the authors' copy on the MARIN publication page). Equation and appendix numbers below are the paper's.

/// The thresholds of the least-squares estimate. The orders and the safety factors are those of the paper (section 2.4.1,
/// section 3, Appendix A); the search range of the order and the iterative fraction are choices of this implementation.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LsCriteria {
    /// Levels needed (the paper: at least 4, so that the three-parameter fits have a residual).
    pub min_levels: usize,
    /// The power-law fit gives the error estimate when its order is in `order_min` to `order_max` (Appendix A, step 1:
    /// `0.5 <= p <= 2` for a second-order method).
    pub order_min: f64,
    pub order_max: f64,
    /// The safety factor is `safety_factor` when `order_min <= p < reliable_order_max` and the fit is good (`sigma < Delta`;
    /// Appendix A, step 3: 2.1, a tolerance on 2 for the safety factor only, footnote 4).
    pub reliable_order_max: f64,
    /// 1.25 (Appendix A, step 3).
    pub safety_factor: f64,
    /// 3: the safety factor otherwise, and the factor of `sigma / Delta` for a poor fit (Eq. (21)).
    pub safety_factor_poor: f64,
    /// Implementation choice: the order of the power-law fit is searched in `-order_search_max .. order_search_max`; a minimum on
    /// the outer edge of that range counts as an order that cannot be established.
    pub order_search_max: f64,
    /// Implementation choice (gate G4 of the estimate): the iterative uncertainty of every level may be at most this fraction of
    /// the data range parameter `Delta`.
    pub iterative_fraction: f64,
}

impl Default for LsCriteria {
    fn default() -> Self {
        Self {
            min_levels: 4,
            order_min: 0.5,
            order_max: 2.0,
            reliable_order_max: 2.1,
            safety_factor: 1.25,
            safety_factor_poor: 3.0,
            order_search_max: 10.0,
            iterative_fraction: 0.1,
        }
    }
}

impl LsCriteria {
    /// The levels the estimate needs: `min_levels`, and never fewer than 4 (with three levels the three-parameter fits pass
    /// through the data and have no standard deviation).
    pub fn levels_needed(&self) -> usize {
        self.min_levels.max(4)
    }
}

/// The error expansions of the paper, Eqs. (1), (5), (6), (7).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum LsKind {
    /// `phi_0 + alpha h^p`, three unknowns (Eq. (1)).
    PowerLaw,
    /// `phi_0 + alpha h` (Eq. (5)).
    FirstOrder,
    /// `phi_0 + alpha h^2` (Eq. (6)).
    SecondOrder,
    /// `phi_0 + alpha_1 h + alpha_2 h^2` (Eq. (7)).
    FirstAndSecondOrder,
}

impl LsKind {
    pub fn name(self) -> &'static str {
        match self {
            LsKind::PowerLaw => "power_law",
            LsKind::FirstOrder => "first_order",
            LsKind::SecondOrder => "second_order",
            LsKind::FirstAndSecondOrder => "first_and_second_order",
        }
    }

    /// The number of unknowns, which the standard deviation of the fit subtracts from the number of levels (Appendix B).
    fn unknowns(self) -> usize {
        match self {
            LsKind::PowerLaw | LsKind::FirstAndSecondOrder => 3,
            LsKind::FirstOrder | LsKind::SecondOrder => 2,
        }
    }
}

/// One least-squares fit of the values against the relative cell size `h` (`h = 1` on the finest level).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct LsFit {
    pub kind: LsKind,
    /// The weighted form (Eqs. (12) to (15), weights `w_i` proportional to `1 / h_i`).
    pub weighted: bool,
    /// The estimate of the exact value.
    pub phi0: f64,
    /// `alpha`, or `alpha_1` of the two-term fit.
    pub alpha: f64,
    /// `alpha_2` of the two-term fit, else 0.
    pub alpha2: f64,
    /// The exponent: the fitted order of the power law, 1 or 2 for the single terms; `None` for the two-term fit.
    pub p: Option<f64>,
    /// Standard deviation of the fit (Appendix B), in the units of the values.
    pub sigma: f64,
    /// Power law only: the minimum of the sum of squares lies on the edge of the orders searched (the outer end of the scan, or
    /// next to an order whose fit cannot be solved).
    pub at_bound: bool,
}

impl LsFit {
    /// `power_law`, `first_order_weighted`, ...
    pub fn name(&self) -> String {
        if self.weighted {
            format!("{}_weighted", self.kind.name())
        } else {
            self.kind.name().to_string()
        }
    }

    /// The error estimate `delta(h)` of the fit: the fitted value minus `phi_0`.
    pub fn delta(&self, h: f64) -> f64 {
        match self.kind {
            LsKind::PowerLaw => self.alpha * h.powf(self.p.unwrap_or(f64::NAN)),
            LsKind::FirstOrder => self.alpha * h,
            LsKind::SecondOrder => self.alpha * h * h,
            LsKind::FirstAndSecondOrder => self.alpha * h + self.alpha2 * h * h,
        }
    }

    /// The fitted value at `h`.
    pub fn value(&self, h: f64) -> f64 {
        self.phi0 + self.delta(h)
    }
}

/// Which error estimate the procedure used (section 2.4, Appendix A step 1).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum LsBranch {
    /// A power-law fit has an order of 0.5 to 2: its error estimate.
    PowerLaw,
    /// The order is above 2: the best of the four fits of `h` and `h^2`.
    OrderAbove,
    /// The order is below 0.5: the best of those four and the two two-term fits.
    OrderBelow,
    /// No power-law fit has a positive order that can be established (anomalous behaviour, oscillation included): the best of
    /// the six fits.
    Anomalous,
}

impl LsBranch {
    pub fn name(self) -> &'static str {
        match self {
            LsBranch::PowerLaw => "power_law",
            LsBranch::OrderAbove => "order_above_range",
            LsBranch::OrderBelow => "order_below_range",
            LsBranch::Anomalous => "anomalous",
        }
    }
}

/// The least-squares estimate of one quantity.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LsEstimate {
    /// The cell size of every level relative to the finest one, finest first.
    pub h: Vec<f64>,
    pub values: Vec<f64>,
    /// The power-law fits, unweighted then weighted (a fit whose equations are singular is left out).
    pub power_law: Vec<LsFit>,
    pub branch: LsBranch,
    /// The observed order on which the branch and the safety factor rest; `None` for anomalous behaviour.
    pub p: Option<f64>,
    /// The fits the procedure chose from (the one with the smallest standard deviation is `selected`).
    pub candidates: Vec<LsFit>,
    pub selected: LsFit,
    /// The data range parameter `Delta = (phi_max - phi_min) / (n_g - 1)` (Eq. (19)).
    pub data_range: f64,
    /// `sigma < Delta` (Eq. (20)); otherwise Eq. (21).
    pub good_fit: bool,
    /// The safety factor (Appendix A, step 3).
    pub fs: f64,
    /// The factor `3 sigma / Delta` of a poor fit (Eq. (21)), else `None`.
    pub poor_fit_factor: Option<f64>,
    /// The uncertainty `U(phi_i)` of every level, in the units of the values (Eqs. (20), (21)).
    pub u: Vec<f64>,
}

impl LsEstimate {
    /// The uncertainty of the finest level, in the units of the value.
    pub fn u_fine(&self) -> f64 {
        self.u[0]
    }

    /// The uncertainty of the finest level as a fraction of `|phi_1|`; `None` when `phi_1 = 0`, where the relative form is not
    /// defined (as for the GCI, whose relative differences need `f1 != 0`). The absolute uncertainty stands.
    pub fn u_fine_relative(&self) -> Option<f64> {
        (self.values[0] != 0.0).then(|| self.u[0] / self.values[0].abs())
    }
}

/// The flag of a least-squares estimate whose finest value is zero: the uncertainty has no relative form.
pub const LS_ZERO_VALUE_FLAG: &str = "f1 is 0: no relative uncertainty";
/// The flag of a least-squares uncertainty above `GciCriteria::gci_unresolved` of `|f1|` (`IY-F545`).
pub const LS_UNRESOLVED_FLAG: &str = "U above 100 % of f1: not resolved";
/// The flag of a poor fit, `sigma >= Delta` (`IY-F546`).
pub const LS_POOR_FIT_FLAG: &str = "poor fit: sigma >= Delta";

/// Why there is no least-squares estimate.
#[derive(Debug, Clone, PartialEq)]
pub enum LsError {
    /// Fewer levels than the estimate needs (levels, needed).
    TooFewLevels(usize, usize),
    /// A value is not finite.
    Value,
    /// A cell size is not finite and positive, or the sizes do not grow from the finest level on.
    CellSize,
    /// All values are equal: the data range parameter is zero.
    NoChange,
    /// No fit could be solved.
    NoFit,
}

impl std::fmt::Display for LsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            LsError::TooFewLevels(n, need) => write!(f, "the least-squares estimate needs at least {need} levels, got {n}"),
            LsError::Value => write!(f, "a value is not finite"),
            LsError::CellSize => write!(f, "the cell sizes are not finite, positive and growing from the finest level on"),
            LsError::NoChange => write!(f, "all values are equal: the data range is zero"),
            LsError::NoFit => write!(f, "no fit could be solved"),
        }
    }
}

/// Step of the scan of the order of the power-law fit.
const LS_ORDER_STEP: f64 = 0.01;
/// Orders closer to zero than this are not used: `h^p` is then nearly the constant column.
const LS_ORDER_EPS: f64 = 1e-4;
/// The order of the power-law fit is found to about 1e-12 (an exact power law) or 1e-8 (scattered data): an order within this
/// relative distance of a bound of `order_min ..= order_max` counts as inside (a fitted 2.0000000001 is the order 2).
const LS_ORDER_TOL: f64 = 1e-7;

/// The weights of Appendix B.1, normalised to sum 1 in both forms (the closed forms of Appendix B hold for `sum w_i = 1`; the
/// minimiser of the unweighted sums of squares does not change with a common factor): `1 / n_g`, or `(1 / h_i) / sum(1 / h_j)`.
fn ls_weights(h: &[f64], weighted: bool) -> Vec<f64> {
    if weighted {
        let s: f64 = h.iter().map(|x| 1.0 / x).sum();
        h.iter().map(|x| (1.0 / x) / s).collect()
    } else {
        vec![1.0 / h.len() as f64; h.len()]
    }
}

/// Weighted linear least squares of `phi` on the columns `cols`: the normal equations of Appendix B (B.3 to B.5), solved by
/// Gaussian elimination with partial pivoting. `None` when the system is singular.
fn ls_linear(phi: &[f64], cols: &[Vec<f64>], w: &[f64]) -> Option<Vec<f64>> {
    let k = cols.len();
    let n = phi.len();
    let mut a = vec![vec![0.0f64; k + 1]; k];
    for r in 0..k {
        for c in 0..k {
            a[r][c] = (0..n).map(|i| w[i] * cols[r][i] * cols[c][i]).sum();
        }
        a[r][k] = (0..n).map(|i| w[i] * cols[r][i] * phi[i]).sum();
    }
    let scale = a.iter().flat_map(|r| r[..k].iter()).fold(0.0f64, |m, v| m.max(v.abs()));
    for col in 0..k {
        let piv = (col..k).max_by(|&x, &y| a[x][col].abs().total_cmp(&a[y][col].abs()))?;
        // a pivot that is not above the noise of the largest entry (or not a number) is a singular system
        if a[piv][col].abs().partial_cmp(&(1e-14 * scale)) != Some(std::cmp::Ordering::Greater) {
            return None;
        }
        a.swap(col, piv);
        let pivot_row = a[col].clone();
        for row in a.iter_mut().skip(col + 1) {
            let f = row[col] / pivot_row[col];
            for (x, p) in row.iter_mut().zip(&pivot_row).skip(col) {
                *x -= f * p;
            }
        }
    }
    let mut x = vec![0.0f64; k];
    for r in (0..k).rev() {
        let s: f64 = (r + 1..k).map(|c| a[r][c] * x[c]).sum();
        x[r] = (a[r][k] - s) / a[r][r];
    }
    x.iter().all(|v| v.is_finite()).then_some(x)
}

/// The standard deviation of a fit (Appendix B): `sqrt(sum n w_i (phi_i - fit_i)^2 / (n_g - unknowns))` with `n w_i = n_g w_i`
/// (1 in the unweighted form).
fn ls_sigma(fit: &LsFit, h: &[f64], phi: &[f64], w: &[f64]) -> f64 {
    let n = h.len();
    let ss: f64 = (0..n).map(|i| n as f64 * w[i] * (phi[i] - fit.value(h[i])).powi(2)).sum();
    (ss / (n - fit.kind.unknowns()) as f64).sqrt()
}

/// A fit with fixed exponents (Eqs. (9) to (11), (13) to (15)).
fn ls_fixed_fit(kind: LsKind, weighted: bool, h: &[f64], phi: &[f64]) -> Option<LsFit> {
    let w = ls_weights(h, weighted);
    let ones = vec![1.0; h.len()];
    let lin: Vec<f64> = h.to_vec();
    let sq: Vec<f64> = h.iter().map(|x| x * x).collect();
    let (cols, p) = match kind {
        LsKind::FirstOrder => (vec![ones, lin], Some(1.0)),
        LsKind::SecondOrder => (vec![ones, sq], Some(2.0)),
        LsKind::FirstAndSecondOrder => (vec![ones, lin, sq], None),
        LsKind::PowerLaw => return None,
    };
    let x = ls_linear(phi, &cols, &w)?;
    let mut fit = LsFit { kind, weighted, phi0: x[0], alpha: x[1], alpha2: x.get(2).copied().unwrap_or(0.0), p, sigma: 0.0, at_bound: false };
    fit.sigma = ls_sigma(&fit, h, phi, &w);
    Some(fit)
}

/// `phi_0`, `alpha` and the weighted sum of squares `S(p)` of the power law at a fixed order: the closed form of Appendix B.2
/// (`sum w = 1`) in its centred form, `alpha = cov_w(phi, h^p) / var_w(h^p)`, `phi_0 = mean_w(phi) - alpha mean_w(h^p)`, with
/// `h^p` divided by its largest value so that the column stays in (0, 1] for every order searched (a wide range of `h` at a
/// high order would otherwise lose the constant column against `h^{2p}`).
fn ls_power_at(h: &[f64], phi: &[f64], w: &[f64], p: f64) -> Option<(f64, f64, f64)> {
    let raw: Vec<f64> = h.iter().map(|x| x.powf(p)).collect();
    let scale = raw.iter().copied().fold(0.0f64, f64::max);
    if !(scale.is_finite() && scale > 0.0) {
        return None;
    }
    let x: Vec<f64> = raw.iter().map(|v| v / scale).collect();
    let n = h.len();
    let (mx, mphi) = ((0..n).map(|i| w[i] * x[i]).sum::<f64>(), (0..n).map(|i| w[i] * phi[i]).sum::<f64>());
    let var: f64 = (0..n).map(|i| w[i] * (x[i] - mx).powi(2)).sum();
    let cov: f64 = (0..n).map(|i| w[i] * (x[i] - mx) * (phi[i] - mphi)).sum();
    if !(var > 0.0 && var.is_finite()) {
        return None;
    }
    let a = cov / var;
    let phi0 = mphi - a * mx;
    let s: f64 = (0..n).map(|i| w[i] * (phi[i] - phi0 - a * x[i]).powi(2)).sum();
    let alpha = a / scale;
    (phi0.is_finite() && alpha.is_finite() && s.is_finite()).then_some((phi0, alpha, s))
}

/// The power-law fit (Eqs. (8), (12)). For a fixed order `phi_0` and `alpha` are linear; the order minimises the sum of squares
/// left. Implementation: a scan of the orders `±(0.005, 0.015, ...)` up to `order_search_max` finds the global minimum; between
/// the neighbours of the best point of the scan the root of `dS/dp` (the third equation of Appendix B.2 times `-2 alpha`) is found
/// by bisection, or, without a sign change, the minimum by golden-section search.
fn ls_power_fit(weighted: bool, h: &[f64], phi: &[f64], c: &LsCriteria) -> Option<LsFit> {
    let w = ls_weights(h, weighted);
    let side = ((c.order_search_max / LS_ORDER_STEP).round() as usize).max(2);
    let grid: Vec<f64> = (0..side).rev().map(|j| -LS_ORDER_STEP * (j as f64 + 0.5)).chain((0..side).map(|j| LS_ORDER_STEP * (j as f64 + 0.5))).collect();
    let s_of = |p: f64| ls_power_at(h, phi, &w, p).map_or(f64::INFINITY, |r| if r.2.is_finite() { r.2 } else { f64::INFINITY });
    let scan: Vec<f64> = grid.iter().map(|&p| s_of(p)).collect();
    let best = (0..grid.len()).filter(|&j| scan[j].is_finite()).min_by(|&a, &b| scan[a].total_cmp(&scan[b]))?;
    // the edge of the search: the outer end of the scan, or a point next to an order whose fit could not be solved (the search
    // stops there short of the end)
    let next_to_unsolved = (best > 0 && !scan[best - 1].is_finite()) || (best + 1 < grid.len() && !scan[best + 1].is_finite());
    let at_bound = best == 0 || best == grid.len() - 1 || next_to_unsolved;
    let pb = grid[best];
    let (mut lo, mut hi) = (if best > 0 { grid[best - 1] } else { pb }, if best + 1 < grid.len() { grid[best + 1] } else { pb });
    // the bracket stays on the side of zero of the best point
    if pb > 0.0 {
        lo = lo.max(LS_ORDER_EPS);
    } else {
        hi = hi.min(-LS_ORDER_EPS);
    }
    // dS/dp with phi_0 and alpha at their optimum for p: -2 alpha sum w_i r_i h_i^p ln h_i (the third equation of Appendix B.2
    // is the sum)
    let d_of = |p: f64| {
        ls_power_at(h, phi, &w, p).map_or(f64::NAN, |(phi0, alpha, _)| {
            -2.0 * alpha * (0..h.len()).map(|i| w[i] * (phi[i] - phi0 - alpha * h[i].powf(p)) * h[i].powf(p) * h[i].ln()).sum::<f64>()
        })
    };
    let (dlo, dhi) = (d_of(lo), d_of(hi));
    let refined = if dlo < 0.0 && dhi > 0.0 {
        // a minimum inside the bracket: the root of dS/dp by bisection
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if mid <= lo || mid >= hi {
                break;
            }
            let d = d_of(mid);
            if d.is_nan() {
                break;
            }
            if d < 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    } else {
        // no sign change (a minimum on the edge, or a flat sum): golden-section search on S
        let g = (5f64.sqrt() - 1.0) / 2.0;
        let (mut x1, mut x2) = (hi - g * (hi - lo), lo + g * (hi - lo));
        let (mut f1, mut f2) = (s_of(x1), s_of(x2));
        for _ in 0..200 {
            if hi - lo <= 1e-13 * (1.0 + lo.abs().max(hi.abs())) {
                break;
            }
            if f1 <= f2 {
                hi = x2;
                x2 = x1;
                f2 = f1;
                x1 = hi - g * (hi - lo);
                f1 = s_of(x1);
            } else {
                lo = x1;
                x1 = x2;
                f1 = f2;
                x2 = lo + g * (hi - lo);
                f2 = s_of(x2);
            }
        }
        0.5 * (lo + hi)
    };
    let p = if s_of(refined) <= scan[best] { refined } else { pb };
    let (phi0, alpha, _) = ls_power_at(h, phi, &w, p)?;
    let mut fit = LsFit { kind: LsKind::PowerLaw, weighted, phi0, alpha, alpha2: 0.0, p: Some(p), sigma: 0.0, at_bound };
    fit.sigma = ls_sigma(&fit, h, phi, &w);
    Some(fit)
}

/// The fit with the smallest standard deviation (the first of equal ones).
fn ls_smallest(fits: &[LsFit]) -> Option<LsFit> {
    fits.iter().copied().min_by(|a, b| a.sigma.total_cmp(&b.sigma))
}

/// The least-squares estimate of Eça and Hoekstra (2014) of `values` (finest level first) on the cell sizes `h` (any unit; they
/// are divided by the finest one). The procedure, in the paper's terms (Appendix A):
///
/// 1. The power law `phi_0 + alpha h^p`, unweighted and weighted. A fit with `p <= 0`, or whose minimum lies on the edge of the
///    orders searched, has no order. If a fit has `0.5 <= p <= 2`, the error estimate is the one of that fit (of the one with
///    the smaller standard deviation if both have). Otherwise the order `p` of the fit with the smaller standard deviation of
///    those with an order decides: above 2, the best of the four fits of `h` and `h^2` (unweighted and weighted); below 0.5,
///    the best of those four and the two fits of `h + h^2`. Without any order (anomalous behaviour), the best of the six.
///    "Best" is the smallest standard deviation `sigma`.
/// 2. `Delta = (phi_max - phi_min) / (n_g - 1)`.
/// 3. `Fs = 1.25` if `0.5 <= p < 2.1` and `sigma < Delta`, else 3.
/// 4. For `sigma < Delta`: `U(phi_i) = Fs |delta(h_i)| + sigma + |phi_i - phi_fit(h_i)|`; otherwise
///    `U(phi_i) = 3 (sigma / Delta) (|delta(h_i)| + sigma + |phi_i - phi_fit(h_i)|)`. `delta` is the error estimate of the selected
///    fit (the fit minus `phi_0`), `phi_fit` its value.
///
/// Where the paper's two descriptions of step 1 differ (section 2.4 takes the power-law fit with the smaller `sigma` first and then
/// checks its order; Appendix A takes a fit in 0.5 to 2 whatever the other one does), Appendix A is followed.
///
/// Three readings of the paper, marked here because the printed equations leave them open:
///
/// * **The bars on the error estimate.** Eq. (20) prints `Fs eps_phi(phi_i)` without bars; the introduction ("we will estimate
///   uncertainties as the absolute value of an error estimator multiplied by a factor of safety") and section 3 after Eq. (21)
///   ("the absolute value of the estimated discretization error times a safety factor") say absolute value: `|delta(h_i)|`.
/// * **The error estimate is the fitted expansion** `delta(h_i) = phi_fit(h_i) - phi_0` of the selected fit (Eqs. (1), (5) to (7)),
///   not `phi_i - phi_0`: the difference `|phi_i - phi_fit(h_i)|` is the third term of `U`, and `phi_i - phi_0` would count it twice.
/// * **The order that sets `Fs` when `p > 2`** is the observed order of the power-law fit that decided the branch, not the fixed
///   exponent 1 or 2 of the selected fit: footnote 4 calls 2.1 "a tolerance for the change in the safety factor" although "the
///   error estimation does not allow p > 2". A good fit with `2 < p < 2.1` therefore has `Fs = 1.25`.
///
/// The values are fitted relative to `phi_1` (the fits are the same, `phi_0` is shifted back), which keeps the digits of a value
/// with a large offset.
pub fn least_squares(values: &[f64], h: &[f64], c: &LsCriteria) -> Result<LsEstimate, LsError> {
    let n = values.len();
    let need = c.levels_needed();
    if n < need || h.len() != n {
        return Err(LsError::TooFewLevels(n.min(h.len()), need));
    }
    if !values.iter().all(|v| v.is_finite()) {
        return Err(LsError::Value);
    }
    if !(h.iter().all(|x| x.is_finite() && *x > 0.0) && h.windows(2).all(|w| w[1] > w[0])) {
        return Err(LsError::CellSize);
    }
    let h: Vec<f64> = h.iter().map(|x| x / h[0]).collect();
    let (lo, hi) = values.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
    let data_range = (hi - lo) / (n - 1) as f64;
    if data_range.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return Err(LsError::NoChange);
    }
    // fit phi_i - phi_1 and shift phi_0 back
    let offset = values[0];
    let centred: Vec<f64> = values.iter().map(|v| v - offset).collect();
    let shift = |mut f: LsFit| {
        f.phi0 += offset;
        f
    };
    let power_law: Vec<LsFit> = [false, true].iter().filter_map(|&wt| ls_power_fit(wt, &h, &centred, c)).map(shift).collect();
    let with_order: Vec<LsFit> = power_law.iter().copied().filter(|f| !f.at_bound && f.p.is_some_and(|p| p > 0.0)).collect();
    let in_range: Vec<LsFit> = with_order
        .iter()
        .copied()
        .filter(|f| f.p.is_some_and(|p| p >= c.order_min * (1.0 - LS_ORDER_TOL) && p <= c.order_max * (1.0 + LS_ORDER_TOL)))
        .collect();
    let fixed = |kinds: &[LsKind]| -> Vec<LsFit> {
        kinds.iter().flat_map(|&k| [false, true].map(|wt| ls_fixed_fit(k, wt, &h, &centred))).flatten().map(shift).collect()
    };
    let singles = [LsKind::FirstOrder, LsKind::SecondOrder];
    let all_three = [LsKind::FirstOrder, LsKind::SecondOrder, LsKind::FirstAndSecondOrder];
    let (branch, p, candidates) = if !in_range.is_empty() {
        (LsBranch::PowerLaw, ls_smallest(&in_range).and_then(|f| f.p), in_range)
    } else if let Some(d) = ls_smallest(&with_order) {
        let p = d.p.unwrap_or(f64::NAN);
        if p > c.order_max {
            (LsBranch::OrderAbove, Some(p), fixed(&singles))
        } else {
            (LsBranch::OrderBelow, Some(p), fixed(&all_three))
        }
    } else {
        (LsBranch::Anomalous, None, fixed(&all_three))
    };
    let selected = ls_smallest(&candidates).ok_or(LsError::NoFit)?;
    let good_fit = selected.sigma < data_range;
    let reliable = good_fit && p.is_some_and(|p| p >= c.order_min * (1.0 - LS_ORDER_TOL) && p < c.reliable_order_max);
    let fs = if reliable { c.safety_factor } else { c.safety_factor_poor };
    let poor_fit_factor = (!good_fit).then(|| c.safety_factor_poor * selected.sigma / data_range);
    let u = (0..n)
        .map(|i| {
            let (err, scatter) = (selected.delta(h[i]).abs(), (values[i] - selected.value(h[i])).abs());
            match poor_fit_factor {
                None => fs * err + selected.sigma + scatter,
                Some(k) => k * (err + selected.sigma + scatter),
            }
        })
        .collect();
    Ok(LsEstimate { h, values: values.to_vec(), power_law, branch, p, candidates, selected, data_range, good_fit, fs, poor_fit_factor, u })
}

/// Where the uncertainty to take comes from ([`Assessment::preferred`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum PreferredSource {
    /// The reported GCI of the finest triplet.
    Gci,
    /// The least-squares estimate.
    LeastSquares,
}

impl PreferredSource {
    pub fn name(self) -> &'static str {
        match self {
            PreferredSource::Gci => "gci",
            PreferredSource::LeastSquares => "least_squares",
        }
    }
}

/// The uncertainty of the finest level by the precedence of the two estimators, with what a conversion to a standard uncertainty
/// needs: the estimator, its safety factor and whether the least-squares fit was poor.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct Preferred {
    /// The estimator: the three-level GCI or the least-squares estimate.
    pub source: PreferredSource,
    /// A fraction of `|f1|` (`None` when `f1 = 0`, least-squares only).
    pub fraction: Option<f64>,
    /// In the units of the quantity.
    pub abs: f64,
    /// The safety factor that was used: for the GCI the factor of the conservative rule on the ratio basis whose GCI is reported,
    /// for the least-squares estimate `Fs` of Appendix A (1.25 or 3).
    pub fs: f64,
    /// Least squares only: the fit is poor (`sigma >= Delta`), and the uncertainty is `poor_fit_factor` (`3 sigma / Delta`) times
    /// the error estimate, `sigma` and the scatter of the finest level, in place of `fs` times the error estimate (Eq. (21)).
    pub poor_fit: bool,
    pub poor_fit_factor: Option<f64>,
}

/// The least-squares estimate of one quantity over all levels, with the gates that apply to it.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct LsQuantity {
    pub key: QuantityKey,
    /// G1 to G4 over all levels (G5 to G7 are tests of three levels and do not apply: the fits take the scatter into account).
    pub gates: Vec<GateResult>,
    /// The estimate on the cell size from the cell counts, whenever the values allow it (also when a gate fails).
    pub estimate: Option<LsEstimate>,
    /// Why there is no estimate.
    pub error: Option<String>,
    /// Every gate passed and there is an estimate.
    pub computed: bool,
    /// Remarks that go with a computed estimate: [`LS_UNRESOLVED_FLAG`], [`LS_POOR_FIT_FLAG`], [`LS_ZERO_VALUE_FLAG`].
    pub flags: Vec<String>,
    /// The warnings of a computed estimate, each starting with its `[IY-Fnnn]` code.
    pub warnings: Vec<String>,
}

impl LsQuantity {
    /// `computed`, or `not computed: <gate> <what it found>`, or `not computed: <why there is no estimate>`.
    pub fn status(&self) -> String {
        if self.computed {
            return "computed".into();
        }
        match self.gates.iter().find(|g| !g.passed()) {
            Some(g) => {
                let how = if g.verdict == Verdict::NotTested { " (not tested)" } else { "" };
                format!("not computed: {} {}{how}: {}", g.gate.id(), g.gate.name(), g.detail)
            }
            None => format!("not computed: {}", self.error.as_deref().unwrap_or("no estimate")),
        }
    }

    /// The uncertainty of the finest level in the units of the quantity, when computed.
    pub fn u_fine(&self) -> Option<f64> {
        self.estimate.as_ref().filter(|_| self.computed).map(LsEstimate::u_fine)
    }

    /// The uncertainty of the finest level as a fraction of `|f1|`, when computed and `f1 != 0`.
    pub fn u_fine_relative(&self) -> Option<f64> {
        self.estimate.as_ref().filter(|_| self.computed).and_then(LsEstimate::u_fine_relative)
    }
}

/// G4 of the least-squares estimate: every case used is `converged`, and the iterative uncertainty of every level is at most
/// `iterative_fraction` of the data range parameter `Delta` (the mean change between consecutive levels of the series).
fn ls_gate_iterative(s: &[Sample], data_range: f64, c: &LsCriteria) -> GateResult {
    let mut fails: Vec<String> = Vec::new();
    for (i, x) in s.iter().enumerate() {
        match &x.state {
            CaseState::Converged => {}
            CaseState::NotConverged(st) => fails.push(format!("{} is {st}, not converged", sample_text(i))),
            CaseState::NoResult(why) => fails.push(format!("{} has no result ({why})", sample_text(i))),
        }
    }
    if !fails.is_empty() {
        return GateResult::fail(Gate::G4, "not_converged", format!("every case used has to be converged: {}", fails.join("; ")));
    }
    let mut u = Vec::with_capacity(s.len());
    let mut missing: Vec<String> = Vec::new();
    for (i, x) in s.iter().enumerate() {
        match &x.iterative {
            Iterative::Known(v) if v.is_finite() && *v >= 0.0 => u.push(*v),
            Iterative::Known(_) => missing.push(format!("{}: the iterative uncertainty is not a finite number", sample_text(i))),
            Iterative::Unavailable(why) => missing.push(format!("{}: {why}", sample_text(i))),
        }
    }
    if !missing.is_empty() {
        return GateResult::not_tested(Gate::G4, "uncertainty_unavailable", format!("the iterative uncertainty cannot be determined ({})", missing.join("; ")));
    }
    let limit = c.iterative_fraction * data_range;
    if let Some((i, v)) = u.iter().enumerate().find(|(_, v)| !matches!(v.partial_cmp(&&limit), Some(std::cmp::Ordering::Less | std::cmp::Ordering::Equal))) {
        return GateResult::fail(
            Gate::G4,
            "not_negligible",
            format!(
                "iterative error not negligible: the uncertainty of {} is {v:.3e}, above {} of the data range parameter Delta = {data_range:.3e}",
                sample_text(i),
                c.iterative_fraction
            ),
        );
    }
    let list = u.iter().map(|v| format!("{v:.2e}")).collect::<Vec<_>>().join(", ");
    GateResult::pass(Gate::G4, format!("all cases converged; iterative uncertainties {list} against Delta = {data_range:.2e}"))
}

/// The least-squares estimate of one quantity (`samples` sorted finest first like `sorted`) with its gates: G1 (enough distinct
/// levels, every triplet's G1), G2 over all levels, G3 of every triplet, and G4 against the data range. The cell size is the one
/// from the cell counts (the measured ratios of the mesh of the quantity).
fn assess_least_squares(
    key: QuantityKey,
    samples: &[Sample],
    sorted: &[LevelInfo],
    levels_gate: &GateResult,
    m: &MeshAssessment,
    c: &GciCriteria,
) -> LsQuantity {
    let lc = &c.least_squares;
    let n = sorted.len();
    let need = lc.levels_needed();
    let triplet_label = |f: &TripletFamily| format!("L{}-L{}", f.first_level + 1, f.first_level + 3);
    let g1 = if n < need {
        GateResult::fail(Gate::G1, "too_few_levels", format!("the least-squares estimate needs at least {need} levels, got {n}"))
    } else if !levels_gate.passed() {
        levels_gate.clone()
    } else if let Some(f) = m.families.iter().find(|f| !f.gates[0].passed()) {
        let g = &f.gates[0];
        GateResult { detail: format!("triplet {}: {}", triplet_label(f), g.detail), warnings: Vec::new(), ..g.clone() }
    } else {
        GateResult::pass(Gate::G1, format!("{n} levels with distinct size_factor; every refinement ratio is at least {}", c.ratio_min))
    };
    let refs: Vec<&LevelInfo> = sorted.iter().collect();
    let g2 = if refs.is_empty() { GateResult::not_tested(Gate::G2, "no_levels", "no level") } else { gate_same_problem(&refs, m.mach) };
    let g3_of = |f: &TripletFamily| f.gates[2].clone();
    let g3 = if let Some(f) = m.families.iter().find(|f| f.gates[2].verdict == Verdict::Fail) {
        let g = g3_of(f);
        GateResult { detail: format!("triplet {}: {}", triplet_label(f), g.detail), warnings: Vec::new(), ..g }
    } else if let Some(f) = m.families.iter().find(|f| f.gates[2].verdict == Verdict::NotTested) {
        let g = g3_of(f);
        GateResult { detail: format!("triplet {}: {}", triplet_label(f), g.detail), warnings: Vec::new(), ..g }
    } else if m.families.is_empty() {
        GateResult::not_tested(Gate::G3, "too_few_levels", "no triplet of levels to compare")
    } else {
        GateResult::pass(Gate::G3, format!("every triplet of levels ({}) is similar", m.families.len()))
    };
    let values: Vec<f64> = samples.iter().map(|s| s.value).collect();
    let finite: Vec<f64> = values.iter().copied().filter(|v| v.is_finite()).collect();
    let data_range = if finite.len() >= 2 {
        (finite.iter().copied().fold(f64::NEG_INFINITY, f64::max) - finite.iter().copied().fold(f64::INFINITY, f64::min)) / (finite.len() - 1) as f64
    } else {
        f64::NAN
    };
    let g4 = ls_gate_iterative(samples, data_range, lc);
    // the cell size of every level relative to the finest one, from the cell counts of the mesh of the quantity
    let h: Option<Vec<f64>> = m.ratios.measured.as_ref().map(|r| {
        let mut v = vec![1.0];
        for x in r {
            v.push(v[v.len() - 1] * x);
        }
        v
    });
    let (estimate, error) = match h {
        None => (None, Some("the cell size comes from the cell counts, which are not recorded for every level".to_string())),
        Some(h) => match least_squares(&values, &h, lc) {
            Ok(e) => (Some(e), None),
            Err(e) => (None, Some(e.to_string())),
        },
    };
    let gates = vec![g1, g2, g3, g4];
    let computed = estimate.is_some() && gates.iter().all(GateResult::passed);
    // flags, not gates: the estimate stays computed
    let (mut flags, mut warnings) = (Vec::new(), Vec::new());
    if let Some(e) = estimate.as_ref().filter(|_| computed) {
        match e.u_fine_relative() {
            None => flags.push(LS_ZERO_VALUE_FLAG.to_string()),
            Some(u) if u > c.gci_unresolved => {
                flags.push(LS_UNRESOLVED_FLAG.to_string());
                warnings.push(format!(
                    "[IY-F545] the least-squares uncertainty is {:.0} % of |f1|: the discretisation uncertainty exceeds the value itself, so this family does not establish even the sign of the quantity; refine further or treat the quantity as unresolved",
                    100.0 * u
                ));
            }
            Some(_) => {}
        }
        if let Some(k) = e.poor_fit_factor {
            flags.push(LS_POOR_FIT_FLAG.to_string());
            warnings.push(format!(
                "[IY-F546] the least-squares fit is poor (sigma = {:.3e} is not below the data range parameter Delta = {:.3e}): the values scatter as much as they change between the levels, so the uncertainty is {k:.3} (3 sigma/Delta) times the error estimate, sigma and the scatter; check the similarity of the meshes and the iterative error",
                e.selected.sigma, e.data_range
            ));
        }
    }
    LsQuantity { key, gates, estimate, error, computed, flags, warnings }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn band(name: &str, from: f64, to: Option<f64>, median: f64) -> LevelBand {
        LevelBand { name: name.into(), from_m: from, to_m: to, cells: 1000, median_m: Some(median) }
    }

    /// A level of a similar family: bands whose medians are `sf` times those of the unit level.
    fn level(label: &str, sf: f64, cells: u64) -> LevelInfo {
        LevelInfo {
            label: label.into(),
            size_factor: sf,
            cells,
            mach_meshes: Vec::new(),
            bands: vec![
                band("0.01L", 0.0, Some(0.01), 1.0e-3 * sf),
                band("0.01L..0.1L", 0.01, Some(0.1), 6.0e-3 * sf),
                band("0.1L..L", 0.1, None, 4.0e-2 * sf),
            ],
            problem: ProblemFingerprint {
                family_hash: Some("abc".into()),
                cases: ["m2.000_a02.00".to_string()].into_iter().collect(),
                far_field: Some([("mesh".to_string(), "r=3".to_string())].into_iter().collect()),
                solver_settings: Some([("m2.000_a02.00".to_string(), "d1".to_string())].into_iter().collect()),
                descriptors: Some("pitch".into()),
                tip_refined: BTreeMap::new(),
                wake_refined: BTreeMap::new(),
            },
        }
    }

    /// Levels of ratio `r`, finest first: size_factor 1, r, r^2 ..., cells falling by r^3 per level.
    fn family(n: usize, r: f64) -> Vec<LevelInfo> {
        (0..n).map(|i| level(&format!("L{}", i + 1), r.powi(i as i32), (1.0e7 / r.powi(3 * i as i32)) as u64)).collect()
    }

    fn sample(v: f64, u: f64) -> Sample {
        Sample { value: v, state: CaseState::Converged, iterative: Iterative::Known(u) }
    }

    fn quantity(name: &str, samples: Vec<Sample>) -> QuantityInput {
        QuantityInput { key: QuantityKey { quantity: name.into(), mach: 2.0, alpha_deg: Some(2.0), beta_deg: 0.0, roll_hat: 0.0 }, samples }
    }

    /// Values of f0 + c h^p with the finest size h1 and the ratios `r`.
    fn sequence(f0: f64, c: f64, p: f64, h1: f64, r: &[f64]) -> Vec<f64> {
        let mut h = h1;
        let mut v = vec![f0 + c * h.powf(p)];
        for ri in r {
            h *= ri;
            v.push(f0 + c * h.powf(p));
        }
        v
    }

    #[test]
    fn manufactured_power_laws_recover_the_order_and_the_limit() {
        for p in [1.0, 2.0, 1.5] {
            for r in [[2.0, 2.0], [1.3, 1.3], [1.3, 1.6], [1.5, 1.5], [1.2, 1.7], [1.25, 1.5]] {
                let f = sequence(10.0, 0.7, p, 0.1, &r);
                let e = estimate([f[0], f[1], f[2]], r[0], r[1], &GciCriteria::default()).unwrap();
                assert!((e.p - p).abs() < 1e-6, "p {p} r {r:?}: {}", e.p);
                assert!((e.extrapolated - 10.0).abs() < 1e-9 * 10.0, "p {p} r {r:?}: {}", e.extrapolated);
                // the true error of the finest level is |f1 - f0| and the extrapolated value reproduces it
                let g = e.gci_fine * f[0].abs();
                assert!(g >= (f[0] - 10.0).abs() * 0.999, "GCI {g} does not contain {}", (f[0] - 10.0).abs());
            }
        }
    }

    #[test]
    fn a_pure_power_law_with_a_much_smaller_second_ratio_is_not_monotone_in_the_sense_of_g5() {
        // R = (r21^p - 1) / (r21^p (r32^p - 1)) reaches 1 for p = 1, r21 = 1.5, r32 = 1.25: the finer pair then changes
        // more than the coarser pair although the data follow an exact power law. G5 (0 < R < 1) refuses such a triplet.
        let f = sequence(10.0, 0.7, 1.0, 0.1, &[1.5, 1.25]);
        assert_eq!(estimate([f[0], f[1], f[2]], 1.5, 1.25, &GciCriteria::default()).unwrap_err(), EstimateError::NotConverging);
    }

    #[test]
    fn the_conservative_rule_of_oberkampf_and_roy() {
        let c = GciCriteria::default();
        // within 10 % of the formal order: Fs 1.25, the observed order (the boundary included)
        for p in [1.8, 1.9, 2.0, 2.1, 2.2] {
            let r = conservative_gci(p, 0.01, 2.0, &c);
            assert_eq!((r.fs, r.p), (1.25, p), "p {p}");
            assert!((r.gci_fine - 1.25 * 0.01 / (2f64.powf(p) - 1.0)).abs() < 1e-15);
        }
        // otherwise Fs 3 and the order clamped to [0.5, 2]
        for (p, used) in [(1.79, 1.79), (1.0, 1.0), (0.3, 0.5), (0.07, 0.5), (2.21, 2.0), (3.39, 2.0), (8.45, 2.0)] {
            let r = conservative_gci(p, 0.01, 2.0, &c);
            assert_eq!((r.fs, r.p), (3.0, used), "p {p}");
            assert!((r.gci_fine - 3.0 * 0.01 / (2f64.powf(used) - 1.0)).abs() < 1e-15);
        }
        // the estimate carries both
        let f = sequence(5.0, 2.0, 3.4, 0.2, &[2.0, 2.0]);
        let e = estimate([f[0], f[1], f[2]], 2.0, 2.0, &c).unwrap();
        assert!((e.p - 3.4).abs() < 1e-9);
        assert_eq!((e.conservative.fs, e.conservative.p), (3.0, 2.0));
        assert!((e.conservative.gci_fine - 3.0 * e.e_a / 3.0).abs() < 1e-12);
        assert!(e.conservative.gci_fine > e.gci_fine, "the conservative GCI is the larger where the order is far above 2");
    }

    #[test]
    fn a_small_higher_order_term_keeps_the_gci_above_the_true_error() {
        // f = f0 + C h^2 + D h^3
        let (f0, cc, d) = (4.0, 1.0, 0.08);
        for r in [2.0f64, 1.5, 1.3] {
            let h1 = 0.2;
            let f: Vec<f64> = (0..3).map(|i| h1 * r.powi(i)).map(|h| f0 + cc * h * h + d * h * h * h).collect();
            let e = estimate([f[0], f[1], f[2]], r, r, &GciCriteria::default()).unwrap();
            let true_error = (f[0] - f0).abs();
            assert!(e.gci_fine * f[0].abs() >= true_error, "r {r}: GCI {} vs error {true_error}", e.gci_fine * f[0].abs());
            assert!(e.p > 1.5 && e.p < 2.5, "p {}", e.p);
            // it is an estimate, not the error: the extrapolated value is closer to f0 than the finest level
            assert!((e.extrapolated - f0).abs() < true_error);
        }
    }

    #[test]
    fn the_constant_ratio_has_the_closed_form_order() {
        let f = sequence(1.0, 0.3, 2.0, 0.5, &[1.4, 1.4]);
        let e = estimate([f[0], f[1], f[2]], 1.4, 1.4, &GciCriteria::default()).unwrap();
        let p = ((f[2] - f[1]) / (f[1] - f[0])).ln() / 1.4f64.ln();
        assert!((e.p - p).abs() < 1e-12);
        assert!((e.ratio - (f[1] - f[0]) / (f[2] - f[1])).abs() < 1e-15);
        // GCI_fine and GCI_coarse of a constant ratio: GCI_coarse = r^p GCI_fine f1/f2
        assert!((e.gci_coarse / (1.4f64.powf(e.p) * e.gci_fine) - f[0] / f[1]).abs() < 1e-9);
    }

    #[test]
    fn estimate_refuses_what_celik_does_not_cover() {
        assert_eq!(estimate([1.0, 1.1, 1.05], 2.0, 2.0, &GciCriteria::default()).unwrap_err(), EstimateError::Oscillatory);
        assert_eq!(estimate([1.0, 1.1, 1.15], 2.0, 2.0, &GciCriteria::default()).unwrap_err(), EstimateError::NotConverging);
        assert_eq!(estimate([1.0, 1.0, 1.1], 2.0, 2.0, &GciCriteria::default()).unwrap_err(), EstimateError::NoChange);
        assert_eq!(estimate([0.0, 0.1, 0.3], 2.0, 2.0, &GciCriteria::default()).unwrap_err(), EstimateError::Value);
        assert_eq!(estimate([1.0, f64::NAN, 1.3], 2.0, 2.0, &GciCriteria::default()).unwrap_err(), EstimateError::Value);
        assert_eq!(estimate([1.0, 1.1, 1.3], 1.0, 2.0, &GciCriteria::default()).unwrap_err(), EstimateError::Ratio);
    }

    /// The study every gate test starts from: three levels of ratio 1.4, a pure power law of order 2 and tiny iterative
    /// uncertainties.
    fn good_study(n: usize) -> (Vec<LevelInfo>, Vec<QuantityInput>) {
        let r = 1.4;
        let levels = family(n, r);
        let f = sequence(5.0, 2.0, 2.0, 0.2, &vec![r; n - 1]);
        let samples = f.iter().map(|&v| sample(v, 1e-9)).collect();
        (levels, vec![quantity("cn", samples)])
    }

    fn first_row(a: &Assessment) -> &Row {
        a.rows.iter().find(|r| r.triplet.first_level == 0).unwrap()
    }

    fn verdicts(r: &Row) -> Vec<(&'static str, &'static str)> {
        r.triplet.gates.iter().map(|g| (g.gate.id(), g.verdict.name())).collect()
    }

    #[test]
    fn three_levels_are_computed_and_say_that_the_asymptotic_range_was_not_tested() {
        let (levels, q) = good_study(3);
        let a = assess_study(levels, q, &GciCriteria::default());
        let r = first_row(&a);
        assert!(r.triplet.computed, "{}", r.triplet.status());
        assert_eq!(verdicts(r), [("G1", "pass"), ("G2", "pass"), ("G3", "pass"), ("G4", "pass"), ("G5", "pass"), ("G6", "pass"), ("G7", "not_tested")]);
        assert_eq!(r.triplet.flags, ["asymptotic range not tested"]);
        assert!(r.triplet.warnings.iter().any(|w| w.starts_with("[IY-F543]")));
        assert_eq!(r.triplet.status(), "computed");
        // the GCI is the larger of the two bases and both are reported
        let (n, m) = (r.triplet.nominal.estimate.unwrap(), r.triplet.measured.as_ref().unwrap().estimate.unwrap());
        assert_eq!(r.triplet.gci_celik, Some(n.gci_fine.max(m.gci_fine)));
        // the order is the formal one: the conservative rule is the rule of Celik et al.
        assert_eq!(r.triplet.gci_fine, Some(n.conservative.gci_fine.max(m.conservative.gci_fine)));
        assert!((n.conservative.gci_fine - n.gci_fine).abs() < 1e-15 && n.conservative.fs == 1.25);
        assert!((n.p - 2.0).abs() < 1e-9);
        assert!(a.all_computed() && a.counts() == (1, 1));
    }

    #[test]
    fn four_consistent_levels_pass_the_asymptotic_range() {
        let (levels, q) = good_study(4);
        let a = assess_study(levels, q, &GciCriteria::default());
        assert_eq!(a.rows.len(), 2);
        for r in &a.rows {
            assert!(r.triplet.computed, "{}", r.triplet.status());
            assert_eq!(r.triplet.gate(Gate::G7).verdict, Verdict::Pass, "{}", r.triplet.gate(Gate::G7).detail);
            assert!(r.triplet.flags.is_empty());
        }
    }

    #[test]
    fn levels_may_be_given_in_any_order() {
        let (mut levels, mut q) = good_study(3);
        levels.reverse();
        q[0].samples.reverse();
        let a = assess_study(levels, q, &GciCriteria::default());
        let r = first_row(&a);
        assert!(r.triplet.computed, "{}", r.triplet.status());
        assert_eq!(r.labels, ["L1", "L2", "L3"]);
        assert_eq!(a.levels.len(), 3);
        assert!(a.levels[0].size_factor < a.levels[1].size_factor);
    }

    fn only_gate_fails(a: &Assessment, gate: Gate, reason: &str) {
        let r = first_row(a);
        let failed: Vec<&str> = r.triplet.gates.iter().filter(|g| g.verdict == Verdict::Fail).map(|g| g.gate.id()).collect();
        assert!(!r.triplet.computed);
        assert!(failed.contains(&gate.id()), "{gate:?} did not fail: {:?}", verdicts(r));
        assert_eq!(r.triplet.gate(gate).reason, reason, "{}", r.triplet.gate(gate).detail);
        let d = r.triplet.decisive_gate().unwrap();
        assert_eq!(d.gate, gate, "{}", r.triplet.status());
        assert!(r.triplet.status().starts_with(&format!("not computed: {} ", gate.id())), "{}", r.triplet.status());
        assert!(a.counts().0 < a.counts().1);
    }

    #[test]
    fn an_oscillatory_sequence_fails_g5() {
        let (levels, mut q) = good_study(3);
        let v = [5.20, 5.30, 5.25];
        for (s, x) in q[0].samples.iter_mut().zip(v) {
            s.value = x;
        }
        let a = assess_study(levels, q, &GciCriteria::default());
        only_gate_fails(&a, Gate::G5, "oscillatory");
        assert_eq!(first_row(&a).triplet.gate(Gate::G6).verdict, Verdict::NotTested);
        assert!(first_row(&a).triplet.status().contains("oscillatory convergence"));
    }

    #[test]
    fn a_diverging_sequence_fails_g5() {
        let (levels, mut q) = good_study(3);
        let v = [5.20, 5.30, 5.34];
        for (s, x) in q[0].samples.iter_mut().zip(v) {
            s.value = x;
        }
        let a = assess_study(levels, q, &GciCriteria::default());
        only_gate_fails(&a, Gate::G5, "not_converging");
        assert!(first_row(&a).triplet.status().contains("not converging"));
    }

    #[test]
    fn an_order_outside_the_celik_range_warns_and_the_celik_gci_is_withheld() {
        for (p, used) in [(0.3, 0.5), (3.4, 2.0), (8.0, 2.0)] {
            let r = 1.4;
            let f = sequence(5.0, 2.0, p, 0.2, &[r, r]);
            let (levels, mut q) = good_study(3);
            for (s, x) in q[0].samples.iter_mut().zip(f) {
                s.value = x;
            }
            let a = assess_study(levels, q, &GciCriteria::default());
            let row = first_row(&a);
            assert!(row.triplet.computed, "p {p}: {}", row.triplet.status());
            assert!(row.triplet.gate(Gate::G6).passed() && !row.triplet.celik_in_range, "p {p}");
            let w = row.triplet.warnings.iter().find(|w| w.starts_with("[IY-F544]")).unwrap_or_else(|| panic!("p {p}: {:?}", row.triplet.warnings));
            assert!(w.contains("outside 0.5 to 3") && w.contains(&format!("p = {used:.3}, Fs = 3")), "{w}");
            // the reported GCI follows the rule, the GCI of Celik et al. is not computed
            assert!(row.triplet.gci_fine.is_some() && row.triplet.gci_celik.is_none(), "p {p}");
            let e = row.triplet.nominal.estimate.unwrap();
            assert_eq!((e.conservative.fs, e.conservative.p), (3.0, used));
            assert!(
                (row.triplet.gci_fine.unwrap() - row.triplet.measured.as_ref().unwrap().estimate.unwrap().conservative.gci_fine).abs()
                    < 1e-3 * e.conservative.gci_fine
            );
        }
    }

    fn set_values(q: &mut [QuantityInput], f: &[f64]) {
        for (s, x) in q[0].samples.iter_mut().zip(f) {
            s.value = *x;
        }
    }

    #[test]
    fn an_order_below_0_25_or_above_10_is_refused_by_g6() {
        for p in [0.05, 0.2, 12.0] {
            let f = sequence(5.0, 2.0, p, 0.2, &[1.4, 1.4]);
            let (levels, mut q) = good_study(3);
            set_values(&mut q, &f);
            let a = assess_study(levels, q, &GciCriteria::default());
            only_gate_fails(&a, Gate::G6, "order_implausible");
            assert!(first_row(&a).triplet.gate(Gate::G6).detail.contains("noise or a sequence that is not asymptotic"));
            assert!(first_row(&a).triplet.gci_fine.is_none() && first_row(&a).triplet.gci_celik.is_none());
        }
        // 0.25 and 10 are inside
        for p in [0.26, 9.0] {
            let f = sequence(5.0, 2.0, p, 0.2, &[1.4, 1.4]);
            let (levels, mut q) = good_study(3);
            set_values(&mut q, &f);
            assert!(assess_study(levels, q, &GciCriteria::default()).rows[0].triplet.computed, "p {p}");
        }
    }

    /// The reported GCI covers the true error of an exact power law `f0 + C h^p` for every order the gate lets through and every
    /// refinement ratio of 1.1 to 2, by at least the factor 1.25 (exactly 1.25 where the observed order is the formal one); at the
    /// hard bound 0.25 the safety factor 3 against the lowest order 0.5 gives `3 (r^p - 1) / (r^0.5 - 1) >= 1.37`. Below about 0.19 it does not (p = 0.15, r = 2: 0.79), which is why the bound is 0.25.
    #[test]
    fn the_reported_gci_covers_an_exact_power_law_down_to_the_hard_bound() {
        let c = GciCriteria::default();
        let covers = |p: f64, r: f64| {
            let f = sequence(5.0, 2.0, p, 0.2, &[r, r]);
            let e = estimate([f[0], f[1], f[2]], r, r, &c).unwrap();
            e.conservative.gci_fine * f[0].abs() / (f[0] - 5.0).abs()
        };
        for p in [0.25, 0.3, 0.5, 1.0, 2.0, 4.0, 9.0] {
            for r in [1.1, 1.3, 1.5, 2.0] {
                let margin = covers(p, r);
                assert!(margin >= 1.2499, "p {p} r {r}: the GCI is only {margin} times the true error");
            }
        }
        // the gate: p = 0.3 is reported and covered, p = 0.2 is refused
        for (p, computed) in [(0.3, true), (0.2, false)] {
            let f = sequence(5.0, 2.0, p, 0.2, &[1.4, 1.4]);
            let (levels, mut q) = good_study(3);
            set_values(&mut q, &f);
            let a = assess_study(levels, q, &c);
            let t = &first_row(&a).triplet;
            assert_eq!(t.computed, computed, "p {p}: {}", t.status());
            if computed {
                assert!(t.gci_fine.unwrap() * f[0].abs() >= (f[0] - 5.0).abs());
            }
        }
        // below the bound the rule would not cover an exact power law
        assert!(covers(0.15, 2.0) < 1.0);
    }

    #[test]
    fn a_reported_gci_above_100_percent_of_the_value_is_flagged_and_stays_computed() {
        // the value is small against its change between the levels: the uncertainty exceeds the value itself
        let (levels, mut q) = good_study(3);
        set_values(&mut q, &[0.01, 0.30, 0.90]);
        let a = assess_study(levels, q, &GciCriteria::default());
        let t = &first_row(&a).triplet;
        assert!(t.computed, "{}", t.status());
        assert!(t.gci_fine.unwrap() > 1.0);
        assert_eq!(t.flags[0], UNRESOLVED_FLAG);
        let w = t.warnings.iter().find(|w| w.starts_with("[IY-F545]")).expect("IY-F545");
        assert!(
            w.contains("% of |f1|: the discretisation uncertainty exceeds the value itself, so this family does not establish even the sign of the quantity; refine further or treat the quantity as unresolved"),
            "{w}"
        );
        // an ordinary row has neither
        let (levels, q) = good_study(3);
        let a = assess_study(levels, q, &GciCriteria::default());
        let t = &first_row(&a).triplet;
        assert!(t.gci_fine.unwrap() < 1.0 && !t.flags.iter().any(|f| f == UNRESOLVED_FLAG) && !t.warnings.iter().any(|w| w.starts_with("[IY-F545]")));
    }

    #[test]
    fn the_levels_needed_for_the_asymptotic_range_come_from_the_criteria() {
        let c = GciCriteria { asymptotic_levels: 5, ..Default::default() };
        let (levels, q) = good_study(4);
        let a = assess_study(levels, q, &c);
        // four levels are not enough when the criteria ask for five
        assert_eq!(first_row(&a).triplet.gate(Gate::G7).verdict, Verdict::NotTested);
        let (levels, q) = good_study(5);
        let a = assess_study(levels, q, &c);
        assert_eq!(first_row(&a).triplet.gate(Gate::G7).verdict, Verdict::Pass);
    }

    #[test]
    fn an_order_far_from_the_formal_one_inside_the_range_warns() {
        let r = 1.4;
        let f = sequence(5.0, 2.0, 0.8, 0.2, &[r, r]);
        let (levels, mut q) = good_study(3);
        for (s, x) in q[0].samples.iter_mut().zip(f) {
            s.value = x;
        }
        let a = assess_study(levels, q, &GciCriteria::default());
        let row = first_row(&a);
        assert!(row.triplet.computed, "{}", row.triplet.status());
        assert!(row.triplet.warnings.iter().any(|w| w.starts_with("[IY-F541]")), "{:?}", row.triplet.warnings);
    }

    #[test]
    fn a_case_that_is_not_converged_fails_g4() {
        let (levels, mut q) = good_study(3);
        q[0].samples[1].state = CaseState::NotConverged("stalled".into());
        let a = assess_study(levels, q, &GciCriteria::default());
        only_gate_fails(&a, Gate::G4, "not_converged");
        assert!(first_row(&a).triplet.gate(Gate::G4).detail.contains("level 2 is stalled"));
        // a failed case has no result
        let (levels, mut q) = good_study(3);
        q[0].samples[2] = Sample { value: f64::NAN, state: CaseState::NoResult("failed".into()), iterative: Iterative::Unavailable("no history".into()) };
        let a = assess_study(levels, q, &GciCriteria::default());
        let r = first_row(&a);
        assert!(!r.triplet.computed);
        assert_eq!(r.triplet.decisive_gate().unwrap().gate, Gate::G4);
    }

    #[test]
    fn an_iterative_uncertainty_that_is_not_negligible_fails_g4() {
        let (levels, mut q) = good_study(3);
        let eps21 = q[0].samples[1].value - q[0].samples[0].value;
        // above 0.1 |eps21| but well below |eps21|
        q[0].samples[0].iterative = Iterative::Known(0.3 * eps21.abs());
        let a = assess_study(levels, q, &GciCriteria::default());
        only_gate_fails(&a, Gate::G4, "not_negligible");
        assert!(first_row(&a).triplet.status().contains("iterative error not negligible"));
        // the middle level enters both differences: the smaller one counts
        let (levels, mut q) = good_study(3);
        let eps21 = q[0].samples[1].value - q[0].samples[0].value;
        q[0].samples[1].iterative = Iterative::Known(0.12 * eps21.abs());
        only_gate_fails(&assess_study(levels, q, &GciCriteria::default()), Gate::G4, "not_negligible");
        // at the limit it passes
        let (levels, mut q) = good_study(3);
        let eps21 = q[0].samples[1].value - q[0].samples[0].value;
        q[0].samples[0].iterative = Iterative::Known(0.099 * eps21.abs());
        assert!(assess_study(levels, q, &GciCriteria::default()).rows[0].triplet.computed);
    }

    #[test]
    fn differences_below_the_iterative_noise_are_reported_by_g5_and_not_by_g4() {
        let (levels, mut q) = good_study(3);
        let eps21 = (q[0].samples[1].value - q[0].samples[0].value).abs();
        for s in &mut q[0].samples {
            s.iterative = Iterative::Known(0.8 * eps21);
        }
        let a = assess_study(levels, q, &GciCriteria::default());
        let r = first_row(&a);
        assert_eq!(r.triplet.gate(Gate::G5).reason, "below_noise");
        assert_eq!(r.triplet.gate(Gate::G4).reason, "not_negligible");
        assert_eq!(r.triplet.decisive_gate().unwrap().gate, Gate::G5);
        assert!(r.triplet.status().contains("differences below iterative noise"), "{}", r.triplet.status());
        assert!(!r.triplet.computed);
    }

    #[test]
    fn an_unavailable_iterative_uncertainty_is_not_tested_and_blocks_the_gci() {
        let (levels, mut q) = good_study(3);
        q[0].samples[1].iterative = Iterative::Unavailable("no per-marker history".into());
        let a = assess_study(levels, q, &GciCriteria::default());
        let r = first_row(&a);
        assert_eq!(r.triplet.gate(Gate::G4).verdict, Verdict::NotTested);
        assert!(!r.triplet.computed);
        assert!(r.triplet.status().starts_with("not computed: G4 iterative (not tested)"), "{}", r.triplet.status());
    }

    #[test]
    fn bands_that_are_not_similar_fail_g3() {
        let (mut levels, q) = good_study(3);
        // the middle band of the coarsest level is 15 % too fine
        levels[2].bands[1].median_m = Some(levels[2].bands[1].median_m.unwrap() * 0.85);
        let a = assess_study(levels, q, &GciCriteria::default());
        only_gate_fails(&a, Gate::G3, "bands_not_similar");
        assert!(first_row(&a).triplet.gate(Gate::G3).detail.contains("0.01L..0.1L"));
    }

    #[test]
    fn the_prism_layer_band_only_warns() {
        let (mut levels, q) = good_study(3);
        for l in &mut levels {
            let sf = l.size_factor;
            l.bands.insert(0, band(LAYER_BAND, 0.0, Some(0.005), 2.0e-4 * sf));
            for b in &mut l.bands[1..] {
                b.from_m = b.from_m.max(0.005);
            }
        }
        // the layer band of the coarse level does not follow the factor
        levels[2].bands[0].median_m = Some(levels[2].bands[0].median_m.unwrap() * 1.2);
        let a = assess_study(levels, q, &GciCriteria::default());
        let r = first_row(&a);
        assert!(r.triplet.computed, "{}", r.triplet.status());
        assert!(r.triplet.warnings.iter().any(|w| w.starts_with("[IY-F542]")), "{:?}", r.triplet.warnings);
    }

    #[test]
    fn nominal_and_measured_ratios_that_disagree_fail_g3() {
        let (mut levels, q) = good_study(3);
        levels[1].cells = (levels[1].cells as f64 * 1.3) as u64;
        let a = assess_study(levels, q, &GciCriteria::default());
        only_gate_fails(&a, Gate::G3, "ratio_mismatch");
    }

    #[test]
    fn missing_size_bands_or_cell_counts_are_not_tested_and_block_the_gci() {
        let (mut levels, q) = good_study(3);
        levels[0].bands.clear();
        let a = assess_study(levels, q.clone(), &GciCriteria::default());
        let r = first_row(&a);
        assert_eq!(r.triplet.gate(Gate::G3).verdict, Verdict::NotTested);
        assert!(!r.triplet.computed);
        let (mut levels, q) = good_study(3);
        levels[2].cells = 0;
        let a = assess_study(levels, q, &GciCriteria::default());
        assert_eq!(first_row(&a).triplet.gate(Gate::G3).verdict, Verdict::NotTested);
        assert!(first_row(&a).triplet.measured.is_none());
    }

    #[test]
    fn another_far_field_another_case_set_or_another_configuration_fails_g2() {
        let (mut levels, q) = good_study(3);
        levels[1].problem.far_field = Some([("mesh".to_string(), "r=4".to_string())].into_iter().collect());
        let a = assess_study(levels, q, &GciCriteria::default());
        only_gate_fails(&a, Gate::G2, "different_problem");
        assert!(first_row(&a).triplet.gate(Gate::G2).detail.contains("far field"));
        let (mut levels, q) = good_study(3);
        levels[2].problem.cases.insert("m2.000_a04.00".into());
        let a = assess_study(levels, q, &GciCriteria::default());
        only_gate_fails(&a, Gate::G2, "different_problem");
        assert!(first_row(&a).triplet.gate(Gate::G2).detail.contains("case set"));
        let (mut levels, q) = good_study(3);
        levels[2].problem.family_hash = Some("other".into());
        only_gate_fails(&assess_study(levels, q, &GciCriteria::default()), Gate::G2, "different_problem");
        let (mut levels, q) = good_study(3);
        // without a hash the settings of the cases decide
        levels.iter_mut().for_each(|l| l.problem.family_hash = None);
        levels[2].problem.solver_settings.as_mut().unwrap().insert("m2.000_a02.00".into(), "d2".into());
        only_gate_fails(&assess_study(levels, q, &GciCriteria::default()), Gate::G2, "different_problem");
    }

    #[test]
    fn levels_with_and_without_the_fin_tip_refinement_are_different_problems() {
        let tips = |states: &[(&str, bool)]| states.iter().map(|(m, s)| (m.to_string(), *s)).collect::<BTreeMap<String, bool>>();
        let with = |pattern: [&[(&str, bool)]; 3]| {
            let (mut levels, q) = good_study(3);
            for (l, p) in levels.iter_mut().zip(pattern) {
                l.problem.tip_refined = tips(p);
            }
            assess_study(levels, q, &GciCriteria::default())
        };
        // Refined on every level, or the fallback on every level: one problem each.
        let all_applied = with([&[("2", true)], &[("2", true)], &[("2", true)]]);
        assert!(first_row(&all_applied).triplet.gate(Gate::G2).passed() && first_row(&all_applied).triplet.computed);
        let all_fallback = with([&[("2", false)], &[("2", false)], &[("2", false)]]);
        assert!(first_row(&all_fallback).triplet.gate(Gate::G2).passed() && first_row(&all_fallback).triplet.computed);
        // Refined on two levels and fallen back on one: refused, with the code and the Mach number and levels named.
        let mixed = with([&[("2", true)], &[("2", false)], &[("2", true)]]);
        only_gate_fails(&mixed, Gate::G2, "different_problem");
        let g2 = first_row(&mixed).triplet.gate(Gate::G2).clone();
        assert!(g2.detail.contains("[IY-F547]") && g2.detail.contains("M 2: L1 refined, L2 not refined, L3 refined"), "{g2:?}");
        assert!(g2.warnings.len() == 1 && g2.warnings[0].starts_with("[IY-F547] "), "{g2:?}");
        // A level of an older version has no record: not refined. Against refined levels it is refused; when no level has the
        // record (all older, or Euler) they agree and the other checks decide as before.
        let old_and_new = with([&[("2", true)], &[], &[("2", true)]]);
        only_gate_fails(&old_and_new, Gate::G2, "different_problem");
        let old_and_fallback = with([&[("2", false)], &[], &[("2", false)]]);
        assert!(first_row(&old_and_fallback).triplet.gate(Gate::G2).passed());
        let all_old = with([&[], &[], &[]]);
        assert!(first_row(&all_old).triplet.gate(Gate::G2).passed() && first_row(&all_old).triplet.computed);
        // A mismatch at one Mach number refuses the triplets of that Mach number only: with one mesh per Mach number, the
        // quantity at M 2 (refined on every level) is computed, the one at M 3 (fallen back on the middle level) is refused.
        let (_, q) = good_study(3);
        let mut levels = per_mach_levels(&[2.0, 3.0]);
        for (l, p) in levels.iter_mut().zip([&[("2", true), ("3", true)], &[("2", true), ("3", false)], &[("2", true), ("3", true)]]) {
            l.problem.tip_refined = tips(p);
        }
        let two = assess_study(levels, vec![q[0].clone(), at_mach(q[0].clone(), 3.0)], &GciCriteria::default());
        let (m2, m3) = (&two.rows[0], &two.rows[1]);
        assert_eq!((m2.key.mach, m3.key.mach), (2.0, 3.0));
        assert!(m2.triplet.gate(Gate::G2).passed() && m2.triplet.computed, "{}", m2.triplet.status());
        let g2 = m3.triplet.gate(Gate::G2).clone();
        assert!(!g2.passed() && g2.detail.contains("M 3: L1 refined, L2 not refined, L3 refined") && !g2.detail.contains("M 2:"), "{g2:?}");
        // The least-squares estimate of each quantity follows the same rule.
        assert_eq!(two.least_squares.iter().map(|l| l.gates[1].passed()).collect::<Vec<_>>(), [true, false]);
    }

    #[test]
    fn levels_with_and_without_the_near_wake_box_are_different_problems() {
        let wake = |states: &[(&str, bool)]| states.iter().map(|(m, s)| (m.to_string(), *s)).collect::<BTreeMap<String, bool>>();
        let with = |pattern: [&[(&str, bool)]; 3]| {
            let (mut levels, q) = good_study(3);
            for (l, p) in levels.iter_mut().zip(pattern) {
                l.problem.wake_refined = wake(p);
            }
            assess_study(levels, q, &GciCriteria::default())
        };
        // The box on every level, or on none: one problem each.
        let all = with([&[("2", true)], &[("2", true)], &[("2", true)]]);
        assert!(first_row(&all).triplet.gate(Gate::G2).passed() && first_row(&all).triplet.computed);
        let none = with([&[("2", false)], &[("2", false)], &[("2", false)]]);
        assert!(first_row(&none).triplet.gate(Gate::G2).passed());
        // The box on two levels: refused (G2), naming the Mach number and the levels.
        let mixed = with([&[("2", true)], &[("2", false)], &[("2", true)]]);
        only_gate_fails(&mixed, Gate::G2, "different_problem");
        let g2 = first_row(&mixed).triplet.gate(Gate::G2).clone();
        assert!(g2.detail.contains("[IY-F549]") && g2.detail.contains("M 2: L1 wake refined, L2 wake not refined, L3 wake refined"), "{g2:?}");
        assert!(g2.warnings.len() == 1 && g2.warnings[0].starts_with("[IY-F549] "), "{g2:?}");
        // A level without the record is a mesh without the box; no record anywhere agrees.
        only_gate_fails(&with([&[("2", true)], &[], &[("2", true)]]), Gate::G2, "different_problem");
        let old = with([&[], &[], &[]]);
        assert!(first_row(&old).triplet.gate(Gate::G2).passed() && first_row(&old).triplet.computed);
        // A mismatch at one Mach number refuses that Mach number only.
        let (_, q) = good_study(3);
        let mut levels = per_mach_levels(&[2.0, 3.0]);
        for (l, p) in levels.iter_mut().zip([&[("2", true), ("3", true)], &[("2", true), ("3", false)], &[("2", true), ("3", true)]]) {
            l.problem.wake_refined = wake(p);
        }
        let two = assess_study(levels, vec![q[0].clone(), at_mach(q[0].clone(), 3.0)], &GciCriteria::default());
        assert!(two.rows[0].triplet.gate(Gate::G2).passed() && !two.rows[1].triplet.gate(Gate::G2).passed());
    }

    #[test]
    fn with_a_hash_that_agrees_the_settings_of_a_case_are_not_compared() {
        // a retry with conservative limits, or a case that left no configuration, changes the digests of one level only
        let (mut levels, q) = good_study(3);
        levels[2].problem.solver_settings.as_mut().unwrap().insert("m2.000_a02.00".into(), "d2".into());
        levels[1].problem.solver_settings = None;
        levels[0].problem.descriptors = Some("other".into());
        let a = assess_study(levels, q, &GciCriteria::default());
        let g2 = first_row(&a).triplet.gate(Gate::G2).clone();
        assert!(g2.passed() && g2.detail.contains("hash"), "{g2:?}");
        assert!(first_row(&a).triplet.computed, "{}", first_row(&a).triplet.status());
        // the cases and the far field are compared whatever the hash says
        let (mut levels, q) = good_study(3);
        levels[1].problem.far_field = Some([("mesh".to_string(), "r=4".to_string())].into_iter().collect());
        only_gate_fails(&assess_study(levels, q, &GciCriteria::default()), Gate::G2, "different_problem");
    }

    #[test]
    fn without_a_hash_the_substitutes_decide_and_without_those_g2_is_not_tested() {
        let (mut levels, q) = good_study(3);
        for l in &mut levels {
            l.problem.family_hash = None;
        }
        let a = assess_study(levels.clone(), q.clone(), &GciCriteria::default());
        let g2 = first_row(&a).triplet.gate(Gate::G2).clone();
        assert!(g2.passed() && g2.detail.contains("no configuration hash"), "{g2:?}");
        assert!(first_row(&a).triplet.computed);
        levels[1].problem.solver_settings = None;
        let a = assess_study(levels, q, &GciCriteria::default());
        assert_eq!(first_row(&a).triplet.gate(Gate::G2).verdict, Verdict::NotTested);
        assert!(!first_row(&a).triplet.computed);
    }

    #[test]
    fn g1_needs_distinct_levels_and_a_ratio_of_at_least_1_1() {
        let (mut levels, q) = good_study(3);
        levels[2].size_factor = levels[1].size_factor;
        let a = assess_study(levels, q, &GciCriteria::default());
        assert_eq!(a.levels_gate.verdict, Verdict::Fail);
        assert_eq!(first_row(&a).triplet.gate(Gate::G1).reason, "not_distinct");
        // a ratio of 1.05
        let levels = family(3, 1.05);
        let f = sequence(5.0, 2.0, 2.0, 0.2, &[1.05, 1.05]);
        let a = assess_study(levels, vec![quantity("cn", f.iter().map(|&v| sample(v, 1e-12)).collect())], &GciCriteria::default());
        only_gate_fails(&a, Gate::G1, "ratio_too_small");
        // a ratio of 1.2 warns, 1.3 does not
        for (r, warns) in [(1.2, true), (1.25, true), (1.35, false), (1.4, false)] {
            let levels = family(3, r);
            let f = sequence(5.0, 2.0, 2.0, 0.2, &[r, r]);
            let a = assess_study(levels, vec![quantity("cn", f.iter().map(|&v| sample(v, 1e-12)).collect())], &GciCriteria::default());
            let row = first_row(&a);
            assert!(row.triplet.computed, "r {r}: {}", row.triplet.status());
            assert_eq!(row.triplet.warnings.iter().any(|w| w.starts_with("[IY-F540]")), warns, "r {r}");
        }
        // too few levels
        let (levels, q) = good_study(3);
        let a = assess_study(
            levels[..2].to_vec(),
            q.iter().map(|x| QuantityInput { samples: x.samples[..2].to_vec(), ..x.clone() }).collect(),
            &GciCriteria::default(),
        );
        assert_eq!(a.levels_gate.reason, "too_few_levels");
        assert!(a.rows.is_empty() && !a.all_computed());
    }

    /// Four levels whose second pair does not follow the order of the first: f = f0 + c h^p for the three finer levels,
    /// the coarsest level on a curve of another order.
    #[test]
    fn four_levels_with_inconsistent_orders_fail_g7() {
        let r = 1.4;
        let mut f = sequence(5.0, 2.0, 2.0, 0.2, &[r, r, r]);
        // the coarsest level: lower error than a second-order law (order about 1)
        f[3] = f[2] + 0.55 * (f[2] - f[1]);
        let levels = family(4, r);
        let a = assess_study(levels, vec![quantity("cn", f.iter().map(|&v| sample(v, 1e-12)).collect())], &GciCriteria::default());
        let r0 = first_row(&a);
        assert_eq!(r0.triplet.gate(Gate::G5).verdict, Verdict::Pass);
        assert_eq!(r0.triplet.gate(Gate::G7).verdict, Verdict::Fail, "{}", r0.triplet.gate(Gate::G7).detail);
        assert!(!r0.triplet.computed);
        assert_eq!(r0.triplet.decisive_gate().unwrap().gate, Gate::G7);
        assert!(r0.triplet.status().contains("outside the asymptotic range"));
        // the finest triplet alone is fine in G1-G6
        assert!(r0.triplet.gates[..6].iter().all(|g| g.passed()), "{:?}", verdicts(r0));
    }

    #[test]
    fn a_neighbouring_triplet_without_an_order_fails_g7() {
        let r = 1.4;
        let mut f = sequence(5.0, 2.0, 2.0, 0.2, &[r, r, r]);
        f[3] = f[2] - 0.01; // the last difference changes sign
        let levels = family(4, r);
        let a = assess_study(levels, vec![quantity("cn", f.iter().map(|&v| sample(v, 1e-12)).collect())], &GciCriteria::default());
        let r0 = first_row(&a);
        assert_eq!(r0.triplet.gate(Gate::G7).verdict, Verdict::Fail);
        assert!(r0.triplet.gate(Gate::G7).detail.contains("has no order"), "{}", r0.triplet.gate(Gate::G7).detail);
        // the triplet that has no order is not tested in G7 (G5 already fails)
        let r1 = a.rows.iter().find(|x| x.triplet.first_level == 1).unwrap();
        assert_eq!(r1.triplet.gate(Gate::G5).verdict, Verdict::Fail);
        assert_eq!(r1.triplet.gate(Gate::G7).verdict, Verdict::NotTested);
    }

    #[test]
    fn the_asymptotic_ratio_of_a_triplet_in_itself_is_one_by_construction() {
        // GCI_32 = r21^p GCI_21 f1/f2 for the fixed-point order, whatever the ratios: it says nothing with three levels
        let f = sequence(5.0, 2.0, 1.7, 0.2, &[1.3, 1.6]);
        let e = estimate([f[0], f[1], f[2]], 1.3, 1.6, &GciCriteria::default()).unwrap();
        assert!((e.gci_coarse / (e.r21.powf(e.p) * e.gci_fine) - f[0] / f[1]).abs() < 1e-9);
    }

    /// The levels of `good_study` with one mesh per Mach number: the single mesh of the run (`cells`, `bands`) is made
    /// useless on purpose, as the report of a run with one mesh per Mach number describes one of them only.
    fn per_mach_levels(machs: &[f64]) -> Vec<LevelInfo> {
        family(3, 1.4)
            .into_iter()
            .map(|mut l| {
                l.mach_meshes = machs.iter().map(|&m| MachMesh { mach: m, cells: l.cells, bands: l.bands.clone() }).collect();
                l.cells = 123;
                l.bands = vec![band("0.01L", 0.0, Some(0.01), 1.0e-3)];
                l
            })
            .collect()
    }

    fn at_mach(mut q: QuantityInput, mach: f64) -> QuantityInput {
        q.key.mach = mach;
        q
    }

    #[test]
    fn the_mesh_of_the_mach_number_of_a_quantity_decides_the_similarity() {
        let (_, q) = good_study(3);
        let a = assess_study(per_mach_levels(&[2.0]), q.clone(), &GciCriteria::default());
        let r = first_row(&a);
        assert!(r.triplet.computed, "{}", r.triplet.status());
        assert_eq!(a.meshes.len(), 1);
        assert_eq!(a.meshes[0].mach, Some(2.0));
        assert!(
            a.meshes[0].ratios.measured.as_ref().is_some_and(|m| (m[0] - 1.4).abs() < 1e-3),
            "measured ratios come from the Mach mesh, not from cells = 123"
        );
        // another Mach number has its own mesh: here the coarsest level is 15 % too fine in a band
        let mut levels = per_mach_levels(&[2.0, 3.0]);
        levels[2].mach_meshes[1].bands[1].median_m = Some(levels[2].mach_meshes[1].bands[1].median_m.unwrap() * 0.85);
        let both = vec![q[0].clone(), at_mach(q[0].clone(), 3.0)];
        let a = assess_study(levels.clone(), both, &GciCriteria::default());
        assert_eq!(a.meshes.iter().map(|m| m.mach).collect::<Vec<_>>(), [Some(2.0), Some(3.0)]);
        let (m2, m3) = (&a.rows[0], &a.rows[1]);
        assert_eq!((m2.key.mach, m3.key.mach), (2.0, 3.0));
        assert!(m2.triplet.computed, "{}", m2.triplet.status());
        assert!(!m3.triplet.computed);
        assert_eq!(m3.triplet.gate(Gate::G3).reason, "bands_not_similar");
        assert!(m3.triplet.gate(Gate::G3).detail.starts_with("M 3: "), "{}", m3.triplet.gate(Gate::G3).detail);
        // a Mach number without a mesh in a level cannot be judged
        let a = assess_study(levels, vec![at_mach(q[0].clone(), 4.0)], &GciCriteria::default());
        assert_eq!(first_row(&a).triplet.gate(Gate::G3).verdict, Verdict::NotTested);
        assert!(first_row(&a).triplet.measured.is_none());
    }

    #[test]
    fn a_level_without_a_mesh_per_mach_keeps_the_single_mesh() {
        let (levels, q) = good_study(3);
        assert!(levels.iter().all(|l| !l.has_mach_meshes()));
        let a = assess_study(levels, vec![at_mach(q[0].clone(), 5.5)], &GciCriteria::default());
        assert_eq!(a.meshes.len(), 1);
        assert_eq!(a.meshes[0].mach, None);
        assert!(first_row(&a).triplet.computed);
    }

    // -----------------------------------------------------------------------------------------------------------------
    // The least-squares estimate

    fn ls(values: &[f64], h: &[f64]) -> LsEstimate {
        least_squares(values, h, &LsCriteria::default()).unwrap_or_else(|e| panic!("{e}: {values:?}"))
    }

    /// Cell sizes `h1, h1 r, h1 r^2, ...` for `n` levels.
    fn sizes(n: usize, r: f64) -> Vec<f64> {
        (0..n).map(|i| 0.2 * r.powi(i as i32)).collect()
    }

    #[test]
    fn an_exact_power_law_of_order_one_to_two_reduces_to_the_gci() {
        // the paper: for monotone data of the expected order and no scatter the procedure reduces to the GCI, here 1.25 |f1 - f0|
        for p in [1.0, 1.5, 2.0] {
            for (n, r) in [(4, 1.3), (5, 1.5), (6, 2.0)] {
                let h = sizes(n, r);
                let f: Vec<f64> = h.iter().map(|x| 5.0 + 2.0 * x.powf(p)).collect();
                let e = ls(&f, &h);
                assert_eq!(e.branch, LsBranch::PowerLaw, "p {p} n {n}");
                assert!((e.p.unwrap() - p).abs() < 1e-6, "p {p} n {n}: {:?}", e.p);
                assert!((e.selected.phi0 - 5.0).abs() < 1e-9, "{}", e.selected.phi0);
                assert!(e.selected.sigma < 1e-9 && e.good_fit && e.fs == 1.25 && e.poor_fit_factor.is_none());
                let err = (f[0] - 5.0).abs();
                assert!((e.u_fine() - 1.25 * err).abs() < 1e-7 * err, "p {p}: U {} against 1.25 x {err}", e.u_fine());
                // the GCI of Celik et al. of the finest triplet on the same law is the same number
                let g = estimate([f[0], f[1], f[2]], r, r, &GciCriteria::default()).unwrap();
                assert!((g.gci_fine * f[0].abs() - e.u_fine()).abs() < 1e-6 * err);
                // U of every level, by the same fit
                for (u, v) in e.u.iter().zip(&f) {
                    assert!((u - 1.25 * (v - 5.0).abs()).abs() < 1e-6 * (v - 5.0).abs());
                }
            }
        }
    }

    #[test]
    fn an_order_above_two_takes_the_fixed_order_fits_with_the_safety_factor_three() {
        let h = sizes(5, 1.4);
        let f: Vec<f64> = h.iter().map(|x| 1.0 - 0.5 * x.powi(3)).collect();
        let e = ls(&f, &h);
        assert_eq!(e.branch, LsBranch::OrderAbove);
        assert!((e.p.unwrap() - 3.0).abs() < 1e-6);
        assert_eq!(e.candidates.len(), 4);
        assert!(e.candidates.iter().all(|c| matches!(c.kind, LsKind::FirstOrder | LsKind::SecondOrder)));
        assert!(matches!(e.selected.kind, LsKind::FirstOrder | LsKind::SecondOrder));
        assert_eq!(e.fs, 3.0, "p = 3 is not below 2.1");
        let s = e.candidates.iter().map(|c| c.sigma).fold(f64::INFINITY, f64::min);
        assert_eq!(e.selected.sigma, s, "the smallest standard deviation is selected");
        assert!(e.u_fine() >= (f[0] - 1.0).abs());
    }

    #[test]
    fn an_order_below_one_half_takes_the_six_fixed_order_fits() {
        let h = sizes(5, 1.4);
        let f: Vec<f64> = h.iter().map(|x| 1.0 + 0.5 * x.powf(0.3)).collect();
        let e = ls(&f, &h);
        assert_eq!(e.branch, LsBranch::OrderBelow);
        assert!((e.p.unwrap() - 0.3).abs() < 1e-6);
        assert_eq!(e.candidates.len(), 6);
        assert!(e.candidates.iter().any(|c| c.kind == LsKind::FirstAndSecondOrder && c.weighted));
        assert_eq!(e.fs, 3.0);
    }

    #[test]
    fn a_sequence_that_moves_away_has_no_positive_order_and_is_anomalous() {
        // the error grows with refinement: the power law has a negative order
        let h = sizes(5, 1.4);
        let f: Vec<f64> = h.iter().map(|x| 1.0 + 0.05 * x.powf(-1.0)).collect();
        let e = ls(&f, &h);
        assert!(e.power_law.iter().all(|f| f.p.unwrap() < 0.0 || f.at_bound), "{:?}", e.power_law);
        assert_eq!(e.branch, LsBranch::Anomalous);
        assert_eq!((e.p, e.fs, e.candidates.len()), (None, 3.0, 6));
    }

    #[test]
    fn a_poor_fit_inflates_the_uncertainty_by_sigma_over_the_data_range() {
        // values that jump up and down by more than they change on average
        let h = sizes(4, 1.3);
        let f = [1.0, 1.3, 0.8, 1.25];
        let e = ls(&f, &h);
        assert!(!e.good_fit && e.selected.sigma >= e.data_range, "sigma {} Delta {}", e.selected.sigma, e.data_range);
        assert_eq!(e.fs, 3.0);
        let k = e.poor_fit_factor.unwrap();
        assert!((k - 3.0 * e.selected.sigma / e.data_range).abs() < 1e-15);
        let s = &e.selected;
        let want = k * (s.delta(1.0).abs() + s.sigma + (f[0] - s.value(1.0)).abs());
        assert!((e.u_fine() - want).abs() < 1e-14);
        assert!((e.data_range - 0.5 / 3.0).abs() < 1e-15);
    }

    #[test]
    fn the_weights_sum_to_one_and_favour_the_fine_levels() {
        let h = [1.0, 1.3, 1.69, 2.197];
        let w = ls_weights(&h, true);
        assert!((w.iter().sum::<f64>() - 1.0).abs() < 1e-15);
        assert!(w.windows(2).all(|x| x[0] > x[1]));
        assert!((w[0] / w[3] - 2.197).abs() < 1e-12);
        assert_eq!(ls_weights(&h, false), vec![0.25; 4]);
        // the fit of phi_0 + alpha h by the closed form of Appendix B.3 (sum w = 1)
        let f = [1.0, 1.2, 1.1, 1.5];
        for wt in [false, true] {
            let w = ls_weights(&h, wt);
            let fit = ls_fixed_fit(LsKind::FirstOrder, wt, &h, &f).unwrap();
            let s = |g: &dyn Fn(usize) -> f64| (0..4).map(|i| w[i] * g(i)).sum::<f64>();
            let (sh, shh, sf, sfh) = (s(&|i| h[i]), s(&|i| h[i] * h[i]), s(&|i| f[i]), s(&|i| f[i] * h[i]));
            let alpha = (sfh - sf * sh) / (shh - sh * sh);
            assert!((fit.alpha - alpha).abs() < 1e-12 && (fit.phi0 - (sf - alpha * sh)).abs() < 1e-12);
            // sigma = sqrt(sum n_g w_i r_i^2 / (n_g - 2))
            let ss: f64 = (0..4).map(|i| 4.0 * w[i] * (f[i] - fit.phi0 - fit.alpha * h[i]).powi(2)).sum();
            assert!((fit.sigma - (ss / 2.0).sqrt()).abs() < 1e-14);
        }
    }

    #[test]
    fn the_least_squares_input_errors() {
        let c = LsCriteria::default();
        assert_eq!(least_squares(&[1.0, 1.1, 1.2], &[1.0, 1.3, 1.69], &c).unwrap_err(), LsError::TooFewLevels(3, 4));
        assert_eq!(least_squares(&[1.0, f64::NAN, 1.2, 1.3], &[1.0, 1.3, 1.69, 2.2], &c).unwrap_err(), LsError::Value);
        assert_eq!(least_squares(&[1.0, 1.1, 1.2, 1.3], &[1.0, 1.3, 1.3, 2.2], &c).unwrap_err(), LsError::CellSize);
        assert_eq!(least_squares(&[1.0; 4], &[1.0, 1.3, 1.69, 2.2], &c).unwrap_err(), LsError::NoChange);
        // the unit of the cell size does not matter
        let f = [1.0, 1.02, 1.05, 1.1];
        let (a, b) = (ls(&f, &[1.0, 1.3, 1.69, 2.2]), ls(&f, &[1e-3, 1.3e-3, 1.69e-3, 2.2e-3]));
        assert!((a.u_fine() - b.u_fine()).abs() < 1e-12 * a.u_fine() && a.selected.name() == b.selected.name(), "{a:?}\n{b:?}");
    }

    fn ls_study(n: usize) -> (Vec<LevelInfo>, Vec<QuantityInput>) {
        good_study(n)
    }

    #[test]
    fn the_least_squares_estimate_is_gated_by_g1_to_g4_over_all_levels() {
        let (levels, q) = ls_study(4);
        let a = assess_study(levels, q, &GciCriteria::default());
        let l = &a.least_squares[0];
        assert!(l.computed, "{}", l.status());
        assert_eq!(
            l.gates.iter().map(|g| (g.gate.id(), g.verdict.name())).collect::<Vec<_>>(),
            [("G1", "pass"), ("G2", "pass"), ("G3", "pass"), ("G4", "pass")]
        );
        assert_eq!(l.status(), "computed");
        assert!(a.complete() && a.counts_either() == (1, 1) && a.counts_least_squares() == 1);
        // three levels: no least-squares estimate, and the GCI alone decides
        let (levels, q) = ls_study(3);
        let a = assess_study(levels, q, &GciCriteria::default());
        let l = &a.least_squares[0];
        assert!(!l.computed && l.gates[0].reason == "too_few_levels", "{}", l.status());
        assert!(l.status().starts_with("not computed: G1 levels: the least-squares estimate needs at least 4 levels, got 3"), "{}", l.status());
        assert!(a.complete(), "the GCI is computed");
        // a case that is not converged
        let (levels, mut q) = ls_study(4);
        q[0].samples[3].state = CaseState::NotConverged("unfinished".into());
        let a = assess_study(levels, q, &GciCriteria::default());
        assert_eq!(a.least_squares[0].gates[3].reason, "not_converged");
        assert!(a.least_squares[0].status().starts_with("not computed: G4 iterative: every case used has to be converged: level 4 is unfinished"));
        // a different far field on one level
        let (mut levels, q) = ls_study(5);
        levels[4].problem.far_field = Some([("mesh".to_string(), "r=4".to_string())].into_iter().collect());
        let a = assess_study(levels, q, &GciCriteria::default());
        assert_eq!(a.least_squares[0].gates[1].reason, "different_problem");
        // a band of one level that is not similar
        let (mut levels, q) = ls_study(5);
        levels[3].bands[1].median_m = Some(levels[3].bands[1].median_m.unwrap() * 0.85);
        let a = assess_study(levels, q, &GciCriteria::default());
        let g3 = &a.least_squares[0].gates[2];
        assert_eq!(g3.reason, "bands_not_similar");
        assert!(g3.detail.starts_with("triplet L2-L4: "), "{}", g3.detail);
        // missing cell counts: G3 not tested and no cell size
        let (mut levels, q) = ls_study(4);
        levels[2].cells = 0;
        let a = assess_study(levels, q, &GciCriteria::default());
        let l = &a.least_squares[0];
        assert!(!l.computed && l.estimate.is_none() && l.gates[2].verdict == Verdict::NotTested);
        assert!(l.error.as_deref().unwrap().contains("cell counts"));
        // G1 of a triplet: the two coarsest levels are only 5 % apart
        let (mut levels, q) = ls_study(5);
        let sf = levels[3].size_factor * 1.05;
        levels[4] = level("L5", sf, (1.0e7 / sf.powi(3)) as u64);
        let a = assess_study(levels, q, &GciCriteria::default());
        let l = &a.least_squares[0];
        assert!(a.levels_gate.passed() && !l.computed);
        assert_eq!(l.gates[0].reason, "ratio_too_small", "{}", l.gates[0].detail);
        assert!(l.gates[0].detail.starts_with("triplet L3-L5: refinement ratio"), "{}", l.gates[0].detail);
        assert!(l.status().starts_with("not computed: G1 levels: triplet L3-L5"), "{}", l.status());
        // G1 of the series: four levels with two distinct size factors
        let (mut levels, q) = ls_study(4);
        levels[1].size_factor = levels[0].size_factor;
        levels[3].size_factor = levels[2].size_factor;
        let a = assess_study(levels, q, &GciCriteria::default());
        let l = &a.least_squares[0];
        assert!(!a.levels_gate.passed() && !l.computed);
        assert_eq!(l.gates[0].reason, "too_few_levels");
        assert!(l.gates[0].detail.contains("a GCI needs at least 3 levels with distinct size_factor"), "{}", l.gates[0].detail);
    }

    #[test]
    fn the_order_search_reaches_its_edge_for_a_wide_range_of_cell_sizes() {
        // cell sizes over a factor 32: an exact law of order 9.5 is found, not cut short by the solver
        let h = sizes(6, 2.0);
        let f: Vec<f64> = h.iter().map(|x| 1.0 + 1e-12 * (x / h[0]).powf(9.5)).collect();
        let e = ls(&f, &h);
        assert!(e.power_law.iter().all(|x| !x.at_bound && (x.p.unwrap() - 9.5).abs() < 1e-6), "{:?}", e.power_law);
        assert_eq!(e.branch, LsBranch::OrderAbove);
        // a step on the coarsest level: the sum of squares falls up to the end of the search, no order is established
        let e = ls(&[1.0, 1.0, 1.0, 1.0, 1.0, 2.0], &h);
        assert!(e.power_law.iter().all(|x| x.at_bound && x.p.unwrap() > 9.9), "{:?}", e.power_law);
        assert_eq!((e.branch, e.p, e.candidates.len(), e.fs), (LsBranch::Anomalous, None, 6, 3.0));
        // a large offset keeps its digits: the values are fitted relative to the finest one
        let h = sizes(5, 1.3);
        let f: Vec<f64> = h.iter().map(|x| 1.0e6 + 0.01 * (x / h[0]).powi(2)).collect();
        let e = ls(&f, &h);
        assert_eq!(e.branch, LsBranch::PowerLaw);
        assert!((e.p.unwrap() - 2.0).abs() < 1e-4, "{:?}", e.p);
        assert!((e.u_fine() - 1.25 * 0.01).abs() < 1e-4 * 0.0125, "U {}", e.u_fine());
        assert!((e.selected.phi0 - 1.0e6).abs() < 1e-6);
    }

    #[test]
    fn a_finest_value_of_zero_has_an_absolute_but_no_relative_uncertainty() {
        let (levels, mut q) = ls_study(4);
        set_values(&mut q, &[0.0, 0.1, 0.25, 0.45]);
        let a = assess_study(levels, q, &GciCriteria::default());
        let l = &a.least_squares[0];
        assert!(l.computed, "{}", l.status());
        assert!(l.u_fine().unwrap().is_finite() && l.u_fine().unwrap() > 0.0);
        assert_eq!(l.u_fine_relative(), None);
        assert_eq!(l.flags, [LS_ZERO_VALUE_FLAG]);
        // the GCI refuses f1 = 0 (its relative differences are undefined): the least-squares estimate is the one to take
        assert!(!first_row(&a).triplet.computed);
        let p = a.preferred(&l.key).unwrap();
        assert_eq!((p.source, p.fraction, p.abs), (PreferredSource::LeastSquares, None, l.u_fine().unwrap()));
    }

    #[test]
    fn an_uncertainty_above_the_value_and_a_poor_fit_are_flagged_and_stay_computed() {
        let (levels, mut q) = ls_study(4);
        set_values(&mut q, &[1.0, 1.3, 0.8, 1.25]);
        let a = assess_study(levels, q, &GciCriteria::default());
        let l = &a.least_squares[0];
        assert!(l.computed, "{}", l.status());
        let e = l.estimate.as_ref().unwrap();
        assert!(!e.good_fit && l.u_fine_relative().unwrap() > 1.0);
        assert_eq!(l.flags, [LS_UNRESOLVED_FLAG, LS_POOR_FIT_FLAG]);
        assert!(
            l.warnings[0].starts_with("[IY-F545] the least-squares uncertainty is ")
                && l.warnings[0].contains("% of |f1|: the discretisation uncertainty exceeds the value itself")
        );
        assert!(l.warnings[1].starts_with("[IY-F546] the least-squares fit is poor (sigma = "), "{}", l.warnings[1]);
        // the precedence carries the poor fit and its factor
        let p = a.preferred(&l.key).unwrap();
        assert_eq!((p.source, p.fs, p.poor_fit, p.poor_fit_factor), (PreferredSource::LeastSquares, 3.0, true, e.poor_fit_factor));
        // an ordinary family has neither
        let (levels, q) = ls_study(4);
        let a = assess_study(levels, q, &GciCriteria::default());
        assert!(a.least_squares[0].flags.is_empty() && a.least_squares[0].warnings.is_empty());
    }

    #[test]
    fn g4_of_the_least_squares_estimate_compares_the_iterative_uncertainty_with_the_data_range() {
        let (levels, q) = ls_study(4);
        let v: Vec<f64> = q[0].samples.iter().map(|s| s.value).collect();
        let delta = (v.iter().copied().fold(f64::MIN, f64::max) - v.iter().copied().fold(f64::MAX, f64::min)) / 3.0;
        for (frac, pass) in [(0.099, true), (0.101, false)] {
            let mut q = q.clone();
            q[0].samples[2].iterative = Iterative::Known(frac * delta);
            let a = assess_study(levels.clone(), q, &GciCriteria::default());
            let g4 = &a.least_squares[0].gates[3];
            assert_eq!(g4.passed(), pass, "{frac}: {}", g4.detail);
            if !pass {
                assert_eq!(g4.reason, "not_negligible");
                assert!(g4.detail.contains("level 3") && g4.detail.contains("data range parameter Delta"), "{}", g4.detail);
            }
        }
        let mut q = q;
        q[0].samples[1].iterative = Iterative::Unavailable("no history".into());
        let a = assess_study(levels, q, &GciCriteria::default());
        assert_eq!(a.least_squares[0].gates[3].verdict, Verdict::NotTested);
        assert!(!a.least_squares[0].computed);
    }

    #[test]
    fn a_family_the_triplets_refuse_has_a_least_squares_uncertainty_and_is_complete() {
        // four levels with inconsistent orders: G7 refuses the finest triplet (see four_levels_with_inconsistent_orders_fail_g7)
        let r = 1.4;
        let mut f = sequence(5.0, 2.0, 2.0, 0.2, &[r, r, r]);
        f[3] = f[2] + 0.55 * (f[2] - f[1]);
        let a = assess_study(family(4, r), vec![quantity("cn", f.iter().map(|&v| sample(v, 1e-12)).collect())], &GciCriteria::default());
        assert!(!first_row(&a).triplet.computed && !a.all_computed());
        let l = &a.least_squares[0];
        assert!(l.computed, "{}", l.status());
        assert!(a.complete() && a.counts_either() == (1, 1) && a.counts() == (0, 1));
        let p = a.preferred(&l.key).unwrap();
        assert_eq!(p.source, PreferredSource::LeastSquares);
        assert_eq!(p.abs, l.u_fine().unwrap());
        assert!(l.u_fine().unwrap() >= (f[0] - 5.0).abs(), "U {} error {}", l.u_fine().unwrap(), (f[0] - 5.0).abs());
        // an oscillating family: G5 refuses both triplets; the least-squares estimate stands
        let f = [5.08, 5.17, 5.15, 5.6024];
        let a = assess_study(family(4, r), vec![quantity("cn", f.iter().map(|&v| sample(v, 1e-12)).collect())], &GciCriteria::default());
        assert_eq!(first_row(&a).triplet.gate(Gate::G5).reason, "oscillatory");
        assert!(a.least_squares[0].computed && a.complete(), "{}", a.least_squares[0].status());
    }

    #[test]
    fn where_both_estimators_are_computed_the_larger_is_preferred() {
        let (levels, q) = ls_study(5);
        let a = assess_study(levels, q, &GciCriteria::default());
        let row = first_row(&a);
        assert!(row.triplet.computed, "{}", row.triplet.status());
        let l = a.least_squares_of(&row.key).unwrap();
        let (g, u) = (row.triplet.gci_fine.unwrap() * row.triplet.values[0].abs(), l.u_fine().unwrap());
        let p = a.preferred(&row.key).unwrap();
        assert_eq!(p.abs, g.max(u));
        assert_eq!(p.source, if u > g { PreferredSource::LeastSquares } else { PreferredSource::Gci });
        // an exact law of order 2: both estimators use the safety factor 1.25, and the fit is good
        assert_eq!((p.fs, p.poor_fit, p.poor_fit_factor), (1.25, false, None));
        assert!((p.fraction.unwrap() * row.triplet.values[0].abs() - p.abs).abs() < 1e-15);
        // neither: no preferred value
        let (levels, mut q) = ls_study(5);
        q[0].samples[0].state = CaseState::NotConverged("stalled".into());
        let a = assess_study(levels, q, &GciCriteria::default());
        assert!(a.preferred(&a.least_squares[0].key).is_none() && !a.complete());
    }

    #[test]
    fn gate_names_and_thresholds_are_the_documented_ones() {
        let l = LsCriteria::default();
        assert_eq!((l.min_levels, l.order_min, l.order_max, l.reliable_order_max), (4, 0.5, 2.0, 2.1));
        assert_eq!((l.safety_factor, l.safety_factor_poor, l.order_search_max, l.iterative_fraction), (1.25, 3.0, 10.0, 0.1));
        let c = GciCriteria::default();
        assert_eq!((c.safety_factor, c.min_levels, c.ratio_min, c.ratio_warn), (1.25, 3, 1.1, 1.3));
        assert_eq!((c.similarity_tolerance, c.iterative_fraction, c.order_min, c.order_max), (0.05, 0.1, 0.5, 3.0));
        assert_eq!((c.order_hard_min, c.order_hard_max), (0.25, 10.0));
        assert_eq!((c.formal_order, c.order_warn_deviation, c.asymptotic_levels), (2.0, 1.0, 4));
        assert_eq!((c.asymptotic_order_agreement, c.asymptotic_ratio_min, c.asymptotic_ratio_max), (0.25, 0.85, 1.15));
        let ids: Vec<String> = Gate::ALL.iter().map(|g| format!("{}={}", g.id(), g.name())).collect();
        assert_eq!(ids, ["G1=levels", "G2=same_problem", "G3=similarity", "G4=iterative", "G5=monotone", "G6=order", "G7=asymptotic"]);
        assert!(CONDITIONAL_STATEMENT.contains("conditional estimate") && CONDITIONAL_STATEMENT.contains("not a bound"));
    }
}
