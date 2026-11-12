// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! Case matrix, directory names, input hashes and the `done.json` status file.
//!
//! # `done.json`
//!
//! Written in a case directory (`<workdir>/m0.800_a04.00/`) when the case has finished; the same input hash makes the
//! case a no-op on the next run. Fields:
//!
//! * `input_hash`: hash of the SU2 configuration (warm-start lines excluded, the work directory written as `<work>`) and of
//!   the mesh hash.
//! * `mach`, `alpha_deg`, `beta_deg`, `roll_hat`: the case.
//! * `coeffs` (`cn`, `ca`, `mom`) and `coeffs6` (`cx`, `cy`, `cz`, `cl`, `cm`, `cn`): body-axis coefficients; for a
//!   half-model case `cy`, `cl`, `cn` are 0.
//! * `iterations`, `converged`, `residual_first`, `residual_last`, `wall_seconds`: as the columns of
//!   `cfd_cases.csv`. `converged` is true for Euler when the residual target was reached and the coefficient trend
//!   settled, for RANS when the verdict is `Converged`.
//! * `reference_peak` (RANS): the residual peak the acceptance is measured against (`rho` density, `nu` SA, log10),
//!   passed on to the warm successors.
//! * `limit_cycle` (RANS, only when true): accepted as a limit cycle or a stall (window average).
//! * `stalled`, `residual_drop` (RANS): `stalled` only when true (then `limit_cycle` is true too); `residual_drop`
//!   the density-residual drop (orders) the verdict was based on (the column of the same name in `cfd_cases.csv`).
//! * `yplus_p95` (RANS): 95th percentile of the wall `y+`, base nodes excluded.
//! * `axial` (RANS): `wall_cfx`, `base_cfx`, `base_in_cfx` (whether the axial force of `coeffs` contains the base
//!   force), `markers_missing` (the history had no per-marker columns).
//! * `warnings`: warnings of an accepted case (wall `y+`, limit cycle or stall, restart after a warm-start failure or a
//!   divergence), each starting with its code (`[IY-F5nn] ...`); absent when empty.
//! * `convergence`: the classification of the case ([`crate::convergence::Classification`]): `status`, `reason`, the
//!   evidence per equation (`equations`) and per coefficient (`coefficients`) cut at the judged row (`rows_judged`).
//!   Absent in a result written before it existed, which reads as `unknown`.
//!
//! # `failed.json`
//!
//! A case that fails leaves no `done.json` (the table builder bridges it) but a record of why, `failed.json` ([`FailedRecord`]):
//! the error and the classification of the history it left. The resume check reads `done.json` only, so the record never makes
//! a case a no-op: a failed case is solved again on the next run, and the record is removed when it starts.

use crate::config::{AlphaMode, CfdOptions, ShapeSymmetry};
use crate::convergence::Classification;
use crate::forces::BodyCoeffs;
use crate::forces::BodyCoeffs6;
use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// One case of the matrix: Mach number, angle of attack, sideslip angle and, for the roll-damping
/// runs, the non-dimensional roll rate `p d / (2 V)` (0 = no rotation).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CaseSpec {
    pub mach: f64,
    pub alpha_deg: f64,
    #[serde(default)]
    pub beta_deg: f64,
    #[serde(default)]
    pub roll_hat: f64,
}

impl CaseSpec {
    /// A case at zero sideslip without rotation.
    pub fn new(mach: f64, alpha_deg: f64) -> Self {
        Self { mach, alpha_deg, beta_deg: 0.0, roll_hat: 0.0 }
    }

    /// Roll-damping run (`alpha = beta = 0`) at the roll rate `roll_hat`.
    pub fn roll(mach: f64, roll_hat: f64) -> Self {
        Self { mach, alpha_deg: 0.0, beta_deg: 0.0, roll_hat }
    }

    pub fn is_roll(&self) -> bool {
        self.roll_hat != 0.0
    }
}

/// `[0, +x ascending, -x by increasing magnitude]` of the non-negative list `pos` (which starts with 0).
fn with_negatives(pos: &[f64], negatives: bool) -> Vec<f64> {
    let mut v = pos.to_vec();
    if negatives {
        v.extend(pos.iter().filter(|&&a| a > 0.0).map(|&a| -a));
    }
    v
}

/// All cases ordered for warm starts: by Mach, then sideslip (`0`, the positive angles ascending, the
/// negative ones by magnitude), then the angles of attack in the same order, and finally the roll pair
/// of the Mach number (`alpha = beta = 0`, `+-roll_rate_hat`) when `roll_damping` is on.
///
/// Which signs are solved follows the shape symmetry ([`CfdOptions::shape`]):
///
/// * `axisymmetric` (mirror symmetric about y = 0 and z = 0): `alpha >= 0` and `beta >= 0` only; in
///   `mirror` mode without an exactly z-symmetric mesh each `alpha > 0` is also solved at `-alpha`
///   (odd/even combination, see [`crate::table::apply_alpha_mode`]).
/// * `pitch_plane` (y = 0 only): `+-alpha`, `beta >= 0`.
/// * `none`: `+-alpha` and `+-beta`.
pub fn case_list(opt: &CfdOptions) -> Vec<CaseSpec> {
    let mut machs = opt.machs.clone();
    let mut alphas = opt.alphas_deg.clone();
    let mut betas = opt.betas_deg.clone();
    machs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    alphas.sort_by(|a, b| a.partial_cmp(b).unwrap());
    betas.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let shape = opt.shape();
    // With an exactly z-symmetric mesh the -alpha solution is the mirror image of +alpha: not solved
    // (the mirror combination then reduces to the +alpha result, whose alpha = 0 offset is zero).
    let neg_alpha = shape != ShapeSymmetry::Axisymmetric || (opt.alpha_mode == AlphaMode::Mirror && !opt.z_mirror_mesh);
    let alphas = with_negatives(&alphas, neg_alpha);
    let betas = with_negatives(&betas, shape == ShapeSymmetry::None);
    let mut out = Vec::new();
    for &mach in &machs {
        for &beta_deg in &betas {
            for &alpha_deg in &alphas {
                out.push(CaseSpec { mach, alpha_deg, beta_deg, roll_hat: 0.0 });
            }
        }
        if opt.roll_damping {
            out.push(CaseSpec::roll(mach, opt.roll_rate_hat));
            out.push(CaseSpec::roll(mach, -opt.roll_rate_hat));
        }
    }
    out
}

/// Index (into `cases`) of the case whose restart file seeds case `i`:
///
/// * roll runs: the non-rotating `alpha = beta = 0` case of the same Mach;
/// * `alpha != 0`: the next smaller angle of the same sign at the same Mach and sideslip (or `alpha = 0`);
/// * `alpha = 0`, `beta != 0`: the next smaller sideslip of the same sign at `alpha = 0` (or `beta = 0`);
/// * `alpha = beta = 0`: the same case at the previous Mach.
pub fn warm_start_source(cases: &[CaseSpec], i: usize) -> Option<usize> {
    warm_start_source_for(cases, i, true)
}

/// [`warm_start_source`]; with `cross_mach = false` (RANS) the `alpha = beta = 0` case of every Mach number starts
/// cold, so that each Mach number has its own cold reference residual peak (the residual level scales with the
/// Mach number, roughly as `M^1.8` for the density residual of the flat plate, and not at all regularly for the SA
/// residual).
pub fn warm_start_source_for(cases: &[CaseSpec], i: usize, cross_mach: bool) -> Option<usize> {
    let c = cases[i];
    let plain = |x: &CaseSpec| !x.is_roll() && x.mach == c.mach;
    let smaller = |v: f64, w: f64| (v == 0.0 || v.signum() == w.signum()) && v.abs() < w.abs();
    if c.is_roll() {
        return cases.iter().position(|x| plain(x) && x.alpha_deg == 0.0 && x.beta_deg == 0.0);
    }
    let best = |sel: &dyn Fn(&CaseSpec) -> bool, key: &dyn Fn(&CaseSpec) -> f64| {
        (0..cases.len()).filter(|&j| sel(&cases[j])).max_by(|&p, &q| key(&cases[p]).abs().partial_cmp(&key(&cases[q]).abs()).unwrap())
    };
    if c.alpha_deg != 0.0 {
        return best(&|x| plain(x) && x.beta_deg == c.beta_deg && smaller(x.alpha_deg, c.alpha_deg), &|x| x.alpha_deg);
    }
    if c.beta_deg != 0.0 {
        return best(&|x| plain(x) && x.alpha_deg == 0.0 && smaller(x.beta_deg, c.beta_deg), &|x| x.beta_deg);
    }
    if !cross_mach {
        return None;
    }
    let prev_mach = cases.iter().map(|x| x.mach).filter(|&m| m < c.mach).fold(f64::NEG_INFINITY, f64::max);
    if prev_mach.is_finite() {
        cases.iter().position(|x| !x.is_roll() && x.mach == prev_mach && x.alpha_deg == 0.0 && x.beta_deg == 0.0)
    } else {
        None
    }
}

fn signed(v: f64, width: usize, prec: usize) -> String {
    format!("{}{:0width$.prec$}", if v < 0.0 { "-" } else { "" }, v.abs())
}

impl CaseSpec {
    /// Directory name, e.g. `m0.950_a04.00` or `m0.950_a-04.00` for a negative angle; a sideslip adds
    /// `_b04.00`, a roll-damping run `_r+0.0100` / `_r-0.0100`.
    pub fn dir_name(&self) -> String {
        let mut s = format!("m{:.3}_a{}", self.mach, signed(self.alpha_deg, 5, 2));
        if self.beta_deg != 0.0 {
            s += &format!("_b{}", signed(self.beta_deg, 5, 2));
        }
        if self.roll_hat != 0.0 {
            s += &format!("_r{}{:.4}", if self.roll_hat < 0.0 { "-" } else { "+" }, self.roll_hat.abs());
        }
        s
    }

    pub fn dir(&self, workdir: &Path) -> PathBuf {
        workdir.join(self.dir_name())
    }
}

/// FNV-1a hash of arbitrary parts, 16 hex digits.
pub fn hash_parts(parts: &[&[u8]]) -> String {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for p in parts {
        for b in p.iter().chain(&[0xffu8]) {
            h ^= *b as u64;
            h = h.wrapping_mul(0x100_0000_01b3);
        }
    }
    format!("{h:016x}")
}

/// Significant digits kept of every floating-point number of the computed values that enter a hash (the extracted geometry and
/// the settings made from it). Such a number comes out of floating-point sums and trigonometry whose last digit depends on the
/// machine (the maths library, the instruction set); 12 digits are far below any change of the input that matters and far above
/// that noise.
pub const HASH_DIGITS: usize = 12;

/// `value` with every floating-point number rounded to `digits` significant digits (integers, strings and the structure are
/// unchanged).
pub fn round_floats(value: &mut serde_json::Value, digits: usize) {
    match value {
        serde_json::Value::Number(n) if n.is_f64() => {
            let x = n.as_f64().unwrap_or_default();
            let rounded = format!("{:.*e}", digits.saturating_sub(1), x).parse::<f64>().unwrap_or(x);
            if let Some(r) = serde_json::Number::from_f64(rounded) {
                *n = r;
            }
        }
        serde_json::Value::Array(a) => a.iter_mut().for_each(|v| round_floats(v, digits)),
        serde_json::Value::Object(o) => o.values_mut().for_each(|v| round_floats(v, digits)),
        _ => {}
    }
}

/// The JSON of `value` with its floating-point numbers rounded to [`HASH_DIGITS`] significant digits: the form in which computed
/// values enter a hash, so that a hash made on one machine is the hash of another.
pub fn hash_json<T: Serialize>(value: &T) -> String {
    let mut v = serde_json::to_value(value).unwrap_or_default();
    round_floats(&mut v, HASH_DIGITS);
    v.to_string()
}

/// Hash of everything that determines a case result: its SU2 configuration text and the mesh hash.
pub fn case_hash(cfg_text: &str, mesh_hash: &str) -> String {
    hash_parts(&[cfg_text.as_bytes(), mesh_hash.as_bytes()])
}

pub use crate::history::ResidualPeak;

impl crate::history::StabilityKind {
    /// The coefficients a case is judged on: roll cases add `CMx`, sideslip cases `CFy` and `CMz`.
    pub fn of(spec: &CaseSpec) -> Self {
        if spec.is_roll() {
            Self::Roll
        } else if spec.beta_deg != 0.0 {
            Self::Sideslip
        } else {
            Self::Pitch
        }
    }
}

/// RANS: the per-marker axial coefficients of the row selection the case coefficients come from.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct AxialRecord {
    /// `CFx` of the wall marker and of the base marker (CFD frame, positive aft); `None` without the columns.
    #[serde(default)]
    pub wall_cfx: Option<f64>,
    #[serde(default)]
    pub base_cfx: Option<f64>,
    /// `coeffs.ca` holds the base-cap force: the monitored total was used (marker columns missing) or
    /// the case was taken with the CFD base (`rans_base = "cfd"`). The table must then not add the Barrowman base.
    #[serde(default)]
    pub base_in_cfx: bool,
    /// The marker columns were missing: `coeffs.ca` is the monitored total.
    #[serde(default)]
    pub markers_missing: bool,
}

impl From<&crate::forces::AxialSplit> for AxialRecord {
    fn from(a: &crate::forces::AxialSplit) -> Self {
        Self { wall_cfx: a.wall, base_cfx: a.base, base_in_cfx: a.base_in_cfx, markers_missing: a.wall.is_none() }
    }
}

fn is_false(v: &bool) -> bool {
    !*v
}

/// Result of a finished case, stored as `done.json`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CaseResult {
    pub input_hash: String,
    pub mach: f64,
    pub alpha_deg: f64,
    pub coeffs: BodyCoeffs,
    /// All six coefficients (absent in results written before they were stored).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coeffs6: Option<BodyCoeffs6>,
    #[serde(default)]
    pub beta_deg: f64,
    #[serde(default)]
    pub roll_hat: f64,
    pub iterations: usize,
    /// Euler: the residual reached the target (`false`: accepted as practically converged). RANS: the residuals
    /// dropped far enough below the cold reference peak and the coefficients are flat (`false`: limit cycle). See `runner`.
    pub converged: bool,
    /// log10 of the RMS density residual in the first and the last row of the history (RANS: of the second-order
    /// stage; the reference of the acceptance is `reference_peak`).
    pub residual_first: Option<f64>,
    pub residual_last: Option<f64>,
    pub wall_seconds: f64,
    /// RANS: residual peaks of the cold start this result descends from (its own startup stage, or that of the
    /// first case of its warm-start chain).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference_peak: Option<ResidualPeak>,
    /// RANS: accepted as a limit cycle (coefficients averaged over the window), listed as unconverged.
    #[serde(default, skip_serializing_if = "is_false")]
    pub limit_cycle: bool,
    /// RANS: accepted with a stalled residual (`limit_cycle` is set as well: the coefficients are averaged).
    #[serde(default, skip_serializing_if = "is_false")]
    pub stalled: bool,
    /// RANS: the drop of the density residual below the reference peak that the verdict rests on \[orders\] (the
    /// median of the window for a stalled residual, else the largest residual of the last rows; see
    /// `runner::rans_verdict_drop`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub residual_drop: Option<f64>,
    /// RANS: 95th percentile of the wall y+ of the final solution (base cap excluded).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub yplus_p95: Option<f64>,
    /// RANS: per-marker axial coefficients (wall, base) and whether `coeffs.ca` includes the base cap.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub axial: Option<AxialRecord>,
    /// Remarks on an accepted result (e.g. a first cell above the target y+).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
    /// Convergence classification of the history the result was taken from (`unknown` when the result was written
    /// without one).
    #[serde(default, skip_serializing_if = "Classification::is_blank")]
    pub convergence: Classification,
}

const DONE: &str = "done.json";

/// File name of the record of a failed case.
pub const FAILED: &str = "failed.json";

/// The record a failed case leaves in its directory, `failed.json`: the case, why it failed and how the history it left
/// classifies. It is a record, not a result: the resume check reads `done.json` only, so a failed case runs again on the
/// next run, and the record is removed when it starts. `cfd_cases.csv` and `cfd_report.json` list the failed case from the same
/// classification.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FailedRecord {
    pub input_hash: String,
    pub mach: f64,
    pub alpha_deg: f64,
    #[serde(default)]
    pub beta_deg: f64,
    #[serde(default)]
    pub roll_hat: f64,
    /// The error that ended the case (with its code).
    pub error: String,
    /// The classification of the history the case left (`unknown` without a history).
    #[serde(default)]
    pub convergence: Classification,
}

pub fn write_failed(dir: &Path, r: &FailedRecord) -> Result<()> {
    std::fs::create_dir_all(dir).with_context(|| format!("cannot create {}", dir.display()))?;
    std::fs::write(dir.join(FAILED), serde_json::to_string_pretty(r)?).with_context(|| format!("cannot write {}", dir.join(FAILED).display()))
}

/// The record of a failed case, when there is one.
pub fn read_failed(dir: &Path) -> Option<FailedRecord> {
    serde_json::from_str(&std::fs::read_to_string(dir.join(FAILED)).ok()?).ok()
}

pub fn write_done(dir: &Path, r: &CaseResult) -> Result<()> {
    std::fs::create_dir_all(dir).with_context(|| format!("cannot create {}", dir.display()))?;
    std::fs::write(dir.join(DONE), serde_json::to_string_pretty(r)?).with_context(|| format!("cannot write {}", dir.join(DONE).display()))
}

/// The stored result when it exists, parses and was produced from `input_hash`.
pub fn read_done(dir: &Path, input_hash: &str) -> Option<CaseResult> {
    let r: CaseResult = serde_json::from_str(&std::fs::read_to_string(dir.join(DONE)).ok()?).ok()?;
    (r.input_hash == input_hash).then_some(r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::ShapeSymmetry;
    use crate::test_tmp::TempDir;

    #[test]
    fn ordering_names_and_warm_starts() {
        let o = CfdOptions { machs: vec![0.5, 2.0], alphas_deg: vec![0.0, 4.0, 8.0], alpha_mode: AlphaMode::Single, ..Default::default() };
        let c = case_list(&o);
        assert_eq!(c.len(), 6);
        assert_eq!((c[0].mach, c[0].alpha_deg, c[5].mach, c[5].alpha_deg), (0.5, 0.0, 2.0, 8.0));
        assert_eq!(c[1].dir_name(), "m0.500_a04.00");
        assert_eq!(warm_start_source(&c, 0), None);
        assert_eq!(warm_start_source(&c, 2), Some(1));
        assert_eq!(warm_start_source(&c, 3), Some(0));
        assert_eq!(case_list(&CfdOptions { alpha_mode: AlphaMode::Offset, ..o.clone() }), c);
        // RANS: no warm start across Mach numbers; the alpha chain is kept.
        assert_eq!(warm_start_source_for(&c, 3, false), None);
        assert_eq!(warm_start_source_for(&c, 2, false), Some(1));
        assert_eq!(warm_start_source_for(&c, 4, false), Some(3));
    }

    #[test]
    fn mirror_mode_adds_negative_angles() {
        let o = CfdOptions { machs: vec![2.0, 0.5], alphas_deg: vec![0.0, 4.0, 8.0], z_mirror_mesh: false, ..Default::default() };
        assert_eq!(o.alpha_mode, AlphaMode::Mirror);
        // z-symmetric mesh: no negative angles needed.
        assert_eq!(case_list(&CfdOptions { z_mirror_mesh: true, ..o.clone() }).len(), 6);
        let c = case_list(&o);
        let a: Vec<f64> = c.iter().map(|x| x.alpha_deg).collect();
        assert_eq!(c.len(), 10);
        assert_eq!(&a[..5], &[0.0, 4.0, 8.0, -4.0, -8.0]);
        assert_eq!((c[0].mach, c[5].mach), (0.5, 2.0));
        let names: Vec<String> = c.iter().map(|x| x.dir_name()).collect();
        assert_eq!(names[3], "m0.500_a-04.00");
        assert_eq!(names.iter().collect::<std::collections::BTreeSet<_>>().len(), c.len());
        // Warm starts: both branches grow from alpha = 0; alpha = 0 chains over Mach.
        assert_eq!(warm_start_source(&c, 0), None);
        assert_eq!(warm_start_source(&c, 1), Some(0));
        assert_eq!(warm_start_source(&c, 2), Some(1));
        assert_eq!(warm_start_source(&c, 3), Some(0));
        assert_eq!(warm_start_source(&c, 4), Some(3));
        assert_eq!(warm_start_source(&c, 5), Some(0));
        assert_eq!(warm_start_source(&c, 8), Some(5));
        assert_eq!(warm_start_source(&c, 9), Some(8));
        // The case hash distinguishes the sign of the angle.
        let cfg = |alpha| {
            crate::su2cfg::su2_config(
                &o,
                0.5,
                alpha,
                &crate::su2cfg::RefDims { length: 0.1, area: 0.01 },
                &aero::atmosphere::AtmosphereModel::default().at(0.0),
                &Default::default(),
            )
        };
        assert_ne!(case_hash(&cfg(4.0), "m"), case_hash(&cfg(-4.0), "m"));
    }

    #[test]
    fn sideslip_and_roll_cases() {
        let base =
            CfdOptions { machs: vec![0.8, 2.0], alphas_deg: vec![0.0, 4.0], betas_deg: vec![0.0, 4.0], alpha_mode: AlphaMode::Single, ..Default::default() };
        // Axisymmetric shape: only the positive quadrant (mirror images are not solved).
        let c = case_list(&base);
        assert_eq!(c.len(), 8);
        // Pitch-plane symmetry: +-alpha, beta >= 0. No symmetry: +-alpha and +-beta.
        let pp = case_list(&CfdOptions { shape_symmetry: Some(ShapeSymmetry::PitchPlane), ..base.clone() });
        assert_eq!(pp.len(), 2 * 3 * 2);
        let none = case_list(&CfdOptions { shape_symmetry: Some(ShapeSymmetry::None), ..base.clone() });
        assert_eq!(none.len(), 2 * 3 * 3);
        assert!(none.iter().any(|x| x.beta_deg == -4.0 && x.alpha_deg == -4.0));
        let names: std::collections::BTreeSet<String> = none.iter().map(|x| x.dir_name()).collect();
        assert_eq!(names.len(), none.len());
        assert!(names.contains("m0.800_a-04.00_b-04.00") && names.contains("m2.000_a00.00"));
        // Existing names are unchanged without sideslip and roll.
        assert_eq!(CaseSpec::new(0.95, 4.0).dir_name(), "m0.950_a04.00");
        // Roll pair after the matrix of each Mach number.
        let r = case_list(&CfdOptions { roll_damping: true, roll_rate_hat: 0.01, ..base.clone() });
        assert_eq!(r.len(), 12);
        assert_eq!((r[4], r[5]), (CaseSpec::roll(0.8, 0.01), CaseSpec::roll(0.8, -0.01)));
        assert_eq!(r[4].dir_name(), "m0.800_a00.00_r+0.0100");
        assert_eq!(r[5].dir_name(), "m0.800_a00.00_r-0.0100");
        // Warm starts: sideslip chains from alpha = 0, alpha from the same sideslip, roll from the plain (0, 0).
        let at = |m: f64, a: f64, b: f64| r.iter().position(|x| *x == CaseSpec { mach: m, alpha_deg: a, beta_deg: b, roll_hat: 0.0 }).unwrap();
        assert_eq!(warm_start_source(&r, at(0.8, 4.0, 4.0)), Some(at(0.8, 0.0, 4.0)));
        assert_eq!(warm_start_source(&r, at(0.8, 0.0, 4.0)), Some(at(0.8, 0.0, 0.0)));
        assert_eq!(warm_start_source(&r, 4), Some(at(0.8, 0.0, 0.0)));
        assert_eq!(warm_start_source(&r, 5), Some(at(0.8, 0.0, 0.0)));
        assert_eq!(warm_start_source(&r, at(2.0, 0.0, 0.0)), Some(at(0.8, 0.0, 0.0)));
    }

    #[test]
    fn done_file_respects_hash() {
        let dir = TempDir::new("cfd_case");
        let h = case_hash("a", "m");
        assert_ne!(h, case_hash("b", "m"));
        let r = CaseResult {
            input_hash: h.clone(),
            mach: 2.0,
            alpha_deg: 4.0,
            coeffs: BodyCoeffs { cn: 0.1, ca: 0.3, mom: 0.08 },
            coeffs6: None,
            beta_deg: 0.0,
            roll_hat: 0.0,
            iterations: 120,
            converged: true,
            residual_first: Some(-2.0),
            residual_last: Some(-6.1),
            wall_seconds: 12.5,
            reference_peak: None,
            limit_cycle: false,
            stalled: false,
            residual_drop: None,
            yplus_p95: None,
            axial: None,
            warnings: vec![],
            convergence: Default::default(),
        };
        // Euler results keep their file layout (no RANS fields, no empty classification).
        let euler = serde_json::to_string(&r).unwrap();
        assert!(
            !euler.contains("reference_peak")
                && !euler.contains("limit_cycle")
                && !euler.contains("stalled")
                && !euler.contains("residual_drop")
                && !euler.contains("yplus")
                && !euler.contains("axial")
                && !euler.contains("warnings")
                && !euler.contains("convergence")
        );
        write_done(&dir, &r).unwrap();
        let back = read_done(&dir, &h).unwrap();
        assert_eq!(back.coeffs, r.coeffs);
        assert!(read_done(&dir, "other").is_none());
        // RANS fields round-trip.
        let rans = CaseResult {
            reference_peak: Some(ResidualPeak { rho: -2.1, nu: -5.0 }),
            limit_cycle: true,
            stalled: true,
            residual_drop: Some(0.9),
            yplus_p95: Some(1.2),
            axial: Some(AxialRecord { wall_cfx: Some(0.25), base_cfx: Some(0.05), base_in_cfx: false, markers_missing: false }),
            warnings: vec!["w".into()],
            ..r.clone()
        };
        write_done(&dir, &rans).unwrap();
        let back = read_done(&dir, &h).unwrap();
        assert_eq!((back.reference_peak, back.limit_cycle, back.yplus_p95, back.warnings), (rans.reference_peak, true, Some(1.2), vec!["w".to_string()]));
        assert_eq!(back.axial, rans.axial);
        assert!(back.stalled && back.residual_drop == Some(0.9));
    }

    #[test]
    fn the_classification_is_stored_and_a_result_without_one_reads_as_unknown() {
        use crate::convergence::{EquationEvidence, Status};
        let dir = TempDir::new("cfd_case_convergence");
        let h = case_hash("a", "m");
        let r = CaseResult {
            input_hash: h.clone(),
            mach: 2.0,
            alpha_deg: 4.0,
            coeffs: BodyCoeffs { cn: 0.1, ca: 0.3, mom: 0.08 },
            coeffs6: None,
            beta_deg: 0.0,
            roll_hat: 0.0,
            iterations: 120,
            converged: false,
            residual_first: Some(-2.0),
            residual_last: Some(-6.1),
            wall_seconds: 12.5,
            reference_peak: None,
            limit_cycle: false,
            stalled: false,
            residual_drop: None,
            yplus_p95: None,
            axial: None,
            warnings: vec![],
            convergence: Classification {
                status: Status::Stalled,
                reason: "stuck".into(),
                rows_judged: 120,
                window: 60,
                equations: vec![EquationEvidence { name: "rms[nu]".into(), peak: Some(-7.0), drop: Some(0.9), need: 2.0, ..Default::default() }],
                coefficients: vec![],
                ..Default::default()
            },
        };
        write_done(&dir, &r).unwrap();
        let back = read_done(&dir, &h).unwrap();
        assert_eq!((back.convergence.status, back.convergence.rows_judged), (Status::Stalled, 120));
        assert_eq!(back.convergence.equations[0].drop, Some(0.9));
        // A result written before the classification existed: the field is absent and reads as unknown, not as an error.
        let mut v = serde_json::to_value(&r).unwrap();
        v.as_object_mut().unwrap().remove("convergence");
        std::fs::write(dir.join("done.json"), v.to_string()).unwrap();
        let old = read_done(&dir, &h).expect("an old done.json still loads");
        assert_eq!(old.convergence.status, Status::Unknown);
        assert!(old.convergence.is_blank());
        // A value that is not finite inside the evidence does not make the file unreadable (the case would be solved again).
        let mut nan = r.clone();
        nan.convergence.equations[0].drop = Some(f64::NAN);
        write_done(&dir, &nan).unwrap();
        assert_eq!(read_done(&dir, &h).unwrap().convergence.equations[0].drop, None);
    }

    #[test]
    fn a_result_read_and_written_again_keeps_every_digit_of_its_numbers() {
        // A result is read and written again when a stall is judged again or a record moves to another hash. Its numbers
        // must come back with the same bits: 0.40333766842150004 (the axial coefficient of a real case) read one unit in the
        // last place off would be written back as 0.4033376684215.
        let dir = TempDir::new("cfd_case_roundtrip");
        let h = case_hash("a", "m");
        let r = CaseResult {
            input_hash: h.clone(),
            mach: 0.4,
            alpha_deg: 0.0,
            coeffs: BodyCoeffs { cn: -2.7755575615628914e-17, ca: 0.40333766842150004, mom: 1.0000000000000002 },
            coeffs6: None,
            beta_deg: 0.0,
            roll_hat: 0.0,
            iterations: 1100,
            converged: false,
            residual_first: Some(-1.2345678901234567),
            residual_last: Some(-6.789012345678901),
            wall_seconds: 1234.5678901234567,
            reference_peak: None,
            limit_cycle: false,
            stalled: false,
            residual_drop: None,
            yplus_p95: None,
            axial: None,
            warnings: vec![],
            convergence: Default::default(),
        };
        write_done(&dir, &r).unwrap();
        let first = std::fs::read_to_string(dir.join("done.json")).unwrap();
        assert!(first.contains("0.40333766842150004"), "{first}");
        let back = read_done(&dir, &h).unwrap();
        assert_eq!(back.coeffs.ca.to_bits(), r.coeffs.ca.to_bits());
        write_done(&dir, &back).unwrap();
        assert_eq!(std::fs::read_to_string(dir.join("done.json")).unwrap(), first);
    }
}
