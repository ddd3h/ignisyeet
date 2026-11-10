// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! SU2 (v8) configuration file for one (Mach, alpha) case.
//!
//! # Frame and sign conventions (CFD frame)
//!
//! * The body is **fixed** in the mesh and the freestream direction is rotated by the angle of
//!   attack, so SU2's force and moment coefficients are directly body-axis coefficients.
//! * `x` points **downstream** and equals the body axis measured **aft from the nose tip**
//!   (nose tip at the origin, base at `x = L`). `z` is up, `y` is span.
//! * SU2 (3-D) uses freestream velocity direction `(cos a cos b, sin b, sin a cos b)`. With
//!   `SIDESLIP_ANGLE = 0` the flow has a `+z` component for `a > 0`, so the normal force on the
//!   body is `+z`: `CN = CFz` and `CA = CFx` (positive aft, drag-like).
//! * Pitch plane = the x-z plane. The symmetry plane is `y = 0`; the half model keeps `y >= 0`.
//! * Moments are taken about the nose tip (`REF_ORIGIN_MOMENT = 0 0 0`). SU2 computes
//!   `M = r x F`, so `CMy = (z Fx - x Fz) / (q S L)` and a positive normal force acting aft of
//!   the nose gives a negative `CMy` (see [`crate::forces`]).
//! * `REF_LENGTH` is the body diameter `d`, `REF_AREA` the body cross-section `S`; with a half
//!   model `REF_AREA = S/2` so the half-model forces yield full-model coefficients.
//! * Sideslip and roll rate: see [`su2_config_case`].
//! * Markers: `wall` (monitored body surface), `base` (flat base cap; for Euler an Euler wall
//!   that is **not** monitored, so the physically meaningless inviscid base pressure never
//!   enters the axial force and the Barrowman base term replaces it; for RANS a monitored
//!   adiabatic wall), `farfield`, `symmetry`.
//! * Thermodynamic state: ideal air at the pressure and temperature of the reference altitude
//!   (`TD_CONDITIONS`, `TEMPERATURE_FS`); for RANS SU2 then derives the Reynolds number from the
//!   mesh length unit (metres) and the Sutherland viscosity, which equals the Sutherland law of
//!   `aero::atmosphere`.
//! * Time stepping: implicit Euler with adaptive CFL starting at `cfl`
//!   (limits `0.2 cfl` .. `50 cfl`, factors 0.5 down / 1.2 up; RANS `0.2 cfl` .. `40 cfl`).
//!
//! # RANS
//!
//! SA-neg (`SA_OPTIONS = NEGATIVE, WITHFT2`: SU2 8.3 rejects `NEGATIVE` alone as a non-standard SA-neg) on the
//! boundary-layer mesh of `mesh`. With `yplus <= 5` the wall is resolved (adiabatic `MARKER_HEATFLUX`, no wall
//! function); with `yplus` in 30..150 the standard wall function is added ([`CfdOptions::wall_function`]).
//! A cold case runs in two stages in the same directory ([`Stage`]):
//!
//! * [`Stage::Startup`]: first-order Roe from the freestream (`scheme = "jst"`: JST), at most [`RANS_STARTUP_MAX_ITER`]
//!   iterations or until the density residual is [`RANS_STARTUP_DROP`] orders below its peak (`REL_RMS_DENSITY`;
//!   checked from iteration [`RANS_STARTUP_MIN_ITER`] on), the SA equation at [`RANS_STARTUP_TURB_CFL`] of the flow
//!   CFL. History `history_startup.csv`, restart [`STARTUP_RESTART`]. After a divergence the runner repeats it once
//!   with the conservative settings ([`CaseFiles::conservative`]: CFL limited to [`RANS_CONSERVATIVE_CFL_FACTOR`]
//!   `cfl`, SA equation at [`RANS_CONSERVATIVE_TURB_CFL`] of it), which the second-order stage then keeps.
//! * [`Stage::Final`]: second-order (MUSCL) Roe, or HLLC for `scheme = "hllc"`, with the limiter of `aero.cfd.limiter`
//!   (the node-based Venkatakrishnan limiter by default, never frozen), restarted from the startup result
//!   [`STARTUP_RESTART`]; history `history.csv`, restart `restart.dat`. A warm start runs this stage only, from the
//!   neighbour's `restart.dat`. After a divergence the runner repeats it once from the startup result with the
//!   conservative settings, which change the CFL limits and the CFL of the SA equation and nothing else: the flux, the
//!   reconstruction and the limiter are the same in every attempt of a case. A warm start that diverged is repeated once
//!   from the same restart with the SA equation at [`RANS_WARM_RETRY_TURB_CFL`] of the flow CFL
//!   ([`CaseFiles::reduced_turb_cfl`]; the CFL limits stay), which adds the line `CFL_REDUCTION_TURB` and nothing else.
//!
//! Both: Green-Gauss gradients with weighted-least-squares reconstruction gradients, first-order upwind SA,
//! FGMRES + ILU(0) to a relative tolerance of 0.05 (25 iterations at most), the
//! per-marker coefficients (`AERO_COEFF_SURF`: `CFx(wall)`, `CFx(base)`, ...) and the SA residual (`rms[nu]`) in
//! the history, `Y_Plus` in the surface file. SU2 itself stops only at the residual floor
//! [`RANS_RESIDUAL_FLOOR`]: the runner judges convergence against the residual peak of the cold start.
//! Verified on a quasi-2-D turbulent flat plate (y+ about 1) at M 0.2 and M 2: residual down more than 4 orders
//! within 500 second-order iterations, skin friction within 1 % of the SA value of the NASA TMR case at M 0.2 and
//! within 4 % of van Driest II at M 2.
//!
//! # Settings written for the numerical scheme
//!
//! Euler: Roe (`scheme = "roe"`) or HLLC (`scheme = "hllc"`, the same file with `CONV_NUM_METHOD_FLOW= HLLC`) with MUSCL
//! reconstruction (weighted-least-squares gradients) and the Venkatakrishnan limiter (`VENKAT_LIMITER_COEFF = 0.05`),
//! active in every iteration (no `LIMITER_ITER`: SU2 8.3.0 recomputes the limiter while the inner iteration is at most
//! `LIMITER_ITER`, default 999999). `aero.cfd.limiter` does not change the Euler file (`"van_albada_edge"` is refused for
//! Euler). `scheme = "jst"` writes the Jameson-Schmidt-Turkel scheme (`JST_SENSOR_COEFF = ( 0.5, 0.02 )`) without
//! reconstruction. Time integration is implicit Euler (pseudo time) with FGMRES + ILU (tolerance 1e-6, 10 iterations); the
//! adaptive CFL starts at `cfl` (default 5), grows by 1.2 while the residual falls, shrinks by 0.5 when it worsens, between
//! `0.2 cfl` and `50 cfl`. `iterations` is `ITER`; the convergence field is the density RMS residual. `multigrid` (0..4)
//! writes `MGLEVEL` and
//! `MGCYCLE`; on the sample meshes SU2 builds no coarse grid and the setting has no effect.
//!
//! RANS (`scheme = "roe"` or `"hllc"`): the second-order stage uses MUSCL with the limiter of `aero.cfd.limiter`, never
//! frozen (no `LIMITER_ITER`; a Venkatakrishnan limiter frozen at iteration 100 or 400 diverged at the sharp fin
//! leading edge of the Basic Finner). `"venkatakrishnan"` (the default) writes `SLOPE_LIMITER_FLOW= VENKATAKRISHNAN` with
//! `VENKAT_LIMITER_COEFF= 0.05`: a node-based limiter that keeps the reconstructed value at an edge essentially within
//! the range of the values at all neighbours of the node (a smooth function: a small excursion remains possible).
//! `"van_albada_edge"` writes `SLOPE_LIMITER_FLOW= VAN_ALBADA_EDGE`: each edge is limited by the difference between its own
//! two nodes only, which does not bound the reconstruction by the other neighbours of the node. In SI units
//! (`nondimensional = false`) the sample rocket at M 0.8 and the cone at M 2 converge with the edge-based limiter; with
//! `"venkatakrishnan"` the sample rocket stalls and the first attempt of the cone trips the divergence rule (the density
//! residual chatters). The first-order startup stage has no limiter. Roe writes `USE_ACCURATE_FLUX_JACOBIANS= YES`; SU2 8.3 reads that flag in the
//! AUSM+up(2) and SLAU(2) fluxes only, so it does not change the Roe flux, and HLLC does not get it. HLLC takes no
//! entropy-fix parameter either (`ENTROPY_FIX_COEFF` is read by the Roe flux, not by HLLC). Green-Gauss gradients for
//! the viscous and turbulence terms, weighted-least-squares reconstruction gradients (also for HLLC), first-order
//! upwind SA (`SCALAR_UPWIND`), FGMRES + ILU(0) at a relative tolerance of 0.05 with at most 25 iterations (the loose
//! solve is what lets the CFL reach its cap), CFL between `0.2 cfl` and `40 cfl`.
//! The formulation of a RANS case follows `aero.cfd.nondimensional`, which is `true` when it is not set (`scheme = "jst"` and
//! Euler: SI units): `REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE` in every stage of every case (the startup, the
//! second-order stage and the conservative retry of both), `DIMENSIONAL` with `false`; nothing else in the file depends on it.
//! SU2 then solves with the freestream pressure, density and temperature equal to 1. Its Venkatakrishnan threshold
//! (`(VENKAT_LIMITER_COEFF * 1 m)^3` in the square of each limited variable) is then a neighbour difference of about 1 % of the
//! freestream value of each variable, where in SI units it is negligible against any difference of the pressure, the velocity
//! and the temperature. The edge-based Van Albada limiter does not depend on the units. A restart file holds the solution in
//! the units of the run that wrote it and SU2 reads it unscaled, so the runner records the formulation next to every restart
//! file (see [`crate::formulation`]). Euler is always `DIMENSIONAL`.
//! The convergence fields are the density and SA residuals at 1e-14; the history carries the residuals,
//! `rms[nu]`, the relative residual, the force coefficients, the per-marker coefficients (`AERO_COEFF_SURF`:
//! `CFx(wall)`, `CFx(base)`, ...), the linear solver iterations and the CFL number. The flow field and wall
//! distribution (`restart.dat`, `surface_flow.vtk`, with the wall `y+`) are written every [`OUTPUT_FREQ`] iterations.
//! The freestream SA variable is `3 nu` (`FREESTREAM_NU_FACTOR = 3`); the viscosity is the Sutherland law
//! (`1.716e-5` Pa s, `273.15` K, `110.4` K) and the walls are adiabatic (`MARKER_HEATFLUX` 0 on `wall` and `base`).
//!
//! The main lines of the Euler file for `M = 2`, `alpha = 4 deg`, half model and a 0.1 m reference diameter:
//! `SOLVER= EULER`, `MACH_NUMBER= 2`, `AOA= 4`, `SIDESLIP_ANGLE= 0`, `FREESTREAM_OPTION= TEMPERATURE_FS` with the
//! pressure and temperature of the launch altitude, `REF_ORIGIN_MOMENT_X= 0`, `REF_LENGTH= 0.1`,
//! `REF_AREA= 0.0039269908` (half of the cross-section for the half model), `MARKER_EULER= ( wall, base )`,
//! `MARKER_MONITORING= ( wall )`, `MARKER_FAR= ( farfield )`, `MARKER_SYM= ( symmetry )`.
//!
//! # Sideslip and roll rate
//!
//! The angle of attack goes to `AOA` and the body-axis sideslip `beta` is passed as `SIDESLIP_ANGLE = -beta`: the
//! SU2 freestream direction in the CFD frame is `(cos a cos b', sin b', sin a cos b')` and its `b'` has the opposite
//! sign of the body-axis `beta` (checked against the expansion of the axisymmetric table). A roll-damping case
//! keeps the body fixed and uses a steady rotating frame (`GRID_MOVEMENT= ROTATING_FRAME`, `MOTION_ORIGIN= 0 0 0`,
//! `ROTATION_RATE= -p 0 0`): the CFD `x` points aft, so a positive body-axis roll rate is a rotation about `-x`.
//! The rate follows from the non-dimensional `p_hat = roll_rate_hat` as `p = 2 V p_hat / d` with `V = M a` at the
//! reference altitude, so `Clp = dCl/dp_hat` has the normalisation of the flight model.

use crate::case::CaseSpec;
use crate::config::{CfdOptions, FlowModel, Limiter, MultigridCycle, Scheme};
use aero::atmosphere::{Atmosphere, GAMMA, R_AIR};

/// `VENKAT_LIMITER_COEFF` of the Venkatakrishnan limiter: larger values limit less, values towards 0 limit more.
pub const VENKAT_LIMITER_COEFF: f64 = 0.05;

/// RANS startup stage: iteration cap ...
pub const RANS_STARTUP_MAX_ITER: usize = 500;
/// ... orders of the density-residual drop below its peak that end it early ...
pub const RANS_STARTUP_DROP: f64 = 2.0;
/// ... and the first iteration at which that drop is checked.
pub const RANS_STARTUP_MIN_ITER: usize = 100;
/// RANS final stage: `CONV_RESIDUAL_MINVAL` (a floor far below any acceptance level; the runner stops the case).
pub const RANS_RESIDUAL_FLOOR: f64 = -14.0;
/// Euler: `CONV_RESIDUAL_MINVAL` is at least this many orders below the target `convergence` (and at most
/// [`RANS_RESIDUAL_FLOOR`]).
pub const EULER_FLOOR_MARGIN: f64 = 2.0;
/// RANS: upper CFL limit in units of `cfl`.
pub const RANS_CFL_MAX_FACTOR: f64 = 40.0;
/// `OUTPUT_WRT_FREQ` (iterations): SU2 writes its restart and surface files every this many iterations. The runner's early
/// stop does not depend on it: asked to finish (SIGTERM to the SU2 processes), SU2 8.3 writes every file once more and exits
/// (see `runner::solve`). The periodic files are what is left when a run is cut short from outside.
pub const OUTPUT_FREQ: usize = 50;
/// RANS conservative retry after a divergence: upper CFL limit in units of `cfl` ...
pub const RANS_CONSERVATIVE_CFL_FACTOR: f64 = 4.0;
/// ... and `CFL_REDUCTION_TURB` (the CFL of the SA equation relative to the flow CFL).
pub const RANS_CONSERVATIVE_TURB_CFL: f64 = 0.2;
/// RANS startup stage: `CFL_REDUCTION_TURB`. At the full flow CFL (200) the SA residual of the sample rocket at M 2
/// on the 8 mm mesh grew from 1e-8 to 1e+15 within 80 iterations while the density residual kept falling; with the
/// SA equation at 0.2 of the flow CFL the startup converged (density residual -8.1, SA -9.0 after 250 iterations).
pub const RANS_STARTUP_TURB_CFL: f64 = 0.2;
/// RANS warm start that diverged, repeated once from the same restart: `CFL_REDUCTION_TURB`, the CFL of the SA equation relative to the
/// flow CFL. The CFL limit of the flow equations stays at [`RANS_CFL_MAX_FACTOR`] `cfl`: only the SA equation, whose residual climbs
/// when a warm start diverges, is slowed down.
pub const RANS_WARM_RETRY_TURB_CFL: f64 = 0.2;
/// History file (without `.csv`) of the RANS startup stage.
pub const STARTUP_HISTORY: &str = "history_startup";
/// Restart file of the RANS startup stage (kept apart from `restart.dat`, so that a diverged second-order stage can
/// be repeated from it).
pub const STARTUP_RESTART: &str = "restart_startup.dat";

/// Stage of a case. Euler cases have the single stage [`Stage::Final`]; see the module documentation for RANS.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Stage {
    /// RANS: first-order startup from the freestream.
    Startup,
    /// Euler: the only stage. RANS: second-order stage.
    #[default]
    Final,
}

/// Reference dimensions of the full (not halved) rocket.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RefDims {
    /// Reference length: body diameter \[m\].
    pub length: f64,
    /// Reference area: body cross-section [m^2].
    pub area: f64,
}

/// File names (relative to the case directory) used by a case.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CaseFiles {
    pub mesh: String,
    /// Restart file used as initial solution: a neighbouring case (warm start) or, in the RANS final stage of a
    /// cold start, the case's own startup result ([`STARTUP_RESTART`]).
    pub restart_from: Option<String>,
    pub stage: Stage,
    /// RANS: the conservative settings of the retry after a divergence (CFL limit [`RANS_CONSERVATIVE_CFL_FACTOR`]
    /// `cfl`, turbulence CFL [`RANS_CONSERVATIVE_TURB_CFL`] of it).
    pub conservative: bool,
    /// RANS second-order stage with the normal CFL limit: the repeat of a warm start that diverged, from the same restart, with the CFL
    /// of the SA equation at [`RANS_WARM_RETRY_TURB_CFL`] of the flow CFL (`CFL_REDUCTION_TURB`, the line after `CFL_ADAPT_PARAM`) and
    /// nothing else changed. Where that line is written already (the first-order startup, the conservative settings) and for Euler it
    /// changes nothing.
    pub reduced_turb_cfl: bool,
}

impl Default for CaseFiles {
    fn default() -> Self {
        Self { mesh: "mesh.su2".into(), restart_from: None, stage: Stage::Final, conservative: false, reduced_turb_cfl: false }
    }
}

#[derive(Default)]
struct Cfg(Vec<String>);

impl Cfg {
    fn kv(&mut self, k: &str, v: impl std::fmt::Display) {
        self.0.push(format!("{k}= {v}"));
    }
    fn blank(&mut self) {
        self.0.push(String::new());
    }
}

/// Text of the SU2 configuration for Mach `mach` and angle of attack `alpha_deg` (no sideslip, no rotation).
pub fn su2_config(opt: &CfdOptions, mach: f64, alpha_deg: f64, dims: &RefDims, atm: &Atmosphere, files: &CaseFiles) -> String {
    su2_config_case(opt, &CaseSpec::new(mach, alpha_deg), dims, atm, files)
}

/// Roll rate [rad/s] of a roll-damping run: `p = 2 V p_hat / d` with `V = M a` at the reference altitude.
pub fn roll_rate(spec: &CaseSpec, dims: &RefDims, atm: &Atmosphere) -> f64 {
    2.0 * spec.mach * atm.sound_speed * spec.roll_hat / dims.length
}

/// Text of the SU2 configuration of one case.
///
/// * `SIDESLIP_ANGLE = -beta`: SU2's freestream direction is `(cos a cos b', sin b', sin a cos b')` with
///   `b'` its sideslip angle, while the body-axis sideslip is `beta = asin(v / V)` with `v` along
///   `y_body = y_cfd`; the two have opposite sign in the CFD frame (verified against the expansion of
///   an axisymmetric table).
/// * Roll-damping runs (`roll_hat != 0`, `alpha = beta = 0`): steady rotating reference frame,
///   `GRID_MOVEMENT = ROTATING_FRAME` about the nose-tip origin with `ROTATION_RATE = (-p, 0, 0)`
///   (the CFD x axis points aft, so a positive body roll rate is a rotation about `-x`). The rate is
///   fixed by `p = 2 V p_hat / d` ([`roll_rate`]), `V` from the Mach number and the reference
///   atmosphere, so that `Clp = dCl / dp_hat` has the normalisation of the flight model.
pub fn su2_config_case(opt: &CfdOptions, spec: &CaseSpec, dims: &RefDims, atm: &Atmosphere, files: &CaseFiles) -> String {
    let (mach, alpha_deg) = (spec.mach, spec.alpha_deg);
    let rans = opt.model == FlowModel::Rans;
    let startup = rans && files.stage == Stage::Startup;
    let conservative = rans && files.conservative;
    let warm_retry = rans && files.reduced_turb_cfl;
    let area = if opt.symmetry { 0.5 * dims.area } else { dims.area };
    let mut c = Cfg::default();
    c.kv("SOLVER", if rans { "RANS" } else { "EULER" });
    if rans {
        c.kv("KIND_TURB_MODEL", "SA");
        c.kv("SA_OPTIONS", "( NEGATIVE, WITHFT2 )");
    }
    c.kv("MATH_PROBLEM", "DIRECT");
    c.kv("SYSTEM_MEASUREMENTS", "SI");
    c.kv("RESTART_SOL", if files.restart_from.is_some() { "YES" } else { "NO" });
    if let Some(f) = &files.restart_from {
        c.kv("SOLUTION_FILENAME", f);
    }
    c.blank();
    c.kv("MACH_NUMBER", format!("{mach:.6}"));
    c.kv("AOA", format!("{alpha_deg:.6}"));
    if spec.beta_deg == 0.0 {
        c.kv("SIDESLIP_ANGLE", "0.0");
    } else {
        c.kv("SIDESLIP_ANGLE", format!("{:.6}", -spec.beta_deg));
    }
    c.kv("FLUID_MODEL", "IDEAL_GAS");
    c.kv("GAMMA_VALUE", GAMMA);
    c.kv("GAS_CONSTANT", format!("{R_AIR:.5}"));
    c.kv("INIT_OPTION", "TD_CONDITIONS");
    c.kv("FREESTREAM_OPTION", "TEMPERATURE_FS");
    c.kv("FREESTREAM_PRESSURE", format!("{:.4}", atm.pressure));
    c.kv("FREESTREAM_TEMPERATURE", format!("{:.4}", atm.temperature));
    if rans {
        c.kv("VISCOSITY_MODEL", "SUTHERLAND");
        c.kv("MU_REF", "1.716E-5");
        c.kv("MU_T_REF", "273.15");
        c.kv("SUTHERLAND_CONSTANT", "110.4");
        c.kv("FREESTREAM_NU_FACTOR", "3.0");
    }
    c.kv("REF_DIMENSIONALIZATION", opt.ref_dimensionalization());
    c.blank();
    c.kv("REF_ORIGIN_MOMENT_X", "0.0");
    c.kv("REF_ORIGIN_MOMENT_Y", "0.0");
    c.kv("REF_ORIGIN_MOMENT_Z", "0.0");
    c.kv("REF_LENGTH", format!("{:.8}", dims.length));
    c.kv("REF_AREA", format!("{area:.10}"));
    c.blank();
    if rans {
        c.kv("MARKER_HEATFLUX", "( wall, 0.0, base, 0.0 )");
        if opt.wall_function() {
            // First cell in the log layer: the wall shear comes from the standard (log-law) wall function.
            c.kv("MARKER_WALL_FUNCTIONS", "( wall, STANDARD_WALL_FUNCTION, base, STANDARD_WALL_FUNCTION )");
        }
        c.kv("MARKER_MONITORING", "( wall, base )");
    } else {
        c.kv("MARKER_EULER", "( wall, base )");
        c.kv("MARKER_MONITORING", "( wall )");
    }
    c.kv("MARKER_FAR", "( farfield )");
    if opt.symmetry {
        c.kv("MARKER_SYM", "( symmetry )");
    }
    c.kv("MARKER_PLOTTING", "( wall, base )");
    if spec.is_roll() {
        c.blank();
        c.kv("GRID_MOVEMENT", "ROTATING_FRAME");
        c.kv("MOTION_ORIGIN", "0.0 0.0 0.0");
        c.kv("ROTATION_RATE", format!("{:.6} 0.0 0.0", -roll_rate(spec, dims, atm)));
    }
    c.blank();
    if !rans {
        c.kv("NUM_METHOD_GRAD", "WEIGHTED_LEAST_SQUARES");
    } else {
        c.kv("NUM_METHOD_GRAD", "GREEN_GAUSS");
        if opt.scheme != Scheme::Jst {
            // SU2 refuses a reconstruction gradient with a centred scheme.
            c.kv("NUM_METHOD_GRAD_RECON", "WEIGHTED_LEAST_SQUARES");
        }
    }
    if opt.scheme == Scheme::Jst {
        c.kv("CONV_NUM_METHOD_FLOW", "JST");
        c.kv("JST_SENSOR_COEFF", "( 0.5, 0.02 )");
        c.kv("MUSCL_FLOW", "NO");
    } else {
        // Roe or HLLC with MUSCL reconstruction. The RANS startup stage is first-order Roe whatever the scheme.
        let hllc = opt.scheme == Scheme::Hllc && !startup;
        c.kv("CONV_NUM_METHOD_FLOW", if hllc { "HLLC" } else { "ROE" });
        if startup {
            c.kv("MUSCL_FLOW", "NO");
        } else {
            c.kv("MUSCL_FLOW", "YES");
            // The node-based Venkatakrishnan limiter (Euler; the RANS default), or the edge-based Van Albada limiter (RANS on
            // request).
            match opt.effective_limiter() {
                Some(Limiter::VanAlbadaEdge) => c.kv("SLOPE_LIMITER_FLOW", "VAN_ALBADA_EDGE"),
                _ => {
                    c.kv("SLOPE_LIMITER_FLOW", "VENKATAKRISHNAN");
                    c.kv("VENKAT_LIMITER_COEFF", VENKAT_LIMITER_COEFF);
                }
            }
        }
        if rans && !hllc {
            // SU2 8.3 reads this flag in the AUSM+up(2) and SLAU(2) fluxes only; it is written with Roe, not with HLLC.
            c.kv("USE_ACCURATE_FLUX_JACOBIANS", "YES");
        }
    }
    c.kv("TIME_DISCRE_FLOW", "EULER_IMPLICIT");
    if rans {
        c.kv("CONV_NUM_METHOD_TURB", "SCALAR_UPWIND");
        c.kv("MUSCL_TURB", "NO");
        c.kv("TIME_DISCRE_TURB", "EULER_IMPLICIT");
    }
    c.blank();
    c.kv("CFL_NUMBER", opt.cfl);
    c.kv("CFL_ADAPT", "YES");
    // ( factor down, factor up, CFL min, CFL max )
    let cfl_max = if conservative {
        RANS_CONSERVATIVE_CFL_FACTOR
    } else if rans {
        RANS_CFL_MAX_FACTOR
    } else {
        50.0
    };
    c.kv("CFL_ADAPT_PARAM", format!("( 0.5, 1.2, {:.3}, {:.1} )", 0.2 * opt.cfl, cfl_max * opt.cfl));
    if conservative {
        c.kv("CFL_REDUCTION_TURB", RANS_CONSERVATIVE_TURB_CFL);
    } else if startup {
        c.kv("CFL_REDUCTION_TURB", RANS_STARTUP_TURB_CFL);
    } else if warm_retry {
        c.kv("CFL_REDUCTION_TURB", RANS_WARM_RETRY_TURB_CFL);
    }
    let mg = opt.multigrid_levels();
    if mg > 0 {
        c.kv("MGLEVEL", mg);
        c.kv(
            "MGCYCLE",
            match opt.multigrid_cycle {
                MultigridCycle::W => "W_CYCLE",
                MultigridCycle::V => "V_CYCLE",
            },
        );
    }
    c.kv("LINEAR_SOLVER", "FGMRES");
    c.kv("LINEAR_SOLVER_PREC", "ILU");
    if rans {
        // Inexact Newton steps: a relative tolerance of 0.05 lets the CFL grow to its limit (flat plate).
        c.kv("LINEAR_SOLVER_ILU_FILL_IN", "0");
        c.kv("LINEAR_SOLVER_ERROR", "0.05");
        c.kv("LINEAR_SOLVER_ITER", "25");
    } else {
        c.kv("LINEAR_SOLVER_ERROR", "1E-6");
        c.kv("LINEAR_SOLVER_ITER", "10");
    }
    c.blank();
    if startup {
        c.kv("ITER", opt.iterations.min(RANS_STARTUP_MAX_ITER));
        c.kv("CONV_FIELD", "REL_RMS_DENSITY");
        c.kv("CONV_RESIDUAL_MINVAL", -RANS_STARTUP_DROP);
        c.kv("CONV_STARTITER", RANS_STARTUP_MIN_ITER);
    } else if rans {
        c.kv("ITER", opt.iterations);
        c.kv("CONV_FIELD", "( RMS_DENSITY, RMS_NU_TILDE )");
        c.kv("CONV_RESIDUAL_MINVAL", RANS_RESIDUAL_FLOOR);
        c.kv("CONV_STARTITER", "10");
    } else {
        c.kv("ITER", opt.iterations);
        c.kv("CONV_FIELD", "RMS_DENSITY");
        // A floor below the target: the runner stops the case once the target is reached and the coefficient trend has
        // settled (SU2 stopping by itself at the target left CN at M 0.8 up to 1.4 % short of its converged value).
        c.kv("CONV_RESIDUAL_MINVAL", (opt.residual_minval() - EULER_FLOOR_MARGIN).min(RANS_RESIDUAL_FLOOR));
        c.kv("CONV_STARTITER", "10");
    }
    c.blank();
    c.kv("MESH_FILENAME", &files.mesh);
    c.kv("MESH_FORMAT", "SU2");
    c.kv("RESTART_FILENAME", if startup { STARTUP_RESTART } else { "restart.dat" });
    c.kv("CONV_FILENAME", if startup { STARTUP_HISTORY } else { "history" });
    c.kv("SURFACE_FILENAME", "surface_flow");
    c.kv("TABULAR_FORMAT", "CSV");
    c.kv("OUTPUT_FILES", "( RESTART, SURFACE_CSV, SURFACE_PARAVIEW_ASCII )");
    if rans {
        c.kv("HISTORY_OUTPUT", "( ITER, RMS_RES, REL_RMS_RES, AERO_COEFF, AERO_COEFF_SURF, LINSOL, CFL_NUMBER )");
        c.kv("SCREEN_OUTPUT", "( INNER_ITER, RMS_DENSITY, RMS_NU_TILDE, LIFT, DRAG, MOMENT_Y, AVG_CFL )");
    } else {
        c.kv("HISTORY_OUTPUT", "( ITER, RMS_RES, AERO_COEFF )");
        c.kv("SCREEN_OUTPUT", "( INNER_ITER, RMS_DENSITY, LIFT, DRAG, MOMENT_Y )");
    }
    c.kv("VOLUME_OUTPUT", "( COORDINATES, SOLUTION, PRIMITIVE )");
    c.kv("SCREEN_WRT_FREQ_INNER", "10");
    c.kv("HISTORY_WRT_FREQ_INNER", "1");
    // Periodic output every `OUTPUT_FREQ` iterations. (The runner's early stop does not wait for it: SU2 writes every file
    // once more when it is asked to finish with SIGTERM; see `runner::solve`.)
    c.kv("OUTPUT_WRT_FREQ", OUTPUT_FREQ);
    c.0.join("\n") + "\n"
}

#[cfg(test)]
mod tests {
    use super::*;
    use aero::atmosphere::AtmosphereModel;

    fn dims() -> RefDims {
        RefDims { length: 0.1, area: std::f64::consts::PI * 0.05 * 0.05 }
    }

    fn atm() -> Atmosphere {
        AtmosphereModel::default().at(0.0)
    }

    fn has(s: &str, line: &str) -> bool {
        s.lines().any(|l| l == line)
    }

    #[test]
    fn euler_half_model_golden_lines() {
        let o = CfdOptions::default();
        let s = su2_config(&o, 2.0, 4.0, &dims(), &atm(), &CaseFiles::default());
        for l in [
            "SOLVER= EULER",
            "MATH_PROBLEM= DIRECT",
            "MACH_NUMBER= 2.000000",
            "AOA= 4.000000",
            "SIDESLIP_ANGLE= 0.0",
            "FREESTREAM_PRESSURE= 101325.0000",
            "FREESTREAM_TEMPERATURE= 288.1500",
            "REF_ORIGIN_MOMENT_X= 0.0",
            "REF_LENGTH= 0.10000000",
            "MARKER_EULER= ( wall, base )",
            "MARKER_MONITORING= ( wall )",
            "MARKER_FAR= ( farfield )",
            "MARKER_SYM= ( symmetry )",
            "CONV_NUM_METHOD_FLOW= ROE",
            "MUSCL_FLOW= YES",
            "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN",
            "TIME_DISCRE_FLOW= EULER_IMPLICIT",
            "CFL_ADAPT= YES",
            "CFL_NUMBER= 5",
            "ITER= 3000",
            "CONV_FIELD= RMS_DENSITY",
            "CONV_RESIDUAL_MINVAL= -14",
            "MESH_FILENAME= mesh.su2",
            "RESTART_SOL= NO",
            "OUTPUT_FILES= ( RESTART, SURFACE_CSV, SURFACE_PARAVIEW_ASCII )",
            "HISTORY_OUTPUT= ( ITER, RMS_RES, AERO_COEFF )",
            "VOLUME_OUTPUT= ( COORDINATES, SOLUTION, PRIMITIVE )",
        ] {
            assert!(has(&s, l), "missing line {l:?} in\n{s}");
        }
        let area = 0.5 * std::f64::consts::PI * 0.05 * 0.05;
        assert!(has(&s, &format!("REF_AREA= {area:.10}")), "{s}");
        assert!(!s.contains("KIND_TURB_MODEL") && !s.contains("MARKER_HEATFLUX"));
        // The first stage never freezes the limiter (SU2's default: active in every iteration).
        assert!(!s.contains("LIMITER_ITER"), "{s}");
        // The residual floor stays below a deep convergence target.
        let deep = su2_config(&CfdOptions { convergence: 1e-13, ..o.clone() }, 2.0, 4.0, &dims(), &atm(), &CaseFiles::default());
        assert!(has(&deep, "CONV_RESIDUAL_MINVAL= -15"), "{deep}");
        // Periodic output that the early stop waits for (restart file of the warm starts).
        assert!(has(&s, "OUTPUT_WRT_FREQ= 50"), "{s}");
    }

    #[test]
    fn multigrid_lines() {
        // Single grid by default: no multigrid lines.
        let d = su2_config(&CfdOptions::default(), 0.8, 2.0, &dims(), &atm(), &CaseFiles::default());
        assert!(!d.contains("MGLEVEL") && !d.contains("MGCYCLE"), "{d}");
        let o =
            CfdOptions { multigrid: Some(3), multigrid_cycle: crate::config::MultigridCycle::V, min_iterations: 100, stable_window: 60, ..Default::default() };
        let s = su2_config(&o, 0.8, 2.0, &dims(), &atm(), &CaseFiles::default());
        for l in ["MGLEVEL= 3", "MGCYCLE= V_CYCLE"] {
            assert!(has(&s, l), "missing {l:?} in\n{s}");
        }
        let w = su2_config(&CfdOptions { multigrid: Some(2), ..Default::default() }, 0.8, 2.0, &dims(), &atm(), &CaseFiles::default());
        assert!(has(&w, "MGLEVEL= 2") && has(&w, "MGCYCLE= W_CYCLE"));
        // The rotating frame of a roll case keeps the multigrid lines.
        let r = su2_config_case(
            &CfdOptions { multigrid: Some(2), symmetry: false, ..Default::default() },
            &CaseSpec::roll(0.8, 0.01),
            &dims(),
            &atm(),
            &CaseFiles::default(),
        );
        assert!(has(&r, "MGLEVEL= 2") && has(&r, "GRID_MOVEMENT= ROTATING_FRAME"));
        // RANS: single grid unless multigrid is set explicitly.
        let rans = CfdOptions { model: FlowModel::Rans, ..Default::default() };
        assert!(!su2_config(&rans, 0.8, 2.0, &dims(), &atm(), &CaseFiles::default()).contains("MGLEVEL"));
        assert!(su2_config(&CfdOptions { multigrid: Some(1), ..rans }, 0.8, 2.0, &dims(), &atm(), &CaseFiles::default()).contains("MGLEVEL= 1"));
    }

    #[test]
    fn sideslip_and_roll_rate_lines() {
        let o = CfdOptions { symmetry: false, ..Default::default() };
        let spec = CaseSpec { mach: 0.8, alpha_deg: 2.0, beta_deg: 4.0, roll_hat: 0.0 };
        let s = su2_config_case(&o, &spec, &dims(), &atm(), &CaseFiles::default());
        assert!(has(&s, "SIDESLIP_ANGLE= -4.000000") && has(&s, "AOA= 2.000000"), "{s}");
        assert!(!s.contains("ROTATING_FRAME") && !s.contains("MARKER_SYM"));
        assert!(has(&s, &format!("REF_AREA= {:.10}", dims().area)));
        let r = CaseSpec::roll(0.8, 0.01);
        let p = 2.0 * 0.8 * atm().sound_speed * 0.01 / 0.1;
        let s = su2_config_case(&o, &r, &dims(), &atm(), &CaseFiles::default());
        for l in [
            "GRID_MOVEMENT= ROTATING_FRAME",
            "MOTION_ORIGIN= 0.0 0.0 0.0",
            &format!("ROTATION_RATE= {:.6} 0.0 0.0", -p),
            "SIDESLIP_ANGLE= 0.0",
            "AOA= 0.000000",
        ] {
            assert!(has(&s, l), "missing {l:?} in\n{s}");
        }
        let n = su2_config_case(&o, &CaseSpec::roll(0.8, -0.01), &dims(), &atm(), &CaseFiles::default());
        assert!(has(&n, &format!("ROTATION_RATE= {:.6} 0.0 0.0", p)));
        // Default cases keep their configuration text (case hashes of existing caches stay valid).
        let d = CfdOptions::default();
        assert_eq!(
            su2_config(&d, 2.0, 4.0, &dims(), &atm(), &CaseFiles::default()),
            su2_config_case(&d, &CaseSpec::new(2.0, 4.0), &dims(), &atm(), &CaseFiles::default())
        );
    }

    #[test]
    fn rans_full_model_with_warm_start() {
        let o = CfdOptions { model: FlowModel::Rans, symmetry: false, scheme: Scheme::Jst, ..Default::default() };
        let f = CaseFiles { restart_from: Some("../m0.600_a02.00/restart.dat".into()), mesh: "../mesh.su2".into(), ..Default::default() };
        let s = su2_config(&o, 0.6, 8.0, &dims(), &atm(), &f);
        for l in [
            "SOLVER= RANS",
            "KIND_TURB_MODEL= SA",
            "INIT_OPTION= TD_CONDITIONS",
            "FREESTREAM_OPTION= TEMPERATURE_FS",
            "MARKER_HEATFLUX= ( wall, 0.0, base, 0.0 )",
            "MARKER_MONITORING= ( wall, base )",
            "NUM_METHOD_GRAD= GREEN_GAUSS",
            "CONV_NUM_METHOD_FLOW= JST",
            "MUSCL_FLOW= NO",
            "RESTART_SOL= YES",
            "SOLUTION_FILENAME= ../m0.600_a02.00/restart.dat",
            "MESH_FILENAME= ../mesh.su2",
        ] {
            assert!(has(&s, l), "missing line {l:?} in\n{s}");
        }
        assert!(!s.contains("MARKER_SYM") && !s.contains("MARKER_WALL_FUNCTIONS") && !s.contains("NUM_METHOD_GRAD_RECON"));
        assert!(has(&s, &format!("REF_AREA= {:.10}", dims().area)));
    }

    #[test]
    fn rans_two_stage_golden_lines() {
        let o = CfdOptions::rans();
        let common = [
            "SOLVER= RANS",
            "KIND_TURB_MODEL= SA",
            "SA_OPTIONS= ( NEGATIVE, WITHFT2 )",
            "VISCOSITY_MODEL= SUTHERLAND",
            "FREESTREAM_NU_FACTOR= 3.0",
            "REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE",
            "MARKER_HEATFLUX= ( wall, 0.0, base, 0.0 )",
            "MARKER_MONITORING= ( wall, base )",
            "MARKER_SYM= ( symmetry )",
            "MARKER_PLOTTING= ( wall, base )",
            "NUM_METHOD_GRAD= GREEN_GAUSS",
            "NUM_METHOD_GRAD_RECON= WEIGHTED_LEAST_SQUARES",
            "CONV_NUM_METHOD_FLOW= ROE",
            "USE_ACCURATE_FLUX_JACOBIANS= YES",
            "TIME_DISCRE_FLOW= EULER_IMPLICIT",
            "CONV_NUM_METHOD_TURB= SCALAR_UPWIND",
            "MUSCL_TURB= NO",
            "TIME_DISCRE_TURB= EULER_IMPLICIT",
            "CFL_NUMBER= 5",
            "CFL_ADAPT= YES",
            "CFL_ADAPT_PARAM= ( 0.5, 1.2, 1.000, 200.0 )",
            "LINEAR_SOLVER= FGMRES",
            "LINEAR_SOLVER_PREC= ILU",
            "LINEAR_SOLVER_ILU_FILL_IN= 0",
            "LINEAR_SOLVER_ERROR= 0.05",
            "LINEAR_SOLVER_ITER= 25",
            "OUTPUT_FILES= ( RESTART, SURFACE_CSV, SURFACE_PARAVIEW_ASCII )",
            "HISTORY_OUTPUT= ( ITER, RMS_RES, REL_RMS_RES, AERO_COEFF, AERO_COEFF_SURF, LINSOL, CFL_NUMBER )",
            "SCREEN_OUTPUT= ( INNER_ITER, RMS_DENSITY, RMS_NU_TILDE, LIFT, DRAG, MOMENT_Y, AVG_CFL )",
            "VOLUME_OUTPUT= ( COORDINATES, SOLUTION, PRIMITIVE )",
        ];
        // Stage A: first order from the freestream.
        let a = su2_config(&o, 0.8, 4.0, &dims(), &atm(), &CaseFiles { stage: Stage::Startup, ..Default::default() });
        for l in common.iter().copied().chain([
            "RESTART_SOL= NO",
            "MUSCL_FLOW= NO",
            "ITER= 500",
            "CONV_FIELD= REL_RMS_DENSITY",
            "CONV_RESIDUAL_MINVAL= -2",
            "CONV_STARTITER= 100",
            "CONV_FILENAME= history_startup",
            "RESTART_FILENAME= restart_startup.dat",
        ]) {
            assert!(has(&a, l), "stage A: missing {l:?} in\n{a}");
        }
        assert!(!a.contains("SLOPE_LIMITER_FLOW") && !a.contains("LIMITER_ITER") && !a.contains("MARKER_WALL_FUNCTIONS") && !a.contains("SOLUTION_FILENAME"));
        // Stage B: second order, restarted from the startup solution in the same directory.
        let own = CaseFiles { restart_from: Some("restart.dat".into()), ..Default::default() };
        let b = su2_config(&o, 0.8, 4.0, &dims(), &atm(), &own);
        for l in common.iter().copied().chain([
            "RESTART_SOL= YES",
            "SOLUTION_FILENAME= restart.dat",
            "MUSCL_FLOW= YES",
            "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN",
            "VENKAT_LIMITER_COEFF= 0.05",
            "ITER= 4000",
            "CONV_FIELD= ( RMS_DENSITY, RMS_NU_TILDE )",
            "CONV_RESIDUAL_MINVAL= -14",
            "CONV_STARTITER= 10",
            "CONV_FILENAME= history",
            "RESTART_FILENAME= restart.dat",
            "OUTPUT_WRT_FREQ= 50",
        ]) {
            assert!(has(&b, l), "stage B: missing {l:?} in\n{b}");
        }
        assert!(!b.contains("RANS_MAX") && !b.contains("MARKER_WALL_FUNCTIONS"));
        // The startup stage is capped by `iterations` too.
        let short =
            su2_config(&CfdOptions { iterations: 300, ..o.clone() }, 0.8, 4.0, &dims(), &atm(), &CaseFiles { stage: Stage::Startup, ..Default::default() });
        assert!(has(&short, "ITER= 300"));
        // The RANS limiter is never frozen. The startup runs the SA equation at 0.2 of the flow CFL, the second-order
        // stage at the full CFL.
        assert!(!b.contains("LIMITER_ITER") && !b.contains("CFL_REDUCTION_TURB"));
        assert!(has(&a, "CFL_REDUCTION_TURB= 0.2") && has(&a, "CFL_ADAPT_PARAM= ( 0.5, 1.2, 1.000, 200.0 )"), "{a}");
        // Conservative retry: CFL limit 4 cfl and the SA equation at 0.2 of it, in both stages.
        let cons = su2_config(&o, 0.8, 4.0, &dims(), &atm(), &CaseFiles { conservative: true, ..own.clone() });
        assert!(has(&cons, "CFL_ADAPT_PARAM= ( 0.5, 1.2, 1.000, 20.0 )") && has(&cons, "MUSCL_FLOW= YES") && !cons.contains("LIMITER_ITER"), "{cons}");
        assert_eq!(cons.replace("1.000, 20.0 )\nCFL_REDUCTION_TURB= 0.2", "1.000, 200.0 )"), b);
        let cons_a = su2_config(&o, 0.8, 4.0, &dims(), &atm(), &CaseFiles { stage: Stage::Startup, conservative: true, ..Default::default() });
        assert_eq!(cons_a.replace("1.000, 20.0 )", "1.000, 200.0 )"), a);
        // Wall-function mode only with a log-layer y+.
        let wf = su2_config(&CfdOptions { yplus: 50.0, ..o.clone() }, 0.8, 4.0, &dims(), &atm(), &own);
        assert!(has(&wf, "MARKER_WALL_FUNCTIONS= ( wall, STANDARD_WALL_FUNCTION, base, STANDARD_WALL_FUNCTION )"), "{wf}");
        // Euler is not affected by the stage.
        let e = CfdOptions::default();
        assert_eq!(
            su2_config(&e, 0.8, 4.0, &dims(), &atm(), &CaseFiles { stage: Stage::Startup, ..Default::default() }),
            su2_config(&e, 0.8, 4.0, &dims(), &atm(), &CaseFiles::default())
        );
    }
    fn rans_files() -> (CaseFiles, CaseFiles) {
        let own = CaseFiles { restart_from: Some("restart.dat".into()), ..Default::default() };
        let warm = CaseFiles { mesh: "../mesh.su2".into(), restart_from: Some("../m0.600_a02.00/restart.dat".into()), ..Default::default() };
        (own, warm)
    }

    /// The RANS texts of the frozen set, in this order: startup, final stage (cold, own restart, warm), each with the retry,
    /// a wall function, the full model, a sideslip case, multigrid with another CFL (11 texts), and `scheme = "jst"` (final,
    /// startup, retry: 3 texts, always in SI units and without a limiter; `nondimensional = Some(true)` is an error for it and
    /// gives the unset key here). `limiter` and `nondimensional` are the keys as written: `None` is the key left out.
    fn rans_text_set(limiter: Option<Limiter>, nondimensional: Option<bool>) -> Vec<String> {
        let (own, warm) = rans_files();
        let startup = CaseFiles { stage: Stage::Startup, ..Default::default() };
        let cons = |f: &CaseFiles| CaseFiles { conservative: true, ..f.clone() };
        let set = |o: CfdOptions| CfdOptions { limiter, nondimensional, ..o };
        let rans = set(CfdOptions::rans());
        let full = set(CfdOptions { symmetry: false, ..CfdOptions::rans() });
        let jst = CfdOptions { scheme: Scheme::Jst, limiter: None, nondimensional: nondimensional.filter(|&v| !v), ..CfdOptions::rans() };
        vec![
            su2_config(&rans, 0.8, 4.0, &dims(), &atm(), &startup),
            su2_config(&rans, 0.8, 4.0, &dims(), &atm(), &own),
            su2_config(&rans, 0.8, 4.0, &dims(), &atm(), &CaseFiles::default()),
            su2_config(&rans, 0.8, 4.0, &dims(), &atm(), &cons(&own)),
            su2_config(&rans, 0.8, 4.0, &dims(), &atm(), &CaseFiles { conservative: true, ..startup.clone() }),
            su2_config(&rans, 2.0, 8.0, &dims(), &atm(), &warm),
            su2_config(&rans, 2.0, 8.0, &dims(), &atm(), &cons(&warm)),
            su2_config(&set(CfdOptions { yplus: 50.0, ..CfdOptions::rans() }), 0.8, 4.0, &dims(), &atm(), &own),
            su2_config(&full, 1.5, 2.0, &dims(), &atm(), &own),
            su2_config_case(&full, &CaseSpec { mach: 1.1, alpha_deg: 2.0, beta_deg: 4.0, roll_hat: 0.0 }, &dims(), &atm(), &warm),
            su2_config(&set(CfdOptions { multigrid: Some(2), cfl: 3.0, iterations: 1500, ..CfdOptions::rans() }), 3.1, 0.0, &dims(), &atm(), &own),
            su2_config(&jst, 0.8, 4.0, &dims(), &atm(), &own),
            su2_config(&jst, 0.8, 4.0, &dims(), &atm(), &startup),
            su2_config(&jst, 0.8, 4.0, &dims(), &atm(), &cons(&own)),
        ]
    }

    /// The texts of the 11 non-`jst` entries of [`rans_text_set`] and of its 3 `jst` entries.
    const NON_JST_TEXTS: usize = 11;

    const SI_LINE: &str = "REF_DIMENSIONALIZATION= DIMENSIONAL";
    const ND_LINE: &str = "REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE";
    const EDGE_LINE: &str = "SLOPE_LIMITER_FLOW= VAN_ALBADA_EDGE";
    const VENKAT_LINES: &str = "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN\nVENKAT_LIMITER_COEFF= 0.05";

    /// The RANS texts of the explicit Van Albada edge limiter in SI units (stage by stage, first attempt and retry, warm and
    /// cold start, wall function, full model, multigrid, a sideslip case, and `scheme = "jst"`) are fixed: the case hashes of
    /// caches made with them stay valid. The hash is that of the texts the RANS default wrote before the defaults followed the
    /// non-dimensional Venkatakrishnan setting.
    #[test]
    fn rans_explicit_van_albada_si_config_texts_are_frozen() {
        let old = rans_text_set(Some(Limiter::VanAlbadaEdge), Some(false));
        assert_eq!(old.len(), 14);
        let old = old.concat();
        assert_eq!(crate::case::hash_parts(&[old.as_bytes()]), "2f24f1c145e7bf0b", "{old}");
    }

    /// The RANS default texts (the keys left out) are fixed. They are the texts of `limiter = "venkatakrishnan"` with
    /// `nondimensional = true` written out, and differ from the explicit old settings in the limiter lines and the units line
    /// of the cases with a second-order stage and in nothing else; the `scheme = "jst"` texts are the old ones.
    #[test]
    fn rans_default_config_texts_are_frozen_and_are_the_old_text_with_the_venkatakrishnan_and_units_lines() {
        let default = rans_text_set(None, None);
        assert_eq!(default.len(), 14);
        let written = rans_text_set(Some(Limiter::Venkatakrishnan), Some(true));
        assert_eq!(default, written, "the default is the written-out Venkatakrishnan non-dimensional setting");
        assert_eq!(crate::case::hash_parts(&[default.concat().as_bytes()]), "c1c25f259a4396b9", "{}", default.concat());
        let old = rans_text_set(Some(Limiter::VanAlbadaEdge), Some(false));
        for (k, (new, old)) in default.iter().zip(&old).enumerate() {
            if k >= NON_JST_TEXTS {
                assert_eq!(new, old, "the jst text {k} does not depend on the defaults");
                assert!(has(new, SI_LINE) && !new.contains("LIMITER"));
                continue;
            }
            // Old text + the units line + the Venkatakrishnan lines in place of the edge line (the startup stage has no limiter).
            let want = old.replace(SI_LINE, ND_LINE).replace(EDGE_LINE, VENKAT_LINES);
            assert_eq!(*new, want, "text {k}");
            assert_eq!((new.lines().filter(|l| *l == ND_LINE).count(), new.lines().filter(|l| *l == SI_LINE).count()), (1, 0), "text {k}");
            let second_order = has(new, "MUSCL_FLOW= YES");
            assert_eq!(has(new, "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN") && has(new, "VENKAT_LIMITER_COEFF= 0.05"), second_order, "text {k}");
            assert!(!new.contains("VAN_ALBADA") && !new.contains("LIMITER_ITER"), "text {k}");
        }
    }

    /// The two keys are independent: each explicit value gives the old texts on its own axis. `nondimensional` changes the units
    /// line and nothing else, in every stage of every case (the startup, the second-order stage in its cold, own-restart and warm
    /// forms, and the conservative retry of both); `limiter` changes the limiter lines of the second-order stage and nothing
    /// else. All four combinations are fixed, for Roe and for HLLC.
    #[test]
    fn the_limiter_and_the_formulation_are_independent_axes_of_the_text() {
        use Limiter::{VanAlbadaEdge as E, Venkatakrishnan as V};
        let base = rans_text_set(Some(E), Some(false));
        for (limiter, nd) in [(Some(E), Some(false)), (Some(E), Some(true)), (Some(V), Some(false)), (Some(V), Some(true))] {
            let t = rans_text_set(limiter, nd);
            for (k, (t, b)) in t.iter().zip(&base).enumerate().take(NON_JST_TEXTS) {
                let mut want = b.clone();
                if nd == Some(true) {
                    want = want.replace(SI_LINE, ND_LINE);
                }
                if limiter == Some(V) {
                    want = want.replace(EDGE_LINE, VENKAT_LINES);
                }
                assert_eq!(*t, want, "text {k} {limiter:?} {nd:?}");
            }
            // The key unset on one axis is the default of that axis, written out.
            let (v_default, nd_default) = (limiter == Some(V), nd == Some(true));
            if v_default {
                assert_eq!(rans_text_set(None, nd)[..NON_JST_TEXTS], t[..NON_JST_TEXTS]);
            }
            if nd_default {
                assert_eq!(rans_text_set(limiter, None)[..NON_JST_TEXTS], t[..NON_JST_TEXTS]);
            }
        }
        // The same for HLLC, whose second-order stage differs from the Roe one in the flux line (and the Jacobian flag) only.
        let (own, warm) = rans_files();
        for scheme in [Scheme::Roe, Scheme::Hllc] {
            let text = |limiter, nd, f: &CaseFiles| {
                su2_config(&CfdOptions { scheme, limiter, nondimensional: nd, ..CfdOptions::rans() }, 2.0, 4.0, &dims(), &atm(), f)
            };
            for f in [&own, &warm, &CaseFiles { conservative: true, ..own.clone() }] {
                let base = text(Some(E), Some(false), f);
                assert!(
                    has(&base, SI_LINE)
                        && has(&base, EDGE_LINE)
                        && has(&base, &format!("CONV_NUM_METHOD_FLOW= {}", if scheme == Scheme::Roe { "ROE" } else { "HLLC" }))
                );
                for (limiter, nd) in [(Some(E), Some(true)), (Some(V), Some(false)), (Some(V), Some(true)), (None, None)] {
                    let mut want = base.clone();
                    if nd.unwrap_or(true) {
                        want = want.replace(SI_LINE, ND_LINE);
                    }
                    if limiter.unwrap_or(V) == V {
                        want = want.replace(EDGE_LINE, VENKAT_LINES);
                    }
                    assert_eq!(text(limiter, nd, f), want, "{scheme:?} {limiter:?} {nd:?} {f:?}");
                }
            }
        }
        // The stages named: the startup and its retry, the second-order stage and its retry all carry the units line.
        let startup = CaseFiles { stage: Stage::Startup, ..Default::default() };
        for scheme in [Scheme::Roe, Scheme::Hllc] {
            for nd in [None, Some(true)] {
                let o = CfdOptions { scheme, nondimensional: nd, ..CfdOptions::rans() };
                for f in [
                    startup.clone(),
                    CaseFiles { conservative: true, ..startup.clone() },
                    CaseFiles::default(),
                    own.clone(),
                    CaseFiles { conservative: true, ..own.clone() },
                    warm.clone(),
                    CaseFiles { conservative: true, ..warm.clone() },
                ] {
                    let t = su2_config(&o, 2.0, 4.0, &dims(), &atm(), &f);
                    assert!(has(&t, ND_LINE) && !t.contains("REF_DIMENSIONALIZATION= DIMENSIONAL"), "{f:?}\n{t}");
                    let si = su2_config(&CfdOptions { nondimensional: Some(false), ..o.clone() }, 2.0, 4.0, &dims(), &atm(), &f);
                    assert!(has(&si, SI_LINE) && !si.contains("FREESTREAM_PRESS_EQ_ONE"), "{f:?}\n{si}");
                    assert_eq!(si.replace(SI_LINE, ND_LINE), t);
                }
            }
        }
    }

    #[test]
    fn euler_text_does_not_depend_on_the_nondimensional_key() {
        let (_, warm) = rans_files();
        for o in [CfdOptions::default(), CfdOptions { scheme: Scheme::Hllc, ..Default::default() }] {
            let si = su2_config(&o, 0.8, 4.0, &dims(), &atm(), &warm);
            // An explicit `true` is refused for Euler; whatever reached the writer, the Euler file stays in SI units.
            for key in [Some(true), Some(false)] {
                let keyed = su2_config(&CfdOptions { nondimensional: key, ..o.clone() }, 0.8, 4.0, &dims(), &atm(), &warm);
                assert_eq!(si, keyed);
            }
            assert!(has(&si, SI_LINE));
        }
    }

    /// `scheme = "jst"` has no limiter and no reconstruction: the defaults of the two keys do not turn it into an error, and its
    /// texts are in SI units.
    #[test]
    fn rans_jst_with_the_keys_left_out_is_valid_and_in_si_units() {
        let (own, _) = rans_files();
        let o = CfdOptions { scheme: Scheme::Jst, ..CfdOptions::rans() };
        o.validate().unwrap();
        let t = su2_config(&o, 0.8, 4.0, &dims(), &atm(), &own);
        assert!(has(&t, SI_LINE) && has(&t, "CONV_NUM_METHOD_FLOW= JST") && !t.contains("LIMITER") && !t.contains("FREESTREAM_PRESS_EQ_ONE"), "{t}");
        assert_eq!(t, su2_config(&CfdOptions { nondimensional: Some(false), ..o }, 0.8, 4.0, &dims(), &atm(), &own));
    }

    /// Only the lines of the pseudo-time path may differ between the first attempt and the retry.
    fn without_cfl_lines(text: &str) -> String {
        text.lines().filter(|l| !l.starts_with("CFL_ADAPT_PARAM=") && !l.starts_with("CFL_REDUCTION_TURB=")).collect::<Vec<_>>().join("\n")
    }

    #[test]
    fn the_retry_changes_the_cfl_lines_and_nothing_else_for_every_flux_and_limiter() {
        let (own, warm) = rans_files();
        let mut checked = 0;
        for scheme in [Scheme::Roe, Scheme::Hllc, Scheme::Jst] {
            for limiter in [None, Some(Limiter::Venkatakrishnan), Some(Limiter::VanAlbadaEdge)] {
                for nondimensional in [None, Some(false), Some(true)] {
                    if scheme == Scheme::Jst && (limiter.is_some() || nondimensional == Some(true)) {
                        continue;
                    }
                    let o = CfdOptions { scheme, limiter, nondimensional, ..CfdOptions::rans() };
                    for stage in [Stage::Startup, Stage::Final] {
                        for base in [CaseFiles::default(), own.clone(), warm.clone()] {
                            let first = su2_config(&o, 2.0, 4.0, &dims(), &atm(), &CaseFiles { stage, conservative: false, ..base.clone() });
                            let retry = su2_config(&o, 2.0, 4.0, &dims(), &atm(), &CaseFiles { stage, conservative: true, ..base.clone() });
                            assert_ne!(first, retry);
                            assert_eq!(without_cfl_lines(&first), without_cfl_lines(&retry), "{scheme:?} {limiter:?} {nondimensional:?} {stage:?}");
                            assert!(has(&retry, "CFL_ADAPT_PARAM= ( 0.5, 1.2, 1.000, 20.0 )") && has(&retry, "CFL_REDUCTION_TURB= 0.2"), "{retry}");
                            checked += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(checked, (9 + 9 + 2) * 2 * 3);
    }

    /// The text of the repeat of a warm start that diverged (`reduced_turb_cfl`) is the text of the first attempt with the CFL of the
    /// SA equation at 0.2 of the flow CFL on the line after the CFL limits, and the limits stay (200 at `cfl` 5), for every flux and
    /// limiter, in the forms of the second-order stage that a warm start and its repeat take.
    #[test]
    fn the_warm_retry_adds_the_line_of_the_sa_cfl_after_the_cfl_limits_and_nothing_else_for_every_flux_and_limiter() {
        const LIMITS: &str = "CFL_ADAPT_PARAM= ( 0.5, 1.2, 1.000, 200.0 )";
        let (own, warm) = rans_files();
        let mut checked = 0;
        for scheme in [Scheme::Roe, Scheme::Hllc, Scheme::Jst] {
            for limiter in [None, Some(Limiter::Venkatakrishnan), Some(Limiter::VanAlbadaEdge)] {
                for nondimensional in [None, Some(false), Some(true)] {
                    if scheme == Scheme::Jst && (limiter.is_some() || nondimensional == Some(true)) {
                        continue;
                    }
                    let o = CfdOptions { scheme, limiter, nondimensional, ..CfdOptions::rans() };
                    for base in [CaseFiles::default(), own.clone(), warm.clone()] {
                        let first = su2_config(&o, 2.0, 4.0, &dims(), &atm(), &base);
                        let retry = su2_config(&o, 2.0, 4.0, &dims(), &atm(), &CaseFiles { reduced_turb_cfl: true, ..base.clone() });
                        assert!(has(&first, LIMITS) && !first.contains("CFL_REDUCTION_TURB"), "{first}");
                        assert_eq!(first.matches(LIMITS).count(), 1);
                        let want = first.replace(&format!("{LIMITS}\n"), &format!("{LIMITS}\nCFL_REDUCTION_TURB= 0.2\n"));
                        assert_eq!(retry, want, "{scheme:?} {limiter:?} {nondimensional:?}");
                        assert_eq!(retry.lines().filter(|l| l.starts_with("CFL_REDUCTION_TURB=")).count(), 1);
                        assert_eq!(without_cfl_lines(&first), without_cfl_lines(&retry));
                        checked += 1;
                    }
                }
            }
        }
        assert_eq!(checked, (9 + 9 + 2) * 3);
    }

    /// The flag is off in every default text, and it changes nothing where the line is written already or where there is no SA
    /// equation: the first-order startup, the conservative settings (CFL limit 20, with their own line), Euler.
    #[test]
    fn the_warm_retry_flag_is_off_by_default_and_changes_neither_the_startup_nor_the_conservative_settings_nor_euler() {
        assert!(!CaseFiles::default().reduced_turb_cfl);
        let (own, warm) = rans_files();
        let startup = CaseFiles { stage: Stage::Startup, ..Default::default() };
        let o = CfdOptions::rans();
        for f in [
            startup.clone(),
            CaseFiles { conservative: true, ..startup.clone() },
            CaseFiles { conservative: true, ..own.clone() },
            CaseFiles { conservative: true, ..warm.clone() },
        ] {
            let plain = su2_config(&o, 2.0, 4.0, &dims(), &atm(), &f);
            let flagged = su2_config(&o, 2.0, 4.0, &dims(), &atm(), &CaseFiles { reduced_turb_cfl: true, ..f.clone() });
            assert_eq!(plain, flagged, "{f:?}");
            assert_eq!(plain.lines().filter(|l| l.starts_with("CFL_REDUCTION_TURB=")).count(), 1, "{f:?}");
        }
        for o in [
            CfdOptions::default(),
            CfdOptions { scheme: Scheme::Hllc, ..Default::default() },
            CfdOptions { symmetry: false, scheme: Scheme::Jst, ..Default::default() },
        ] {
            for f in [CaseFiles::default(), own.clone(), warm.clone()] {
                let plain = su2_config(&o, 2.0, 4.0, &dims(), &atm(), &f);
                assert_eq!(plain, su2_config(&o, 2.0, 4.0, &dims(), &atm(), &CaseFiles { reduced_turb_cfl: true, ..f.clone() }));
                assert!(!plain.contains("CFL_REDUCTION_TURB"));
            }
        }
    }

    #[test]
    fn rans_second_order_stage_limiter_lines() {
        let (own, _) = rans_files();
        let line = |o: &CfdOptions| su2_config(o, 0.8, 4.0, &dims(), &atm(), &own);
        // Unset: the node-based Venkatakrishnan limiter with K = 0.05, not frozen: two lines and no LIMITER_ITER.
        let d = line(&CfdOptions::rans());
        for l in ["MUSCL_FLOW= YES", "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN", "VENKAT_LIMITER_COEFF= 0.05"] {
            assert!(has(&d, l), "missing {l:?} in\n{d}");
        }
        assert!(!d.contains("LIMITER_ITER") && !d.contains("VAN_ALBADA"), "{d}");
        // Spelled out: the same text.
        assert_eq!(d, line(&CfdOptions { limiter: Some(Limiter::Venkatakrishnan), ..CfdOptions::rans() }));
        // The edge-based Van Albada limiter, not frozen: its line only.
        let v = line(&CfdOptions { limiter: Some(Limiter::VanAlbadaEdge), ..CfdOptions::rans() });
        assert!(has(&v, "MUSCL_FLOW= YES") && has(&v, EDGE_LINE), "{v}");
        assert!(!v.contains("LIMITER_ITER") && !v.contains("VENKAT"), "{v}");
        assert_eq!(d.replace(VENKAT_LINES, EDGE_LINE), v);
        // The first-order startup stage has no limiter whichever is set.
        let startup = CaseFiles { stage: Stage::Startup, ..Default::default() };
        for limiter in [None, Some(Limiter::Venkatakrishnan), Some(Limiter::VanAlbadaEdge)] {
            let a = su2_config(&CfdOptions { limiter, ..CfdOptions::rans() }, 0.8, 4.0, &dims(), &atm(), &startup);
            assert!(!a.contains("LIMITER") && !a.contains("VENKAT") && has(&a, "MUSCL_FLOW= NO"), "{a}");
            assert_eq!(a, su2_config(&CfdOptions::rans(), 0.8, 4.0, &dims(), &atm(), &startup));
        }
    }

    #[test]
    fn euler_text_does_not_depend_on_the_limiter_key() {
        let (_, warm) = rans_files();
        for o in [CfdOptions::default(), CfdOptions { multigrid: Some(2), min_iterations: 150, stable_window: 60, ..Default::default() }] {
            let none = su2_config(&o, 0.8, 4.0, &dims(), &atm(), &warm);
            let spelled = su2_config(&CfdOptions { limiter: Some(Limiter::Venkatakrishnan), ..o.clone() }, 0.8, 4.0, &dims(), &atm(), &warm);
            assert_eq!(none, spelled);
            assert!(has(&none, "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN") && has(&none, "VENKAT_LIMITER_COEFF= 0.05"));
            assert!(!none.contains("LIMITER_ITER"), "{none}");
        }
    }

    #[test]
    fn hllc_replaces_the_flux_of_the_second_order_stage_only() {
        let (own, _) = rans_files();
        let at = |o: &CfdOptions, f: &CaseFiles| su2_config(o, 2.0, 4.0, &dims(), &atm(), f);
        // Euler: the Roe text with the flux line changed (reconstruction, limiter, Jacobian lines).
        let roe = at(&CfdOptions::default(), &CaseFiles::default());
        let hllc = at(&CfdOptions { scheme: Scheme::Hllc, ..Default::default() }, &CaseFiles::default());
        assert!(has(&roe, "CONV_NUM_METHOD_FLOW= ROE") && has(&hllc, "CONV_NUM_METHOD_FLOW= HLLC"));
        assert_eq!(roe.replace("CONV_NUM_METHOD_FLOW= ROE", "CONV_NUM_METHOD_FLOW= HLLC"), hllc);
        for l in ["MUSCL_FLOW= YES", "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN", "VENKAT_LIMITER_COEFF= 0.05"] {
            assert!(has(&hllc, l), "missing {l:?} in\n{hllc}");
        }
        assert!(!hllc.contains("LIMITER_ITER"), "{hllc}");
        // RANS: HLLC with MUSCL, the reconstruction gradient and the limiter of Roe; no Roe-only Jacobian flag.
        let rans_roe = at(&CfdOptions::rans(), &own);
        let rans_hllc = at(&CfdOptions { scheme: Scheme::Hllc, ..CfdOptions::rans() }, &own);
        for l in [
            "CONV_NUM_METHOD_FLOW= HLLC",
            "MUSCL_FLOW= YES",
            "NUM_METHOD_GRAD= GREEN_GAUSS",
            "NUM_METHOD_GRAD_RECON= WEIGHTED_LEAST_SQUARES",
            "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN",
            "VENKAT_LIMITER_COEFF= 0.05",
        ] {
            assert!(has(&rans_hllc, l), "missing {l:?} in\n{rans_hllc}");
        }
        assert!(
            !rans_hllc.contains("LIMITER_ITER")
                && !rans_hllc.contains("VAN_ALBADA")
                && !rans_hllc.contains("ENTROPY")
                && !rans_hllc.contains("USE_ACCURATE_FLUX_JACOBIANS"),
            "{rans_hllc}"
        );
        assert_eq!(rans_roe.replace("CONV_NUM_METHOD_FLOW= ROE", "CONV_NUM_METHOD_FLOW= HLLC").replace("USE_ACCURATE_FLUX_JACOBIANS= YES\n", ""), rans_hllc);
        // The Van Albada edge limiter works with HLLC the same way.
        let both = at(&CfdOptions { scheme: Scheme::Hllc, limiter: Some(Limiter::VanAlbadaEdge), ..CfdOptions::rans() }, &own);
        assert!(has(&both, "CONV_NUM_METHOD_FLOW= HLLC") && has(&both, EDGE_LINE), "{both}");
        assert!(!both.contains("VENKAT") && !both.contains("LIMITER_ITER"), "{both}");
        assert_eq!(rans_hllc.replace(VENKAT_LINES, EDGE_LINE), both);
        // The RANS startup stage is the same first-order Roe text whichever scheme the second-order stage uses.
        let startup = CaseFiles { stage: Stage::Startup, ..Default::default() };
        let a = at(&CfdOptions::rans(), &startup);
        assert_eq!(a, at(&CfdOptions { scheme: Scheme::Hllc, ..CfdOptions::rans() }, &startup));
        assert!(has(&a, "CONV_NUM_METHOD_FLOW= ROE") && has(&a, "MUSCL_FLOW= NO") && has(&a, "USE_ACCURATE_FLUX_JACOBIANS= YES"), "{a}");
        assert!(!a.contains("HLLC"));
    }

    /// Euler configurations are frozen: their text is the input of the case hashes of existing caches (changing it
    /// re-runs every cached Euler case once).
    #[test]
    fn euler_config_text_is_frozen() {
        let files = CaseFiles {
            mesh: "../mesh.su2".into(),
            restart_from: Some("../m0.600_a02.00/restart.dat".into()),
            stage: Stage::Final,
            conservative: false,
            reduced_turb_cfl: false,
        };
        let opts = [
            CfdOptions::default(),
            CfdOptions { symmetry: false, scheme: Scheme::Jst, ..Default::default() },
            CfdOptions { multigrid: Some(2), min_iterations: 150, stable_window: 60, ..Default::default() },
        ];
        let mut all = String::new();
        for o in &opts {
            all += &su2_config(o, 0.8, 4.0, &dims(), &atm(), &CaseFiles::default());
            all += &su2_config(o, 2.0, 8.0, &dims(), &atm(), &files);
            all += &su2_config_case(o, &CaseSpec { mach: 1.1, alpha_deg: 2.0, beta_deg: 4.0, roll_hat: 0.0 }, &dims(), &atm(), &files);
        }
        all += &su2_config_case(&CfdOptions { symmetry: false, ..Default::default() }, &CaseSpec::roll(0.8, 0.01), &dims(), &atm(), &files);
        assert_eq!(crate::case::hash_parts(&[all.as_bytes()]), "610a08bce2834e3e", "{all}");
    }
}
