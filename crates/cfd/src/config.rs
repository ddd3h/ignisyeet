// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
//! User-facing options of the CFD mode (`[aero.cfd]` in the configuration file).

use anyhow::{bail, Result};
use serde::{Deserialize, Serialize};
use std::path::PathBuf;

/// Governing equations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum FlowModel {
    /// Inviscid compressible Euler equations; viscous drag terms come from the Barrowman build-up.
    #[default]
    Euler,
    /// Reynolds-averaged Navier-Stokes with the Spalart-Allmaras turbulence model.
    Rans,
}

/// Where the wall surface comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum SurfaceKind {
    /// The geometry rebuilt from the extracted profile and fins as one fused solid (`"cad"`; the
    /// historical name `"panel_mesh"` is still accepted and is what is serialised).
    #[default]
    #[serde(alias = "cad")]
    PanelMesh,
    /// The raw STL, transformed to the CFD frame; it must be watertight.
    Stl,
    /// The CAD B-rep of `step_file` (STEP, IGES or BREP) with every detail, moved to the CFD frame like the STL and
    /// checked against it (see [`crate::step_mesh`]).
    Step,
}

/// `surface = "step"`: the length unit of the CAD file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum StepUnit {
    /// The unit the file declares (STEP, IGES); a BREP file has none and is read as metres.
    #[default]
    Auto,
    M,
    Cm,
    Mm,
    /// Inch.
    In,
    /// Foot.
    Ft,
}

impl StepUnit {
    /// Metres per unit (`None` for `auto`).
    pub fn metres(self) -> Option<f64> {
        match self {
            StepUnit::Auto => None,
            StepUnit::M => Some(1.0),
            StepUnit::Cm => Some(0.01),
            StepUnit::Mm => Some(0.001),
            StepUnit::In => Some(0.0254),
            StepUnit::Ft => Some(0.3048),
        }
    }
}

/// File extensions accepted for `step_file` (case-insensitive).
pub const STEP_EXTENSIONS: [&str; 6] = ["step", "stp", "iges", "igs", "brep", "brp"];

/// Mirror symmetries of the shape that the case matrix may use to skip runs.
///
/// The symmetry planes are the body-axis planes y = 0 (pitch plane) and z = 0; the table of a
/// symmetric shape is completed by reflecting the solved points ([`crate::table`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ShapeSymmetry {
    /// `cad`: from the fin layout (`axisymmetric` while the table stays axisymmetric); `stl`: the planes y = 0 and z = 0
    /// that the mirror check of the united surface verifies are used (both: `axisymmetric`, y = 0 only: `pitch_plane`, else `none`).
    Auto,
    /// Mirror symmetric about y = 0 and z = 0 (e.g. 4 fins at 0 or 45 deg roll): only `alpha >= 0`, `beta >= 0` are solved.
    Axisymmetric,
    /// Mirror symmetric about the pitch plane y = 0 only: `+-alpha`, `beta >= 0` are solved.
    PitchPlane,
    /// No symmetry: `+-alpha` and `+-beta` are solved.
    None,
}

/// `surface = "stl"`: how the wall surface of the union is prepared for the volume mesher.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum StlRemesh {
    /// `classifySurfaces` (40 deg) + `createGeometry`, then gmsh's surface mesher at `wall_size` (the STL's thin
    /// facets on curved faces and huge facets on flat faces, e.g. fins, are replaced by an isotropic mesh; the
    /// fidelity report measures the deviation). An error when gmsh cannot parametrise the surface.
    #[default]
    Classify,
    /// The triangles of the union as they are. On the sample STL the fins are then under-resolved (their faces are
    /// a few huge triangles) and the normal force is about 30 % low.
    None,
}

/// Euler + STL surface: what to do with the flat base (the inviscid flow behind a flat base does not converge).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BaseTreatment {
    /// Append a closed cone behind the base (the input STL is modified; reported as a warning).
    Fairing,
    /// Keep the flat base; the case is likely not to converge (non-converged cases fail).
    Flat,
}

fn is_default<T: Default + PartialEq>(v: &T) -> bool {
    *v == T::default()
}

fn is_empty_path(p: &std::path::Path) -> bool {
    p.as_os_str().is_empty()
}

#[allow(clippy::ptr_arg)] // serde `skip_serializing_if` passes `&Vec<f64>`
fn zero_betas(v: &Vec<f64>) -> bool {
    v.len() == 1 && v[0] == 0.0
}

fn default_betas() -> Vec<f64> {
    vec![0.0]
}

fn default_roll_rate() -> f64 {
    0.01
}

fn is_default_roll_rate(v: &f64) -> bool {
    *v == 0.01
}

fn default_size_factor() -> f64 {
    1.0
}

fn is_default_size_factor(v: &f64) -> bool {
    *v == 1.0
}

fn default_general_mach_step() -> f64 {
    0.1
}

fn is_default_general_mach_step(v: &f64) -> bool {
    *v == 0.1
}

/// Surface element size on the fins (`fin_size`): `"auto"` or a size \[m\].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum FinSize {
    /// Euler: `min(wall_size, fin thickness / 4)`; RANS: `wall_size` (see [`CfdOptions::fin_size_for`]).
    #[default]
    Auto,
    /// This size \[m\] on the fin faces.
    Size(f64),
}

impl Serialize for FinSize {
    fn serialize<S: serde::Serializer>(&self, s: S) -> std::result::Result<S::Ok, S::Error> {
        match self {
            FinSize::Auto => s.serialize_str("auto"),
            FinSize::Size(v) => s.serialize_f64(*v),
        }
    }
}

impl<'de> Deserialize<'de> for FinSize {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        #[derive(Deserialize)]
        #[serde(untagged)]
        enum Raw {
            Num(f64),
            Text(String),
        }
        match Raw::deserialize(d)? {
            Raw::Num(v) => Ok(FinSize::Size(v)),
            Raw::Text(t) if t == "auto" => Ok(FinSize::Auto),
            Raw::Text(t) => Err(serde::de::Error::custom(format!("[IY-C136] fin_size must be \"auto\" or a size in metres, got \"{t}\""))),
        }
    }
}

/// `fin_size = "auto"` with Euler: the fin faces get elements of the fin thickness divided by this.
pub const FIN_SIZE_THICKNESS_DIVISOR: f64 = 4.0;

/// Convective flux scheme.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum Scheme {
    /// Roe's approximate Riemann solver with MUSCL reconstruction and a slope limiter ([`Limiter`]).
    #[default]
    Roe,
    /// The HLLC approximate Riemann solver with the same reconstruction and limiter as Roe. The first-order startup
    /// stage of a RANS case is solved with Roe.
    Hllc,
    /// Jameson-Schmidt-Turkel central scheme with artificial dissipation, no reconstruction and no limiter.
    Jst,
}

/// Slope limiter of the second-order (MUSCL) reconstruction of the Roe and HLLC schemes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Limiter {
    /// The node-based Venkatakrishnan limiter with `VENKAT_LIMITER_COEFF = 0.05`: the gradient at a node is limited so that
    /// the reconstructed value stays essentially within the range of the values at all neighbours of the node (the function
    /// is smooth, so a small excursion remains possible). The only limiter of the Euler model and the RANS default.
    Venkatakrishnan,
    /// The edge-based Van Albada limiter: each edge is limited by the difference between its own two nodes only, so the
    /// reconstructed value is not bound by the other neighbours. RANS only.
    VanAlbadaEdge,
}

impl Limiter {
    /// The limiter of the RANS second-order stage when `limiter` is not set.
    pub const RANS_DEFAULT: Limiter = Limiter::Venkatakrishnan;
    /// The limiter a RANS table carries no cache stamp for: the Van Albada edge limiter of the first RANS cache keys. A table
    /// whose second-order stage uses another limiter has the limiter in its key ([`CfdOptions::table_limiter_stamp`]). It is
    /// fixed, whatever [`Limiter::RANS_DEFAULT`] is, so that the keys of tables of the same numerics do not move.
    pub const TABLE_STAMP_BASE: Limiter = Limiter::VanAlbadaEdge;

    /// The name in the configuration file.
    pub fn name(self) -> &'static str {
        match self {
            Limiter::Venkatakrishnan => "venkatakrishnan",
            Limiter::VanAlbadaEdge => "van_albada_edge",
        }
    }
}

/// How the angle-of-attack matrix is solved and the zero-angle asymmetry of the steady solution is handled.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum AlphaMode {
    /// Every solved `alpha > 0` is solved at `-alpha` too; `CN` and the nose moment are the odd part
    /// `(f(+a) - f(-a)) / 2`, `CA` the even part. `alpha = 0` is solved once and only reported
    /// (the measured asymmetry). Robust against any mirror-asymmetric numerical offset.
    #[default]
    Mirror,
    /// Only the configured angles; the `alpha = 0` values of `CN` and the nose moment are subtracted. General
    /// table: `CY`, `CZ`, `Cm`, `Cn` (and `Cl` of a mirror-symmetric shape) of the `(0, 0)` point are subtracted, as
    /// in `mirror` mode (see [`crate::asymmetry`]).
    Offset,
    /// Only the configured angles, results used as they are.
    Single,
}

/// Multigrid cycle (`MGCYCLE`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum MultigridCycle {
    #[default]
    W,
    V,
}

/// RANS: where the base drag of the table comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum RansBase {
    /// The empirical base-drag term of the flight model, as for Euler; the pressure that RANS integrates on the
    /// base cap is not used.
    #[default]
    Model,
    /// The axial force that RANS integrates on the base cap (marker `base`) replaces the empirical base term.
    Cfd,
}

/// RANS: which stalled cases are solved again from their converged neighbour at the end of a run (see `runner`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum RecheckStalls {
    /// The stalls of the cases started from the freestream whose density residual stayed short of the drop below the peak of their
    /// own startup: the peak lies only 2-3 orders above the floor of the second-order stage, so such a case cannot converge by the
    /// rule although its coefficients are those a warm start reaches.
    #[default]
    Cold,
    /// Every stall of a case at sideslip 0 without roll, the warm starts as well.
    Any,
}

/// RANS: which coefficients of the re-solve of a stall have to agree with the stalled result (see `runner`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum RecheckMatch {
    /// The coefficients the table takes from the case: the axial force alone at alpha 0 of an axisymmetric `mirror` table whose
    /// angles of that Mach number all have a result at both signs ([`crate::table::zero_angle_normal_read`]); otherwise the axial
    /// and normal force and the moment.
    #[default]
    Table,
    /// The axial and normal force and the moment of every case.
    Full,
}

/// `REF_DIMENSIONALIZATION` of the SI formulation: SU2 solves in the units of the input.
pub const REF_DIMENSIONAL: &str = "DIMENSIONAL";
/// `REF_DIMENSIONALIZATION` of the non-dimensional formulation: the freestream pressure, density and temperature are 1.
pub const REF_NONDIMENSIONAL: &str = "FREESTREAM_PRESS_EQ_ONE";

/// Default early-stop minimum iteration count.
pub const DEFAULT_MIN_ITERATIONS: usize = 100;
/// Default length of the coefficient-stability window of the early stop.
pub const DEFAULT_STABLE_WINDOW: usize = 60;
/// Default agglomeration multigrid levels of Euler cases (RANS: 0).
pub const DEFAULT_EULER_MULTIGRID: usize = 0;
/// RANS defaults of `iterations`, `min_iterations`, `stable_window` and `wall_size`, used when the configuration
/// selects `model = "rans"` and does not set the value (programmatic options: [`CfdOptions::rans`]). In the sample
/// mesh study (8 / 4.8 / 3 mm, doc/data/cfd) the 4.8 mm level is within about 1 % (CN) and 1.3 % (CA) of the 3 mm
/// one; a half-model case needs about 7.5 GB at 5 mm and 19 GB at 3 mm (from 10.2 kB per node, doc/data/cfd/rans_memory.csv; the eq-cfd-mem-rans estimate is about
/// 9 GB and 22 GB).
pub const RANS_DEFAULT_ITERATIONS: usize = 4000;
pub const RANS_DEFAULT_MIN_ITERATIONS: usize = 400;
pub const RANS_DEFAULT_STABLE_WINDOW: usize = 200;
pub const RANS_DEFAULT_WALL_SIZE: f64 = 0.005;
/// RANS `wall_size` below which [`CfdOptions::warnings`] warns about the memory of a case.
pub const RANS_FINE_WALL_SIZE: f64 = 0.004;
/// Smallest `size_factor`: five times finer in every direction, about 100 times the cells.
pub const SIZE_FACTOR_MIN: f64 = 0.2;
/// Largest `size_factor` of Euler (five times coarser) and of RANS, where the growth ratio `1.2^size_factor` of the prism
/// layer must stay well below 2.
pub const SIZE_FACTOR_MAX_EULER: f64 = 5.0;
pub const SIZE_FACTOR_MAX_RANS: f64 = 3.0;
/// RANS `yplus` ranges: resolved wall (no wall function) up to this value ...
pub const RANS_YPLUS_RESOLVED_MAX: f64 = 5.0;
/// ... or the log layer of the standard wall function.
pub const RANS_YPLUS_WALL_FUNCTION: std::ops::RangeInclusive<f64> = 30.0..=150.0;

/// Deserialisation placeholders of the options whose default depends on `model` (replaced right after parsing).
const UNSET_COUNT: usize = usize::MAX;
fn unset_count() -> usize {
    UNSET_COUNT
}
fn unset_size() -> f64 {
    f64::NAN
}
/// An explicit size must be finite: NaN is the placeholder of "not set" and must not be written in the file.
fn finite_size<'de, D: serde::Deserializer<'de>>(d: D) -> std::result::Result<f64, D::Error> {
    let v = f64::deserialize(d)?;
    if v.is_finite() {
        Ok(v)
    } else {
        Err(serde::de::Error::custom(format!("[IY-C137] wall_size = {v} is not a finite length; leave it out to use the default of the model")))
    }
}

fn is_default_min_iterations(v: &usize) -> bool {
    *v == DEFAULT_MIN_ITERATIONS
}
fn is_default_stable_window(v: &usize) -> bool {
    *v == DEFAULT_STABLE_WINDOW
}

/// `Serialize` / `Deserialize` go through the derived (`remote = "Self"`) functions; deserialisation then fills the
/// model-dependent defaults (see [`RANS_DEFAULT_ITERATIONS`]).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields, default, remote = "Self")]
pub struct CfdOptions {
    /// Treatment of the angle-of-attack asymmetry, see [`AlphaMode`].
    pub alpha_mode: AlphaMode,
    /// Roll of the fin set about the body axis \[deg\] (0: fins at +-y and +-z, so two fins lie in the
    /// y = 0 symmetry plane; 45: no fin in the symmetry plane). Only meaningful for symmetric layouts.
    pub fin_roll_deg: f64,
    /// Mesh a quarter of the domain and mirror it about the x-y plane, so the half-model mesh is exactly
    /// symmetric in z. An unstructured mesh of the half model is not, which gives a spurious normal force
    /// at alpha = 0 (see `alpha_mode`). With the exact z-symmetry `-alpha` is the mirror image of `+alpha`,
    /// so `alpha_mode = "mirror"` needs no extra `-alpha` runs. Used only when the fin layout is symmetric
    /// about the x-y plane too (see [`z_symmetric_layout`]); otherwise ignored.
    pub z_mirror_mesh: bool,
    pub model: FlowModel,
    /// Solved Mach numbers (strictly increasing, positive).
    pub machs: Vec<f64>,
    /// Solved angles of attack \[deg\] (strictly increasing, >= 0, must contain 0). In `mirror` mode each
    /// angle above 0 is also solved at its negative.
    pub alphas_deg: Vec<f64>,
    pub surface: SurfaceKind,
    /// `surface = "cad"`: allow the half model about the pitch plane (y = 0, keeping y >= 0). The half
    /// model is used only while the case matrix permits it (shape symmetric about y = 0, `betas_deg = [0]`,
    /// no roll cases); otherwise the full domain is used (for a symmetric shape the half mesh is
    /// mirrored). `false` forces the full domain. `surface = "stl"`: the same rule, with the symmetry verified on the
    /// united surface (see `shape_symmetry`).
    pub symmetry: bool,
    /// Solved sideslip angles \[deg\] (increasing, >= 0, starting with 0). For shapes with a y = 0 mirror
    /// symmetry only `beta >= 0` is solved (the negative side follows by reflection); `shape_symmetry = "none"`
    /// solves `+-beta`. Anything but `[0]` makes the table a general (six-component) table.
    #[serde(default = "default_betas", skip_serializing_if = "zero_betas")]
    pub betas_deg: Vec<f64>,
    /// Solve the roll-damping pair (rotating frame at `+-roll_rate_hat`, alpha = beta = 0, full domain) per Mach
    /// number and take `Clp` from CFD instead of the Barrowman estimate.
    #[serde(skip_serializing_if = "is_default")]
    pub roll_damping: bool,
    /// Non-dimensional roll rate `p d / (2 V)` of the roll-damping runs.
    #[serde(default = "default_roll_rate", skip_serializing_if = "is_default_roll_rate")]
    pub roll_rate_hat: f64,
    /// Mirror symmetries used to skip cases (`None` = `auto`, see [`ShapeSymmetry`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub shape_symmetry: Option<ShapeSymmetry>,
    /// `surface = "stl"` with Euler: required, see [`BaseTreatment`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub base_treatment: Option<BaseTreatment>,
    /// `surface = "step"`: the CAD file (STEP, IGES or BREP). A relative path is relative to the configuration file
    /// (the command line resolves it before the CFD mode sees it).
    #[serde(skip_serializing_if = "is_empty_path")]
    pub step_file: PathBuf,
    /// `surface = "step"`: length unit of `step_file`, see [`StepUnit`].
    #[serde(skip_serializing_if = "is_default")]
    pub step_unit: StepUnit,
    /// `surface = "stl"`: preparation of the wall surface, see [`StlRemesh`].
    #[serde(skip_serializing_if = "is_default")]
    pub stl_remesh: StlRemesh,
    /// `surface = "stl"`: the run fails when the CFD wall is farther than this \[m\] from the input STL or its
    /// union (see `fidelity`); `None` = `wall_size`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_geometry_error: Option<f64>,
    /// Mach step of a general (six-component) table; 0 = the Mach step of `[aero]`. The general grid has
    /// 61 x 43 angle nodes per Mach number, so a coarser Mach step keeps the file small.
    #[serde(default = "default_general_mach_step", skip_serializing_if = "is_default_general_mach_step")]
    pub general_mach_step: f64,
    /// Euler only: the flat base is followed by a conical tail fairing of this length in base radii
    /// (0 = flat base). The inviscid flow behind a flat base is ill-posed (asymmetric steady wake);
    /// the fairing, marker `base`, is not monitored, so the base drag comes from the Barrowman term.
    /// RANS always keeps the flat base (the wake is part of the solution).
    pub tail_fairing: f64,
    /// Farfield radius in body lengths.
    pub farfield: f64,
    /// Surface element size \[m\]. 2 mm gives about 1.4 M half-model cells for the 1.5 m sample rocket with the Euler
    /// default `fin_size` (1 mm on the 4 mm fins; 0.9 M with the fins at 2 mm too) and a normal force within 0.1 % of
    /// the 1.8 mm mesh (mesh study with the fins at 1 mm, doc/data/cfd/mesh_convergence.csv).
    /// RANS default: 5 mm.
    #[serde(default = "unset_size", deserialize_with = "finite_size")]
    pub wall_size: f64,
    /// Surface element size on the fin faces \[m\], see [`FinSize`] and [`CfdOptions::fin_size_for`]. Euler on fins
    /// meshed at `wall_size` (thicker than the fin) carries a spurious steady fin lift at subsonic Mach numbers
    /// (`CN(0)` about 12 % of `CN(4 deg)` at 6 mm on the 4 mm fins of the sample); elements of a quarter of the fin
    /// thickness remove it (see [`crate::asymmetry`]).
    #[serde(skip_serializing_if = "is_default")]
    pub fin_size: FinSize,
    /// Refinement level of the whole mesh: every target length of the mesh (`wall_size`, `fin_size`, the growth of the
    /// size away from the wall, the largest size, the size of the curvature refinement and, for RANS, the first
    /// layer height and the size at the layer top) is multiplied by it, so `0.5` is twice as fine in every direction.
    /// The far field (`farfield`), the geometry and the total thickness of the prism layer are unchanged, and so are
    /// the gates on the geometry (they use `wall_size` as given). 1 is the mesh of `wall_size` and `fin_size` alone.
    #[serde(default = "default_size_factor", skip_serializing_if = "is_default_size_factor")]
    pub size_factor: f64,
    /// RANS: target y+ of the first layer. At most 5: the boundary layer is resolved down to the wall (no wall
    /// function); 30..150: the standard wall function bridges the inner layer.
    pub yplus: f64,
    /// Maximum iterations per case (RANS default: 4000, counted in the second-order stage).
    #[serde(default = "unset_count")]
    pub iterations: usize,
    /// Agglomeration multigrid levels (`MGLEVEL`, 0..=4; 0 = single grid). `None` = automatic: the measured
    /// default for Euler, 0 for RANS.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub multigrid: Option<usize>,
    /// Multigrid cycle (`MGCYCLE`).
    #[serde(skip_serializing_if = "is_default")]
    pub multigrid_cycle: MultigridCycle,
    /// No case is stopped before this iteration (the stop rule or the stall stop). A floor only: the decisions themselves come
    /// from the state of the solution. RANS default: 400.
    #[serde(default = "unset_count", skip_serializing_if = "is_default_min_iterations")]
    pub min_iterations: usize,
    /// Early stop: the force coefficients must be flat over this many last iterations.
    /// RANS default: 200.
    #[serde(default = "unset_count", skip_serializing_if = "is_default_stable_window")]
    pub stable_window: usize,
    pub cfl: f64,
    /// Euler: target level of the RMS density residual (e.g. 1e-6 -> `CONV_RESIDUAL_MINVAL = -6`). RANS cases are
    /// judged by the drop below the residual peak of their cold start instead (see `runner`).
    pub convergence: f64,
    /// RANS: source of the base drag, see [`RansBase`].
    #[serde(skip_serializing_if = "is_default")]
    pub rans_base: RansBase,
    /// RANS: which stalls are solved again from their converged neighbour, see [`RecheckStalls`]. Not part of the input of a case
    /// (the verdict decides which stored result the table takes); written, and with it part of the cache key of the table, only
    /// when it is not the default.
    #[serde(skip_serializing_if = "is_default")]
    pub recheck_stalls: RecheckStalls,
    /// RANS: what the re-solve of a stall has to agree on with the stalled result, see [`RecheckMatch`]. Written as `recheck_stalls`.
    #[serde(skip_serializing_if = "is_default")]
    pub recheck_match: RecheckMatch,
    /// Convective scheme.
    pub scheme: Scheme,
    /// Slope limiter of the second-order reconstruction of `scheme = "roe"` and `"hllc"`, see [`Limiter`]. RANS: unset means
    /// `"venkatakrishnan"`; the limiter is never frozen, `"van_albada_edge"` selects the edge-based limiter. Euler: the limiter is
    /// Venkatakrishnan, active in every iteration, and `"van_albada_edge"` is an error. Not allowed with `scheme = "jst"`
    /// (no reconstruction). It acts on the second-order stage only. See [`CfdOptions::effective_limiter`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub limiter: Option<Limiter>,
    /// RANS: solve in the non-dimensional formulation of SU2 (`REF_DIMENSIONALIZATION= FREESTREAM_PRESS_EQ_ONE`, pressure,
    /// density and temperature of the freestream are 1) instead of SI units, in every stage of every case. Unset means `true`
    /// for RANS with `scheme = "roe"` or `"hllc"`, and the SI formulation for Euler and `scheme = "jst"`; `false` writes the file of
    /// the SI formulation. The equations and the boundary conditions are the same; what changes is the reference of the
    /// thresholds of the solver that carry a unit. The Venkatakrishnan threshold then refers to the freestream values, so with
    /// that limiter the converged solution differs slightly from the SI one; the edge-based Van Albada limiter has no such
    /// threshold of consequence, and with it the units change only. The force coefficients, `Cp`, `Cf` and `y+` are the same
    /// quantities in both formulations; the residuals and the raw flow variables of the output files are in the units of the
    /// formulation. Restart files of the two formulations are never mixed. An explicit `true` with Euler or `scheme = "jst"`
    /// is an error. `None` (unset) and `Some(false)` are different settings for RANS, so the key is written when it is set;
    /// the key itself is not part of the cache key, the formulation in effect is (see [`CfdOptions::is_nondimensional`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nondimensional: Option<bool>,
    /// RANS on the CAD B-rep (`surface = "step"`): the boundary edges of the fin tip faces get a refined edge size, the finished
    /// mesh is checked against a quality rule, and the mesh without the refinement replaces it when the mesher fails or the
    /// rule does (see [`crate::tip_edges`]). Unset: on for RANS, off for Euler. `false`: the mesh of the wall size alone, as
    /// without the key; `true` with Euler or another surface: an error. Part of the cache key of a RANS table of the CAD
    /// B-rep through [`CfdOptions::refines_tip_edges`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tip_refinement: Option<bool>,
    /// RANS: refine the near wake behind the base plane (a box 2.5 reference diameters long and 1.5 in radius, with the target
    /// size of the cells capped there, see [`crate::wake_box`]). The CFD base force depends on the cells of the near wake; the
    /// option refines them, it does not make the CFD base force the base drag of the table (`rans_base` decides that).
    /// `false` (the default, not written): the meshes without the key. `true` with Euler: an error. Part of the cache key of a
    /// RANS table when it is on ([`CfdOptions::refines_wake`]).
    #[serde(skip_serializing_if = "is_default")]
    pub wake_refinement: bool,
    /// Installation prefix of the CFD tools (`<prefix>/bin/SU2_CFD`, `mpirun`, `python` with gmsh).
    /// Empty: use the `IGNISYEET_CFD_PREFIX` environment variable, else look in `PATH`.
    /// A leading `~` is expanded.
    pub prefix: String,
    /// SU2 executable name (or path). Left at the default `SU2_CFD`, the `IGNISYEET_SU2_CFD` environment variable
    /// (if set), else the SU2 compiled by `install.sh` below the install prefix, names it instead (see
    /// [`crate::tools::resolve_su2`]).
    pub su2: String,
    /// MPI launcher (only needed when `ranks_per_case > 1`).
    pub mpi: String,
    /// MPI ranks per case; 0 = automatic (4, or fewer if the thread budget is smaller).
    pub ranks_per_case: usize,
    /// Concurrent cases; 0 = automatic (as many as fit the thread and memory budget).
    pub parallel_cases: usize,
    /// Wall-clock limit per case \[minutes\]; 0 disables it. A case hitting the limit is stopped and
    /// accepted only if it is practically converged (see `runner`).
    pub timeout_minutes: f64,
    /// Working directory below `output.dir`; one sub-directory per case.
    pub workdir: PathBuf,
}

impl Default for CfdOptions {
    fn default() -> Self {
        Self {
            alpha_mode: AlphaMode::Mirror,
            fin_roll_deg: 0.0,
            z_mirror_mesh: true,
            model: FlowModel::Euler,
            machs: vec![0.3, 0.6, 0.8, 0.95, 1.1, 1.3, 1.6, 2.0, 2.5, 3.0],
            alphas_deg: vec![0.0, 2.0, 4.0, 8.0, 12.0, 16.0],
            surface: SurfaceKind::PanelMesh,
            symmetry: true,
            betas_deg: default_betas(),
            roll_damping: false,
            roll_rate_hat: default_roll_rate(),
            shape_symmetry: None,
            base_treatment: None,
            step_file: PathBuf::new(),
            step_unit: StepUnit::Auto,
            stl_remesh: StlRemesh::Classify,
            max_geometry_error: None,
            general_mach_step: default_general_mach_step(),
            tail_fairing: 6.0,
            farfield: 20.0,
            wall_size: 0.002,
            fin_size: FinSize::Auto,
            size_factor: 1.0,
            yplus: 1.0,
            iterations: 3000,
            multigrid: None,
            multigrid_cycle: MultigridCycle::W,
            min_iterations: DEFAULT_MIN_ITERATIONS,
            stable_window: DEFAULT_STABLE_WINDOW,
            cfl: 5.0,
            convergence: 1e-6,
            rans_base: RansBase::Model,
            recheck_stalls: RecheckStalls::Cold,
            recheck_match: RecheckMatch::Table,
            scheme: Scheme::Roe,
            limiter: None,
            nondimensional: None,
            tip_refinement: None,
            wake_refinement: false,
            prefix: String::new(),
            su2: crate::tools::DEFAULT_SU2.into(),
            mpi: "mpirun".into(),
            ranks_per_case: 4,
            parallel_cases: 4,
            timeout_minutes: 0.0,
            workdir: "cfd".into(),
        }
    }
}

/// Whether `count` fins (one at +z before the roll of `roll_deg`) form a layout that is mirror symmetric
/// about the x-y plane (z -> -z), so that a quarter model can represent it. No fins is symmetric.
pub fn z_symmetric_layout(count: usize, roll_deg: f64) -> bool {
    let ang = |k: usize| (90.0 + roll_deg + 360.0 * k as f64 / count.max(1) as f64).rem_euclid(360.0);
    count == 0
        || (0..count).all(|k| {
            let m = (-ang(k)).rem_euclid(360.0);
            (0..count).any(|j| {
                let d = (ang(j) - m).rem_euclid(360.0);
                d < 1e-6 || d > 360.0 - 1e-6
            })
        })
}

/// Whether `count` fins (one at +z before the roll of `roll_deg`) form a layout that is mirror symmetric
/// about the pitch plane y = 0 (fin angle `a` maps to `180 - a`).
pub fn y_symmetric_layout(count: usize, roll_deg: f64) -> bool {
    let ang = |k: usize| (90.0 + roll_deg + 360.0 * k as f64 / count.max(1) as f64).rem_euclid(360.0);
    count == 0
        || (0..count).all(|k| {
            let m = (180.0 - ang(k)).rem_euclid(360.0);
            (0..count).any(|j| {
                let d = (ang(j) - m).rem_euclid(360.0);
                d < 1e-6 || d > 360.0 - 1e-6
            })
        })
}

fn strictly_increasing(v: &[f64]) -> bool {
    v.windows(2).all(|w| w[0] < w[1])
}

impl<'de> Deserialize<'de> for CfdOptions {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        let mut o = CfdOptions::deserialize(d)?;
        o.fill_model_defaults();
        Ok(o)
    }
}

impl Serialize for CfdOptions {
    fn serialize<S: serde::Serializer>(&self, s: S) -> std::result::Result<S::Ok, S::Error> {
        CfdOptions::serialize(self, s)
    }
}

impl CfdOptions {
    /// The defaults with `model = "rans"` and the RANS defaults of the iteration counts and the wall size.
    pub fn rans() -> Self {
        Self {
            model: FlowModel::Rans,
            iterations: RANS_DEFAULT_ITERATIONS,
            min_iterations: RANS_DEFAULT_MIN_ITERATIONS,
            stable_window: RANS_DEFAULT_STABLE_WINDOW,
            wall_size: RANS_DEFAULT_WALL_SIZE,
            ..Default::default()
        }
    }

    /// Replaces the placeholders of the values the configuration did not set by the defaults of `model`.
    fn fill_model_defaults(&mut self) {
        let d = if self.model == FlowModel::Rans { Self::rans() } else { Self::default() };
        if self.iterations == UNSET_COUNT {
            self.iterations = d.iterations;
        }
        if self.min_iterations == UNSET_COUNT {
            self.min_iterations = d.min_iterations;
        }
        if self.stable_window == UNSET_COUNT {
            self.stable_window = d.stable_window;
        }
        if self.wall_size.is_nan() {
            self.wall_size = d.wall_size;
        }
    }

    /// The range of `size_factor` for this model: the same lower bound, and an upper bound that depends on the model.
    pub fn size_factor_range(&self) -> (f64, f64) {
        (SIZE_FACTOR_MIN, if self.model == FlowModel::Rans { SIZE_FACTOR_MAX_RANS } else { SIZE_FACTOR_MAX_EULER })
    }

    /// `length` of the mesh of the unscaled options on the level of `size_factor`: the one place where a mesh length is
    /// multiplied by the factor (see `mesh::LevelSizes`, which resolves all lengths of a mesh with it).
    pub fn level_length(&self, length: f64) -> f64 {
        length * self.size_factor
    }

    /// `wall_size` on the level of `size_factor`. The gates on the geometry use `wall_size` itself.
    pub fn level_wall_size(&self) -> f64 {
        self.level_length(self.wall_size)
    }

    /// `fin_size_for(thickness)` on the level of `size_factor`.
    pub fn level_fin_size(&self, thickness: Option<f64>) -> f64 {
        self.level_length(self.fin_size_for(thickness))
    }

    /// Target y+ of the first prism layer on the level of `size_factor`: the first layer height follows the level.
    pub fn level_yplus(&self) -> f64 {
        self.level_length(self.yplus)
    }

    /// Surface element size on the fin faces for fins of `thickness` \[m\] (`None`: no fins): an explicit `fin_size`;
    /// `auto` is `min(wall_size, thickness / 4)` for Euler and `wall_size` for RANS (the prism layer on fins meshed at a
    /// quarter of their thickness is too large a mesh, and the zero-angle force of RANS is a base-wake effect). Never
    /// larger than `wall_size`; equal to it means no fin refinement.
    pub fn fin_size_for(&self, thickness: Option<f64>) -> f64 {
        match self.fin_size {
            FinSize::Size(v) => v.min(self.wall_size),
            FinSize::Auto => match (self.model, thickness) {
                (FlowModel::Euler, Some(t)) if t.is_finite() && t > 0.0 => (t / FIN_SIZE_THICKNESS_DIVISOR).min(self.wall_size),
                _ => self.wall_size,
            },
        }
    }

    /// The slope limiter of the second-order reconstruction that the configuration selects: `None` for `scheme = "jst"` (no
    /// reconstruction); Venkatakrishnan for Euler; for RANS the value of `limiter`, [`Limiter::RANS_DEFAULT`] when it is unset. The
    /// first-order startup stage of a RANS case has no limiter whatever this returns.
    pub fn effective_limiter(&self) -> Option<Limiter> {
        match (self.scheme, self.model) {
            (Scheme::Jst, _) => None,
            (_, FlowModel::Euler) => Some(Limiter::Venkatakrishnan),
            (_, FlowModel::Rans) => Some(self.limiter.unwrap_or(Limiter::RANS_DEFAULT)),
        }
    }

    /// The limiter stamp of the table cache key of a CFD run: the name of the limiter of a RANS table whose second-order stage
    /// uses a limiter other than [`Limiter::TABLE_STAMP_BASE`], `None` otherwise. The key itself is not hashed, so a spelled-out
    /// default and an unset key give one table; Euler tables and RANS tables of `scheme = "jst"` carry no stamp.
    pub fn table_limiter_stamp(&self) -> Option<&'static str> {
        if self.model != FlowModel::Rans {
            return None;
        }
        self.effective_limiter().filter(|&l| l != Limiter::TABLE_STAMP_BASE).map(Limiter::name)
    }

    /// Whether the cases are solved in the non-dimensional formulation. It is the one place that decides it: the SU2 text, the
    /// restart records, the cache stamp and the provenance read it here. Euler is never; for RANS the key `nondimensional` decides
    /// and, unset, the formulation follows the scheme: non-dimensional with Roe and HLLC, SI units with `scheme = "jst"` (which
    /// has no limiter threshold to refer to the freestream).
    pub fn is_nondimensional(&self) -> bool {
        self.model == FlowModel::Rans && self.nondimensional.unwrap_or(self.scheme != Scheme::Jst)
    }

    /// The `REF_DIMENSIONALIZATION` of the SU2 file of every stage of every case.
    pub fn ref_dimensionalization(&self) -> &'static str {
        if self.is_nondimensional() {
            REF_NONDIMENSIONAL
        } else {
            REF_DIMENSIONAL
        }
    }

    /// Whether the fin-tip edge refinement is asked for: RANS and `tip_refinement` not `false` (whether a mesh gets it depends
    /// on the surface and on the shape, see [`crate::tip_edges`]).
    pub fn tip_refinement_enabled(&self) -> bool {
        self.model == FlowModel::Rans && self.tip_refinement != Some(false)
    }

    /// Whether the RANS meshes of the CAD B-rep are made with the fin-tip edge refinement (`surface = "step"` and
    /// [`CfdOptions::tip_refinement_enabled`]): the one place that decides the stamp of the table cache key. An unset key
    /// and `true` are the same setting; `false`, Euler and the other surfaces are meshed as without the key.
    pub fn refines_tip_edges(&self) -> bool {
        self.surface == SurfaceKind::Step && self.tip_refinement_enabled()
    }

    /// Whether the RANS meshes are asked to have the near-wake box (`wake_refinement = true` with RANS): the one place that
    /// decides the stamp of the table cache key. Whether a mesh gets it depends on the shape ([`crate::wake_box::applicability`]).
    pub fn refines_wake(&self) -> bool {
        self.model == FlowModel::Rans && self.wake_refinement
    }

    /// RANS with `rans_base = "cfd"`: the base drag is the force integrated on the base cap.
    pub fn base_from_cfd(&self) -> bool {
        self.model == FlowModel::Rans && self.rans_base == RansBase::Cfd
    }

    /// RANS with the standard wall function (`yplus` in the log layer); otherwise the wall is resolved.
    pub fn wall_function(&self) -> bool {
        self.model == FlowModel::Rans && self.yplus > RANS_YPLUS_RESOLVED_MAX
    }

    pub fn validate(&self) -> Result<()> {
        if self.machs.is_empty() || self.machs.iter().any(|&m| !(m.is_finite() && m > 0.0)) {
            bail!("[IY-C100] aero.cfd.machs must be a non-empty list of positive Mach numbers");
        }
        if !strictly_increasing(&self.machs) {
            bail!("[IY-C101] aero.cfd.machs must be sorted in increasing order without duplicates");
        }
        if self.alphas_deg.is_empty() || self.alphas_deg.iter().any(|&a| !(a.is_finite() && a >= 0.0)) {
            bail!("[IY-C102] aero.cfd.alphas_deg must be a non-empty list of angles >= 0");
        }
        if !strictly_increasing(&self.alphas_deg) {
            bail!("[IY-C103] aero.cfd.alphas_deg must be sorted in increasing order without duplicates");
        }
        if self.alphas_deg[0] != 0.0 {
            bail!("[IY-C104] aero.cfd.alphas_deg must include 0 (the zero-lift axial force and the small-angle slopes)");
        }
        if self.alphas_deg.len() < 2 {
            bail!("[IY-C105] aero.cfd.alphas_deg needs at least one angle above 0");
        }
        for (name, v) in [("farfield", self.farfield), ("wall_size", self.wall_size), ("yplus", self.yplus), ("cfl", self.cfl)] {
            if !(v.is_finite() && v > 0.0) {
                bail!("[IY-C106] aero.cfd.{name} must be positive");
            }
        }
        if let FinSize::Size(v) = self.fin_size {
            if !(v.is_finite() && v > 0.0) {
                bail!("[IY-C107] aero.cfd.fin_size must be \"auto\" or a positive size in metres");
            }
            if v > self.wall_size {
                bail!("[IY-C108] aero.cfd.fin_size = {v} is larger than wall_size = {}: the fin faces are never meshed coarser than the wall", self.wall_size);
            }
            if v < self.wall_size / 50.0 {
                bail!("[IY-C109] aero.cfd.fin_size = {v} is below wall_size / 50 = {}: the mesh would be impractically large", self.wall_size / 50.0);
            }
        }
        if self.betas_deg.is_empty() || self.betas_deg.iter().any(|&b| !(b.is_finite() && (0.0..=90.0).contains(&b))) {
            bail!("[IY-C110] aero.cfd.betas_deg must be a non-empty list of sideslip angles in [0, 90] deg");
        }
        if !strictly_increasing(&self.betas_deg) {
            bail!("[IY-C111] aero.cfd.betas_deg must be sorted in increasing order without duplicates");
        }
        if self.betas_deg[0] != 0.0 {
            bail!("[IY-C112] aero.cfd.betas_deg must start with 0");
        }
        if !(self.roll_rate_hat.is_finite() && self.roll_rate_hat > 0.0 && self.roll_rate_hat <= 0.05) {
            bail!("[IY-C113] aero.cfd.roll_rate_hat must be in (0, 0.05] (p d / 2V of the roll-damping runs)");
        }
        if !(self.general_mach_step.is_finite() && self.general_mach_step >= 0.0) {
            bail!("[IY-C114] aero.cfd.general_mach_step must be >= 0 (0 = the [aero] mach_step)");
        }
        if self.max_geometry_error.is_some_and(|e| !(e.is_finite() && e > 0.0)) {
            bail!("[IY-C115] aero.cfd.max_geometry_error must be positive");
        }
        if self.surface == SurfaceKind::Stl && self.model == FlowModel::Euler && self.base_treatment.is_none() {
            bail!(
                "[IY-C116] aero.cfd.surface = \"stl\" with model = \"euler\" needs base_treatment: the inviscid flow behind a flat base does not converge \
                 (the residual stalls and the normal force flips sign).\n  \
                 base_treatment = \"fairing\": a closed cone (tail_fairing x base radius long) is united with the body behind the base; \
                 this MODIFIES the input STL and the base drag comes from the empirical base term.\n  \
                 base_treatment = \"flat\": the shape is kept, the base is not integrated, but the solution is likely not to converge \
                 and cases that do not converge fail."
            );
        }
        if self.surface == SurfaceKind::Step {
            if self.step_file.as_os_str().is_empty() {
                bail!("[IY-C117] aero.cfd.surface = \"step\" needs step_file = \"<path>\" (the CAD model as STEP, IGES or BREP, relative to the configuration file)");
            }
            let ext = self.step_file.extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase).unwrap_or_default();
            if !STEP_EXTENSIONS.contains(&ext.as_str()) {
                bail!(
                    "[IY-C118] aero.cfd.step_file = \"{}\": not a CAD file OpenCASCADE reads; use a STEP (.step, .stp), IGES (.iges, .igs) or BREP (.brep, .brp) file",
                    self.step_file.display()
                );
            }
            if self.model == FlowModel::Euler && self.base_treatment.is_none() {
                bail!(
                    "[IY-C119] aero.cfd.surface = \"step\" with model = \"euler\" needs base_treatment: the inviscid flow behind a flat base does not converge \
                     (the residual stalls and the normal force flips sign).\n  \
                     base_treatment = \"fairing\": an exact cone (tail_fairing x base radius long) is fused with the CAD solid behind its flat base; \
                     this MODIFIES the CAD shape and the base drag comes from the empirical base term.\n  \
                     base_treatment = \"flat\": the shape is kept, the base is not integrated, but the solution is likely not to converge \
                     and cases that do not converge fail."
                );
            }
        } else if !self.step_file.as_os_str().is_empty() || self.step_unit != StepUnit::Auto {
            bail!("[IY-C120] aero.cfd.step_file and aero.cfd.step_unit are only used with surface = \"step\"");
        }
        if self.base_treatment == Some(BaseTreatment::Fairing)
            && matches!(self.surface, SurfaceKind::Stl | SurfaceKind::Step)
            && self.model == FlowModel::Euler
            && self.tail_fairing <= 0.0
        {
            bail!("[IY-C121] aero.cfd.base_treatment = \"fairing\" needs tail_fairing > 0 (cone length in base radii)");
        }
        if self.surface == SurfaceKind::Stl && self.model == FlowModel::Rans {
            bail!(
                "[IY-C122] aero.cfd.surface = \"stl\" with model = \"rans\": RANS needs the boundary-layer mesh, which is built only for the CAD surface \
                 (surface = \"cad\") and the CAD B-rep (surface = \"step\")"
            );
        }
        if self.model == FlowModel::Rans && !(self.yplus <= RANS_YPLUS_RESOLVED_MAX || RANS_YPLUS_WALL_FUNCTION.contains(&self.yplus)) {
            bail!(
                "[IY-C123] aero.cfd.yplus = {} lies in the buffer layer, where neither a resolved wall nor a wall function is valid: \
                 use yplus <= 5 (resolved wall, recommended 1) or 30..150 (standard wall function)",
                self.yplus
            );
        }
        let (lowest, highest) = self.size_factor_range();
        if !(lowest..=highest).contains(&self.size_factor) {
            bail!(
                "[IY-C138] aero.cfd.size_factor = {} is outside {lowest} to {highest} for model = \"{}\": it multiplies every mesh length, so 0.5 is twice as fine in every direction",
                self.size_factor,
                if self.model == FlowModel::Rans { "rans" } else { "euler" }
            );
        }
        if self.model == FlowModel::Rans && self.size_factor != 1.0 {
            // The first layer height follows the level, so the target y+ of the first layer is yplus x size_factor: it must stay
            // in the regime that yplus selected (a resolved wall, or the log layer of the wall function).
            let eff = self.level_yplus();
            let ok = if self.yplus <= RANS_YPLUS_RESOLVED_MAX { eff <= RANS_YPLUS_RESOLVED_MAX } else { RANS_YPLUS_WALL_FUNCTION.contains(&eff) };
            if !ok {
                bail!(
                    "[IY-C139] aero.cfd.size_factor = {} moves the first layer to y+ = {eff} (yplus = {} x size_factor), outside the range of the regime yplus selects: \
                     use y+ <= 5 for a resolved wall or 30..150 for the wall function",
                    self.size_factor,
                    self.yplus
                );
            }
        }
        if let Some(l) = self.limiter {
            if self.scheme == Scheme::Jst {
                bail!(
                    "[IY-C141] aero.cfd.limiter = \"{}\" has no effect with scheme = \"jst\" (a central scheme without reconstruction): leave the key out",
                    l.name()
                );
            }
            if self.model == FlowModel::Euler && l == Limiter::VanAlbadaEdge {
                bail!(
                    "[IY-C140] aero.cfd.limiter = \"van_albada_edge\" needs model = \"rans\": the Euler model uses the Venkatakrishnan limiter, active in \
                     every iteration (leave the key out or write \"venkatakrishnan\")"
                );
            }
        }
        if self.nondimensional == Some(true) {
            if self.model == FlowModel::Euler {
                bail!(
                    "[IY-C142] aero.cfd.nondimensional = true needs model = \"rans\": the Euler model is solved in SI units (leave the key out or \
                     write false)"
                );
            }
            if self.scheme == Scheme::Jst {
                bail!(
                    "[IY-C143] aero.cfd.nondimensional = true is not available with scheme = \"jst\" (a central scheme without reconstruction \
                     and limiter; the option puts the limiter threshold on the freestream values): leave the key out"
                );
            }
        }
        if self.tip_refinement == Some(true) {
            if self.model == FlowModel::Euler {
                bail!(
                    "[IY-C144] aero.cfd.tip_refinement = true needs model = \"rans\": the Euler mesh has no prism layer and refines the fins with \
                     fin_size (leave the key out or write false)"
                );
            }
            if self.surface != SurfaceKind::Step {
                bail!(
                    "[IY-C145] aero.cfd.tip_refinement = true needs surface = \"step\": the fin tip faces are found among the faces of a CAD \
                     B-rep (leave the key out or write false)"
                );
            }
        }
        if self.wake_refinement && self.model == FlowModel::Euler {
            bail!(
                "[IY-C146] aero.cfd.wake_refinement = true needs model = \"rans\": the Euler cases do not integrate the base, whose wake the option \
                 refines (leave the key out or write false)"
            );
        }
        if self.rans_base == RansBase::Cfd && self.model != FlowModel::Rans {
            bail!("[IY-C124] aero.cfd.rans_base = \"cfd\" needs model = \"rans\" (the inviscid base pressure is not used)");
        }
        if self.recheck_stalls != RecheckStalls::Cold && self.model != FlowModel::Rans {
            bail!(
                "[IY-C150] aero.cfd.recheck_stalls = \"any\" needs model = \"rans\": the Euler cases are classified at the end of a run and \
                 no stall is solved again (leave the key out or write \"cold\")"
            );
        }
        if self.recheck_match != RecheckMatch::Table && self.model != FlowModel::Rans {
            bail!(
                "[IY-C151] aero.cfd.recheck_match = \"full\" needs model = \"rans\": the Euler cases are classified at the end of a run and \
                 no stall is solved again (leave the key out or write \"table\")"
            );
        }
        if self.roll_damping && self.model == FlowModel::Rans {
            bail!("[IY-C125] aero.cfd.roll_damping is only implemented for model = \"euler\"");
        }
        if !(self.fin_roll_deg.is_finite() && self.fin_roll_deg.abs() <= 360.0) {
            bail!("[IY-C126] aero.cfd.fin_roll_deg must be a finite angle");
        }
        if !(self.tail_fairing.is_finite() && self.tail_fairing >= 0.0) {
            bail!("[IY-C127] aero.cfd.tail_fairing must be >= 0");
        }
        if self.farfield < 5.0 {
            bail!("[IY-C128] aero.cfd.farfield must be at least 5 body lengths");
        }
        if !(self.convergence > 0.0 && self.convergence < 1.0) {
            bail!("[IY-C129] aero.cfd.convergence must be in (0, 1), e.g. 1e-6");
        }
        if self.iterations == 0 {
            bail!("[IY-C130] aero.cfd.iterations must be at least 1");
        }
        if self.multigrid.is_some_and(|m| m > 4) {
            bail!("[IY-C131] aero.cfd.multigrid must be in 0..=4 (agglomeration multigrid levels)");
        }
        if self.stable_window < 10 {
            bail!("[IY-C132] aero.cfd.stable_window must be at least 10 iterations");
        }
        if self.min_iterations < self.stable_window {
            bail!("[IY-C133] aero.cfd.min_iterations ({}) must not be smaller than stable_window ({})", self.min_iterations, self.stable_window);
        }
        if !(self.timeout_minutes.is_finite() && self.timeout_minutes >= 0.0) {
            bail!("[IY-C134] aero.cfd.timeout_minutes must be >= 0");
        }
        if self.su2.trim().is_empty() {
            bail!("[IY-C135] aero.cfd.su2 must name the SU2_CFD executable");
        }
        Ok(())
    }

    /// Non-fatal remarks, e.g. oversubscribed cores.
    pub fn warnings(&self) -> Vec<String> {
        self.warnings_for(std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1))
    }

    pub fn warnings_for(&self, available: usize) -> Vec<String> {
        let mut w = Vec::new();
        let need = self.ranks_per_case * self.parallel_cases;
        if self.ranks_per_case > 0 && self.parallel_cases > 0 && need > available {
            w.push(format!("[IY-C510] aero.cfd: ranks_per_case x parallel_cases = {need} exceeds the {available} available cores; cases will be slowed down"));
        }
        if self.model == FlowModel::Rans && self.level_wall_size() < RANS_FINE_WALL_SIZE {
            let size = if self.size_factor == 1.0 {
                format!("{}", self.wall_size)
            } else {
                format!("{} x size_factor {} = {}", self.wall_size, self.size_factor, self.level_wall_size())
            };
            w.push(format!(
                "[IY-C511] aero.cfd: model = \"rans\" with wall_size = {size} m, finer than the RANS default {RANS_DEFAULT_WALL_SIZE} m: a half-model case of the \
                 sample rocket needs about 7.5 GB at 5 mm and 19 GB at 3 mm, and more on a finer mesh; check the estimate with \
                 `ignisyeet cfd-check <config> --mesh` (an explicit wall_size overrides the RANS default)"
            ));
        }
        if self.wall_function() {
            w.push(format!(
                "[IY-C512] aero.cfd: yplus = {} selects the standard wall function (30..150), which is not verified (the RANS verification uses \
                 a resolved wall, yplus = 1); use yplus <= 5 unless you check the results yourself",
                self.yplus
            ));
        }
        if self.min_iterations >= self.iterations {
            w.push(format!(
                "[IY-C513] aero.cfd: min_iterations = {} is not below iterations = {}: no case is stopped early or on a stall before the \
                 iteration limit, so every case runs to it; leave min_iterations out to use the default",
                self.min_iterations, self.iterations
            ));
        }
        w
    }

    /// Whether the table built from this configuration is a general (six-component) table: an STL or STEP surface,
    /// an explicit `none` / `pitch_plane` shape symmetry, or a non-zero sideslip.
    pub fn general_table(&self) -> bool {
        self.surface_is_user_shape()
            || matches!(self.shape_symmetry, Some(ShapeSymmetry::None | ShapeSymmetry::PitchPlane))
            || self.betas_deg.iter().any(|&b| b != 0.0)
    }

    /// The shape symmetry that determines the case matrix. `auto` is `axisymmetric` for the rebuilt geometry (use
    /// [`crate::resolve_options`] to take the fin layout into account when sideslip is solved). For an STL or STEP
    /// surface it is `none` until the shape has been checked: [`crate::stl_mesh::ensure_mesh_stl`] and
    /// [`crate::step_mesh::ensure_mesh_step`] return the options with the verified symmetry, and the case matrix must be
    /// made from those.
    pub fn shape(&self) -> ShapeSymmetry {
        match self.shape_symmetry {
            Some(s) if s != ShapeSymmetry::Auto => s,
            _ if self.surface_is_user_shape() => ShapeSymmetry::None,
            _ => ShapeSymmetry::Axisymmetric,
        }
    }

    /// The wall is the user's own geometry (`stl` or `step`), not the rebuilt body of revolution: its symmetry is
    /// checked on the shape, the table is a general (six-component) table, and fin cant and fin edges are part of it.
    pub fn surface_is_user_shape(&self) -> bool {
        matches!(self.surface, SurfaceKind::Stl | SurfaceKind::Step)
    }

    /// Multigrid levels in effect: the explicit value, else [`DEFAULT_EULER_MULTIGRID`] for Euler and 0 for RANS.
    pub fn multigrid_levels(&self) -> usize {
        self.multigrid.unwrap_or(if self.model == FlowModel::Euler { DEFAULT_EULER_MULTIGRID } else { 0 })
    }

    /// `CONV_RESIDUAL_MINVAL` (log10 of the RMS density residual target).
    pub fn residual_minval(&self) -> f64 {
        self.convergence.log10()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn defaults_are_valid_and_match_plan() {
        let o = CfdOptions::default();
        o.validate().unwrap();
        assert_eq!(o.machs.len(), 10);
        assert_eq!(o.alphas_deg, vec![0.0, 2.0, 4.0, 8.0, 12.0, 16.0]);
        assert_eq!((o.ranks_per_case, o.parallel_cases, o.iterations), (4, 4, 3000));
        assert!((o.residual_minval() + 6.0).abs() < 1e-12);
    }

    #[test]
    fn layout_symmetry() {
        assert!(z_symmetric_layout(4, 0.0) && z_symmetric_layout(4, 45.0) && z_symmetric_layout(2, 0.0) && z_symmetric_layout(0, 0.0));
        assert!(z_symmetric_layout(6, 0.0));
        assert!(!z_symmetric_layout(3, 0.0) && !z_symmetric_layout(4, 10.0) && !z_symmetric_layout(5, 0.0));
    }

    #[test]
    fn rejects_bad_grids() {
        let bad = |f: fn(&mut CfdOptions)| {
            let mut o = CfdOptions::default();
            f(&mut o);
            o.validate().unwrap_err().to_string()
        };
        assert!(bad(|o| o.machs = vec![0.0, 1.0]).contains("positive"));
        assert!(bad(|o| o.machs = vec![0.5, 0.5]).contains("sorted"));
        assert!(bad(|o| o.machs = vec![2.0, 1.0]).contains("sorted"));
        assert!(bad(|o| o.alphas_deg = vec![2.0, 4.0]).contains("include 0"));
        assert!(bad(|o| o.alphas_deg = vec![0.0, -1.0]).contains(">= 0"));
        assert!(bad(|o| o.alphas_deg = vec![0.0]).contains("at least one"));
        assert!(bad(|o| o.wall_size = 0.0).contains("wall_size"));
        assert!(bad(|o| o.convergence = 2.0).contains("convergence"));
    }

    #[test]
    fn new_options_defaults_aliases_and_validation() {
        let o = CfdOptions::default();
        assert_eq!((o.betas_deg.clone(), o.roll_damping, o.roll_rate_hat, o.shape_symmetry, o.base_treatment), (vec![0.0], false, 0.01, None, None));
        assert!(!o.general_table());
        // `cad` is an alias, `panel_mesh` is what is written.
        let c: CfdOptions = serde_json::from_str(r#"{"surface":"cad"}"#).unwrap();
        assert_eq!(c.surface, SurfaceKind::PanelMesh);
        assert!(serde_json::to_string(&c).unwrap().contains("\"panel_mesh\""));
        // Defaults are not serialised (hash of existing configurations).
        let j = serde_json::to_string(&o).unwrap();
        assert!(!j.contains("betas_deg") && !j.contains("roll_damping") && !j.contains("shape_symmetry") && !j.contains("base_treatment"));
        // STL + Euler needs an explicit base treatment (the message explains both options).
        let stl = CfdOptions { surface: SurfaceKind::Stl, ..Default::default() };
        let e = stl.validate().unwrap_err().to_string();
        assert!(e.contains("base_treatment") && e.contains("fairing") && e.contains("flat") && e.contains("MODIFIES"), "{e}");
        CfdOptions { base_treatment: Some(BaseTreatment::Flat), ..stl.clone() }.validate().unwrap();
        CfdOptions { base_treatment: Some(BaseTreatment::Fairing), ..stl.clone() }.validate().unwrap();
        assert!(CfdOptions { base_treatment: Some(BaseTreatment::Fairing), tail_fairing: 0.0, ..stl.clone() }
            .validate()
            .unwrap_err()
            .to_string()
            .contains("tail_fairing"));
        assert!(CfdOptions { base_treatment: Some(BaseTreatment::Flat), max_geometry_error: Some(0.0), ..stl.clone() }
            .validate()
            .unwrap_err()
            .to_string()
            .contains("max_geometry_error"));
        let p: CfdOptions =
            serde_json::from_str(r#"{"shape_symmetry":"pitch_plane","base_treatment":"fairing","betas_deg":[0,4],"roll_damping":true,"symmetry":false}"#)
                .unwrap();
        assert_eq!((p.shape_symmetry, p.base_treatment), (Some(ShapeSymmetry::PitchPlane), Some(BaseTreatment::Fairing)));
        p.validate().unwrap();
        assert!(p.general_table());
        let bad = |f: fn(&mut CfdOptions)| {
            let mut o = CfdOptions::default();
            f(&mut o);
            o.validate().unwrap_err().to_string()
        };
        assert!(bad(|o| o.betas_deg = vec![]).contains("betas_deg"));
        assert!(bad(|o| o.betas_deg = vec![0.0, -2.0]).contains("betas_deg"));
        assert!(bad(|o| o.betas_deg = vec![2.0, 4.0]).contains("start with 0"));
        assert!(bad(|o| o.betas_deg = vec![0.0, 4.0, 4.0]).contains("sorted"));
        assert!(bad(|o| o.roll_rate_hat = 0.0).contains("roll_rate_hat"));
        assert!(bad(|o| o.roll_rate_hat = 0.5).contains("roll_rate_hat"));
        assert!(bad(|o| {
            o.roll_damping = true;
            o.model = FlowModel::Rans;
        })
        .contains("roll_damping"));
        assert!(CfdOptions { surface: SurfaceKind::Stl, ..Default::default() }.general_table());
        assert_eq!(CfdOptions { surface: SurfaceKind::Stl, ..Default::default() }.shape(), ShapeSymmetry::None);
        assert_eq!(CfdOptions::default().shape(), ShapeSymmetry::Axisymmetric);
        assert!(y_symmetric_layout(4, 0.0) && y_symmetric_layout(4, 45.0) && y_symmetric_layout(3, 0.0) && y_symmetric_layout(0, 0.0));
        assert!(!y_symmetric_layout(4, 10.0) && !y_symmetric_layout(5, 10.0) && !y_symmetric_layout(3, 20.0));
    }

    #[test]
    fn solver_acceleration_options_are_validated_and_not_serialised_at_their_defaults() {
        let o = CfdOptions::default();
        assert_eq!(
            (o.multigrid, o.multigrid_cycle, o.min_iterations, o.stable_window),
            (None, MultigridCycle::W, DEFAULT_MIN_ITERATIONS, DEFAULT_STABLE_WINDOW)
        );
        let j = serde_json::to_string(&o).unwrap();
        assert!(!j.contains("multigrid") && !j.contains("min_iterations") && !j.contains("stable_window"), "{j}");
        let p: CfdOptions = serde_json::from_str(r#"{"multigrid":3,"multigrid_cycle":"v","min_iterations":120,"stable_window":50}"#).unwrap();
        p.validate().unwrap();
        assert_eq!((p.multigrid_levels(), p.multigrid_cycle, p.min_iterations, p.stable_window), (3, MultigridCycle::V, 120, 50));
        let j = serde_json::to_string(&p).unwrap();
        assert!(j.contains("\"multigrid\":3") && j.contains("\"multigrid_cycle\":\"v\"") && j.contains("min_iterations") && j.contains("stable_window"), "{j}");
        // RANS keeps the single grid unless asked.
        let r = CfdOptions { model: FlowModel::Rans, ..Default::default() };
        assert_eq!(r.multigrid_levels(), 0);
        assert_eq!(CfdOptions { model: FlowModel::Rans, multigrid: Some(2), ..Default::default() }.multigrid_levels(), 2);
        let bad = |f: fn(&mut CfdOptions)| {
            let mut o = CfdOptions::default();
            f(&mut o);
            o.validate().unwrap_err().to_string()
        };
        assert!(bad(|o| o.multigrid = Some(5)).contains("multigrid"));
        assert!(bad(|o| o.stable_window = 5).contains("stable_window"));
        assert!(bad(|o| {
            o.min_iterations = 60;
            o.stable_window = 80;
        })
        .contains("min_iterations"));
        assert!(serde_json::from_str::<CfdOptions>(r#"{"multigrid_cycle":"f"}"#).is_err());
    }

    #[test]
    fn size_factor_is_not_serialised_at_one_and_is_validated() {
        let o = CfdOptions::default();
        assert_eq!(o.size_factor, 1.0);
        assert!(!serde_json::to_string(&o).unwrap().contains("size_factor"));
        // An explicit 1 is the default: the same serialised options (so the same configuration hash and cache keys).
        let one: CfdOptions = serde_json::from_str(r#"{"size_factor":1.0}"#).unwrap();
        assert_eq!(serde_json::to_string(&one).unwrap(), serde_json::to_string(&o).unwrap());
        let p: CfdOptions = serde_json::from_str(r#"{"size_factor":0.794}"#).unwrap();
        p.validate().unwrap();
        let j = serde_json::to_string(&p).unwrap();
        assert!(j.contains("\"size_factor\":0.794"), "{j}");
        assert_eq!(serde_json::from_str::<CfdOptions>(&j).unwrap().size_factor, 0.794);
        // Euler up to 5, RANS up to 3 (the growth ratio 1.2^size_factor of the prism layer stays well below 2).
        for (v, euler, rans) in [
            (0.2, true, true),
            (3.0, true, true),
            (3.1, true, false),
            (5.0, true, false),
            (0.19, false, false),
            (5.1, false, false),
            (0.0, false, false),
            (-1.0, false, false),
            (f64::NAN, false, false),
            (f64::INFINITY, false, false),
        ] {
            for (opt, ok) in [(CfdOptions::default(), euler), (CfdOptions::rans(), rans)] {
                let r = CfdOptions { size_factor: v, ..opt }.validate();
                assert_eq!(r.is_ok(), ok, "{v}");
                if let Err(e) = r {
                    assert!(e.to_string().starts_with("[IY-C138]") && e.to_string().contains("size_factor"), "{e}");
                }
            }
        }
        let o = CfdOptions { size_factor: 0.5, wall_size: 0.004, yplus: 2.0, ..Default::default() };
        assert_eq!((o.level_wall_size(), o.level_yplus(), o.level_length(0.01)), (0.002, 1.0, 0.005));
    }

    #[test]
    fn size_factor_keeps_the_first_layer_in_its_yplus_regime() {
        let rans = |yplus: f64, f: f64| CfdOptions { yplus, size_factor: f, ..CfdOptions::rans() }.validate();
        // A resolved wall stays resolved: y+ 1 at 5 times coarser is 5, 2 at 3 times coarser is 6.
        assert!(rans(1.0, 0.63).is_ok() && rans(1.0, 3.0).is_ok() && rans(1.0, 0.2).is_ok());
        let e = rans(2.0, 3.0).unwrap_err().to_string();
        assert!(e.starts_with("[IY-C139]") && e.contains("y+ = 6"), "{e}");
        // A wall function stays in the log layer: 30 at 0.63 is 18.9, 100 at 3 is 300.
        assert!(rans(50.0, 1.0).is_ok() && rans(50.0, 0.7).is_ok() && rans(100.0, 1.4).is_ok());
        assert!(rans(30.0, 0.63).unwrap_err().to_string().starts_with("[IY-C139]"));
        assert!(rans(100.0, 3.0).unwrap_err().to_string().starts_with("[IY-C139]"));
        // Euler has no layer.
        assert!(CfdOptions { yplus: 2.0, size_factor: 3.0, ..Default::default() }.validate().is_ok());
    }

    #[test]
    fn rans_memory_warning_uses_the_scaled_wall_size() {
        let w = CfdOptions { size_factor: 0.5, ..CfdOptions::rans() }.warnings_for(64);
        assert!(w.len() == 1 && w[0].contains("wall_size = 0.005 x size_factor 0.5 = 0.0025 m"), "{w:?}");
        assert!(CfdOptions { wall_size: 0.003, size_factor: 2.0, ..CfdOptions::rans() }.warnings_for(64).is_empty());
    }

    #[test]
    fn oversubscription_is_a_warning() {
        let o = CfdOptions::default();
        assert!(o.warnings_for(20).is_empty());
        assert_eq!(o.warnings_for(8).len(), 1);
        // A fine RANS mesh warns about the memory per case; the same wall_size for Euler does not.
        let fine = CfdOptions { wall_size: 0.002, ..CfdOptions::rans() };
        let w = fine.warnings_for(64);
        assert!(w.len() == 1 && w[0].contains("wall_size = 0.002 m") && w[0].contains("19 GB at 3 mm") && w[0].contains("cfd-check"), "{w:?}");
        assert!(CfdOptions { wall_size: 0.004, ..CfdOptions::rans() }.warnings_for(64).is_empty());
        assert!(CfdOptions { wall_size: 0.002, ..Default::default() }.warnings_for(64).is_empty());
        o.validate().unwrap();
    }

    #[test]
    fn a_minimum_at_or_above_the_iteration_limit_is_a_warning() {
        // No decision can come before min_iterations: with min_iterations not below iterations every case runs to the limit.
        let w = CfdOptions { iterations: 2000, min_iterations: 3000, ..Default::default() }.warnings_for(64);
        assert!(w.len() == 1 && w[0].starts_with("[IY-C513] aero.cfd: min_iterations = 3000 is not below iterations = 2000"), "{w:?}");
        assert_eq!(CfdOptions { iterations: 2000, min_iterations: 2000, ..Default::default() }.warnings_for(64).len(), 1);
        assert!(CfdOptions { iterations: 2000, min_iterations: 1999, ..Default::default() }.warnings_for(64).is_empty());
        // The RANS defaults (4000, 400) do not warn.
        assert!(CfdOptions::rans().warnings_for(64).is_empty());
    }

    #[test]
    fn parses_and_rejects_unknown_fields() {
        let o: CfdOptions = serde_json::from_str(r#"{"model":"rans","surface":"stl","machs":[0.5,2.0]}"#).unwrap();
        assert_eq!(o.model, FlowModel::Rans);
        assert_eq!(o.surface, SurfaceKind::Stl);
        assert!(serde_json::from_str::<CfdOptions>(r#"{"bogus":1}"#).is_err());
    }
    #[test]
    fn rans_defaults_apply_only_to_values_left_unset() {
        // Euler: the familiar defaults, and nothing new is serialised.
        let e: CfdOptions = serde_json::from_str("{}").unwrap();
        assert_eq!((e.iterations, e.min_iterations, e.stable_window, e.wall_size), (3000, 100, 60, 0.002));
        assert_eq!(serde_json::to_string(&e).unwrap(), serde_json::to_string(&CfdOptions::default()).unwrap());
        assert!(!serde_json::to_string(&e).unwrap().contains("rans_base"));
        // RANS without explicit values: the RANS defaults.
        let r: CfdOptions = serde_json::from_str(r#"{"model":"rans"}"#).unwrap();
        assert_eq!((r.iterations, r.min_iterations, r.stable_window, r.wall_size), (4000, 400, 200, 0.005));
        r.validate().unwrap();
        assert_eq!(serde_json::to_string(&r).unwrap(), serde_json::to_string(&CfdOptions::rans()).unwrap());
        // Explicit values are kept, also when they equal the Euler defaults.
        let x: CfdOptions = serde_json::from_str(r#"{"model":"rans","iterations":3000,"min_iterations":100,"stable_window":60,"wall_size":0.002}"#).unwrap();
        assert_eq!((x.iterations, x.min_iterations, x.stable_window, x.wall_size), (3000, 100, 60, 0.002));
        // A serialised RANS configuration reads back unchanged.
        let back: CfdOptions = serde_json::from_str(&serde_json::to_string(&r).unwrap()).unwrap();
        assert_eq!((back.iterations, back.min_iterations, back.stable_window, back.wall_size), (4000, 400, 200, 0.005));
        // `deny_unknown_fields` still applies.
        assert!(serde_json::from_str::<CfdOptions>(r#"{"model":"rans","bogus":1}"#).is_err());
    }

    #[test]
    fn step_surface_options_are_validated() {
        // Parsing: `surface = "step"`, the file and the unit; defaults are not serialised.
        let o: CfdOptions = serde_json::from_str(r#"{"surface":"step","step_file":"cad/rocket.STEP","step_unit":"mm","base_treatment":"fairing"}"#).unwrap();
        assert_eq!((o.surface, o.step_unit), (SurfaceKind::Step, StepUnit::Mm));
        o.validate().unwrap();
        assert!(o.general_table() && o.surface_is_user_shape());
        assert_eq!(o.shape(), ShapeSymmetry::None);
        let j = serde_json::to_string(&CfdOptions::default()).unwrap();
        assert!(!j.contains("step_file") && !j.contains("step_unit"), "{j}");
        assert!(serde_json::from_str::<CfdOptions>(r#"{"step_unit":"furlong"}"#).is_err());
        let step = CfdOptions { surface: SurfaceKind::Step, base_treatment: Some(BaseTreatment::Flat), ..Default::default() };
        // The file is required and must be a CAD format OpenCASCADE reads.
        let e = step.validate().unwrap_err().to_string();
        assert!(e.contains("needs step_file"), "{e}");
        for f in ["r.step", "r.stp", "r.STP", "r.iges", "r.igs", "r.brep", "r.brp"] {
            CfdOptions { step_file: f.into(), ..step.clone() }.validate().unwrap();
        }
        for f in ["r.stl", "r", "r.obj"] {
            let e = CfdOptions { step_file: f.into(), ..step.clone() }.validate().unwrap_err().to_string();
            assert!(e.contains("STEP (.step, .stp), IGES (.iges, .igs) or BREP (.brep, .brp)"), "{e}");
        }
        // Euler needs a base treatment as for the STL; RANS does not.
        let e = CfdOptions { base_treatment: None, step_file: "r.step".into(), ..step.clone() }.validate().unwrap_err().to_string();
        assert!(e.contains("surface = \"step\" with model = \"euler\" needs base_treatment") && e.contains("MODIFIES the CAD shape"), "{e}");
        CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), ..CfdOptions::rans() }.validate().unwrap();
        let e = CfdOptions { step_file: "r.step".into(), base_treatment: Some(BaseTreatment::Fairing), tail_fairing: 0.0, ..step.clone() }
            .validate()
            .unwrap_err()
            .to_string();
        assert!(e.contains("tail_fairing"), "{e}");
        // The STEP options belong to the STEP surface.
        let e = CfdOptions { step_file: "r.step".into(), ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.contains("only used with surface = \"step\""), "{e}");
        assert!(CfdOptions { step_unit: StepUnit::In, ..Default::default() }.validate().is_err());
        assert_eq!((StepUnit::Auto.metres(), StepUnit::In.metres(), StepUnit::Mm.metres()), (None, Some(0.0254), Some(0.001)));
    }

    #[test]
    fn fin_size_parses_validates_and_resolves_per_model() {
        // Default `auto`, not serialised (existing configuration hashes stay).
        let o = CfdOptions::default();
        assert_eq!(o.fin_size, FinSize::Auto);
        assert!(!serde_json::to_string(&o).unwrap().contains("fin_size"));
        let a: CfdOptions = serde_json::from_str(r#"{"fin_size":"auto"}"#).unwrap();
        assert_eq!(a.fin_size, FinSize::Auto);
        let n: CfdOptions = serde_json::from_str(r#"{"fin_size":0.0005}"#).unwrap();
        assert_eq!(n.fin_size, FinSize::Size(0.0005));
        n.validate().unwrap();
        assert!(serde_json::to_string(&n).unwrap().contains("\"fin_size\":0.0005"));
        let back: CfdOptions = serde_json::from_str(&serde_json::to_string(&n).unwrap()).unwrap();
        assert_eq!(back.fin_size, FinSize::Size(0.0005));
        let e = serde_json::from_str::<CfdOptions>(r#"{"fin_size":"fine"}"#).unwrap_err().to_string();
        assert!(e.contains("fin_size must be \"auto\" or a size in metres"), "{e}");
        // auto: Euler a quarter of the fin thickness (at most wall_size), RANS wall_size; no fins: wall_size.
        assert_eq!(o.fin_size_for(Some(0.004)), 0.001);
        assert_eq!(CfdOptions { wall_size: 0.0008, ..Default::default() }.fin_size_for(Some(0.004)), 0.0008);
        assert_eq!(o.fin_size_for(None), o.wall_size);
        assert_eq!(o.fin_size_for(Some(0.0)), o.wall_size);
        let r = CfdOptions::rans();
        assert_eq!(r.fin_size_for(Some(0.004)), r.wall_size);
        // An explicit size applies to both models.
        assert_eq!(CfdOptions { fin_size: FinSize::Size(0.0015), ..CfdOptions::rans() }.fin_size_for(Some(0.004)), 0.0015);
        assert_eq!(CfdOptions { fin_size: FinSize::Size(0.0015), ..Default::default() }.fin_size_for(None), 0.0015);
        // Validation.
        let bad = |v: f64| CfdOptions { fin_size: FinSize::Size(v), ..Default::default() }.validate().unwrap_err().to_string();
        assert!(bad(0.0).contains("positive") && bad(f64::NAN).contains("positive"));
        assert!(bad(0.003).contains("larger than wall_size"), "{}", bad(0.003));
        assert!(bad(1e-5).contains("below wall_size / 50"), "{}", bad(1e-5));
        CfdOptions { fin_size: FinSize::Size(0.002), ..Default::default() }.validate().unwrap();
    }

    #[test]
    fn rans_surface_yplus_and_base_validation() {
        let e = CfdOptions { surface: SurfaceKind::Stl, ..CfdOptions::rans() }.validate().unwrap_err().to_string();
        assert!(e.contains("RANS needs the boundary-layer mesh, which is built only for the CAD surface"), "{e}");
        for y in [0.5, 1.0, 5.0, 30.0, 100.0, 150.0] {
            CfdOptions { yplus: y, ..CfdOptions::rans() }.validate().unwrap();
        }
        for y in [5.5, 10.0, 29.0, 151.0, 300.0] {
            let e = CfdOptions { yplus: y, ..CfdOptions::rans() }.validate().unwrap_err().to_string();
            assert!(e.contains("yplus") && e.contains("buffer layer"), "{e}");
        }
        // Euler ignores yplus (it is only checked for being positive).
        CfdOptions { yplus: 10.0, ..Default::default() }.validate().unwrap();
        assert!(!CfdOptions::rans().wall_function() && CfdOptions { yplus: 50.0, ..CfdOptions::rans() }.wall_function());
        assert!(!CfdOptions { yplus: 50.0, ..Default::default() }.wall_function());
        // The wall function is accepted but not verified: a warning.
        let w = CfdOptions { yplus: 50.0, ..CfdOptions::rans() }.warnings_for(64);
        assert!(w.len() == 1 && w[0].contains("yplus = 50 selects the standard wall function") && w[0].contains("not verified"), "{w:?}");
        assert!(CfdOptions::rans().warnings_for(64).is_empty() && CfdOptions { yplus: 50.0, ..Default::default() }.warnings_for(64).is_empty());
        // rans_base
        let r: CfdOptions = serde_json::from_str(r#"{"model":"rans","rans_base":"cfd"}"#).unwrap();
        assert!(r.base_from_cfd());
        assert!(serde_json::to_string(&r).unwrap().contains("\"rans_base\":\"cfd\""));
        assert!(!CfdOptions::rans().base_from_cfd() && !CfdOptions::default().base_from_cfd());
        let e = CfdOptions { rans_base: RansBase::Cfd, ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.contains("rans_base"), "{e}");
        assert!(serde_json::from_str::<CfdOptions>(r#"{"rans_base":"wake"}"#).is_err());
    }

    #[test]
    fn scheme_and_limiter_keys_parse_validate_and_resolve() {
        // Parsing: the names of the file; an unset key is not written back.
        for (text, scheme) in [("roe", Scheme::Roe), ("hllc", Scheme::Hllc), ("jst", Scheme::Jst)] {
            assert_eq!(serde_json::from_str::<CfdOptions>(&format!(r#"{{"scheme":"{text}"}}"#)).unwrap().scheme, scheme);
        }
        let l: CfdOptions = serde_json::from_str(r#"{"model":"rans","limiter":"van_albada_edge"}"#).unwrap();
        assert_eq!(l.limiter, Some(Limiter::VanAlbadaEdge));
        assert!(serde_json::to_string(&l).unwrap().contains("\"limiter\":\"van_albada_edge\""));
        assert_eq!(serde_json::from_str::<CfdOptions>(r#"{"limiter":"venkatakrishnan"}"#).unwrap().limiter, Some(Limiter::Venkatakrishnan));
        assert!(!serde_json::to_string(&CfdOptions::rans()).unwrap().contains("limiter"));
        assert!(!serde_json::to_string(&CfdOptions::default()).unwrap().contains("limiter"));
        // An unknown value is refused by name (like an unknown scheme).
        let e = serde_json::from_str::<CfdOptions>(r#"{"limiter":"minmod"}"#).unwrap_err().to_string();
        assert!(e.contains("unknown variant `minmod`") && e.contains("venkatakrishnan") && e.contains("van_albada_edge"), "{e}");
        assert!(serde_json::from_str::<CfdOptions>(r#"{"scheme":"ausm"}"#).is_err());
        // Euler: the edge-based limiter is an error; Venkatakrishnan written out is fine.
        let e = CfdOptions { limiter: Some(Limiter::VanAlbadaEdge), ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.starts_with("[IY-C140] ") && e.contains("model = \"rans\"") && e.contains("Venkatakrishnan"), "{e}");
        let e = CfdOptions { limiter: Some(Limiter::VanAlbadaEdge), scheme: Scheme::Hllc, ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.starts_with("[IY-C140] "), "{e}");
        CfdOptions { limiter: Some(Limiter::Venkatakrishnan), ..Default::default() }.validate().unwrap();
        // RANS accepts both limiters with Roe and with HLLC.
        for scheme in [Scheme::Roe, Scheme::Hllc] {
            for limiter in [None, Some(Limiter::Venkatakrishnan), Some(Limiter::VanAlbadaEdge)] {
                CfdOptions { scheme, limiter, ..CfdOptions::rans() }.validate().unwrap();
            }
        }
        // JST has no reconstruction: any limiter key is an error, whatever the model and the value.
        for model_opts in [CfdOptions::default(), CfdOptions::rans()] {
            for limiter in [Limiter::Venkatakrishnan, Limiter::VanAlbadaEdge] {
                let e = CfdOptions { scheme: Scheme::Jst, limiter: Some(limiter), ..model_opts.clone() }.validate().unwrap_err().to_string();
                assert!(e.starts_with("[IY-C141] ") && e.contains("scheme = \"jst\"") && e.contains(limiter.name()), "{e}");
            }
            CfdOptions { scheme: Scheme::Jst, ..model_opts }.validate().unwrap();
        }
        // The limiter the solver gets: none for JST, Venkatakrishnan for Euler, the key (default Venkatakrishnan) for RANS.
        let eff = |o: CfdOptions| o.effective_limiter();
        assert_eq!(Limiter::RANS_DEFAULT, Limiter::Venkatakrishnan);
        assert_eq!(eff(CfdOptions::default()), Some(Limiter::Venkatakrishnan));
        assert_eq!(eff(CfdOptions { scheme: Scheme::Hllc, ..Default::default() }), Some(Limiter::Venkatakrishnan));
        assert_eq!(eff(CfdOptions { scheme: Scheme::Jst, ..Default::default() }), None);
        assert_eq!(eff(CfdOptions::rans()), Some(Limiter::Venkatakrishnan));
        assert_eq!(eff(CfdOptions { scheme: Scheme::Hllc, ..CfdOptions::rans() }), Some(Limiter::Venkatakrishnan));
        assert_eq!(eff(CfdOptions { limiter: Some(Limiter::VanAlbadaEdge), ..CfdOptions::rans() }), Some(Limiter::VanAlbadaEdge));
        assert_eq!(eff(CfdOptions { limiter: Some(Limiter::Venkatakrishnan), ..CfdOptions::rans() }), Some(Limiter::Venkatakrishnan));
        assert_eq!(eff(CfdOptions { scheme: Scheme::Jst, ..CfdOptions::rans() }), None);
        // The cache stamp: only a RANS table whose limiter is not the Van Albada edge limiter of the first RANS keys carries it,
        // whatever the default is; the unset key and a spelled-out "venkatakrishnan" are one table.
        let stamp = |o: CfdOptions| o.table_limiter_stamp();
        assert_eq!(Limiter::TABLE_STAMP_BASE, Limiter::VanAlbadaEdge);
        assert_eq!(stamp(CfdOptions::rans()), Some("venkatakrishnan"));
        assert_eq!(stamp(CfdOptions { limiter: Some(Limiter::Venkatakrishnan), ..CfdOptions::rans() }), Some("venkatakrishnan"));
        assert_eq!(stamp(CfdOptions { limiter: Some(Limiter::VanAlbadaEdge), ..CfdOptions::rans() }), None);
        assert_eq!(stamp(CfdOptions { scheme: Scheme::Hllc, limiter: Some(Limiter::VanAlbadaEdge), ..CfdOptions::rans() }), None);
        assert_eq!(stamp(CfdOptions { scheme: Scheme::Hllc, ..CfdOptions::rans() }), Some("venkatakrishnan"));
        assert_eq!(stamp(CfdOptions { scheme: Scheme::Jst, ..CfdOptions::rans() }), None);
        assert_eq!(stamp(CfdOptions::default()), None);
        assert_eq!(stamp(CfdOptions { limiter: Some(Limiter::Venkatakrishnan), ..Default::default() }), None);
        assert_eq!(stamp(CfdOptions { scheme: Scheme::Hllc, ..Default::default() }), None);
    }

    #[test]
    fn nondimensional_key_parses_validates_and_names_the_units() {
        // Parsing: a bool, unset when absent; written when set (an unset key and `false` are different settings of RANS).
        let parse = |t: &str| serde_json::from_str::<CfdOptions>(t).unwrap();
        assert_eq!(parse(r#"{"model":"rans"}"#).nondimensional, None);
        assert_eq!((CfdOptions::default().nondimensional, CfdOptions::rans().nondimensional), (None, None));
        let on = parse(r#"{"model":"rans","nondimensional":true}"#);
        assert_eq!(on.nondimensional, Some(true));
        assert!(serde_json::to_string(&on).unwrap().contains("\"nondimensional\":true"));
        let off = parse(r#"{"model":"rans","nondimensional":false}"#);
        assert_eq!(off.nondimensional, Some(false));
        assert!(serde_json::to_string(&off).unwrap().contains("\"nondimensional\":false"));
        for o in [parse(r#"{"model":"rans"}"#), CfdOptions::rans(), CfdOptions::default()] {
            assert!(!serde_json::to_string(&o).unwrap().contains("nondimensional"));
        }
        assert!(serde_json::from_str::<CfdOptions>(r#"{"nondimensional":"yes"}"#).is_err());
        // RANS: allowed with either limiter and either flux; the units line follows the key, unset means non-dimensional.
        for scheme in [Scheme::Roe, Scheme::Hllc] {
            for limiter in [None, Some(Limiter::Venkatakrishnan), Some(Limiter::VanAlbadaEdge)] {
                let base = CfdOptions { scheme, limiter, ..CfdOptions::rans() };
                for (key, nd) in [(None, true), (Some(true), true), (Some(false), false)] {
                    let o = CfdOptions { nondimensional: key, ..base.clone() };
                    o.validate().unwrap();
                    assert_eq!(o.is_nondimensional(), nd, "{scheme:?} {limiter:?} {key:?}");
                    assert_eq!(o.ref_dimensionalization(), if nd { "FREESTREAM_PRESS_EQ_ONE" } else { "DIMENSIONAL" });
                }
            }
        }
        assert_eq!(CfdOptions::rans().ref_dimensionalization(), "FREESTREAM_PRESS_EQ_ONE");
        // Euler: an explicit `true` is an error, the key unset or false is fine, and the Euler units are SI whatever reached
        // the accessor.
        let e = CfdOptions { nondimensional: Some(true), ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.starts_with("[IY-C142] ") && e.contains("model = \"rans\""), "{e}");
        CfdOptions { nondimensional: Some(false), ..Default::default() }.validate().unwrap();
        CfdOptions::default().validate().unwrap();
        for key in [None, Some(false), Some(true)] {
            assert!(!CfdOptions { nondimensional: key, ..Default::default() }.is_nondimensional());
            assert_eq!(CfdOptions { nondimensional: key, ..Default::default() }.ref_dimensionalization(), "DIMENSIONAL");
        }
        // JST: an explicit `true` is an error as the limiter key is (IY-C141); Euler is named first. The key unset (and false)
        // is a valid configuration in SI units.
        let j = CfdOptions { scheme: Scheme::Jst, nondimensional: Some(true), ..CfdOptions::rans() }.validate().unwrap_err().to_string();
        assert!(j.starts_with("[IY-C143] ") && j.contains("scheme = \"jst\""), "{j}");
        let ej = CfdOptions { scheme: Scheme::Jst, nondimensional: Some(true), ..Default::default() }.validate().unwrap_err().to_string();
        assert!(ej.starts_with("[IY-C142] "), "{ej}");
        for key in [None, Some(false)] {
            let o = CfdOptions { scheme: Scheme::Jst, nondimensional: key, ..CfdOptions::rans() };
            o.validate().unwrap();
            assert!(!o.is_nondimensional());
            assert_eq!(o.ref_dimensionalization(), "DIMENSIONAL");
        }
    }

    #[test]
    fn tip_refinement_key_parses_validates_and_is_written_only_when_set() {
        let parse = |t: &str| serde_json::from_str::<CfdOptions>(t).unwrap();
        let step = |o: CfdOptions| CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), ..o };
        // Unset: on for RANS, off for Euler; not written.
        let unset = parse(r#"{"model":"rans","surface":"step","step_file":"r.step"}"#);
        assert_eq!(unset.tip_refinement, None);
        assert!(unset.tip_refinement_enabled() && unset.refines_tip_edges());
        assert!(!CfdOptions::default().tip_refinement_enabled() && !CfdOptions::default().refines_tip_edges());
        assert!(!serde_json::to_string(&unset).unwrap().contains("tip_refinement"));
        // `true` and `false` are written as set; `false` switches it off.
        let on = parse(r#"{"model":"rans","surface":"step","step_file":"r.step","tip_refinement":true}"#);
        let off = parse(r#"{"model":"rans","surface":"step","step_file":"r.step","tip_refinement":false}"#);
        assert!(on.refines_tip_edges() && !off.refines_tip_edges() && !off.tip_refinement_enabled());
        assert!(serde_json::to_string(&on).unwrap().contains("\"tip_refinement\":true"));
        assert!(serde_json::to_string(&off).unwrap().contains("\"tip_refinement\":false"));
        assert!(serde_json::from_str::<CfdOptions>(r#"{"tip_refinement":"yes"}"#).is_err());
        for o in [unset, on, off] {
            o.validate().unwrap();
        }
        // RANS on the rebuilt geometry: enabled (recorded as not applicable) but no mesh of the CAD B-rep to refine.
        let cad = CfdOptions::rans();
        assert!(cad.tip_refinement_enabled() && !cad.refines_tip_edges());
        CfdOptions { tip_refinement: Some(false), ..CfdOptions::rans() }.validate().unwrap();
        // Explicit `true`: an error with Euler (any surface) and with RANS off the CAD B-rep.
        let e = step(CfdOptions { tip_refinement: Some(true), base_treatment: Some(BaseTreatment::Flat), ..Default::default() })
            .validate()
            .unwrap_err()
            .to_string();
        assert!(e.starts_with("[IY-C144] ") && e.contains("model = \"rans\""), "{e}");
        let e = CfdOptions { tip_refinement: Some(true), ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.starts_with("[IY-C144] "), "{e}");
        let e = CfdOptions { tip_refinement: Some(true), ..CfdOptions::rans() }.validate().unwrap_err().to_string();
        assert!(e.starts_with("[IY-C145] ") && e.contains("surface = \"step\""), "{e}");
        // `false` is accepted everywhere.
        CfdOptions { tip_refinement: Some(false), ..Default::default() }.validate().unwrap();
        step(CfdOptions { tip_refinement: Some(false), base_treatment: Some(BaseTreatment::Flat), ..Default::default() }).validate().unwrap();
    }

    #[test]
    fn wake_refinement_key_parses_validates_and_is_written_only_when_true() {
        let parse = |t: &str| serde_json::from_str::<CfdOptions>(t).unwrap();
        // Unset and `false` are one setting: off, not written (the serialised options, and with them the cache keys, of the
        // configurations without the key are unchanged).
        let unset = parse(r#"{"model":"rans"}"#);
        let off = parse(r#"{"model":"rans","wake_refinement":false}"#);
        assert!(!unset.wake_refinement && !unset.refines_wake() && !off.refines_wake());
        assert_eq!(serde_json::to_string(&unset).unwrap(), serde_json::to_string(&off).unwrap());
        assert!(!serde_json::to_string(&off).unwrap().contains("wake_refinement"));
        // `true` with RANS: on and written, on both RANS surfaces.
        let on = parse(r#"{"model":"rans","wake_refinement":true}"#);
        assert!(on.refines_wake() && serde_json::to_string(&on).unwrap().contains("\"wake_refinement\":true"));
        on.validate().unwrap();
        let step = CfdOptions { surface: SurfaceKind::Step, step_file: "r.step".into(), wake_refinement: true, ..CfdOptions::rans() };
        step.validate().unwrap();
        assert!(step.refines_wake());
        assert!(serde_json::from_str::<CfdOptions>(r#"{"wake_refinement":"yes"}"#).is_err());
        // `true` with Euler: an error; `false` is accepted.
        let e = CfdOptions { wake_refinement: true, ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.starts_with("[IY-C146] ") && e.contains("model = \"rans\""), "{e}");
        CfdOptions { wake_refinement: false, ..Default::default() }.validate().unwrap();
        assert!(!CfdOptions { wake_refinement: true, ..Default::default() }.refines_wake());
    }

    #[test]
    fn the_recheck_keys_default_to_the_cold_stalls_and_the_table_coefficients_and_are_written_only_when_changed() {
        let parse = |t: &str| serde_json::from_str::<CfdOptions>(t).unwrap();
        // Unset and the spelled-out defaults are one setting, not written (the cache keys of the configurations without the keys
        // are unchanged).
        let unset = parse(r#"{"model":"rans"}"#);
        let spelled = parse(r#"{"model":"rans","recheck_stalls":"cold","recheck_match":"table"}"#);
        assert_eq!((unset.recheck_stalls, unset.recheck_match), (RecheckStalls::Cold, RecheckMatch::Table));
        assert_eq!(serde_json::to_string(&unset).unwrap(), serde_json::to_string(&spelled).unwrap());
        assert!(!serde_json::to_string(&spelled).unwrap().contains("recheck"));
        // The other values are written, so that they enter the cache key of the table.
        let other = parse(r#"{"model":"rans","recheck_stalls":"any","recheck_match":"full"}"#);
        assert_eq!((other.recheck_stalls, other.recheck_match), (RecheckStalls::Any, RecheckMatch::Full));
        let text = serde_json::to_string(&other).unwrap();
        assert!(text.contains("\"recheck_stalls\":\"any\"") && text.contains("\"recheck_match\":\"full\""), "{text}");
        other.validate().unwrap();
        assert!(serde_json::from_str::<CfdOptions>(r#"{"recheck_stalls":"warm"}"#).is_err());
        assert!(serde_json::from_str::<CfdOptions>(r#"{"recheck_match":"all"}"#).is_err());
        // Euler solves no stall again: a value other than the default is an error, the defaults are accepted.
        let e = CfdOptions { recheck_stalls: RecheckStalls::Any, ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.starts_with("[IY-C150] aero.cfd.recheck_stalls") && e.contains("model = \"rans\""), "{e}");
        let e = CfdOptions { recheck_match: RecheckMatch::Full, ..Default::default() }.validate().unwrap_err().to_string();
        assert!(e.starts_with("[IY-C151] aero.cfd.recheck_match") && e.contains("model = \"rans\""), "{e}");
        CfdOptions { recheck_stalls: RecheckStalls::Cold, recheck_match: RecheckMatch::Table, ..Default::default() }.validate().unwrap();
    }

    #[test]
    fn validation_errors_and_warnings_start_with_their_code() {
        let err = |o: CfdOptions| o.validate().unwrap_err().to_string();
        assert!(err(CfdOptions { machs: vec![], ..Default::default() }).starts_with("[IY-C100] aero.cfd.machs"));
        assert!(err(CfdOptions { farfield: 3.0, ..Default::default() }).starts_with("[IY-C128] aero.cfd.farfield"));
        assert!(err(CfdOptions { iterations: 0, ..Default::default() }).starts_with("[IY-C130] "));
        assert!(err(CfdOptions { su2: " ".into(), ..Default::default() }).starts_with("[IY-C135] "));
        let w = CfdOptions { yplus: 50.0, ..CfdOptions::rans() }.warnings_for(64);
        assert!(w.len() == 1 && w[0].starts_with("[IY-C512] aero.cfd: yplus"), "{w:?}");
        let w = CfdOptions { ranks_per_case: 8, parallel_cases: 8, ..Default::default() }.warnings_for(4);
        assert!(w[0].starts_with("[IY-C510] "), "{w:?}");
    }
}
